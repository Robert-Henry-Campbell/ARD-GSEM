# Combining the discovery cohorts (plan section 3.3): put a cohort's GWAS on FinnGen's variants, then
# fixed-effect inverse-variance meta-analysis. Inputs are data.tables; the command-line wrappers are
# nonukb/scripts/aou_align.R and nonukb/scripts/run_meta.R. UK Biobank columns are refused.

# fg: CHR POS REF ALT af_alt (FinnGen's variants). x: CHR POS REF ALT ea beta se p af (af of `ea`).
# Matched by position and alleles: exact first, then REF/ALT swapped, then (single-nucleotide variants only)
# the other strand. Effects are returned for FinnGen's ALT. Variants whose frequency differs from
# FinnGen's by more than af_max_diff are dropped. Returns row (index in fg), beta, se, p, af_alt; the
# attribute "counts" records each step.
align_to_fg <- function(fg, x, af_max_diff = 0.2) {
  comp <- function(a) chartr("ACGT", "TGCA", a)
  x <- x[is.finite(beta) & is.finite(se) & se > 0]
  m <- merge(fg[, .(row = .I, CHR, POS, REF, ALT, fg_af = af_alt)],
             x[, .(CHR, POS, ref = REF, alt = ALT, ea, beta, se, p, af)], by = c("CHR", "POS"), allow.cartesian = TRUE)
  m[, snv := nchar(ref) == 1L & nchar(alt) == 1L]
  m[, how := fcase(ref == REF & alt == ALT, 1L, ref == ALT & alt == REF, 2L,
                   snv & comp(ref) == REF & comp(alt) == ALT, 3L, snv & comp(ref) == ALT & comp(alt) == REF, 4L)]
  m <- m[!is.na(how)]
  setorder(m, row, how)
  m <- m[!duplicated(row)]
  m[, ea_fg := fifelse(how >= 3L, comp(ea), ea)]
  stopifnot(m[, all(ea_fg == ALT | ea_fg == REF)])
  m[, flip := ea_fg != ALT]
  m[, `:=`(beta = fifelse(flip, -beta, beta), af_alt = fifelse(flip, 1 - af, af))]
  far <- m[, !is.na(af_alt) & !is.na(fg_af) & abs(af_alt - fg_af) > af_max_diff]
  out <- m[!far, .(row, beta, se, p, af_alt)]
  setattr(out, "counts", c(input = nrow(x), exact = m[, sum(how == 1L)], swapped = m[, sum(how == 2L)],
                           other_strand = m[, sum(how >= 3L)], flipped = m[, sum(flip)], af_dropped = sum(far), kept = nrow(out)))
  out[]
}

# Fixed-effect inverse-variance meta-analysis across the columns of B (effects) and S (standard errors).
# A cohort without a variant is NA there. het_p is Cochran's Q (NA where one cohort has the variant).
ivw_meta <- function(B, S) {
  has <- is.finite(B) & is.finite(S) & S > 0
  W <- ifelse(has, 1 / S^2, 0); B0 <- ifelse(has, B, 0)
  w <- rowSums(W); k <- rowSums(has)
  beta <- rowSums(W * B0) / w; se <- 1 / sqrt(w)
  Q <- rowSums(W * (B0 - beta)^2)
  data.table(beta = fifelse(k > 0, beta, NA_real_), se = fifelse(k > 0, se, NA_real_),
             pval = fifelse(k > 0, pmax(2 * pnorm(-abs(beta / se)), 1e-300), NA_real_),   # never exactly 0: munge takes its quantile
             n_cohorts = k, het_p = fifelse(k > 1, pchisq(Q, k - 1, lower.tail = FALSE), NA_real_))
}

# fg: CHR POS REF ALT rsid beta se af_alt. others: named list (mvp, aou) of align_to_fg() results; a cohort
# left out by the agreement rule is simply not in the list. Returns the file 01_munge.R reads.
combine_cohorts <- function(fg, others = list()) {
  stopifnot(all(names(others) %in% c("mvp", "aou")))
  out <- fg[, .(`#CHR` = CHR, POS, REF, ALT, SNP = sub(",.*", "", rsid), rsid = sub(",.*", "", rsid),
                fg_beta = beta, fg_se = se, fg_af_alt = af_alt)]
  for (co in c("mvp", "aou")) {
    b <- s <- f <- rep(NA_real_, nrow(fg)); a <- others[[co]]
    if (!is.null(a)) { b[a$row] <- a$beta; s[a$row] <- a$se; f[a$row] <- a$af_alt }
    out[, paste0(co, c("_beta", "_se", "_af_alt")) := list(b, s, f)]
  }
  co <- c("fg", "mvp", "aou")
  out <- cbind(out, ivw_meta(as.matrix(out[, paste0(co, "_beta"), with = FALSE]), as.matrix(out[, paste0(co, "_se"), with = FALSE])))
  assert_no_ukb_columns(names(out), "the combined GWAS")
  out[n_cohorts > 0]
}

# One manifest row per disease: each cohort's cases and controls (0 for a cohort left out) and their sums.
# `counts`: named list fg/mvp/aou of c(cases, controls). The age trend and Neff decide between near-duplicates.
meta_manifest_row <- function(trait, disease, counts, age_trend_tau = NA_real_) {
  if (!all(vapply(counts, function(v) length(v) == 2L && all(is.finite(v)) && all(v > 0), NA))) stop(trait, ": cases and controls of a cohort are missing", call. = FALSE)
  n <- lapply(c(fg = "fg", mvp = "mvp", aou = "aou"), function(co) if (is.null(counts[[co]])) c(0, 0) else as.numeric(counts[[co]]))
  data.frame(phenotype = trait, disease = disease, n_cases = sum(vapply(n, `[`, 0, 1)), n_controls = sum(vapply(n, `[`, 0, 2)),
             fg_n_cases = n$fg[1], fg_n_controls = n$fg[2], mvp_n_cases = n$mvp[1], mvp_n_controls = n$mvp[2],
             aou_n_cases = n$aou[1], aou_n_controls = n$aou[2], age_trend_tau = age_trend_tau,
             neff = sum(vapply(n, function(v) if (all(v > 0)) compute_neff(v[1], v[2]) else 0, 0)))
}

# --- Does a cohort's GWAS measure the same disease as FinnGen's? (plan section 3.3) -----------------------------------------
# The rule (decided 15 Dec 2026): a cohort leaves a disease if its genetic correlation with FinnGen's GWAS is confidently below 0.8,
# that is, if the upper 95% limit is. The limit is Fieller's: is covariance - 0.8 sqrt(h2 x h2) below zero, given the jackknifed errors
# of all three? (The usual limit, rg + 1.96 se, errs more often when a heritability is weak: 3 to 8% at the boundary, against 2 to 4%.)
# A correlation that cannot be estimated gives no such confidence: that cohort stays, with the small weight its size gives it.
genetic_correlations <- function(ld, min_rg = 0.8) {
  k <- nrow(ld$S); nm <- colnames(ld$S); ij <- which(lower.tri(ld$S, diag = TRUE), arr.ind = TRUE); at <- function(a, b) which(ij[, 1] == max(a, b) & ij[, 2] == min(a, b))
  rbindlist(apply(utils::combn(k, 2L), 2L, function(p) {
    v <- c(at(p[1], p[2]), at(p[1], p[1]), at(p[2], p[2])); V <- ld$V[v, v]; h <- diag(ld$S)[p]; s <- sqrt(prod(pmax(h, 0))); x <- ld$S[p[1], p[2]]
    err <- function(r) sqrt(drop(c(1, -r * s / (2 * h)) %*% V %*% c(1, -r * s / (2 * h))))       # of covariance - r sqrt(h2 x h2), delta method
    if (s > 0) data.table(a = nm[p[1]], b = nm[p[2]], rg = x / s, se = err(x / s) / s, z_below = (x - min_rg * s) / err(min_rg), intercept = ld$I[p[1], p[2]])
    else data.table(a = nm[p[1]], b = nm[p[2]], rg = NA_real_, se = NA_real_, z_below = NA_real_, intercept = ld$I[p[1], p[2]])
  }, simplify = FALSE))
}
disagrees <- function(z_below) !is.na(z_below) & z_below < -qnorm(0.975)

# Effects of another cohort against FinnGen's at FinnGen's lead variants (P < 5e-8, the strongest per 1-Mb window): sign and slope.
lead_agreement <- function(fg, x) {
  h <- fg[x$row, .(CHR, w = POS %/% 1000000L, z = abs(beta / se), b = beta)][, `:=`(bx = x$beta, wt = 1 / x$se^2)][z > qnorm(1 - 2.5e-8)][order(-z)]
  h <- h[!duplicated(h[, .(CHR, w)])]
  if (!nrow(h)) return(data.table(n_lead = 0L, same_sign = 0L, slope = NA_real_, slope_se = NA_real_))
  data.table(n_lead = nrow(h), same_sign = h[, sum(sign(b) == sign(bx))], slope = h[, sum(wt * b * bx) / sum(wt * b^2)], slope_se = h[, 1 / sqrt(sum(wt * b^2))])
}

# One disease: LD-score regression of each cohort's GWAS together. others, counts: as in run_meta(). Works in `dir`.
check_cohorts <- function(fg, others, counts, hm3, ld_scores, dir) {
  old <- setwd(dir); on.exit(setwd(old)); snps <- fread(hm3, select = "SNP")$SNP
  d <- c(list(fg = fg[, .(row = .I, beta, se, af_alt)]), others); fg[, SNP := sub(",.*", "", rsid)]
  n <- lapply(counts[names(d)], as.numeric); neff <- vapply(n, function(v) compute_neff(v[1], v[2]), 0); K <- vapply(n, function(v) v[1] / sum(v), 0)
  for (co in names(d)) {
    x <- cbind(d[[co]], fg[d[[co]]$row, .(SNP, A1 = ALT, A2 = REF)])[SNP %in% snps & is.finite(beta) & is.finite(se) & se > 0]
    fwrite(x[, .(SNP, A1, A2, effect = beta, SE = se, MAF = pmin(af_alt, 1 - af_alt), P = pmax(2 * pnorm(-abs(beta / se)), 1e-300))], paste0(co, ".tsv"), sep = "\t")
    GenomicSEM::munge(files = paste0(co, ".tsv"), hm3 = hm3, trait.names = co, N = neff[[co]], maf.filter = 0.01, log.name = co)
  }
  f <- paste0(names(d), ".sumstats.gz"); z <- lapply(f, function(p) fread(cmd = paste("zcat", p))$Z)
  if (length(d) > 1L) ld <- GenomicSEM::ldsc(f, rep(0.5, length(d)), K, ld_scores, ld_scores, names(d), stand = FALSE, ldsc.log = "cohorts")
  else { ld <- GenomicSEM::ldsc(rep(f, 2L), c(0.5, 0.5), rep(K, 2L), ld_scores, ld_scores, c("fg", "again"), stand = FALSE, ldsc.log = "cohorts")   # it needs two traits
    ld <- list(S = ld$S[1, 1, drop = FALSE], V = ld$V[1, 1, drop = FALSE], I = ld$I[1, 1, drop = FALSE]) }
  h2 <- data.table(cohort = names(d), neff = round(neff), snps = lengths(z), mean_chi2 = vapply(z, function(v) mean(v^2), 0), h2 = diag(ld$S),
                   h2_se = sqrt(diag(ld$V)[vech_diag_index(length(d))]), intercept = diag(ld$I))
  leads <- rbindlist(lapply(others, lead_agreement, fg = fg), idcol = "b")
  list(h2 = h2, rg = if (length(d) > 1L) merge(genetic_correlations(ld), leads[, a := "fg"], by = c("a", "b"), all.x = TRUE, sort = FALSE))
}

# --- Files ---------------------------------------------------------------------------------------
# Only the columns asked for leave the pipe, because fread unpacks it to disk first.
read_gz <- function(path, select, ...) {
  i <- match(select, strsplit(system(paste("zcat", shQuote(path), "2>/dev/null | head -n 1"), intern = TRUE), "\t")[[1]])
  if (anyNA(i)) stop(path, " has no column ", paste(select[is.na(i)], collapse = ", "), call. = FALSE)
  fread(cmd = sprintf("zcat %s | cut -f%s", shQuote(path), paste(sort(i), collapse = ",")), sep = "\t", na.strings = c("NA", ""), select = select, showProgress = FALSE, ...)
}

# A slimmed FinnGen file. Only FinnGen's own columns are read: older files also carry UK Biobank's.
read_fg <- function(path) {
  cols <- c("#CHR", "POS", "REF", "ALT", "rsid", "fg_beta", "fg_sebeta", "fg_af_alt")
  assert_no_ukb_columns(cols, path)
  d <- read_gz(path, cols, colClasses = list(character = c("#CHR", "rsid")))
  setnames(d, cols, c("CHR", "POS", "REF", "ALT", "rsid", "beta", "se", "af_alt"))
  d[]
}

# An All of Us "All by All" file as delivered; chromosome names as FinnGen's (1-22, 23 = X).
read_aou_raw <- function(path) {
  d <- read_gz(path, c("CHR", "POS", "REF", "ALT", "EFFECT_ALLELE", "BETA", "SE", "P", "EAF"), colClasses = list(character = "CHR"))
  setnames(d, c("EFFECT_ALLELE", "BETA", "SE", "P", "EAF"), c("ea", "beta", "se", "p", "af"))
  d[, CHR := sub("^X$", "23", sub("^chr", "", CHR))]
  d[]
}

# A cohort's GWAS already on FinnGen's variants (mvp_align.R, aou_align.R): columns <prefix>_beta etc.
read_aligned <- function(path, prefix, fg) {
  cols <- c("#CHR", "POS", "REF", "ALT", paste0(prefix, c("_beta", "_sebeta", "_af_alt")))
  d <- read_gz(path, cols, colClasses = list(character = "#CHR"))
  setnames(d, cols, c("CHR", "POS", "REF", "ALT", "beta", "se", "af_alt"))
  d[, row := fg[d, on = c("CHR", "POS", "REF", "ALT"), which = TRUE, mult = "first"]]
  if (anyNA(d$row)) stop(sprintf("%s holds %d variants that are not in the FinnGen file: aligned to another file?", path, sum(is.na(d$row))), call. = FALSE)
  d[]
}

# One disease's files: FinnGen's GWAS, the other cohorts on its variants, and every cohort's cases and controls. r: a row of candidate_cohorts.tsv.
read_disease <- function(r, root, skip = character()) {
  ep <- r$finngen_endpoint; code <- function(x) gsub(".", "_", x, fixed = TRUE)
  fg <- read_fg(file.path(root, "data/slim", paste0(ep, ".all.tsv.gz")))
  others <- list(); counts <- list(fg = c(r$fg_cases, r$fg_controls))
  if (nzchar(r$mvp_phecode) && !"mvp" %in% skip) {
    others$mvp <- read_aligned(file.path(root, "data/mvp_aligned", sprintf("%s.Phe_%s.GIA.tsv.gz", ep, code(r$mvp_phecode))), "MVP_EUR", fg)
    counts$mvp <- c(r$mvp_cases_EUR, r$mvp_controls_EUR)
  }
  if (r$allofus_delivered == "yes" && !"aou" %in% skip) {
    others$aou <- read_aligned(file.path(root, "data/aou_aligned", sprintf("%s.%s.tsv.gz", ep, r$allofus_phecodeX)), "AOU_EUR", fg)
    counts$aou <- c(r$allofus_cases_EUR, r$allofus_controls_EUR)
  }
  list(fg = fg, others = others, counts = counts)
}

# Combine the cohorts of every disease in `cohorts` (candidate_cohorts.tsv) and write the files and manifest
# that 01_munge.R reads. left_out: data.table(finngen_endpoint, cohort) from the agreement rule.
run_meta <- function(cohorts, root, left_out = data.table(finngen_endpoint = character(), cohort = character()), cores = 1L) {
  out_dir <- file.path(root, "data/meta/bothsex_meta"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  rows <- parallel::mclapply(seq_len(nrow(cohorts)), function(i) {
    r <- cohorts[i]; ep <- r$finngen_endpoint; x <- read_disease(r, root, left_out[finngen_endpoint == ep, cohort])
    f <- file.path(out_dir, paste0(ep, "_meta_out.tsv.gz"))
    fwrite(combine_cohorts(x$fg, x$others), paste0(f, ".part"), sep = "\t", na = "NA", quote = FALSE, compress = "gzip")
    file.rename(paste0(f, ".part"), f)
    meta_manifest_row(ep, r$indicator, x$counts, r$age_trend_tau)
  }, mc.cores = cores, mc.preschedule = FALSE)
  bad <- !vapply(rows, is.data.frame, logical(1)); if (any(bad)) stop(paste(cohorts$finngen_endpoint[bad], vapply(rows[bad], function(e) paste(e, collapse = " "), ""), collapse = "; "), call. = FALSE)
  manifest <- do.call(rbind, rows)
  save(manifest, file = file.path(root, "data/meta/bothsex_meta_manifest.rda"))
  fwrite(manifest, file.path(root, "data/meta/bothsex_meta_manifest.tsv"), sep = "\t")
  invisible(manifest)
}

read_cohorts <- function(path) fread(path, sep = "\t", na.strings = NULL, colClasses = list(character = c("mvp_phecode", "allofus_phecodeX")))
