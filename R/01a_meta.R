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
  n <- lapply(c(fg = "fg", mvp = "mvp", aou = "aou"), function(co) { v <- counts[[co]]; if (is.null(v) || anyNA(v)) c(0, 0) else as.numeric(v) })
  data.frame(phenotype = trait, disease = disease, n_cases = sum(vapply(n, `[`, 0, 1)), n_controls = sum(vapply(n, `[`, 0, 2)),
             fg_n_cases = n$fg[1], fg_n_controls = n$fg[2], mvp_n_cases = n$mvp[1], mvp_n_controls = n$mvp[2],
             aou_n_cases = n$aou[1], aou_n_controls = n$aou[2], age_trend_tau = age_trend_tau,
             neff = sum(vapply(n, function(v) if (all(v > 0)) compute_neff(v[1], v[2]) else 0, 0)))
}

# --- Files ---------------------------------------------------------------------------------------
read_gz <- function(path, select, ...) fread(cmd = paste("zcat", shQuote(path)), sep = "\t", na.strings = c("NA", ""), select = select, showProgress = FALSE, ...)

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

# Combine the cohorts of every disease in `cohorts` (candidate_cohorts.tsv) and write the files and manifest
# that 01_munge.R reads. left_out: data.table(finngen_endpoint, cohort) from the agreement rule.
run_meta <- function(cohorts, root, left_out = data.table(finngen_endpoint = character(), cohort = character())) {
  out_dir <- file.path(root, "data/meta/bothsex_meta"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  code <- function(x) gsub(".", "_", x, fixed = TRUE)
  rows <- lapply(seq_len(nrow(cohorts)), function(i) {
    r <- cohorts[i]; ep <- r$finngen_endpoint; skip <- left_out[finngen_endpoint == ep, cohort]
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
    f <- file.path(out_dir, paste0(ep, "_meta_out.tsv.gz"))
    fwrite(combine_cohorts(fg, others), paste0(f, ".part"), sep = "\t", na = "NA", quote = FALSE, compress = "gzip")
    file.rename(paste0(f, ".part"), f)
    meta_manifest_row(ep, r$indicator, counts, r$age_trend_tau)
  })
  manifest <- do.call(rbind, rows)
  save(manifest, file = file.path(root, "data/meta/bothsex_meta_manifest.rda"))
  fwrite(manifest, file.path(root, "data/meta/bothsex_meta_manifest.tsv"), sep = "\t")
  invisible(manifest)
}

read_cohorts <- function(path) fread(path, sep = "\t", na.strings = NULL, colClasses = list(character = c("mvp_phecode", "allofus_phecodeX")))
