# UK Biobank replication of the frozen model (decision 29; plan 2.2, 5.3 and 9.5), run only after the freeze: a REGENIE GWAS of the model's
# diseases on FinnGen's own ICD-10 lists (nonukb/map_draft/ukb_indicator_map.tsv), the frozen model refitted to it, its loadings set against
# discovery's (Genomic SEM's local SRMD, from both samples' GWAS in one LD-score regression), and B4's test of the loci only the multivariate
# model finds. Stages: replication_inputs (REGENIE files), then nonukb/scripts/regenie_replication.sh, then replication.

rep_guard <- function(stage) if (!file.exists("nonukb/checks/frozen_scores.sha256"))
  log_fatal(stage, "the model and the score weights are not frozen (nonukb/checks/frozen_scores.sha256 missing): UK Biobank may not be read yet")

# The benchmarks' QC (ukb_qc) with relatives kept, since REGENIE models relatedness; age and UK Biobank's 10 principal components present.
rep_sample <- function(ph, in_pgen) {
  q <- ukb_qc(ph, in_pgen); num <- function(x) suppressWarnings(as.numeric(x))
  q$d <- q$d[Reduce(`&`, lapply(c("age", paste0("gpc", 1:10)), function(p) !is.na(num(q$d[[p]]))))]; q$steps$complete_covariates <- nrow(q$d); q
}

# 0/1 per disease: a case has a code of its list in any source (rec: bm_cause_records); everyone else is a control. A one-sex disease is
# missing in the other sex (field 31: 1 male, 0 female).
rep_phenotypes <- function(d, rec, endpoints) {
  p <- data.table(FID = d$eid, IID = d$eid); male <- as.integer(round(as.numeric(d$sex))) == 1L
  for (i in seq_len(nrow(endpoints))) {
    y <- as.integer(d$eid %in% rec[cause_id == endpoints$endpoint[i], eid])
    y[switch(endpoints$sex[i], male = !male, female = male, logical(length(y)))] <- NA_integer_; set(p, j = endpoints$endpoint[i], value = y)
  }
  p[]
}

# As the cause-count GWAS: age centred in the run's sample, its square, sex and age x sex (both-sex run only), 10 principal components.
rep_covariates <- function(d, with_sex) {
  a <- as.numeric(d$age); a <- a - mean(a); cv <- data.table(FID = d$eid, IID = d$eid, age_c = a, age_c2 = a^2)
  if (with_sex) { s <- as.integer(round(as.numeric(d$sex))); cv[, `:=`(sex = s, age_sex = a * s)] }
  for (k in 1:10) set(cv, j = paste0("PC", k), value = as.numeric(d[[paste0("gpc", k)]]))
  cv[]
}

# Participant-level REGENIE files (private_dir, mode 700) and aggregate counts. One run per sex the diseases need: both sexes, men only.
run_replication_inputs <- function(config, sex) {
  stage <- "replication_inputs"; rc <- config$ukb_replication; refs <- config$refs; rep_guard(stage)
  priv <- rc$private_dir; dir.create(priv, recursive = TRUE, showWarnings = FALSE); Sys.chmod(priv, "0700"); out <- stage_dir(config, sex, "replication"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ends <- fread("nonukb/map_draft/ukb_indicator_endpoints.tsv", colClasses = "character"); map <- fread("nonukb/map_draft/ukb_indicator_map.tsv", colClasses = "character")[, .(code, unit_id = cause_id)]
  s1 <- paste0(rc$step1_pgen, c(".pvar", ".psam")); fg <- fread(s1[1], skip = "#CHROM", select = 3)[[1]]
  if (digest::digest(paste0(paste(fg, collapse = "\n"), "\n"), "sha256", serialize = FALSE) != rc$step1_variants_sha256) log_fatal(stage, "the step-1 variant set is not the recorded one")
  ph <- bm_read_extract(refs$ukb_pheno_extract); s <- rep_sample(ph, fread(file.path(refs$ukb_pgen_dir, "UKB_chr22.psam"), colClasses = "character")[[2]])
  if (!all(s$d$eid %in% fread(s1[2], colClasses = "character")[[2]])) log_fatal(stage, "participants missing from the step-1 genotypes")
  rec <- bm_cause_records(s$d, map, build_coding19(refs$ukb_codings_csv)$code, censor = config$prs_eval$censor); male <- as.integer(round(as.numeric(s$d$sex))) == 1L
  runs <- list(bothsex = list(rows = rep(TRUE, nrow(s$d)), sex = "both"), male = list(rows = male, sex = "male"), female = list(rows = !male, sex = "female"))
  cc <- rbindlist(lapply(names(runs), function(r) { e <- ends[sex == runs[[r]]$sex]; if (!nrow(e)) return(NULL); d <- s$d[runs[[r]]$rows]
    p <- rep_phenotypes(d, rec, e); w <- function(t, f, ...) { fwrite(t, file.path(priv, f), sep = " ", na = "NA", quote = FALSE, ...); Sys.chmod(file.path(priv, f), "0600") }   # na = "NA" would quote the IDs
    w(p, sprintf("pheno_%s.txt", r)); w(rep_covariates(d, r == "bothsex"), sprintf("covar_%s.txt", r)); w(d[, .(eid, eid)], sprintf("keep_%s.txt", r), col.names = FALSE)
    data.table(run = r, endpoint = e$endpoint, cases = vapply(e$endpoint, function(x) sum(p[[x]] == 1L, na.rm = TRUE), 0L), controls = vapply(e$endpoint, function(x) sum(p[[x]] == 0L, na.rm = TRUE), 0L)) }))
  fwrite(cc, file.path(priv, "case_counts.tsv"), sep = "\t")
  small <- function(n) fifelse(n >= 1L & n <= 9L, "<10", as.character(n))
  fwrite(merge(ends[, .(endpoint, label)], cc, by = "endpoint")[, `:=`(cases = small(cases), controls = small(controls))], file.path(out, "case_counts.tsv"), sep = "\t")
  fwrite(data.table(step = names(s$steps), n = small(unlist(s$steps))), file.path(out, "sample_flow.tsv"), sep = "\t")
  writeLines(c(sprintf("REGENIE=%s", config$tools$regenie), sprintf("STEP1_PGEN=%s", rc$step1_pgen), sprintf("PGEN_DIR=%s", refs$ukb_pgen_dir), sprintf("RUNS='%s'", paste(unique(cc$run), collapse = " ")),
               sprintf("THREADS=%d", as.integer(rc$threads)), sprintf("BSIZE1=%d", as.integer(rc$step1_bsize)), sprintf("BSIZE2=%d", as.integer(rc$step2_bsize)), sprintf("MIN_MAC=%d", as.integer(rc$min_mac)),
               sprintf("PTHRESH=%s", rc$firth_p), sprintf("MEM_MIN_GB=%d", as.integer(rc$mem_min_gb))), file.path(priv, "settings.sh"))
  log_info(stage, sprintf("%s participants; runs: %s", format(nrow(s$d), big.mark = ","), paste(unique(cc$run), collapse = ", ")))
  invisible(cc)
}

# One disease's REGENIE results over the chromosomes, laid out for GenomicSEM's munge and sumstats: effect = log odds ratio of ALLELE1.
rep_read_regenie <- function(files, keep = NULL) {          # INFO is written for imputed dosages only
  x <- rbindlist(lapply(files, function(f) { d <- fread(f, select = c("CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "A1FREQ", "INFO", "N", "BETA", "SE", "LOG10P"), showProgress = FALSE)
    if (!"INFO" %in% names(d)) d[, INFO := NA_real_]; if (is.null(keep)) d else d[ID %in% keep] }), use.names = TRUE)
  x[is.finite(BETA) & is.finite(SE) & SE > 0, .(SNP = ID, CHR = CHROM, BP = GENPOS, A1 = ALLELE1, A2 = ALLELE0, effect = BETA, SE, P = 10^-LOG10P, MAF = pmin(A1FREQ, 1 - A1FREQ), INFO, N)]
}

# The frozen bifactor structure in both samples side by side, for one LD-score regression of both samples' GWAS: each factor correlated with its
# counterpart (at most 1) and each disease's residual with its own (the same disease, measured twice), every other covariance between the
# samples 0. equal = TRUE: one set of loadings for both samples (factor variances are 1 in both, std.lv).
rep_two_sample_model <- function(spec, sfx = "_ukb", equal = FALSE) {
  if (spec$model_type != "bifactor") stop("rep_two_sample_model: written for the bifactor model")
  fac <- c(setNames(list(spec$general_traits), spec$general_name), spec$domains); f <- names(fac); all_f <- c(f, paste0(f, sfx)); ind <- spec$general_traits
  lab <- function(k, t) if (equal) paste0("l_", k, "_", t, "*") else ""
  load <- unlist(lapply(c("", sfx), function(x) vapply(f, function(k) paste0(k, x, " =~ ", paste0(lab(k, fac[[k]]), fac[[k]], x, collapse = " + ")), "")))
  pr <- t(combn(all_f, 2)); cov <- ifelse(paste0(pr[, 1], sfx) == pr[, 2], sprintf("%s ~~ c_%s*%s", pr[, 1], pr[, 1], pr[, 2]), sprintf("%s ~~ 0*%s", pr[, 1], pr[, 2]))
  cov <- c(cov, sprintf("c_%s < 1", f))
  res <- c(sprintf("%s ~~ rvv_%s*%s", c(ind, paste0(ind, sfx)), c(ind, paste0(ind, sfx)), c(ind, paste0(ind, sfx))), sprintf("rvv_%s > 0.001", c(ind, paste0(ind, sfx))), sprintf("%s ~~ %s%s", ind, ind, sfx))
  paste(c(load, cov, res), collapse = "\n")
}

# Genomic SEM's local SRMD over the loadings: the two-sample model with loadings free against one with them equal. Loadings are on the
# unstandardized scale; the factors' variances are 1 and each disease's variance is its heritability in that sample.
rep_local_srmd <- function(ld2, spec, sfx = "_ukb") {
  fits <- lapply(c(free = FALSE, equal = TRUE), function(e) fit_usermodel(ld2, rep_two_sample_model(spec, sfx, e)))
  if (any(vapply(fits, function(x) is.null(x$results), NA))) return(list(value = NA_real_, fits = fits))
  lam <- function(fit) { r <- as.data.table(fit$results)[op == "=~", .(lhs, rhs, est = as.numeric(Unstand_Est))]; r[, `:=`(f = sub(paste0(sfx, "$"), "", lhs), t = sub(paste0(sfx, "$"), "", rhs), g = grepl(paste0(sfx, "$"), rhs))]
    r[order(g, f, t)] }
  a <- lam(fits$free); b <- lam(fits$equal); stopifnot(identical(a[, .(f, t, g)], b[, .(f, t, g)])); h <- a[g == FALSE]; S <- ld2$S; dimnames(S) <- list(colnames(S), colnames(S))
  value <- GenomicSEM::localSRMD(a$est, b$est, lapply(seq_len(nrow(h)), function(i) c(1, 1)), lapply(h$t, function(x) c(S[x, x], S[paste0(x, sfx), paste0(x, sfx)])))
  cor_f <- as.data.table(fits$free$results)[op == "~~" & lhs %in% c(spec$general_name, names(spec$domains)) & paste0(lhs, sfx) == rhs,
                                            .(factor = lhs, correlation = as.numeric(STD_All), se = as.numeric(STD_Genotype_SE))]
  list(value = value, fits = fits, factor_correlation = cor_f)
}

# B4 (plan 9.5): per factor and group of loci, how often the UK Biobank effect has the discovery sign (one-sided binomial test against 50%,
# with an exact 95% CI) and how often it reaches one-sided P < 0.05 in that direction.
rep_b4 <- function(x) x[is.finite(ukb_est) & is.finite(ukb_se), {
  k <- sum(sign(ukb_est) == sign(disc_est)); ci <- if (.N) binom.test(k, .N)$conf.int else c(NA_real_, NA_real_)
  .(loci = .N, same_sign = k, share_same_sign = k / .N, ci_low = ci[1], ci_high = ci[2], p_sign = if (.N) binom.test(k, .N, 0.5, alternative = "greater")$p.value else NA_real_,
    one_sided_p_below_05 = sum(pnorm(-sign(disc_est) * ukb_est / ukb_se) < 0.05)) }, by = .(factor, group)][, share_p_below_05 := one_sided_p_below_05 / loci][]

# Stage replication: per-disease results, LD-score regression in UK Biobank alone and of both samples together, the refit, the local SRMD,
# and B4's locus test with the model as refitted in UK Biobank (the general factor estimated alone, as in discovery).
run_replication <- function(config, sex) {
  stage <- "replication"; rc <- config$ukb_replication; P <- config$paths; rep_guard(stage); out <- stage_dir(config, sex, "replication"); work <- file.path(rc$gwas_dir, "collect")
  for (d in c(out, work)) dir.create(d, recursive = TRUE, showWarnings = FALSE); o <- function(...) file.path(P$output_dir, sex, ...)
  spec <- readRDS(o("cfa/model_spec.rds")); frozen <- readRDS(o("cfa/model_locked_full.rds")); traits <- spec$general_traits; full <- readRDS(o("ldsc/ldsc_full.rds")); blocks <- n_jackknife_blocks(ncol(full$S))
  cc <- fread(file.path(rc$private_dir, "case_counts.tsv")); if (!setequal(cc$endpoint, traits)) log_fatal(stage, "the replication GWAS does not hold the model's diseases")
  reg <- fread(o("loci/regions.tsv"))[heterogeneous == FALSE]; b4 <- fread(o("benchmarks/b4_loci.tsv"))[multivariate_only == TRUE, region_id]
  reg[, group := fifelse(region_id %in% b4, "multivariate only", "other loci without heterogeneity")]
  ref <- fread(resolve_1000g_reference(P$thousand_g_reference), select = c("SNP", "A1", "A2")); reg <- merge(reg, ref, by.x = "lead_snp", by.y = "SNP", all.x = TRUE)
  reg[, palindromic := paste0(A1, A2) %in% c("AT", "TA", "CG", "GC")]; hm3 <- fread(P$hm3_snplist, select = "SNP")$SNP
  cc[, `:=`(neff = 4 / (1 / cases + 1 / controls), K = cases / (cases + controls))]
  for (tr in traits) {                                   # munge input (HapMap3) and the loci's lead variants, one disease at a time
    f <- file.path(work, paste0(tr, c(".tsv", ".sumstats.gz", "_leads.tsv"))); if (file.exists(f[2]) && file.exists(f[3])) next
    r <- cc[endpoint == tr]; x <- rep_read_regenie(Sys.glob(file.path(rc$gwas_dir, r$run, "step2", sprintf("%s_chr*_%s.regenie.gz", r$run, tr))), c(hm3, reg$lead_snp))
    if (uniqueN(x$CHR) != 22L) log_fatal(stage, sprintf("%s: results for %d chromosomes", tr, uniqueN(x$CHR)))
    fwrite(x[SNP %in% reg$lead_snp], f[3], sep = "\t"); fwrite(x[SNP %in% hm3], f[1], sep = "\t")
    old <- setwd(work); GenomicSEM::munge(basename(f[1]), hm3 = P$hm3_snplist, trait.names = tr, N = r$neff, maf.filter = 0.01, log.name = tr); setwd(old); file.remove(f[1])
  }
  run_ld <- function(files, names, K, tag) { f <- file.path(work, paste0("ldsc_", tag, ".rds")); if (file.exists(f)) return(readRDS(f)); old <- setwd(work); on.exit(setwd(old))
    x <- ldsc_with_blocks(blocks)(files, rep(0.5, length(files)), K, P$ld_scores, P$ld_scores, names, stand = FALSE, ldsc.log = tag); saveRDS(x, f); x }
  K <- cc[match(traits, endpoint), K]; ukb_files <- normalizePath(file.path(work, paste0(traits, ".sumstats.gz")))
  ld <- run_ld(ukb_files, traits, K, "ukb"); disc_K <- vapply(traits, function(tr) { x <- get_case_control(config, sex, tr); x$n_cases / (x$n_cases + x$n_controls) }, 0)
  ld2 <- run_ld(c(normalizePath(file.path(o("munge"), paste0(sex, "_", traits, ".sumstats.gz"))), ukb_files), c(traits, paste0(traits, "_ukb")), c(disc_K, K), "both")

  k <- length(traits); se <- sqrt(diag(ld$V)[vech_diag_index(k)]); I2 <- ld2$I; S2 <- ld2$S
  h2 <- data.table(endpoint = traits, h2_liability = diag(ld$S), h2_se = se, h2_z = diag(ld$S) / se, intercept = diag(ld$I), K = K, neff = cc[match(traits, endpoint), neff],
                   rg_with_discovery = vapply(seq_len(k), function(i) S2[i, k + i] / sqrt(S2[i, i] * S2[k + i, k + i]), 0), cross_sample_intercept = vapply(seq_len(k), function(i) I2[i, k + i], 0))
  fwrite(h2, file.path(out, "heritability_ukb.tsv"), sep = "\t")
  rf <- refit_frozen(ld, spec, frozen); fwrite(rf$fit, file.path(out, "refit.csv")); if (!is.null(rf$loadings)) fwrite(rf$loadings, file.path(out, "loadings.csv"))
  inv <- rep_local_srmd(ld2, spec); fr <- lapply(inv$fits, function(x) if (is.null(x$modelfit)) NULL else as.data.table(x$modelfit))
  fwrite(cbind(data.table(local_srmd = inv$value), rbindlist(fr, idcol = "loadings", fill = TRUE)), file.path(out, "invariance.csv")); if (!is.null(inv$factor_correlation)) fwrite(inv$factor_correlation, file.path(out, "factor_correlation_between_samples.csv"))

  if (is.null(rf$model)) { log_warn(stage, "the refit in UK Biobank did not converge: no B4 test"); return(invisible(rf$fit)) }
  sel <- reg[!palindromic & !is.na(A1)]; leads <- file.path(work, paste0(traits, "_leads.tsv"))
  old <- setwd(work); snps <- GenomicSEM::sumstats(files = normalizePath(leads), ref = resolve_1000g_reference(P$thousand_g_reference), trait.names = traits, se.logit = rep(TRUE, k), OLS = rep(FALSE, k),
                                                   linprob = rep(FALSE, k), N = cc[match(traits, endpoint), neff], info.filter = config$sumstats$info_filter %||% 0.6, maf.filter = config$munge$maf_threshold, keep.indel = FALSE); setwd(old)
  snps <- as.data.table(snps)[SNP %in% sel$lead_snp]; cov <- subset_covstruc(ld, traits); I <- cov$I; dimnames(I) <- list(traits, traits); fit <- rf$model
  L <- snp_loadings(fit, spec, traits); implied <- implied_cov(fit, traits); S <- cov$S; if (!check_psd(S - diag(1e-12, k))) S <- as.matrix(Matrix::nearPD(S, corr = FALSE)$mat)
  x <- smooth_snps(snps[, paste0("beta.", traits), with = FALSE], snps[, paste0("se.", traits), with = FALSE], snps$MAF, S, I); v <- 2 * snps$MAF * (1 - snps$MAF); used <- list(S = S, V = cov$V, I = I)
  joint <- closed_form_gwas(x$B, x$SE, v, L, used, implied); alone <- closed_form_gwas(x$B, x$SE, v, L[, spec$general_name, drop = FALSE], used, implied)
  est <- joint$est; se_ <- joint$se; est[, spec$general_name] <- alone$est[, 1]; se_[, spec$general_name] <- alone$se[, 1]
  u <- rbindlist(lapply(spec$factors, function(f) data.table(factor = f, lead_snp = snps$SNP, ukb_est = est[, f], ukb_se = se_[, f])))
  loci <- merge(reg[, .(factor, region_id, group, lead_snp, palindromic, disc_est = lead_beta, disc_se = lead_se)], u, by = c("factor", "lead_snp"), all.x = TRUE)
  loci[, ukb_p_one_sided := pnorm(-sign(disc_est) * ukb_est / ukb_se)][, factor := factor_label(config, factor)]
  fwrite(loci, file.path(out, "b4_loci_ukb.tsv"), sep = "\t"); res <- rep_b4(loci); fwrite(res, file.path(out, "b4_summary.tsv"), sep = "\t")
  log_info(stage, sprintf("refit CFI %.3f, SRMR %.3f, loading r %.3f; local SRMD %.3f; B4: %s", rf$fit$CFI, rf$fit$SRMR, rf$fit$loading_r %||% NA, inv$value,
                          paste(res[group == "multivariate only", sprintf("%s %d/%d", factor, same_sign, loci)], collapse = "; ")))
  invisible(res)
}
