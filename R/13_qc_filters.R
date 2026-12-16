# QC filters stage: the GenomicSEM authors' post-GWAS QC, applied once to the factor GWAS.
# Writes the canonical per-factor artefacts every later stage reads (output/<sex>/qc_filters/
# <factor>.qc.rds + bgzipped/tabixed <factor>.qc.tsv.gz) and a factor registry.
#
# Tiers (both kept as flags on every SNP):
#   pass_full    converged (estimate present, no lavaan error, not "solution has NOT been
#                found") and |Z_smooth| <= zsmooth_threshold (GenomicSEM wiki: drop SNPs that
#                needed heavy smoothing, e.g. Z > 1.96)
#   pass_qfilter pass_full minus Q_SNP p < postgwas$qsnp_p and their LD partners (wiki: "remove
#                SNPs at some Q_SNP_pval threshold ... along with any SNPs that are in LD with
#                Q_SNP significant results"). Partners: r2 > qfilter_r2 within qfilter_kb in
#                1000G EUR; hits without LD information (chrX, absent from the panel) lose a
#                +-nold_window_kb window instead. In a bifactor model a domain also loses the SNPs that are
#                heterogeneous for the general factor (filter_hits).
# A factor named in postgwas$excluded_factors is not processed; the registry records why.

# Per-SNP lavaan messages -> class. "fail" SNPs have no usable estimate; "gradient" (NLMINB
# gradient not ~0, seen when a residual sits on its 0.001 bound) and "ok" are kept.
classify_gsem_warnings <- function(warning, fail_regex, benign_regex) {
  w <- as.character(warning)
  cls <- rep("other", length(w))
  cls[is.na(w) | w == "0"] <- "ok"
  for (rx in benign_regex) cls[cls == "other" & grepl(rx, w)] <- "ok"
  cls[grepl("gradient are \\(near\\) zero", w)] <- "gradient"
  cls[grepl(fail_regex, w)] <- "fail"
  cls
}

# Reads the userGWAS output for `keep_factors`: from the per-chunk checkpoints in parallel
# when they exist (fast), else from the combined RDS. Returns list(info, warning, error,
# factors = named list of data.tables).
read_factor_gwas <- function(config, sex, all_factors, keep_factors, workers = 8L) {
  gwas_dir <- file.path(config$paths$output_dir, sex, "gwas")
  cols <- c("est", "SE", "Z_Estimate", "Pval_Estimate", "Q_SNP", "Q_SNP_df", "Q_SNP_pval",
            "Z_smooth")
  idx <- match(keep_factors, all_factors)
  pick <- function(x) {
    if (length(x) != length(all_factors)) stop("userGWAS result has ", length(x),
                                               " elements; model spec has ", length(all_factors))
    first <- x[[1]]
    need <- c("SNP", "CHR", "BP", "MAF", "A1", "A2", cols, "error", "warning")
    miss <- setdiff(need, names(first))
    if (length(miss)) stop("userGWAS columns missing: ", paste(miss, collapse = ", "))
    for (j in idx) if (!identical(x[[j]]$SNP, first$SNP)) stop("SNP order differs across factors")
    list(info = as.data.table(first[, c("SNP", "CHR", "BP", "MAF", "A1", "A2")]),
         warning = as.character(first$warning),
         error = as.character(first$error),
         factors = lapply(x[idx], function(d) as.data.table(d[, c(cols, intersect("Q_SNP_joint_pval", names(d)))])))
  }
  chunk_files <- sort(list.files(file.path(gwas_dir, "chunks"),
                                 pattern = sprintf("^%s_chunk_[0-9]+\\.rds$", sex), full.names = TRUE))
  if (length(chunk_files)) {
    log_info("qc_filters", sprintf("Reading %d userGWAS chunks (%d workers)", length(chunk_files), workers))
    parts <- parallel::mclapply(chunk_files, function(f) pick(readRDS(f)), mc.cores = workers)
    bad <- vapply(parts, inherits, logical(1), "try-error")
    if (any(bad)) log_fatal("qc_filters", sprintf("failed to read chunk(s): %s",
                                                  paste(basename(chunk_files[bad]), collapse = ", ")))
    out <- list(info = rbindlist(lapply(parts, `[[`, "info")),
                warning = unlist(lapply(parts, `[[`, "warning"), use.names = FALSE),
                error = unlist(lapply(parts, `[[`, "error"), use.names = FALSE),
                factors = setNames(lapply(seq_along(idx), function(j)
                  rbindlist(lapply(parts, function(p) p$factors[[j]]))), keep_factors))
  } else {
    raw <- file.path(gwas_dir, paste0(sex, "_userGWAS_raw.rds"))
    if (!file.exists(raw)) log_fatal("qc_filters", sprintf("no userGWAS output in %s", gwas_dir))
    log_info("qc_filters", sprintf("Reading %s", raw))
    out <- pick(readRDS(raw))
    names(out$factors) <- keep_factors
  }
  out
}

# GRCh38 -> GRCh37 strand of each position: "+", "-", or NA unless it maps exactly once.
lift_strand <- function(chr, pos, chain_path) {
  out <- rep(NA_character_, length(pos)); if (!length(pos)) return(out)
  gr <- GenomicRanges::GRanges(paste0("chr", chr), IRanges::IRanges(as.integer(pos), width = 1L), strand = "+", i = seq_along(pos))
  l <- unlist(rtracklayer::liftOver(gr, rtracklayer::import.chain(chain_path))); once <- tabulate(l$i, length(pos))[l$i] == 1L
  out[l$i[once]] <- as.character(GenomicRanges::strand(l))[once]; out
}
is_palindrome <- function(a1, a2) paste0(a1, a2) %in% c("AT", "TA", "CG", "GC")

# Frequency of A1 in the discovery cohorts (participant-weighted), and whether A1 is GRCh38's reference allele. A cohort's frequencies
# are those of its whole sample, so the largest disease with all three cohorts serves for every factor. GenomicSEM's MAF column is the
# 1000G minor-allele frequency, not A1's. strand_flipped: an A/T or C/G variant where GRCh38 and GRCh37 run on opposite strands. The
# lift moved its position but kept GRCh38's letters, and Genomic SEM matches letters, so its effects and frequency belong to the other
# allele (found 16 Dec 2026: rs72704264); EAF_A1 is corrected here and the effects in run_qc_filters().
discovery_allele_annotation <- function(info, config) {
  env <- new.env(); load(file.path(config$paths$manifest_dir, "bothsex_meta_manifest.rda"), envir = env); man <- as.data.table(get(ls(env)[1L], envir = env))
  d <- man[fg_n_cases > 0 & mvp_n_cases > 0 & aou_n_cases > 0][order(-neff)][1L]; af_cols <- c("fg_af_alt", "mvp_af_alt", "aou_af_alt")
  f <- file.path(config$paths$sumstats_dir, "bothsex_meta", paste0(d$phenotype, "_meta_out.tsv.gz")); log_info("qc_filters", sprintf("allele frequencies from the discovery cohorts (%s)", d$phenotype))
  x <- fread(cmd = paste("zcat", shQuote(f)), select = c("#CHR", "POS", "rsid", "REF", "ALT", af_cols), na.strings = c("NA", ""), showProgress = FALSE); setnames(x, c("#CHR", "POS"), c("CHR38", "POS38"))
  x[, p := nweighted_meta_af(as.matrix(x[, ..af_cols]), c(d$fg_n_cases + d$fg_n_controls, d$mvp_n_cases + d$mvp_n_controls, d$aou_n_cases + d$aou_n_controls))]
  m <- x[info[, .(row = .I, rsid = SNP, A1, A2)], on = "rsid", nomatch = NULL, allow.cartesian = TRUE][(A1 == REF & A2 == ALT) | (A1 == ALT & A2 == REF)][!duplicated(row)]
  m[, flip := FALSE]; m[is_palindrome(A1, A2), flip := lift_strand(CHR38, POS38, config$bothsex_meta$chain_file) %in% "-"]
  out <- data.table(a1_is_ref38 = rep(NA, nrow(info)), EAF_A1 = NA_real_, strand_flipped = FALSE)
  out[m$row, `:=`(a1_is_ref38 = m$A1 == m$REF, EAF_A1 = fifelse(m$A1 == m$ALT, m$p, 1 - m$p), strand_flipped = m$flip)]
  out[strand_flipped == TRUE, `:=`(a1_is_ref38 = !a1_is_ref38, EAF_A1 = 1 - EAF_A1)][]
}

# Is A1 the GRCh37 reference base? From the sequence, one chromosome at a time; NA where neither allele is.
a1_is_hg19_ref <- function(info, fasta) {
  fa <- Rsamtools::FaFile(fasta); len <- GenomeInfoDb::seqlengths(Rsamtools::seqinfo(fa)); out <- rep(NA, nrow(info))
  for (ch in unique(info$CHR)) {
    s <- paste0("chr", if (ch == 23L) "X" else ch); i <- which(info$CHR == ch); if (!s %in% names(len)) next
    dna <- Rsamtools::getSeq(fa, GenomicRanges::GRanges(s, IRanges::IRanges(1L, len[[s]])))[[1]]; ok <- i[info$BP[i] <= len[[s]]]
    b <- strsplit(toupper(as.character(dna[info$BP[ok]])), "", fixed = TRUE)[[1]]; out[ok] <- fifelse(b == info$A1[ok], TRUE, fifelse(b == info$A2[ok], FALSE, NA))
  }
  out
}

# Loadings of the locked full-sample model (cfa/model_locked_full.rds) -> marker per factor.
marker_loadings <- function(config, sex) {
  fit <- readRDS(file.path(config$paths$output_dir, sex, "cfa", "model_locked_full.rds"))
  r <- as.data.table(fit$results)[op == "=~"]
  r[, .(factor = lhs, indicator = rhs, lambda = as.numeric(Unstand_Est),
        std = as.numeric(STD_All))]
}

choose_marker <- function(load_tab, fac, rule = "max_std") {
  lt <- load_tab[factor == fac]
  if (!nrow(lt)) stop("no loadings for factor ", fac)
  if (identical(rule, "max_std")) lt[which.max(std)]
  else if (rule %in% lt$indicator) lt[indicator == rule]
  else stop("marker_indicator must be 'max_std' or an indicator of ", fac)
}

# The heterogeneous SNPs that factor f is cleared of: its own, and for a domain of a bifactor model those heterogeneous across all diseases
# when every factor is estimated at once. A SNP that acts on one disease moves the general factor and, to cancel that in the other diseases,
# the domains the opposite way; a domain's own Q_SNP covers only its own diseases and does not see it (found 16 Dec 2026: SLC2A9, gout, as a
# Smoking-related locus). `general` comes from joint_hits().
filter_hits <- function(own, f, spec, general) if (identical(spec$model_type, "bifactor") && f != spec$general_name) union(own, general) else own
# Those SNPs, from the general factor's table g: its own Q_SNP when it was estimated with the domains (userGWAS), else Q_SNP_joint_pval.
joint_hits <- function(g, keep, snp, own, p) if (is.null(g$Q_SNP_joint_pval) || all(is.na(g$Q_SNP_joint_pval))) own else snp[which(keep & g$Q_SNP_joint_pval < p)]

# Flag Q_SNP LD partners (exact r2 in 1000G EUR) and window-flag hits that have no LD info.
flag_qsnp_partners <- function(config, dt, hits, bfile, r2, kb, nold_kb, prefix) {
  in_panel <- dt$in_1000g & dt$CHR <= 22L
  hit_rows <- which(dt$SNP %in% hits)
  ld_hits <- dt$SNP[hit_rows[in_panel[hit_rows]]]
  nold_rows <- hit_rows[!in_panel[hit_rows]]
  partner <- rep(FALSE, nrow(dt)); method <- rep(NA_character_, nrow(dt))
  if (length(ld_hits)) {
    ld <- plink_ld_partners(config, bfile, ld_hits, r2, kb, prefix, "qc_filters",
                            threads = as.integer(config$postgwas$workers %||% 8L))
    p_rows <- which(dt$SNP %in% ld$SNP_B)
    partner[p_rows] <- TRUE; method[p_rows] <- "r2"
  }
  if (length(nold_rows)) {
    w <- data.table(CHR = dt$CHR[nold_rows], lo = dt$BP[nold_rows] - nold_kb * 1000,
                    hi = dt$BP[nold_rows] + nold_kb * 1000)
    pos <- dt[, .(row = .I, CHR, BP)]
    hit_w <- pos[w, on = .(CHR, BP >= lo, BP <= hi), nomatch = NULL, .(row = x.row)]$row
    hit_w <- setdiff(unique(hit_w), which(partner))
    partner[hit_w] <- TRUE; method[hit_w] <- "window"
  }
  is_hit <- seq_len(nrow(dt)) %in% hit_rows
  partner[is_hit] <- FALSE; method[is_hit] <- NA_character_
  list(qsnp_ld = partner, qsnp_ld_method = method, n_ld_hits = length(ld_hits),
       n_window_hits = length(nold_rows))
}

run_qc_filters <- function(config, sex) {
  stage <- "qc_filters"
  log_info(stage, sprintf("=== Post-GWAS QC filters: %s ===", sex))
  pg <- config$postgwas %||% list()
  qc <- config$qc_filters %||% list()
  out_dir <- stage_dir(config, sex, stage)
  work <- file.path(out_dir, "work")
  dir.create(work, recursive = TRUE, showWarnings = FALSE)
  workers <- as.integer(pg$workers %||% 8L)
  zthr <- as.numeric(qc$zsmooth_threshold %||% 1.96)
  qsnp_p <- as.numeric(pg$qsnp_p %||% 5e-8)
  maf_nhat <- as.numeric(pg$nhat_maf_threshold %||% 0.10)
  bfile <- config$refs$ld_1000g_bfile
  if (!file.exists(paste0(bfile, ".bim"))) log_fatal(stage, sprintf("1000G bfile missing: %s.bim", bfile))

  spec <- readRDS(file.path(config$paths$output_dir, sex, "gwas", paste0(sex, "_model_spec.rds")))
  factors <- postgwas_factors(config)
  miss <- setdiff(factors, spec$factors)
  if (length(miss)) log_fatal(stage, sprintf("factor(s) not in the GWAS model: %s", paste(miss, collapse = ", ")))
  excluded <- pg$excluded_factors %||% list()
  for (f in names(excluded)) log_info(stage, sprintf("Excluded factor %s: %s", f, excluded[[f]]))

  gw <- read_factor_gwas(config, sex, spec$factors, factors, workers)
  info <- gw$info
  info[, `:=`(CHR = as.integer(CHR), BP = as.integer(BP))]
  n <- nrow(info)
  log_info(stage, sprintf("%s SNPs x %d factor(s): %s", format(n, big.mark = ","), length(factors),
                          paste(factors, collapse = ", ")))

  # --- SNP-level annotation shared by all factors ---
  cls <- classify_gsem_warnings(gw$warning, qc$fail_warning_regex %||% "solution has NOT been found",
                                unlist(qc$benign_warning_regex))
  warn_tab <- data.table(class = cls)[, .N, by = class]
  log_info(stage, sprintf("lavaan message classes: %s",
                          paste(sprintf("%s=%s", warn_tab$class, format(warn_tab$N, big.mark = ",")), collapse = ", ")))
  if (any(cls == "other")) {
    ex <- unique(gw$warning[cls == "other"])[1:min(3, sum(cls == "other"))]
    log_warn(stage, sprintf("%d SNP(s) with an unrecognised lavaan message, e.g.: %s",
                            sum(cls == "other"), paste(substr(ex, 1, 160), collapse = " | ")))
  }
  err <- !(is.na(gw$error) | gw$error == "0")

  alle <- discovery_allele_annotation(info, config); alle[, a1_is_ref := a1_is_hg19_ref(info, config$refs$hg19_fasta)]
  audit <- c(frequency_found = mean(!is.na(alle$EAF_A1)), reference_base_found = mean(!is.na(alle$a1_is_ref)), same_reference_in_both_builds = alle[, mean(a1_is_ref == a1_is_ref38, na.rm = TRUE)],
             palindromes_resigned = sum(alle$strand_flipped))
  log_info(stage, sprintf("%d A/T or C/G variants lie where GRCh38 and GRCh37 run on opposite strands: their effects are re-signed and their frequencies flipped", sum(alle$strand_flipped)))
  sgn <- fifelse(alle$strand_flipped, -1, 1)
  log_info(stage, sprintf("A1 frequency found for %.2f%% of SNPs; GRCh37 reference base for %.2f%%; GRCh38's reference is the same at %.3f%%", 100 * audit[[1]], 100 * audit[[2]], 100 * audit[[3]]))

  bim <- fread(paste0(bfile, ".bim"), header = FALSE, select = 2L, col.names = "SNP")
  in_1000g <- info$SNP %in% bim$SNP
  rm(bim); gc(verbose = FALSE)
  is_mhc <- in_mhc(info$CHR, info$BP, config)

  annot <- cbind(info[, .(SNP, CHR, BP, A1, A2, MAF)], alle[, .(a1_is_ref, EAF_A1)], in_1000g = in_1000g)
  saveRDS(annot, file.path(out_dir, "variant_annot.rds"), compress = FALSE)

  load_tab <- marker_loadings(config, sex)
  registry <- list(); summary_rows <- list(); calib_rows <- list(); sens_rows <- list()

  for (f in factors) {
    log_info(stage, sprintf("--- factor %s ---", f))
    g <- gw$factors[[f]]
    dt <- data.table(SNP = info$SNP, CHR = info$CHR, BP = info$BP, A1 = info$A1, A2 = info$A2,
                     a1_is_ref = alle$a1_is_ref, MAF = info$MAF, EAF_A1 = alle$EAF_A1,
                     beta = sgn * g$est, SE = suppressWarnings(as.numeric(g$SE)), Z = sgn * g$Z_Estimate,
                     P = g$Pval_Estimate, Q_SNP = g$Q_SNP, Q_SNP_df = g$Q_SNP_df,
                     Q_SNP_pval_gsem = g$Q_SNP_pval, Z_smooth = g$Z_smooth, warn_class = cls,
                     flag_error = err, is_mhc = is_mhc, is_chrX = info$CHR == 23L, in_1000g = in_1000g)
    dt[, LOG10P := log10p_from_z(Z)]
    dt[, fail_fit := is.na(beta) | is.na(SE) | warn_class == "fail"]
    dt[, flag_smooth := !is.na(Z_smooth) & abs(Z_smooth) > zthr]
    dt[, pass_full := !fail_fit & !flag_error & !flag_smooth & SE > 0]
    dt[is.na(pass_full), pass_full := FALSE]

    df_gsem <- unique(na.omit(dt$Q_SNP_df))
    df_eff <- as.numeric(pg$qsnp_df_override[[f]] %||% df_gsem)
    dt[, Q_SNP_df_eff := df_eff]
    dt[, Q_SNP_pval := pchisq(Q_SNP, Q_SNP_df_eff, lower.tail = FALSE)]
    dt[, Q_LOG10P := log10p_chisq(Q_SNP, Q_SNP_df_eff)]

    full <- dt$pass_full
    n_hat_std <- compute_factor_nhat(dt$MAF[full], dt$SE[full], maf_threshold = maf_nhat)
    mk <- choose_marker(load_tab, f, pg$marker_indicator %||% "max_std")
    dt[, `:=`(beta_marker = mk$lambda * beta, SE_marker = mk$lambda * SE)]
    n_hat_marker <- n_hat_std / mk$lambda^2
    sens_rows[[f]] <- load_tab[factor == f, .(factor, indicator, lambda, std,
                                             N_hat_marker = n_hat_std / lambda^2)]
    log_info(stage, sprintf("N_hat_std = %.0f; marker %s (lambda %.4f, std %.3f) -> N_hat_marker = %.0f",
                            n_hat_std, mk$indicator, mk$lambda, mk$std, n_hat_marker))

    own <- dt[full & !is.na(Q_SNP_pval) & Q_SNP_pval < qsnp_p, SNP]; if (identical(f, spec$general_name)) general <- joint_hits(g, full, dt$SNP, own, qsnp_p)
    hits <- filter_hits(own, f, spec, general); dt[, qsnp_hit := SNP %in% hits]
    partners <- function(h, tag) flag_qsnp_partners(config, dt, h, bfile, as.numeric(qc$qfilter_r2 %||% 0.1), as.integer(qc$qfilter_kb %||% 1000L),
                                                    as.integer(qc$nold_window_kb %||% 500L), file.path(work, paste0(f, tag)))
    fl <- partners(hits, "_qsnp"); dt[, `:=`(qsnp_ld = fl$qsnp_ld, qsnp_ld_method = fl$qsnp_ld_method)]
    dt[, pass_qfilter := pass_full & !qsnp_hit & !qsnp_ld]
    dt[, pass_own_q := if (setequal(own, hits)) pass_qfilter else pass_full & !SNP %in% own & !partners(own, "_own_qsnp")$qsnp_ld]      # by its own Q_SNP only, for comparison
    log_info(stage, sprintf("Q_SNP (df %s; GenomicSEM df %s): %s hits, %s LD partners (%d hits by r2, %d by window); qfilter keeps %s of %s",
                            df_eff, paste(df_gsem, collapse = "/"), format(length(hits), big.mark = ","),
                            format(sum(fl$qsnp_ld), big.mark = ","), fl$n_ld_hits, fl$n_window_hits,
                            format(sum(dt$pass_qfilter), big.mark = ","), format(sum(full), big.mark = ",")))

    setcolorder(dt, c("CHR", "BP", "SNP", "A1", "A2", "a1_is_ref", "MAF", "EAF_A1",
                      "beta", "SE", "Z", "P", "LOG10P", "beta_marker", "SE_marker",
                      "Q_SNP", "Q_SNP_df", "Q_SNP_df_eff", "Q_SNP_pval_gsem", "Q_SNP_pval", "Q_LOG10P",
                      "Z_smooth", "warn_class", "fail_fit", "flag_error", "flag_smooth",
                      "qsnp_hit", "qsnp_ld", "qsnp_ld_method", "is_mhc", "is_chrX", "in_1000g",
                      "pass_full", "pass_qfilter", "pass_own_q"))
    setorder(dt, CHR, BP)
    saveRDS(dt, qc_rds_path(config, sex, f), compress = FALSE)
    write_bgz_tsv(dt, file.path(out_dir, paste0(f, ".qc.tsv.gz")))
    fwrite(dt[qsnp_hit == TRUE, .(CHR, BP, SNP, A1, A2, beta, SE, P, Q_SNP, Q_SNP_df_eff, Q_SNP_pval)],
           file.path(out_dir, paste0(f, "_qsnp_hits.tsv")), sep = "\t")

    q_full <- dt$Q_SNP[full]
    lam <- function(df) median(q_full, na.rm = TRUE) / qchisq(0.5, df)
    calib_rows[[f]] <- data.table(factor = f, df_gsem = paste(df_gsem, collapse = "/"), df_eff = df_eff,
                                  median_Q = median(q_full, na.rm = TRUE),
                                  lambda_Q_gsem = lam(df_gsem[1]), lambda_Q_eff = lam(df_eff),
                                  n_hits_gsem = sum(full & dt$Q_SNP_pval_gsem < qsnp_p, na.rm = TRUE),
                                  n_hits_eff = length(hits))
    gws <- full & dt$P < as.numeric(pg$p_gws %||% 5e-8)
    summary_rows[[f]] <- data.table(
      factor = f, n_snps = n, n_fail_fit = sum(dt$fail_fit), n_error = sum(dt$flag_error),
      n_gradient_warning = sum(dt$warn_class == "gradient"), n_smooth = sum(dt$flag_smooth),
      n_full = sum(full), n_qsnp_hit = length(hits), n_qsnp_ld = sum(dt$qsnp_ld),
      n_qfilter = sum(dt$pass_qfilter), n_own_q = sum(dt$pass_own_q), lambda_gc_full = compute_lambda_gc(dt$P[full]),
      mean_chisq_full = mean(dt$Z[full]^2), n_gws_full = sum(gws),
      n_gws_qfilter = sum(gws & dt$pass_qfilter), N_hat_std = n_hat_std, marker = mk$indicator,
      marker_lambda = mk$lambda, N_hat_marker = n_hat_marker)
    registry[[f]] <- list(role = if (f == spec$general_name %||% "ARD") "general" else "specific", model = spec$model_type,
                          identified = TRUE, excluded = FALSE,
                          indicators = if (f == (spec$general_name %||% "ARD")) spec$general_traits else spec$domains[[f]],
                          std_lv = isTRUE(pg$std_lv %||% TRUE), marker = mk$indicator,
                          marker_lambda = mk$lambda, marker_std = mk$std,
                          N_hat_std = n_hat_std, N_hat_marker = n_hat_marker,
                          qsnp_df_gsem = df_gsem, qsnp_df_eff = df_eff,
                          lambda_gc_full = summary_rows[[f]]$lambda_gc_full,
                          n_full = sum(full), n_qfilter = sum(dt$pass_qfilter))
    rm(dt, g); gc(verbose = FALSE)
  }
  for (f in names(excluded)) {
    registry[[f]] <- list(role = "specific", identified = FALSE, excluded = TRUE,
                          indicators = spec$domains[[f]] %||% character(0), reason = excluded[[f]])
  }

  fwrite(rbindlist(summary_rows), file.path(out_dir, "qc_summary.csv"))
  fwrite(warn_tab, file.path(out_dir, "warning_classes.csv"))
  fwrite(rbindlist(calib_rows), file.path(out_dir, "qsnp_calibration.csv"))
  fwrite(rbindlist(sens_rows), file.path(out_dir, "nhat_marker_sensitivity.csv"))
  jsonlite::write_json(as.list(audit), file.path(out_dir, "allele_audit.json"), auto_unbox = TRUE, pretty = TRUE, digits = 6)
  jsonlite::write_json(registry, factor_registry_path(config, sex), auto_unbox = TRUE, pretty = TRUE, digits = NA)
  clear_postgwas_cache()

  write_stage_manifest(stage, sex, config, list.files(out_dir, full.names = TRUE))
  invisible(registry)
}
