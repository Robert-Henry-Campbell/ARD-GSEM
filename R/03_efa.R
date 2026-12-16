# EFA stage: structure discovery on the odd-chromosome half (plan section 5.3; 04_cfa confirms on the even half), by
# the rules of the published frailty model (Foote et al. 2025). Diseases that share too little with the rest leave first
# (related_set); then as many factors as eigenvalues above 1, promax rotation, and each disease on the factor it loads
# on most, at loading_min or more. A domain needs min_indicators_per_factor diseases.

run_efa <- function(config, sex, ldsc_results = NULL) {
  log_info("efa", sprintf("=== EFA stage: %s ===", sex))
  ldsc_dir <- file.path(config$paths$output_dir, sex, "ldsc")
  out_dir  <- file.path(config$paths$output_dir, sex, "efa")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  odd_path <- file.path(ldsc_dir, "ldsc_odd.rds")
  if (!isTRUE(config$ldsc$chr_split) || !file.exists(odd_path))
    log_fatal("efa", "needs the odd-chromosome LDSC (ldsc: chr_split: true); structure is never found on the full sample")
  ldsc_output <- readRDS(odd_path)

  h2 <- fread(file.path(ldsc_dir, "h2_qc.csv"))
  trait_names <- colnames(ldsc_output$S)
  retained <- intersect(h2[pass == TRUE]$trait, trait_names)
  cs <- subset_covstruc(ldsc_output, retained); retained <- colnames(cs$S)
  rg <- cov2cor(cs$S); dimnames(rg) <- list(retained, retained)
  ind <- related_set(rg, config$efa$min_mean_rg)
  log_info("efa", sprintf("odd half: %d traits, mean rg %.3f; left out for a mean rg of %.2f or less with the others: %s", length(retained),
                          mean(rg[upper.tri(rg)]), config$efa$min_mean_rg, paste(setdiff(retained, ind), collapse = ", ")))
  # Two domains of three is the least a nested model needs; three traits fit one factor perfectly whatever the data.
  if (length(ind) < 6L) log_fatal("efa", sprintf("only %d traits share enough for a common factor (6 needed); there is no model to fit", length(ind)))
  rg <- rg[ind, ind]
  rg_pd <- as.matrix(Matrix::nearPD(rg, corr = TRUE)$mat); dimnames(rg_pd) <- dimnames(rg)

  ev <- eigen(rg_pd, symmetric = TRUE, only.values = TRUE)$values
  k <- sum(ev > 1)
  log_info("efa", sprintf("%d eigenvalue(s) above 1; leading: %s", k, paste(round(head(ev, 8), 2), collapse = ", ")))
  fwrite(data.table(component = seq_along(ev), eigenvalue = ev), file.path(out_dir, "eigenvalues.csv"))

  domains <- list(); L <- NULL
  if (k >= 2L) {
    fa <- psych::fa(rg_pd, nfactors = k, rotate = config$efa$rotation, fm = "minres", n.obs = 1e5)   # n.obs only affects fit statistics, not used
    L <- matrix(as.numeric(fa$loadings), nrow = length(ind), dimnames = list(ind, paste0("F", seq_len(k))))
    domains <- assign_domains(L, config$efa$loading_min, config$cfa$min_indicators_per_factor)
    for (nm in names(domains)) {
      co <- factor_coherence(rg, domains[[nm]])
      log_info("efa", sprintf("   %s (n=%d, within-domain mean rg %.2f, min %.2f): %s", nm, length(domains[[nm]]), co$mean, co$min, paste(domains[[nm]], collapse = ",")))
    }
  }
  log_info("efa", sprintf("k=%d -> %d domain(s) with at least %d traits", k, length(domains), config$cfa$min_indicators_per_factor))

  out <- list(k = k, domains = domains, loadings = L, broad = ind, retained = retained, half = "odd")
  saveRDS(out, file.path(out_dir, "candidate_structures.rds"))
  write_stage_manifest("efa", sex, config, list.files(out_dir, full.names = TRUE))
  invisible(out)
}
