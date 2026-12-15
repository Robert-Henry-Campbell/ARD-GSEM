# EFA stage: structure discovery on the odd-chromosome half (plan section 5.3; 04_cfa confirms
# on the even half). The number of factors is GenomicSEM's parallel analysis rule (n_factors_pa).
# A trait joins the general set at a one-factor loading >= general_loading_min, and a domain at a
# loading >= specific_loading_min that is at least cross_load_ratio times its next largest; a domain
# needs min_indicators_per_factor traits. Nothing is carried over from earlier models.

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
  cs <- subset_covstruc(ldsc_output, retained)
  S <- cs$S; dimnames(S) <- list(colnames(S), colnames(S)); retained <- colnames(S)
  rg <- cov2cor(S)
  rg_pd <- as.matrix(Matrix::nearPD(rg, corr = TRUE)$mat); dimnames(rg_pd) <- dimnames(rg)
  gmean <- mean(rg[upper.tri(rg)])

  neffs <- vapply(retained, function(tr) {
    cc <- get_case_control(config, sex, tr); compute_neff(cc$n_cases, cc$n_controls)
  }, numeric(1))
  n_obs <- harmonic_neff(neffs); if (is.na(n_obs)) n_obs <- 1000
  log_info("efa", sprintf("odd half: %d traits | n.obs = harmonic Neff = %.0f | mean rg = %.3f",
                          length(retained), n_obs, gmean))

  # --- Number of factors: parallel analysis on the standardized odd-half matrix ---
  stand <- !is.null(cs$S_Stand) && !is.null(cs$V_Stand)
  pa <- n_factors_pa(if (stand) cs$S_Stand else S, if (stand) cs$V_Stand else cs$V,
                     reps = config$efa$pa_reps %||% 500L, q = config$efa$pa_quantile %||% 0.95,
                     seed = config$efa$seed %||% 1L)
  k <- pa$k
  log_info("efa", sprintf("parallel analysis (%s matrix): %d factor(s); leading eigenvalues %s vs null %s",
                          if (stand) "standardized" else "unstandardized", k,
                          paste(round(head(pa$observed, 5), 2), collapse = ","),
                          paste(round(head(pa$null_quantile, 5), 2), collapse = ",")))
  fwrite(data.table(component = seq_along(pa$observed), observed = pa$observed,
                    null_quantile = pa$null_quantile), file.path(out_dir, "parallel_analysis.csv"))

  # --- General set: one-factor loading >= general_loading_min ---
  gmin <- config$efa$general_loading_min %||% 0.30
  gload <- setNames(as.numeric(psych::fa(rg_pd, nfactors = 1, rotate = "none", fm = "ml",
                                         n.obs = n_obs)$loadings[, 1]), retained)
  broad <- names(gload)[abs(gload) >= gmin]
  log_info("efa", sprintf("general set (|loading| >= %.2f): %d/%d traits; left out: %s",
                          gmin, length(broad), length(retained), paste(setdiff(retained, broad), collapse = ",")))

  # --- Domains: the k-factor solution, strict assignment, no forced cross-loaders ---
  domains <- list(); L <- NULL
  if (k >= 2L) {
    rot <- config$efa$rotation %||% "promax"
    fa <- tryCatch(psych::fa(rg_pd, nfactors = k, rotate = rot, fm = "ml", n.obs = n_obs),
                   error = function(e) psych::fa(rg_pd, nfactors = k, rotate = rot, fm = "minres", n.obs = n_obs))
    L <- matrix(as.numeric(fa$loadings), nrow = length(retained),
                dimnames = list(retained, paste0("F", seq_len(k))))
    smin <- config$efa$specific_loading_min %||% 0.40
    cross <- config$efa$cross_load_ratio %||% 1.30
    a <- apply(L, 1, function(x) {
      o <- order(abs(x), decreasing = TRUE)
      if (abs(x[o[1]]) >= smin && abs(x[o[1]]) >= cross * abs(x[o[2]])) colnames(L)[o[1]] else NA_character_
    })
    domains <- split(names(a)[!is.na(a)], a[!is.na(a)])
    domains <- domains[lengths(domains) >= (config$cfa$min_indicators_per_factor %||% 3L)]
    for (nm in names(domains)) {
      co <- factor_coherence(rg, domains[[nm]])
      log_info("efa", sprintf("   %s (n=%d, within-domain mean rg %.2f, min %.2f): %s", nm,
                              length(domains[[nm]]), co$mean, co$min, paste(domains[[nm]], collapse = ",")))
    }
  }
  log_info("efa", sprintf("k=%d -> %d domain(s) with at least %d traits", k, length(domains),
                          config$cfa$min_indicators_per_factor %||% 3L))

  out <- list(k = k, domains = domains, loadings = L, broad = broad, retained = retained, n_obs = n_obs,
              gmean = gmean, gload = gload, half = "odd")
  saveRDS(out, file.path(out_dir, "candidate_structures.rds"))
  write_stage_manifest("efa", sex, config, list.files(out_dir, full.names = TRUE))
  invisible(out)
}
