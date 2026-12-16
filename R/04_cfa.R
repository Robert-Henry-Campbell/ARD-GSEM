# CFA stage: confirm on the even-chromosome half the structure 03_efa found on the odd half, choose one model by the rules
# fixed in advance (plan section 5.3) and lock it for the factor GWAS. The steps: the published fit limits; if only CFI
# misses, CFI corrected for noise; one retry with a stricter entry cut; otherwise no model.

run_cfa <- function(config, sex, ldsc_results = NULL, efa_results = NULL) {
  log_info("cfa", sprintf("=== CFA stage: %s ===", sex))
  out <- function(...) file.path(config$paths$output_dir, sex, ...); dir.create(out("cfa"), recursive = TRUE, showWarnings = FALSE)
  fits <- NULL
  for (z in c(config$ldsc$h2_z_threshold, config$ldsc$h2_z_retry)) {
    if (!is.null(fits)) {                                                  # the retry; the first attempt's diseases and structure are kept
      file.copy(out("ldsc", "h2_qc.csv"), out("cfa", "first_attempt_h2_qc.csv"), overwrite = TRUE)
      file.copy(out("efa", "candidate_structures.rds"), out("cfa", "first_attempt_structures.rds"), overwrite = TRUE)
      run_entry(config, sex, z); run_efa(config, sex)
    }
    b <- compare_models(config, sex)
    fits <- rbind(fits, b$fits[, h2_z_cut := z]); fwrite(fits, out("cfa", "fit_comparison.csv"))
    if (!is.na(b$pick$model)) break
    log_warn("cfa", sprintf("entry at h2 Z >= %g: no admissible model meets the limits, with or without the correction", z))
  }
  if (is.na(b$pick$model)) log_fatal("cfa", "no model fits these diseases, nor after the one retry: nothing is locked and no factor GWAS is run")
  lock_model(config, sex, b, fits)
}

extract_fit <- function(model_result) {
  if (is.null(model_result$modelfit)) {
    return(list(cfi = NA, rmsea = NA, srmr = NA, chisq = NA, df = NA))
  }
  mf <- model_result$modelfit
  pick <- function(...) {
    for (nm in c(...)) {
      if (nm %in% colnames(mf)) return(mf[1, nm])
    }
    NA
  }
  list(
    cfi = as.numeric(pick("CFI", "cfi")),
    rmsea = as.numeric(pick("RMSEA", "rmsea")),
    srmr = as.numeric(pick("SRMR", "srmr")),
    chisq = as.numeric(pick("chisq", "Chisq", "CHISQ")),
    df = as.integer(pick("df", "DF"))
  )
}

# Genomic SEM's fit. It returns nothing if its refit on the standardized scale misses lavaan's gradient tolerance, which is absolute, so
# that precise data can miss it at the solution; then refit_scaled() gives the same solution.
fit_usermodel <- function(covstruc, model, estimation = "DWLS") {
  fit <- tryCatch(suppressWarnings(GenomicSEM::usermodel(covstruc, estimation, model, std.lv = TRUE)), error = function(e) { log_warn("cfa", conditionMessage(e)); NULL })
  if (is.null(fit$modelfit) && estimation == "DWLS") fit <- tryCatch(refit_scaled(covstruc, model), error = function(e) NULL)
  fit
}

# The sampling covariance times `by` gives the same DWLS estimates with smaller gradients. Standard errors are scaled back, and chi-square
# and CFI computed from the implied matrix with the true sampling covariance, as usermodel does.
refit_scaled <- function(covstruc, model, by = 100) {
  x <- covstruc; x$V <- x$V * by; fit <- suppressWarnings(GenomicSEM::usermodel(x, "DWLS", model, std.lv = TRUE, imp_cov = TRUE)); if (is.null(fit$modelfit)) return(fit)
  pd <- function(m) if (min(eigen(m, symmetric = TRUE, only.values = TRUE)$values) <= 0) as.matrix(Matrix::nearPD(m, corr = FALSE)$mat) else m
  S <- pd(covstruc$S); Vi <- solve(pd(covstruc$V)); low <- lower.tri(S, diag = TRUE); q <- function(m) drop(m[low] %*% Vi %*% m[low]); k <- ncol(S); mf <- fit$modelfit
  chisq <- q(S - as.matrix(fit$resid_cov[[1]])[colnames(S), colnames(S)]); null <- q(S * !diag(k)) - k * (k - 1) / 2
  mf$AIC <- mf$AIC - mf$chisq + chisq; mf$chisq <- chisq; mf$CFI <- min(1, 1 - (chisq - mf$df) / null); mf$p_chisq <- pchisq(chisq, mf$df, lower.tail = FALSE); fit$modelfit <- mf
  for (s in c("Unstand_SE", "STD_Genotype_SE")) fit$results[[s]] <- suppressWarnings(as.numeric(fit$results[[s]])) / sqrt(by)
  fit$results$p_value <- 2 * pnorm(-abs(as.numeric(fit$results$Unstand_Est) / fit$results$Unstand_SE)); fit$resid_cov <- NULL
  fit
}

# Indicators whose residual variance sits on its 0.001 bound.
bound_traits <- function(fit, indicators) {
  if (is.null(fit$results)) return(character(0))
  r <- as.data.table(fit$results); setnames(r, tolower(names(r)))
  r[op == "~~" & lhs == rhs & lhs %in% indicators & abs(as.numeric(unstand_est) - 0.001) < 1e-5]$lhs
}

# Bifactor model with the refit rule (plan section 5.3): a disease whose residual sits on its bound leaves its domains,
# keeps the general factor, and the model is refitted. fits_on(domains) returns a list of fits, one per set of chromosomes; a
# bound in any of them counts, so that the model chosen on the even half is the one frozen on the full genome.
refit_bifactor <- function(fits_on, indicators, domains, min_traits = 3L) {
  repeat {
    fits <- fits_on(domains)
    out <- intersect(unique(unlist(lapply(fits, bound_traits, indicators))), unlist(domains))
    if (!length(out)) return(list(fits = fits, domains = domains))
    log_info("cfa", sprintf("residual on its bound, domain loading removed: %s", paste(out, collapse = ", ")))
    domains <- lapply(domains, setdiff, out); domains <- domains[lengths(domains) >= min_traits]
    if (!length(domains)) return(list(fits = NULL, domains = domains))           # nothing nested is left: the one-factor model
  }
}

# One row of the model comparison. Admissible: converged, no residual at zero (a disease's on its 0.001 bound, or a domain that the
# general factor of a second-order model explains completely), no standardized loading above 1.
fit_row <- function(fit, type, indicators) {
  if (is.null(fit) || is.null(fit$modelfit))
    return(data.table(model = type, converged = FALSE, residual_on_bound = NA, loading_over_one = NA, admissible = FALSE,
                      CFI = NA_real_, SRMR = NA_real_, chisq = NA_real_, df = NA_integer_, AIC = NA_real_))
  mf <- fit$modelfit
  r <- as.data.table(fit$results); setnames(r, tolower(names(r)))
  std <- intersect(c("std_all", "std_genotype"), names(r))[1]   # std_genotype leaves the latent variances of a second-order model above 1
  l <- if (!is.na(std)) r[op == "=~", .(rhs, std = abs(as.numeric(get(std))))] else data.table(rhs = character(), std = numeric())
  on_bound <- length(bound_traits(fit, indicators)) > 0L || l[!rhs %in% indicators, any(std^2 > 0.999)]; over_one <- l[, any(std > 1, na.rm = TRUE)]
  data.table(model = type, converged = TRUE, residual_on_bound = on_bound, loading_over_one = over_one,
             admissible = !on_bound && !over_one, CFI = as.numeric(mf$CFI), SRMR = as.numeric(mf$SRMR),
             chisq = as.numeric(mf$chisq), df = as.integer(mf$df), AIC = as.numeric(mf$AIC))
}

# Fit the candidate models to the same diseases and apply the rules: fit is judged on the even half, and a model must be admissible both
# there and on the full genome, where it is frozen. Returns the fit table, the choice and its full-genome fit for lock_model().
compare_models <- function(config, sex) {
  dir <- file.path(config$paths$output_dir, sex); min_traits <- config$cfa$min_indicators_per_factor
  cand_path <- file.path(dir, "efa", "candidate_structures.rds"); even_path <- file.path(dir, "ldsc", "ldsc_even.rds"); full_path <- file.path(dir, "ldsc", "ldsc_full.rds")
  if (!all(file.exists(cand_path, even_path, full_path))) log_fatal("cfa", "needs the EFA structure (odd chromosomes) and the even-chromosome and full LDSC")
  cand <- readRDS(cand_path); ind <- cand$broad; dom <- cand$domains; ld <- list(even = readRDS(even_path), full = readRDS(full_path))
  full <- if (length(dom)) complete_domains(dom, cand$loadings, ind) else dom
  types <- c("common", if (length(dom) >= 2L) "correlated", if (length(dom) >= 3L) "hierarchical", if (length(dom) >= 1L) "bifactor")
  log_info("cfa", sprintf("even half: %d indicators, %d domain(s) %s; candidate models: %s", length(ind), length(dom),
                          paste(sprintf("%s(%d)", names(dom), lengths(dom)), collapse = ","), paste(types, collapse = ", ")))

  fits_on <- function(type, domains = dom) parallel::mclapply(ld, function(x) fit_usermodel(subset_covstruc(x, ind), build_candidate_model(type, ind, domains, full), config$cfa$estimator), mc.cores = 2L)
  bif <- if ("bifactor" %in% types) refit_bifactor(function(d) fits_on("bifactor", d), ind, dom, min_traits)
  fitted <- lapply(setNames(nm = types), function(t) if (t == "bifactor") bif$fits else fits_on(t))
  blocks <- n_jackknife_blocks(ncol(ld$even$S)); rows <- function(h) rbindlist(lapply(types, function(t) fit_row(fitted[[t]][[h]], t, ind)))[, CFI_corrected := corrected_cfi(chisq, df, CFI, length(ind), blocks)]
  fits <- rows("even")[, admissible_even := admissible][, admissible_full := rows("full")$admissible][, admissible := admissible_even & admissible_full]

  sel <- config$cfa$selection; pick <- select_model(fits, sel$cfi_min, sel$srmr_max, sel$delta_cfi_min)
  fits[, `:=`(n_indicators = length(ind), chosen = model %in% pick$model, chosen_on = fifelse(model %in% pick$model, pick$index, ""))]
  for (i in seq_len(nrow(fits)))
    log_info("cfa", with(fits[i], sprintf("  %-12s CFI=%.3f (corrected %.3f) SRMR=%.3f chisq=%.0f df=%s admissible: even %s, full genome %s%s", model, CFI, CFI_corrected,
                                          SRMR, chisq, df, admissible_even, admissible_full, if (chosen) paste("  <- chosen on", chosen_on) else "")))
  list(fits = fits, pick = pick, ind = ind, full = full, dom = if (pick$model %in% "bifactor") bif$domains else dom,
       locked = if (!is.na(pick$model)) fitted[[pick$model]]$full, locked_row = rows("full")[model %in% pick$model])
}

# Save the chosen model's full-genome fit and its specification for the factor GWAS.
lock_model <- function(config, sex, b, fits) {
  out_dir <- file.path(config$paths$output_dir, sex, "cfa"); chosen <- b$pick$model; row <- b$locked_row
  saveRDS(b$locked, file.path(out_dir, "model_locked_full.rds")); fwrite(row, file.path(out_dir, "model_locked_full_fit.csv"))

  factors <- model_factors(chosen, b$dom, b$full)
  spec <- list(model_type = chosen, general_name = "ARD", general_traits = b$ind, domains = if (chosen == "bifactor") b$dom else b$full, factors = factors,
               measurement_model = build_candidate_model(chosen, b$ind, b$dom, b$full),
               gwas_model = build_candidate_model(chosen, b$ind, b$dom, b$full, add_snp = TRUE), sub = paste0(factors, " ~ SNP"))
  saveRDS(spec, file.path(out_dir, "model_spec.rds"))
  log_info("cfa", sprintf("locked the %s model (chosen on %s): CFI=%.3f (corrected %.3f) SRMR=%.3f on the full genome; factor GWAS over %s", chosen, b$pick$index,
                          row$CFI, row$CFI_corrected, row$SRMR, paste(factors, collapse = ", ")))
  write_stage_manifest("cfa", sex, config, list.files(out_dir, full.names = TRUE))
  invisible(list(fit_comparison = fits, spec = spec))
}
