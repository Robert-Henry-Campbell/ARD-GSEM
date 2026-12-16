# CFA stage: confirm on the even-chromosome half the structure 03_efa found on the odd half, choose
# one model by the rule fixed in advance (plan section 5.3) and lock it for the factor GWAS. The
# candidate models are built from the new EFA only; nothing is carried over from earlier models.

run_cfa <- function(config, sex, ldsc_results = NULL, efa_results = NULL) {
  log_info("cfa", sprintf("=== CFA stage: %s ===", sex))
  run_cfa_bakeoff(config, sex)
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

# Indicators whose residual variance sits on its 0.001 bound.
bound_traits <- function(fit, indicators) {
  if (is.null(fit$results)) return(character(0))
  r <- as.data.table(fit$results); setnames(r, tolower(names(r)))
  r[op == "~~" & lhs == rhs & lhs %in% indicators & abs(as.numeric(unstand_est) - 0.001) < 1e-5]$lhs
}

# Bifactor model with the refit rule (plan section 5.3): a disease whose residual sits on its bound leaves its domain,
# keeps the general factor, and the model is refitted. fit_on(domains) returns a usermodel fit.
refit_bifactor <- function(fit_on, indicators, domains, min_traits = 3L) {
  repeat {
    fit <- fit_on(domains)
    out <- intersect(bound_traits(fit, indicators), unlist(domains))
    if (!length(out)) return(list(fit = fit, domains = domains))
    log_info("cfa", sprintf("residual on its bound, domain loading removed: %s", paste(out, collapse = ", ")))
    domains <- lapply(domains, setdiff, out); domains <- domains[lengths(domains) >= min_traits]
    if (!length(domains)) return(list(fit = NULL, domains = domains))            # nothing nested is left: the one-factor model
  }
}

# One row of the model comparison. Admissible: converged, no indicator residual on its 0.001 bound,
# no standardized loading above 1 (every factor has >= 3 indicators by construction).
fit_row <- function(fit, type, indicators) {
  if (is.null(fit) || is.null(fit$modelfit))
    return(data.table(model = type, converged = FALSE, residual_on_bound = NA, loading_over_one = NA, admissible = FALSE,
                      CFI = NA_real_, SRMR = NA_real_, chisq = NA_real_, df = NA_integer_, AIC = NA_real_))
  mf <- fit$modelfit
  r <- as.data.table(fit$results); setnames(r, tolower(names(r)))
  std <- grep("std_genotype$|std_all$", names(r), value = TRUE)[1]
  on_bound <- length(bound_traits(fit, indicators)) > 0L
  over_one <- !is.na(std) && r[op == "=~", any(abs(as.numeric(get(std))) > 1, na.rm = TRUE)]
  data.table(model = type, converged = TRUE, residual_on_bound = on_bound, loading_over_one = over_one,
             admissible = !on_bound && !over_one, CFI = as.numeric(mf$CFI), SRMR = as.numeric(mf$SRMR),
             chisq = as.numeric(mf$chisq), df = as.integer(mf$df), AIC = as.numeric(mf$AIC))
}

run_cfa_bakeoff <- function(config, sex) {
  ldsc_dir  <- file.path(config$paths$output_dir, sex, "ldsc")
  out_dir   <- file.path(config$paths$output_dir, sex, "cfa")
  cand_path <- file.path(config$paths$output_dir, sex, "efa", "candidate_structures.rds")
  even_path <- file.path(ldsc_dir, "ldsc_even.rds")
  if (!file.exists(cand_path) || !file.exists(even_path))
    log_fatal("cfa", "needs the EFA structure (odd chromosomes) and the even-chromosome LDSC")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cand <- readRDS(cand_path); ind <- cand$broad
  dom <- lapply(cand$domains, intersect, ind)
  dom <- dom[lengths(dom) >= (config$cfa$min_indicators_per_factor %||% 3L)]
  full <- if (length(dom)) complete_domains(dom, cand$loadings, ind) else dom
  types <- c("common", if (length(dom) >= 2L) "correlated", if (length(dom) >= 3L) "hierarchical",
             if (length(dom) >= 1L) "bifactor")
  log_info("cfa", sprintf("even half: %d indicators, %d domain(s) %s; candidate models: %s", length(ind),
                          length(dom), paste(sprintf("%s(%d)", names(dom), lengths(dom)), collapse = ","),
                          paste(types, collapse = ", ")))

  est <- config$cfa$estimator %||% "DWLS"
  fit_on <- function(covstruc, type, domains = dom) tryCatch(
    suppressWarnings(GenomicSEM::usermodel(covstruc = covstruc, model = build_candidate_model(type, ind, domains, full),
                                           estimation = est, std.lv = TRUE)),
    error = function(e) { log_warn("cfa", sprintf("%s failed: %s", type, conditionMessage(e))); NULL })
  ld_even <- readRDS(even_path)
  bif <- if ("bifactor" %in% types) refit_bifactor(function(d) fit_on(ld_even, "bifactor", d), ind, dom, config$cfa$min_indicators_per_factor %||% 3L)
  tab <- rbindlist(lapply(types, function(t) fit_row(if (t == "bifactor") bif$fit else fit_on(ld_even, t), t, ind)), fill = TRUE)
  if (!is.null(bif)) dom <- bif$domains

  sel <- config$cfa$selection %||% list()
  pick <- select_model(tab, cfi_min = sel$cfi_min %||% 0.90, srmr_max = sel$srmr_max %||% 0.10,
                         dcfi_min = sel$delta_cfi_min %||% 0.01, p_max = sel$chisq_p %||% 0.05)
  tab[, chosen := model %in% pick]
  fwrite(tab, file.path(out_dir, "fit_comparison.csv"))
  for (i in seq_len(nrow(tab)))
    log_info("cfa", sprintf("  %-12s CFI=%.3f SRMR=%.3f chisq=%.0f df=%s admissible=%s%s", tab$model[i], tab$CFI[i],
                            tab$SRMR[i], tab$chisq[i], tab$df[i], tab$admissible[i], if (tab$chosen[i]) "  <- chosen" else ""))
  if (is.na(pick)) log_fatal("cfa", "no admissible model has acceptable fit on the even half; nothing is locked")

  chosen <- pick
  locked <- fit_on(readRDS(file.path(ldsc_dir, "ldsc_full.rds")), chosen)
  if (is.null(locked)) log_fatal("cfa", sprintf("the chosen %s model failed on the full sample", chosen))
  saveRDS(locked, file.path(out_dir, "model_locked_full.rds"))
  fwrite(fit_row(locked, chosen, ind), file.path(out_dir, "model_locked_full_fit.csv"))

  factors <- model_factors(chosen, dom, full)
  spec <- list(model_type = chosen, general_name = "ARD", general_traits = ind,
               domains = if (chosen == "bifactor") dom else full, factors = factors,
               measurement_model = build_candidate_model(chosen, ind, dom, full),
               gwas_model = build_candidate_model(chosen, ind, dom, full, add_snp = TRUE),
               sub = paste0(factors, " ~ SNP"))
  saveRDS(spec, file.path(out_dir, "model_spec.rds"))
  log_info("cfa", sprintf("locked the %s model; factor GWAS over %s", chosen, paste(factors, collapse = ", ")))
  write_stage_manifest("cfa", sex, config, list.files(out_dir, full.names = TRUE))
  invisible(list(fit_comparison = tab, spec = spec))
}
