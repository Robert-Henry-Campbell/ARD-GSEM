# LD-score regression of the discovery GWAS on the full genome and on each half of the chromosomes, then the entry rules
# (plan section 5.3). Structure is found on the odd half (03_efa) and confirmed on the even half (04_cfa).

run_ldsc <- function(config, sex) {
  log_info("ldsc", sprintf("=== LDSC stage: %s ===", sex))
  out_dir <- file.path(config$paths$output_dir, sex, "ldsc"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  files <- list.files(file.path(config$paths$output_dir, sex, "munge"), pattern = "\\.sumstats\\.gz$", full.names = TRUE)
  if (length(files) < 2L) log_fatal("ldsc", sprintf("Need >=2 munged traits for LDSC, found %d", length(files)))
  files <- normalizePath(files); traits <- sub(paste0("^", sex, "_"), "", sub("\\.sumstats\\.gz$", "", basename(files)))
  # Summed effective sample size with sample prevalence 0.5; population prevalence = the case fraction of the cohorts behind each GWAS
  prev <- vapply(traits, function(tr) { cc <- get_case_control(config, sex, tr); cc$n_cases / (cc$n_cases + cc$n_controls) }, numeric(1))
  log_info("ldsc", sprintf("%d traits, %d jackknife blocks (Genomic SEM warns above 1,000): %s", length(traits), n_jackknife_blocks(length(traits)), paste(traits, collapse = ", ")))

  one <- function(half) {
    setwd(out_dir)                              # a forked child; GenomicSEM writes its log to the working directory
    # stand = FALSE: with TRUE, Genomic SEM fails at the end of the run if any trait has a negative estimate
    out <- GenomicSEM::ldsc(traits = files, sample.prev = rep(0.5, length(files)), population.prev = prev, ld = config$paths$ld_scores,
                            wld = config$paths$ld_scores, trait.names = traits, stand = FALSE, select = if (half == "full") FALSE else toupper(half), ldsc.log = half)
    saveRDS(out, sprintf("ldsc_%s.rds", half)); TRUE
  }
  done <- parallel::mclapply(c("full", "odd", "even"), one, mc.cores = 3L)
  failed <- !vapply(done, isTRUE, logical(1))
  if (any(failed)) log_fatal("ldsc", paste("LD-score regression failed:", paste(unlist(done[failed]), collapse = "; ")))

  I <- readRDS(file.path(out_dir, "ldsc_full.rds"))$I; dimnames(I) <- list(traits, traits)
  fwrite(as.data.table(I, keep.rownames = "trait"), file.path(out_dir, "intercepts.csv"))
  retained <- run_entry(config, sex, config$ldsc$h2_z_threshold)
  write_stage_manifest("ldsc", sex, config, list.files(out_dir, full.names = TRUE))
  invisible(retained)
}

# The entry rules at one heritability cut, from the saved regressions. 04_cfa calls it again, with a stricter cut, for the one retry.
run_entry <- function(config, sex, z_min) {
  out_dir <- file.path(config$paths$output_dir, sex, "ldsc")
  ld <- lapply(setNames(nm = c("full", "odd", "even")), function(h) readRDS(file.path(out_dir, sprintf("ldsc_%s.rds", h))))
  load(file.path(config$paths$manifest_dir, "bothsex_meta_manifest.rda")); ld <- lapply(ld, subset_covstruc, intersect(colnames(ld$full$S), manifest$phenotype))   # only diseases still on the list
  S <- ld$full$S; traits <- colnames(S)
  h2 <- data.table(trait = traits, h2 = diag(S), se = sqrt(diag(ld$full$V)[vech_diag_index(length(traits))]), h2_odd = diag(ld$odd$S), h2_even = diag(ld$even$S))[, z := h2 / se]
  entered <- entry_set(setNames(h2$z, traits), ld[c("odd", "even")], z_min, config$ldsc$max_smoothing_se)
  if (length(entered) < 2L) log_fatal("ldsc", sprintf("fewer than 2 traits enter at h2 Z >= %.2f", z_min))
  m <- rbindlist(lapply(entered, function(tr) get_case_control(config, sex, tr)$manifest_row[c("phenotype", "age_trend_tau", "neff")]))
  i <- match(entered, traits); rg <- cov2cor(S[i, i]); dimnames(rg) <- list(entered, entered)
  retained <- drop_near_duplicates(rg, setNames(m$age_trend_tau, m$phenotype), setNames(m$neff, m$phenotype), config$ldsc$max_rg)
  h2[, `:=`(h2_z_cut = z_min, pass = trait %in% retained,
            outcome = fcase(trait %in% retained, "enters", trait %in% entered, "out: near-duplicate of another", z < z_min, "out: Z below the cut",
                            h2_odd <= 0 | h2_even <= 0, "out: not positive in both halves", default = "out: matrix not valid with it"))]
  for (j in seq_len(nrow(h2))) log_info("ldsc", with(h2[j], sprintf("  %s: h2=%.4f, SE=%.4f, Z=%.2f [%s]", trait, h2, se, z, outcome)))
  log_info("ldsc", sprintf("%d of %d traits enter at h2 Z >= %.1f", length(retained), length(traits), z_min))
  fwrite(h2, file.path(out_dir, "h2_qc.csv"))
  retained
}
