#!/usr/bin/env Rscript

# GenomicSEM wiki 1.1: on Linux with implicit OpenBLAS / OMP threading, the
# foreach cluster spawns cores * BLAS_threads tasks -> CPU congestion. Pin to 1
# before any package load. Up to 28x speedup on a 24-core machine.
Sys.setenv(OPENBLAS_NUM_THREADS = "1",
           OMP_NUM_THREADS = "1",
           MKL_NUM_THREADS = "1",
           NUMEXPR_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1")

args <- commandArgs(trailingOnly = TRUE)

parse_args <- function(args) {
  opts <- list(sex = NULL, stage = "all", threads = 24, resume = FALSE,
               config = "config/pipeline.yaml")
  i <- 1
  while (i <= length(args)) {
    if (args[i] == "--sex") { opts$sex <- args[i + 1]; i <- i + 2 }
    else if (args[i] == "--mode") {
      # Accepted but ignored; kept for backward compatibility with old launch scripts.
      i <- i + 2
    }
    else if (args[i] == "--stage") { opts$stage <- args[i + 1]; i <- i + 2 }
    else if (args[i] == "--threads") { opts$threads <- as.integer(args[i + 1]); i <- i + 2 }
    else if (args[i] == "--resume") { opts$resume <- TRUE; i <- i + 1 }
    else if (args[i] == "--config") { opts$config <- args[i + 1]; i <- i + 2 }
    else if (args[i] == "--help" || args[i] == "-h") {
      cat("Usage: Rscript scripts/run_pipeline.R --sex <list> [options]\n\n")
      cat("Options:\n")
      cat("  --sex       REQUIRED. Comma-separated subset of {male, female, bothsex, bothsex_meta}.\n")
      cat("              e.g. --sex male,female  or  --sex bothsex  or  --sex bothsex_meta\n")
      cat("              (bothsex_meta = FinnGen+UKBB EUR-only meta-analysis; liftover GRCh38->GRCh37)\n")
      cat("  --stage     all|<name>[,<name>...]  e.g. 'gwas,vcf,plots' (default: all)\n")
      cat("              names: munge|ldsc|efa|cfa|sumstats|gwas|qc_filters|vcf|split_vcf|factor_ldsc|\n")
      cat("                     loci|annotate|mr_export|ld_panel|finemap|cojo|qtl_lookup|coloc|\n")
      cat("                     magma|sldsc|twas|scdrs|gene_priority|prs|prs_eval|postgwas_plots|figures|\n")
      cat("                     factor_summary|comparison|plots|report\n")
      cat("              Post-GWAS stages: run them by name (e.g. 'qc_filters,vcf,factor_ldsc'),\n")
      cat("              not '--stage all --resume', whose upstream hashes include the paths block.\n")
      cat("  --threads   N                 (default: 24)\n")
      cat("  --config    path to YAML config (default: config/pipeline.yaml)\n")
      cat("  --resume    Skip stages with valid output manifests\n")
      cat("  --help      Show this message\n")
      quit(status = 0)
    }
    else { cat("Unknown argument:", args[i], "\n"); quit(status = 1) }
  }
  if (is.null(opts$sex) || is.na(opts$sex) || !nzchar(opts$sex)) {
    stop("--sex is required: comma-separated subset of {male, female, bothsex, bothsex_meta}.",
         call. = FALSE)
  }
  opts
}

parse_sexes <- function(sex_arg) {
  valid <- c("male", "female", "bothsex", "bothsex_meta")
  sexes <- trimws(strsplit(sex_arg, ",", fixed = TRUE)[[1L]])
  sexes <- sexes[nzchar(sexes)]
  if (length(sexes) == 0L) {
    stop("--sex parsed to an empty list", call. = FALSE)
  }
  unknown <- setdiff(sexes, valid)
  if (length(unknown) > 0L) {
    stop(sprintf("Unknown --sex value(s): %s (valid: %s)",
                 paste(unknown, collapse = ","),
                 paste(valid, collapse = ",")), call. = FALSE)
  }
  if (anyDuplicated(sexes)) {
    stop(sprintf("--sex contains duplicates: %s",
                 paste(sexes, collapse = ",")), call. = FALSE)
  }
  sexes
}

opts <- parse_args(args)

find_project_root <- function() {
  full_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- full_args[grep("^--file=", full_args)]
  start_d <- if (length(file_arg) > 0L) {
    dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]), mustWork = FALSE))
  } else {
    normalizePath(getwd(), mustWork = FALSE)
  }
  d <- start_d
  visited <- character(0)
  while (d != dirname(d)) {
    visited <- c(visited, d)
    if (file.exists(file.path(d, "config", "pipeline.yaml"))) return(d)
    d <- dirname(d)
  }
  stop(sprintf(
    "project root not found.\n  CWD: %s\n  walked: %s\n  hint: run this script from the repo or any subdirectory containing 'config/pipeline.yaml'.",
    getwd(), paste(visited, collapse = " -> ")))
}

project_root <- find_project_root()
setwd(project_root)
source("R/00_setup.R")
source("R/01_munge.R")
source("R/02_ldsc.R")
source("R/03_efa.R")
source("R/04_cfa.R")
source("R/05_comparison.R")
source("R/06_report.R")
source("R/07_sumstats.R")
source("R/07b_gwas_smoke.R")
source("R/08_gwas.R")
source("R/09_write_vcf.R")
source("R/10_plots.R")
source("R/11_factor_summary.R")
source("R/12_factor_ldsc.R")
source("R/13_qc_filters.R")
source("R/14_split_vcf.R")
source("R/15_postgwas_common.R")
source("R/16_loci.R")
source("R/17_mr_export.R")
source("R/18_annotate.R")
source("R/19_ld_panel.R")
source("R/20_finemap.R")
source("R/21_cojo.R")
source("R/22_qtl_lookup.R")
source("R/23_coloc.R")
source("R/24_gene_priority.R")
source("R/25_magma.R")
source("R/26_sldsc.R")
source("R/27_twas.R")
source("R/28_scdrs.R")
source("R/29_prs_external.R")
source("R/29_prs.R")
source("R/30_postgwas_plots.R")
source("R/31_prs_eval_pheno.R")
source("R/31_prs_eval_stats.R")
source("R/31_prs_eval_finngen.R")
source("R/31_prs_eval.R")
source("R/32_figures.R")
source("R/32_figures_panels.R")
source("R/32_figures_panels_prs.R")

sexes <- parse_sexes(opts$sex)
both_strat <- all(c("male", "female") %in% sexes)

config <- read_config(opts$config, root = project_root)
assert_tempdir()
assert_no_ukb_discovery(config, sexes)   # UK Biobank only evaluates the frozen model (Robert, 15 Dec 2026)
config <- setup_pipeline(config, sex = sexes, threads = opts$threads)

all_stages <- c("munge", "ldsc", "efa", "cfa", "sumstats", "gwas", "qc_filters", "vcf",
                "split_vcf", "factor_ldsc", "loci", "annotate", "mr_export", "ld_panel", "finemap",
                "cojo", "qtl_lookup", "coloc", "magma", "sldsc", "twas", "scdrs", "gene_priority", "prs",
                "prs_eval", "postgwas_plots", "figures", "factor_summary",
                "comparison", "plots", "report")
stages <- if (opts$stage == "all") all_stages else trimws(strsplit(opts$stage, ",", fixed = TRUE)[[1L]])
unknown <- setdiff(stages, all_stages)
if (length(unknown) > 0L) stop(sprintf("Unknown --stage value(s): %s", paste(unknown, collapse = ", ")))

should_run <- function(stage_name) {
  stage_name %in% stages
}

should_skip <- function(stage_name, sex_val) {
  if (!opts$resume) return(FALSE)
  manifest <- read_stage_manifest(stage_name, sex_val, config)
  # Source-specific config block (panukb / bothsex_meta). discover$* is
  # intentionally excluded: filename pattern changes shouldn't invalidate
  # already-processed traits (existing convention).
  source_key <- switch(sex_val,
                       bothsex      = "panukb",
                       bothsex_meta = "bothsex_meta",
                       NULL)
  source_cfg <- if (is.null(source_key)) NULL else config[[source_key]]
  # Current hash: stage block + paths + source-specific block (+ the shared postgwas /
  # refs / tools blocks for post-GWAS stages). A change to config$bothsex_meta$het_p_min
  # (etc.) will correctly invalidate the manifest.
  current_hash <- digest::digest(stage_hash_payload(stage_name, sex_val, config), algo = "sha256")
  # Compat hash: pre-source-keyed scheme (stage + paths). Manifests written
  # under the older scheme still validate so existing male/female/bothsex runs
  # don't get re-executed the first time after this code lands.
  compat_hash <- digest::digest(
    list(stage = config[[stage_name]] %||% list(), paths = config$paths),
    algo = "sha256")
  # Legacy hash: stage block only (pre-paths-in-hash convention). Manifests
  # written under the oldest scheme still validate so users don't lose hours
  # of upstream work the first time they pull the new code.
  legacy_hash <- digest::digest(config[[stage_name]] %||% list(), algo = "sha256")
  fresh <- stage_is_fresh(manifest, current_hash) ||
           stage_is_fresh(manifest, compat_hash) ||
           stage_is_fresh(manifest, legacy_hash)
  if (fresh) {
    log_info("setup", sprintf("--resume: %s/%s manifest fresh; skipping", stage_name, sex_val))
  }
  fresh
}

tryCatch({

  if (should_run("munge")) {
    for (sex in sexes) {
      if (!should_skip("munge", sex)) run_munge(config, sex)
    }
  }

  if (should_run("ldsc")) {
    for (sex in sexes) {
      if (!should_skip("ldsc", sex)) run_ldsc(config, sex)
    }
  }

  if (should_run("efa")) {
    for (sex in sexes) {
      if (!should_skip("efa", sex)) {
        h2 <- fread(file.path(config$paths$output_dir, sex, "ldsc", "h2_qc.csv"))
        n_valid <- sum(h2$pass)
        if (n_valid >= 3) {
          tryCatch(run_efa(config, sex),
                   error = function(e) {
                     log_error("efa", sprintf("EFA failed for %s: %s (continuing; apriori CFA does not depend on EFA)",
                                              sex, conditionMessage(e)))
                   })
        } else {
          log_warn("efa", sprintf("Skipping EFA for %s: only %d valid traits (need >=3)", sex, n_valid))
        }
      }
    }
  }

  if (should_run("cfa")) {
    for (sex in sexes) {
      if (!should_skip("cfa", sex)) run_cfa(config, sex)
    }
  }

  if (should_run("sumstats")) {
    for (sex in sexes) {
      if (!should_skip("sumstats", sex)) run_sumstats(config, sex)
    }
  }

  if (should_run("gwas")) {
    for (sex in sexes) {
      if (!should_skip("gwas", sex)) {
        run_gwas_smoke(config, sex)
        run_gwas(config, sex)
      }
    }
  }

  if (should_run("qc_filters")) {
    for (sex in sexes) {
      if (!should_skip("qc_filters", sex)) run_qc_filters(config, sex)
    }
  }

  if (should_run("vcf")) {
    for (sex in sexes) {
      if (!should_skip("vcf", sex)) run_write_vcf(config, sex)
    }
  }

  if (should_run("split_vcf")) {
    for (sex in sexes) {
      if (!should_skip("split_vcf", sex)) run_split_vcf(config, sex)
    }
  }

  if (should_run("factor_ldsc")) {
    for (sex in sexes) {
      if (!should_skip("factor_ldsc", sex)) run_factor_ldsc(config, sex)
    }
  }

  if (should_run("loci")) {
    for (sex in sexes) {
      if (!should_skip("loci", sex)) run_loci(config, sex)
    }
  }

  if (should_run("annotate")) {
    for (sex in sexes) {
      if (!should_skip("annotate", sex)) run_annotate(config, sex)
    }
  }

  if (should_run("mr_export")) {
    for (sex in sexes) {
      if (!should_skip("mr_export", sex)) run_mr_export(config, sex)
    }
  }

  for (st in c("ld_panel", "finemap", "cojo", "qtl_lookup", "coloc", "magma", "sldsc", "twas", "scdrs",
               "gene_priority", "prs", "prs_eval", "postgwas_plots", "figures")) {
    if (should_run(st)) {
      for (sex in sexes) {
        if (!should_skip(st, sex)) get(paste0("run_", st))(config, sex)
      }
    }
  }

  if (should_run("factor_summary")) {
    for (sex in sexes) {
      if (!should_skip("factor_summary", sex)) run_factor_summary(config, sex)
    }
  }

  if (should_run("comparison") && both_strat) {
    if (!should_skip("comparison", "both")) run_comparison(config)
  } else if (should_run("comparison")) {
    log_info("setup", "Skipping comparison stage: requires both male and female in --sex")
  }

  if (should_run("plots")) {
    for (sex in sexes) {
      if (!should_skip("plots", sex)) run_plots(config, sex)
    }
    if (both_strat) {
      run_miami(config)
      run_comparison_plot(config)
    }
  }

  if (should_run("report")) {
    suppressPackageStartupMessages(library(rmarkdown))
    run_report(config)
  }

}, error = function(e) {
  log_error("pipeline", sprintf("Pipeline failed: %s", e$message))
  close_logging()
  quit(status = 1)
})

close_logging()
cat("\nPipeline completed successfully.\n")
