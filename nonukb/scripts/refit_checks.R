#!/usr/bin/env Rscript
# The frozen model refitted in FinnGen alone, in MVP alone and under the sensitivity analyses (plan section 5.3; R/04b_refits.R).
#   Rscript nonukb/scripts/refit_checks.R <analysis folder> tables <parallel jobs>     HapMap3 table of every disease in the model -> data/hm3/
#   Rscript nonukb/scripts/refit_checks.R <analysis folder> <fg|mvp|close|ready_made|mvp_r2>     that version's LD-score regression
#   Rscript nonukb/scripts/refit_checks.R <analysis folder> summary     all refits, also by maximum likelihood, without one-sex and without contested diseases -> output/bothsex_meta/refits/
suppressPackageStartupMessages({library(data.table); library(GenomicSEM)})
for (f in c("utils", "01a_meta", "04_cfa", "04b_refits")) source(sprintf("R/%s.R", f)); assert_tempdir()
a <- commandArgs(TRUE); root <- a[1]; cfg <- read_config("config/pipeline.yaml"); P <- cfg$paths; out <- function(...) file.path(P$output_dir, "bothsex_meta", ...)
spec <- readRDS(out("cfa/model_spec.rds")); frozen <- readRDS(out("cfa/model_locked_full.rds")); dir.create(out("refits"), showWarnings = FALSE); dir.create(file.path(root, "data/hm3"), showWarnings = FALSE)
co <- read_cohorts(file.path(root, "map_draft/candidate_cohorts.tsv"))[finngen_endpoint %in% spec$general_traits]; tab <- function(ep) file.path(root, "data/hm3", paste0(ep, ".rds"))

if (a[2] == "tables") {
  left_out <- fread(file.path(root, "data/agreement/left_out.tsv"), colClasses = "character"); snps <- fread(P$hm3_snplist, select = "SNP")$SNP; map <- fread(file.path(root, "refs/FinnGen_R12_MVP_UKBB_mapping.tsv"))
  done <- parallel::mclapply(seq_len(nrow(co)), mc.cores = as.integer(a[3]), mc.preschedule = FALSE, FUN = function(i) { r <- co[i]; f <- tab(r$finngen_endpoint); if (file.exists(f)) return(TRUE)
    saveRDS(hm3_table(r, root, snps, left_out, if (r$mvp_pairing == "FinnGen's") map[fg_phenotype == r$finngen_endpoint]), paste0(f, ".part")); file.rename(paste0(f, ".part"), f) })
  if (any(bad <- !vapply(done, isTRUE, NA))) stop(paste(co$finngen_endpoint[bad], unlist(done[bad]), collapse = "; ")); cat(nrow(co), "tables\n")
} else if (a[2] == "summary") {
  full <- readRDS(out("ldsc/ldsc_full.rds")); one_sex <- co[sex != "both", finngen_endpoint]; keep <- function(x) subset_covstruc(full, x)
  ld <- c(list(main = full, no_one_sex = keep(setdiff(spec$general_traits, one_sex)), no_contested = keep(setdiff(spec$general_traits, CONTESTED)), ml = full), lapply(setNames(nm = REFIT_DATA), function(d) readRDS(out("refits", paste0("ldsc_", d, ".rds")))))
  res <- lapply(setNames(nm = names(ld)), function(d) refit_frozen(ld[[d]], spec, frozen, if (d == "ml") "ML" else "DWLS"))
  fwrite(rbindlist(lapply(res, `[[`, "fit"), idcol = "data", fill = TRUE), out("refits/refits.csv")); fwrite(rbindlist(lapply(res, `[[`, "loadings"), idcol = "data"), out("refits/loadings.csv"))
  print(fread(out("refits/refits.csv")))
} else {
  data <- a[2]; stopifnot(data %in% REFIT_DATA); dir <- out("refits", data); dir.create(dir, showWarnings = FALSE); blocks <- n_jackknife_blocks(ncol(readRDS(out("ldsc/ldsc_full.rds"))$S)); old <- setwd(dir); meta <- list()
  for (i in seq_len(nrow(co))) { r <- co[i]; ep <- r$finngen_endpoint
    g <- refit_gwas(readRDS(tab(ep)), r, data); if (is.null(g)) next
    fwrite(g$gwas, paste0(ep, ".tsv"), sep = "\t"); munge(paste0(ep, ".tsv"), hm3 = P$hm3_snplist, trait.names = ep, N = g$neff, maf.filter = 0.01, log.name = ep); file.remove(paste0(ep, ".tsv"))
    meta[[ep]] <- data.table(trait = ep, neff = g$neff, K = g$K) }
  meta <- rbindlist(meta); cat(data, nrow(meta), "diseases\n")
  x <- ldsc_with_blocks(blocks)(paste0(meta$trait, ".sumstats.gz"), rep(0.5, nrow(meta)), meta$K, P$ld_scores, P$ld_scores, meta$trait, stand = FALSE, ldsc.log = data); setwd(old); saveRDS(x, out("refits", paste0("ldsc_", data, ".rds")))
}
