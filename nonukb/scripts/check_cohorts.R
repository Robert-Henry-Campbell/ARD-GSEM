#!/usr/bin/env Rscript
# Does each cohort measure the same disease as FinnGen? Heritability in each cohort and genetic correlations between them
# (plan section 3.3), before anything is combined.
#   Rscript nonukb/scripts/check_cohorts.R <analysis folder> <FinnGen endpoint>      one disease -> data/agreement/<endpoint>.rds
#   Rscript nonukb/scripts/check_cohorts.R <analysis folder> summary                 all -> cohort_h2.tsv, cohort_agreement.tsv and left_out.tsv there
suppressPackageStartupMessages({library(data.table); library(GenomicSEM)})
source("R/utils.R"); source("R/01a_meta.R"); assert_tempdir()
a <- commandArgs(TRUE); stopifnot(length(a) == 2L); dir <- file.path(a[1], "data/agreement")
co <- read_cohorts(file.path(a[1], "map_draft/candidate_cohorts.tsv"))[meets_floor == "yes"]
if (a[2] == "summary") {
  f <- file.path(dir, paste0(co$finngen_endpoint, ".rds")); if (any(!file.exists(f))) stop("not finished: ", paste(basename(f[!file.exists(f)]), collapse = ", "))
  res <- setNames(lapply(f, readRDS), co$indicator); used <- co[, .(k = c(paste(indicator, "fg"), paste(indicator, "mvp")[nzchar(mvp_phecode)], paste(indicator, "aou")[allofus_delivered == "yes"]))]$k   # a match can be rejected after the comparison
  h2 <- rbindlist(lapply(res, `[[`, "h2"), idcol = "indicator")[paste(indicator, cohort) %in% used][, h2_z := h2 / h2_se]
  rg <- rbindlist(lapply(res, `[[`, "rg"), idcol = "indicator")[paste(indicator, a) %in% used & paste(indicator, b) %in% used][, left_out := a == "fg" & disagrees(z_below)]
  num <- function(d) d[, lapply(.SD, function(v) if (is.double(v)) signif(v, 4) else v)]
  fwrite(num(h2), file.path(dir, "cohort_h2.tsv"), sep = "\t"); fwrite(num(rg), file.path(dir, "cohort_agreement.tsv"), sep = "\t", na = "NA")
  out <- rg[left_out == TRUE, .(finngen_endpoint = co$finngen_endpoint[match(indicator, co$indicator)], cohort = b)]
  fwrite(out, file.path(dir, "left_out.tsv"), sep = "\t")
  cat(sprintf("%d diseases, %d comparisons with FinnGen, median rg %.2f; not estimable %d; left out %d: %s\n", length(res), rg[a == "fg", .N], rg[a == "fg", median(rg, na.rm = TRUE)],
              rg[a == "fg", sum(is.na(rg))], nrow(out), paste(out$finngen_endpoint, out$cohort, collapse = ", ")))
} else {
  ref <- read_config("config/pipeline.yaml")$paths; work <- tempfile(paste0(a[2], "_")); dir.create(work); dir.create(dir, showWarnings = FALSE)
  x <- read_disease(co[finngen_endpoint == a[2]], a[1]); r <- check_cohorts(x$fg, x$others, x$counts, ref$hm3_snplist, ref$ld_scores, work)
  saveRDS(r, file.path(dir, paste0(a[2], ".rds"))); print(r)
}
