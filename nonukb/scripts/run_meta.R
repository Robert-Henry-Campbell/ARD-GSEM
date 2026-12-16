#!/usr/bin/env Rscript
# Combine the discovery cohorts of every disease above the sample-size floor (plan section 3.3).
#   Rscript nonukb/scripts/run_meta.R <analysis folder> <cohorts left out by the agreement rule, .tsv> <parallel jobs>
suppressPackageStartupMessages(library(data.table))
source("R/utils.R"); source("R/01a_meta.R"); assert_tempdir()
a <- commandArgs(TRUE); stopifnot(length(a) == 3L)
co <- read_cohorts(file.path(a[1], "map_draft/candidate_cohorts.tsv"))[meets_floor == "yes"]
left_out <- fread(a[2], colClasses = "character")
m <- run_meta(co, a[1], left_out, as.integer(a[3]))
cat(sprintf("%d diseases combined; %d cohorts left out: %s\n", nrow(m), nrow(left_out), paste(left_out$finngen_endpoint, left_out$cohort, collapse = ", ")))
