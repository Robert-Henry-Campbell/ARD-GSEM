#!/usr/bin/env Rscript
# Combine the discovery cohorts of every disease above the sample-size floor (plan section 3.3).
# This is a result-producing step: not before Robert says start (CLAUDE.md).
#   Rscript nonukb/scripts/run_meta.R <analysis folder> [cohorts left out by the agreement rule, .tsv]
suppressPackageStartupMessages(library(data.table))
source("R/utils.R"); source("R/01a_meta.R"); assert_tempdir()
a <- commandArgs(TRUE); stopifnot(length(a) %in% 1:2)
co <- read_cohorts(file.path(a[1], "map_draft/candidate_cohorts.tsv"))[meets_floor == "yes"]
m <- if (length(a) == 2L) run_meta(co, a[1], fread(a[2])) else run_meta(co, a[1])
cat(sprintf("%d diseases combined\n", nrow(m)))
