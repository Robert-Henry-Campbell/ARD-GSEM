#!/usr/bin/env Rscript
# Known-answer check of ivw_meta (R/01a_meta.R): from FinnGen and MVP's three groups, as held in FinnGen's
# FinnGen-MVP file, it must reproduce FinnGen's own published meta-analysis of the same four (leave_ukbb_*, the
# one without UK Biobank). This tests the code; it is not this analysis's meta-analysis.
#   Rscript nonukb/scripts/check_meta_known_answer.R <data/slim/EP.all.tsv.gz> > nonukb/checks/<name>.log
suppressPackageStartupMessages(library(data.table)); source("R/utils.R"); source("R/01a_meta.R"); assert_tempdir()
f <- commandArgs(TRUE)[1]; g <- c("fg", "MVP_EUR", "MVP_AFR", "MVP_HIS")
d <- read_gz(f, c(paste0(g, "_beta"), paste0(g, "_sebeta"), paste0("leave_ukbb_inv_var_meta_", c("beta", "sebeta", "p", "het_p"))))
setnames(d, sub("leave_ukbb_inv_var_meta_", "pub_", names(d)))
m <- ivw_meta(as.matrix(d[, paste0(g, "_beta"), with = FALSE]), as.matrix(d[, paste0(g, "_sebeta"), with = FALSE]))
i <- d[, which(is.finite(pub_beta) & is.finite(pub_sebeta))]; i <- i[is.finite(m$beta[i])]
h <- i[is.finite(d$pub_het_p[i]) & is.finite(m$het_p[i])]
cat(sprintf("%s: %d variants with a published value; %d of them computed here\n", basename(f), d[, sum(is.finite(pub_beta))], length(i)))
cat(sprintf("effect: r %.7f, median |difference| %.1e, largest %.1e\n", cor(m$beta[i], d$pub_beta[i]), median(abs(m$beta[i] - d$pub_beta[i])), max(abs(m$beta[i] - d$pub_beta[i]))))
cat(sprintf("standard error: median ratio %.5f, 1st to 99th percentile %.5f to %.5f\n", median(m$se[i] / d$pub_sebeta[i]), quantile(m$se[i] / d$pub_sebeta[i], .01), quantile(m$se[i] / d$pub_sebeta[i], .99)))
cat(sprintf("heterogeneity P: r %.6f over %d variants\n", cor(m$het_p[h], d$pub_het_p[h]), length(h)))
