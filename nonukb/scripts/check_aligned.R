#!/usr/bin/env Rscript
# One aligned cohort file against its FinnGen file: every variant must be FinnGen's (read_aligned stops
# otherwise), frequencies must agree, and effects at FinnGen's lead variants should share their sign.
# Writes: endpoint, cohort, variants, share of FinnGen's, frequency r, lead variants, same sign, opposite with P < 0.05. A check of files and allele orientation, not an analysis.
#   Rscript nonukb/scripts/check_aligned.R <fg file> <aligned file> <MVP_EUR|AOU_EUR>
suppressPackageStartupMessages(library(data.table)); setDTthreads(2L); source("R/utils.R"); source("R/01a_meta.R"); assert_tempdir()
a <- commandArgs(TRUE); fg <- read_fg(a[1]); x <- read_aligned(a[2], a[3], fg)
# one lead variant per 1-Mb window among FinnGen's genome-wide significant ones, so a long haplotype counts once
h <- fg[x$row, .(i = .I, w = paste(CHR, POS %/% 1000000L), z = abs(beta / se))][z > qnorm(1 - 2.5e-8)][order(-z)][!duplicated(w)]
s <- sign(x$beta[h$i]) == sign(fg$beta[x$row][h$i]); zc <- x$beta[h$i] / x$se[h$i]
cat(paste(sub("\\.all\\.tsv\\.gz$", "", basename(a[1])), a[3], nrow(x), round(nrow(x) / nrow(fg), 3), round(cor(fg$af_alt[x$row], x$af_alt), 4), nrow(h),
          sum(s), sum(!s & abs(zc) > 1.96), sep = "\t"), "\n", sep = "")
