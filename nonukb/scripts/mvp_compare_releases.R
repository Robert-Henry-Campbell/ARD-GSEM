#!/usr/bin/env Rscript
# Compare the two MVP analyses (GIA: published, genetic ancestry; HARE: earlier, the one in FinnGen's files)
# for one phenotype, on the variants both share after alignment to FinnGen.
#   Rscript mvp_compare_releases.R <aligned GIA file> <aligned HARE file>
suppressPackageStartupMessages(library(data.table))
setDTthreads(4)
a <- commandArgs(trailingOnly = TRUE)
rd <- function(f) fread(cmd = paste("zcat", shQuote(f)), sep = "\t", na.strings = "NA", showProgress = FALSE)
g <- rd(a[1]); h <- rd(a[2])
m <- merge(g, h, by = c("#CHR", "POS", "REF", "ALT"), suffixes = c(".g", ".h"))
m[, `:=`(zg = MVP_EUR_beta.g / MVP_EUR_sebeta.g, zh = MVP_EUR_beta.h / MVP_EUR_sebeta.h)]
sig <- m[abs(zh) > qnorm(2.5e-8, lower.tail = FALSE)]
cat(sprintf("%s\n  variants: GIA %d, HARE %d, both %d\n  mean chi-square: GIA %.3f, HARE %.3f\n  Z correlation over all shared variants: %.4f\n",
            basename(a[1]), nrow(g), nrow(h), nrow(m), m[, mean(zg^2)], m[, mean(zh^2)], m[, cor(zg, zh)]))
cat(sprintf("  genome-wide significant variants (p < 5e-8): GIA %d, HARE %d, in both %d\n", m[, sum(abs(zg) > 5.4513)], nrow(sig), sig[, sum(abs(zg) > 5.4513)]))
if (nrow(sig) > 10) cat(sprintf("  at HARE's significant variants: effect correlation %.4f, slope of GIA on HARE %.4f, same sign %.2f%%\n",
                                 sig[, cor(MVP_EUR_beta.g, MVP_EUR_beta.h)], sig[, coef(lm(MVP_EUR_beta.g ~ 0 + MVP_EUR_beta.h))],
                                 100 * sig[, mean(sign(MVP_EUR_beta.g) == sign(MVP_EUR_beta.h))]))
