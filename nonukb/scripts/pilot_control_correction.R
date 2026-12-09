#!/usr/bin/env Rscript
# Pilot for PLAN.md section 3.5: apply the control-exclusion correction to FinnGen's
# atrial-fibrillation GWAS (controls exclude everyone with any cardiovascular disease) using the
# published GWAS of the chapter endpoint FG_CVD, then ask whether its genetic correlations move
# to where MVP and UKB (controls = everyone else) sit.
#
#   b_pop = b_A * (1 + w p / (1 - p)) - b_E * w / (1 - p)
#     p = n_A / n_E          share of the chapter's cases who have A
#     w = n_X / (n_X + n_C)  share of A's non-cases that FinnGen removed (X = chapter cases without A)
#   error correlation of b_A and b_E: sqrt((1/n_E + 1/n_C) / (1/n_A + 1/n_C))
#
#   cd /mnt/sdg/robert/ardmr/GSEM && Rscript <this file>
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(data.table); library(GenomicSEM) })
plan_dir <- "/mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb"
gsem_dir <- "/mnt/sdg/robert/ardmr/GSEM"
out_dir  <- file.path(plan_dir, "pilot", "ldsc")
hm3 <- file.path(gsem_dir, "reference", "w_hm3.snplist")
ld  <- file.path(gsem_dir, "reference", "eur_w_ld_chr")

man <- fread(file.path(plan_dir, "refs", "finngen_R12_manifest.tsv"))
nA <- man[phenocode == "I9_AF", num_cases]; nC <- man[phenocode == "I9_AF", num_controls]
nE <- man[phenocode == "FG_CVD", num_cases]
stopifnot(man[phenocode == "FG_CVD", num_controls] == nC)     # same control group, as the algebra needs
nX <- nE - nA
p <- nA / nE; w <- nX / (nX + nC)
a <- 1 + w * p / (1 - p); b <- w / (1 - p)
rho <- sqrt((1 / nE + 1 / nC) / (1 / nA + 1 / nC))
cat(sprintf("n_A=%d n_E=%d n_C=%d n_X=%d | p=%.4f w=%.4f | b_pop = %.4f*b_A - %.4f*b_E | error corr %.3f\n",
            nA, nE, nC, nX, p, w, a, b, rho))

af  <- fread(file.path(plan_dir, "pilot", "slim_hm3", "I9_AF.hm3.tsv.gz"), na.strings = c("NA", ""))
cvd <- fread(file.path(plan_dir, "pilot", "slim_hm3_fgonly", "FG_CVD.hm3.tsv.gz"), na.strings = c("NA", ""))
m <- merge(af[!is.na(fg_beta), .(rsid, REF, ALT, bA = fg_beta, sA = fg_sebeta, af = fg_af_alt)],
           cvd[!is.na(beta), .(rsid, REF, ALT, bE = beta, sE = sebeta)], by = c("rsid", "REF", "ALT"))
m[, beta := a * bA - b * bE]
m[, se := sqrt(a^2 * sA^2 + b^2 * sE^2 - 2 * a * b * rho * sA * sE)]
cat(sprintf("%d SNPs; median SE ratio corrected/reported %.3f (expected %.3f from the larger control group)\n",
            nrow(m), median(m$se / m$sA), sqrt((1 / nA + 1 / (nC + nX)) / (1 / nA + 1 / nC))))
neff <- 4 * nA * (nC + nX) / (nA + nC + nX)
x <- m[, .(SNP = rsid, A1 = ALT, A2 = REF, effect = beta, SE = se, INFO = 1, MAF = pmin(af, 1 - af),
           P = 2 * pnorm(-abs(beta / se)), N = neff)]
x <- x[is.finite(P) & P > 0]
f <- file.path(out_dir, "I9_AF_FGcorr.premunge.tsv"); fwrite(x, f, sep = "\t")

old <- setwd(out_dir)
if (!file.exists("I9_AF_FGcorr.sumstats.gz"))
  munge(files = f, hm3 = hm3, trait.names = "I9_AF_FGcorr", N = neff, info.filter = 0.9, maf.filter = 0.01,
        log.name = "I9_AF_FGcorr_munge")
h2 <- fread("pilot_h2.tsv")
tn <- c("I9_AF_FGcorr", "I9_AF_FG", "I9_AF_MVP", "I9_AF_UKB", "I9_IHD_FG", "I9_IHD_MVP", "T2D_FG", "T2D_MVP")
K <- c(nA / (nA + nC + nX), h2$K[match(tn[-1], h2$trait)])
res <- ldsc(traits = paste0(tn, ".sumstats.gz"), sample.prev = rep(0.5, length(tn)), population.prev = K,
            ld = ld, wld = ld, trait.names = tn, stand = TRUE, ldsc.log = "pilot_correction")
setwd(old)
saveRDS(res, file.path(out_dir, "pilot_correction_ldsc.rds"))

k <- length(tn); R <- res$S_Stand; dimnames(R) <- list(tn, tn); I <- res$I; dimnames(I) <- list(tn, tn)
low <- which(lower.tri(matrix(0, k, k), diag = TRUE), arr.ind = TRUE)
SE <- matrix(NA_real_, k, k, dimnames = list(tn, tn)); SE[low] <- sqrt(diag(res$V_Stand)); SE[low[, 2:1]] <- SE[low]
show <- function(x, y) sprintf("%.3f (%.3f)", R[x, y], SE[x, y])
tab <- data.table(
  quantity = c("rg(AF, IHD) within FinnGen", "rg(AF, T2D) within FinnGen", "rg(FinnGen AF, MVP AF)", "rg(FinnGen AF, UKB AF)",
               "LDSC intercept, FinnGen AF", "h2 (liability), FinnGen AF"),
  as_released = c(show("I9_AF_FG", "I9_IHD_FG"), show("I9_AF_FG", "T2D_FG"), show("I9_AF_FG", "I9_AF_MVP"), show("I9_AF_FG", "I9_AF_UKB"),
                  sprintf("%.3f", I["I9_AF_FG", "I9_AF_FG"]), sprintf("%.3f", res$S["I9_AF_FG" == tn, "I9_AF_FG" == tn])),
  corrected = c(show("I9_AF_FGcorr", "I9_IHD_FG"), show("I9_AF_FGcorr", "T2D_FG"), show("I9_AF_FGcorr", "I9_AF_MVP"), show("I9_AF_FGcorr", "I9_AF_UKB"),
                sprintf("%.3f", I["I9_AF_FGcorr", "I9_AF_FGcorr"]), sprintf("%.3f", res$S["I9_AF_FGcorr" == tn, "I9_AF_FGcorr" == tn])),
  mvp_reference = c(show("I9_AF_MVP", "I9_IHD_MVP"), show("I9_AF_MVP", "T2D_MVP"), "", "", "", ""))
print(tab)
cat(sprintf("rg(corrected, as released) = %s\n", show("I9_AF_FGcorr", "I9_AF_FG")))
fwrite(tab, file.path(out_dir, "pilot_correction.tsv"), sep = "\t")
