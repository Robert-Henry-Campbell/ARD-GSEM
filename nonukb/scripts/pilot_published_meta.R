#!/usr/bin/env Rscript
# Pilot for PLAN.md section 3.3: FinnGen's published leave-UKB-out meta-analysis (FinnGen + MVP European,
# African and Hispanic ancestry groups; columns leave_ukbb_*) against the European-only pooling of the
# FinnGen and MVP-European columns of the same files. Same SNPs, same QC; the only difference is whether
# the two non-European MVP groups are in. Atrial fibrillation, ischaemic heart disease, type 2 diabetes, gout.
#   cd /mnt/sdg/robert/ardmr/GSEM && Rscript <this file>
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(data.table); library(GenomicSEM) })
plan_dir <- "/mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb"
gsem_dir <- "/mnt/sdg/robert/ardmr/GSEM"
out_dir  <- file.path(plan_dir, "pilot", "ldsc_published")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
hm3 <- file.path(gsem_dir, "reference", "w_hm3.snplist")
ld  <- file.path(gsem_dir, "reference", "eur_w_ld_chr")
map <- fread(file.path(plan_dir, "refs", "FinnGen_R12_MVP_UKBB_mapping.tsv"))
neff <- function(a, b) ifelse(is.na(a) | is.na(b) | a <= 0 | b <= 0, 0, 4 * a * b / (a + b))
cK <- function(K) dnorm(qnorm(1 - K)) / (K * (1 - K))
K_eff <- function(K, w) uniroot(function(k) cK(k) - sum(w * cK(K)) / sum(w), c(1e-4, 0.5))$root

eps <- c("I9_AF", "I9_IHD", "T2D", "M13_GOUT")
meta <- list()
for (ep in eps) {
  d <- fread(file.path(plan_dir, "pilot", "slim_hm3_full", paste0(ep, ".hm3.tsv.gz")), na.strings = c("NA", ""))
  row <- map[fg_phenotype == ep]
  n <- c(fg = neff(row$fg_n_cases, row$fg_n_controls), eur = neff(row$MVP_EUR_n_cases, row$MVP_EUR_n_controls),
         afr = neff(row$MVP_AFR_n_cases, row$MVP_AFR_n_controls), his = neff(row$MVP_AMR_n_cases, row$MVP_AMR_n_controls))
  K <- K_eff(c(row$fg_n_cases / (row$fg_n_cases + row$fg_n_controls), row$MVP_EUR_n_cases / (row$MVP_EUR_n_cases + row$MVP_EUR_n_controls)),
             c(n[["fg"]], n[["eur"]]))
  has <- function(s) !is.na(s) & s > 0
  d <- d[has(fg_sebeta)]
  # published: FinnGen's own leave-UKB-out columns, per-SNP N from the groups present
  pub <- d[has(leave_ukbb_inv_var_meta_sebeta),
           .(SNP = rsid, A1 = ALT, A2 = REF, effect = leave_ukbb_inv_var_meta_beta, SE = leave_ukbb_inv_var_meta_sebeta,
             MAF = pmin(fg_af_alt, 1 - fg_af_alt),
             N = n[["fg"]] + has(MVP_EUR_sebeta) * n[["eur"]] + has(MVP_AFR_sebeta) * n[["afr"]] + has(MVP_HIS_sebeta) * n[["his"]],
             w_noneur = (has(MVP_AFR_sebeta) / MVP_AFR_sebeta^2 + has(MVP_HIS_sebeta) / MVP_HIS_sebeta^2) * leave_ukbb_inv_var_meta_sebeta^2)]
  pub[is.na(w_noneur), w_noneur := 0]
  # European only: FinnGen + MVP European by inverse variance, FinnGen alone where MVP has no value
  w1 <- 1 / d$fg_sebeta^2; w2 <- ifelse(has(d$MVP_EUR_sebeta), 1 / d$MVP_EUR_sebeta^2, 0); b2 <- ifelse(w2 > 0, d$MVP_EUR_beta, 0)
  eur <- d[, .(SNP = rsid, A1 = ALT, A2 = REF, effect = (w1 * fg_beta + w2 * b2) / (w1 + w2), SE = sqrt(1 / (w1 + w2)),
               MAF = pmin(fg_af_alt, 1 - fg_af_alt), N = n[["fg"]] + (w2 > 0) * n[["eur"]])]
  for (v in c("pub", "eur")) {
    x <- get(v)[is.finite(effect) & is.finite(SE) & SE > 0]
    x[, P := 2 * pnorm(-abs(effect / SE))]
    x <- x[is.finite(P) & P > 0]
    nm <- paste(ep, v, sep = "_")
    f <- file.path(out_dir, paste0(nm, ".premunge.tsv"))
    fwrite(x[, .(SNP, A1, A2, effect, SE, MAF, P, N)], f, sep = "\t")
    meta[[nm]] <- data.table(trait = nm, ep = ep, version = v, file = f, K = K, n_snps = nrow(x), mean_N = mean(x$N),
                             noneur_weight = if (v == "pub") mean(x$w_noneur) else 0,
                             noneur_neff_share = if (v == "pub") (n[["afr"]] + n[["his"]]) / sum(n) else 0)
  }
}
meta <- rbindlist(meta)
old <- setwd(out_dir)
for (i in seq_len(nrow(meta))) if (!file.exists(paste0(meta$trait[i], ".sumstats.gz")))
  munge(files = meta$file[i], hm3 = hm3, trait.names = meta$trait[i], maf.filter = 0.01, log.name = paste0(meta$trait[i], "_munge"))
res <- ldsc(traits = paste0(meta$trait, ".sumstats.gz"), sample.prev = rep(0.5, nrow(meta)), population.prev = meta$K,
            ld = ld, wld = ld, trait.names = meta$trait, stand = TRUE, ldsc.log = "pilot_published")
setwd(old)
unlink(meta$file)
saveRDS(res, file.path(out_dir, "pilot_published_ldsc.rds"))

tn <- meta$trait; k <- length(tn)
R <- res$S_Stand; dimnames(R) <- list(tn, tn)
low <- which(lower.tri(matrix(0, k, k), diag = TRUE), arr.ind = TRUE)
SE <- matrix(NA_real_, k, k, dimnames = list(tn, tn)); SE[low] <- sqrt(diag(res$V_Stand)); SE[low[, 2:1]] <- SE[low]
h2se <- sqrt(diag(res$V))[low[, 1] == low[, 2]]
sig <- rbindlist(lapply(tn, function(tr) { x <- fread(file.path(out_dir, paste0(tr, ".sumstats.gz")))
  data.table(trait = tr, snps = nrow(x), mean_chi2 = round(mean(x$Z^2), 2), gws = sum(abs(x$Z) > qnorm(1 - 2.5e-8))) }))
tab <- cbind(meta[, .(trait, noneur_neff_share = round(noneur_neff_share, 3), noneur_weight = round(noneur_weight, 3))], sig[, -1],
             h2 = round(diag(res$S), 3), h2_z = round(diag(res$S) / h2se, 1), intercept = round(diag(res$I), 3))
tab[, ratio := round((intercept - 1) / (mean_chi2 - 1), 2)]
cat("\n== per GWAS ==\n"); print(tab)
sh <- function(x, y) sprintf("%.3f (%.3f)", R[x, y], SE[x, y])
pairs <- t(combn(eps, 2))
rg <- data.table(pair = paste(pairs[, 1], pairs[, 2], sep = " - "),
                 published = mapply(function(a, b) sh(paste0(a, "_pub"), paste0(b, "_pub")), pairs[, 1], pairs[, 2]),
                 european_only = mapply(function(a, b) sh(paste0(a, "_eur"), paste0(b, "_eur")), pairs[, 1], pairs[, 2]),
                 diff = round(mapply(function(a, b) R[paste0(a, "_pub"), paste0(b, "_pub")] - R[paste0(a, "_eur"), paste0(b, "_eur")], pairs[, 1], pairs[, 2]), 3))
cat("\n== genetic correlations between diseases ==\n"); print(rg)
same <- data.table(disease = eps, rg_published_vs_european = sapply(eps, function(e) sh(paste0(e, "_pub"), paste0(e, "_eur"))))
cat("\n== the same disease, published against European-only ==\n"); print(same)
fwrite(tab, file.path(out_dir, "pilot_published_per_gwas.tsv"), sep = "\t")
fwrite(rg, file.path(out_dir, "pilot_published_rg.tsv"), sep = "\t")
