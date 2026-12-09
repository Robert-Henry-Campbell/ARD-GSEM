#!/usr/bin/env Rscript
# Pilot for PLAN.md section 3.5: what do the options for FinnGen's control exclusions cost or buy in
# signal? For atrial fibrillation (AF), ischaemic heart disease (IHD), type 2 diabetes (T2D) and gout:
#   - FinnGen and MVP European pooled by inverse variance (FinnGen as released);
#   - the same with FinnGen AF corrected for its control exclusion.
# Reports, per GWAS: mean chi-square, h2 Z and the number of HapMap3 SNPs with P < 5e-8; and the
# AF-IHD and AF-T2D genetic correlations under each option.
#   cd /mnt/sdg/robert/ardmr/GSEM && Rscript <this file>
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(data.table); library(GenomicSEM) })
plan_dir <- "/mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb"
gsem_dir <- "/mnt/sdg/robert/ardmr/GSEM"
out_dir  <- file.path(plan_dir, "pilot", "ldsc")
hm3 <- file.path(gsem_dir, "reference", "w_hm3.snplist")
ld  <- file.path(gsem_dir, "reference", "eur_w_ld_chr")
map <- fread(file.path(plan_dir, "refs", "FinnGen_R12_MVP_UKBB_mapping.tsv"))
man <- fread(file.path(plan_dir, "refs", "finngen_R12_manifest.tsv"))

cK <- function(K) dnorm(qnorm(1 - K)) / (K * (1 - K))                 # log-OR per unit of liability effect
K_eff <- function(K, w) uniroot(function(k) cK(k) - sum(w * cK(K)) / sum(w), c(1e-4, 0.5))$root
neff <- function(a, b) 4 * a * b / (a + b)

# AF correction constants (as in pilot_control_correction.R)
nA <- man[phenocode == "I9_AF", num_cases]; nC <- man[phenocode == "I9_AF", num_controls]
nE <- man[phenocode == "FG_CVD", num_cases]; nX <- nE - nA
p <- nA / nE; w <- nX / (nX + nC); a <- 1 + w * p / (1 - p); b <- w / (1 - p)
rho <- sqrt((1 / nE + 1 / nC) / (1 / nA + 1 / nC))
cvd <- fread(file.path(plan_dir, "pilot", "slim_hm3_fgonly", "FG_CVD.hm3.tsv.gz"), na.strings = c("NA", ""))

meta <- list()
for (ep in c("I9_AF", "I9_IHD", "T2D", "M13_GOUT")) {
  d <- fread(file.path(plan_dir, "pilot", "slim_hm3", paste0(ep, ".hm3.tsv.gz")), na.strings = c("NA", ""))
  row <- map[fg_phenotype == ep]
  n_fg <- neff(row$fg_n_cases, row$fg_n_controls); n_mvp <- neff(row$MVP_EUR_n_cases, row$MVP_EUR_n_controls)
  K_fg <- row$fg_n_cases / (row$fg_n_cases + row$fg_n_controls)
  K_mvp <- row$MVP_EUR_n_cases / (row$MVP_EUR_n_cases + row$MVP_EUR_n_controls)
  x <- d[!is.na(fg_beta) & !is.na(MVP_EUR_beta) & fg_sebeta > 0 & MVP_EUR_sebeta > 0]
  versions <- list(pooled = x[, .(rsid, REF, ALT, b1 = fg_beta, s1 = fg_sebeta, af = fg_af_alt, b2 = MVP_EUR_beta, s2 = MVP_EUR_sebeta, r2 = MVP_EUR_r2)])
  nf <- c(pooled = n_fg); Kf <- c(pooled = K_fg)
  if (ep == "I9_AF") {
    y <- merge(x, cvd[!is.na(beta), .(rsid, REF, ALT, bE = beta, sE = sebeta)], by = c("rsid", "REF", "ALT"))
    versions$pooledcorr <- y[, .(rsid, REF, ALT, b1 = a * fg_beta - b * bE,
                                 s1 = sqrt(a^2 * fg_sebeta^2 + b^2 * sE^2 - 2 * a * b * rho * fg_sebeta * sE),
                                 af = fg_af_alt, b2 = MVP_EUR_beta, s2 = MVP_EUR_sebeta, r2 = MVP_EUR_r2)]
    nf["pooledcorr"] <- neff(nA, nC + nX); Kf["pooledcorr"] <- nA / (nA + nC + nX)
  }
  for (v in names(versions)) {
    z <- versions[[v]]
    w1 <- 1 / z$s1^2; w2 <- 1 / z$s2^2
    z[, beta := (w1 * b1 + w2 * b2) / (w1 + w2)][, se := sqrt(1 / (w1 + w2))]
    z[, het_p := pchisq((b1 - b2)^2 / (s1^2 + s2^2), 1, lower.tail = FALSE)]
    n_tot <- nf[[v]] + n_mvp
    nm <- paste(ep, v, sep = "_")
    out <- z[, .(SNP = rsid, A1 = ALT, A2 = REF, effect = beta, SE = se, INFO = r2, MAF = pmin(af, 1 - af),
                 P = 2 * pnorm(-abs(beta / se)), N = n_tot)][is.finite(P) & P > 0]
    f <- file.path(out_dir, paste0(nm, ".premunge.tsv")); fwrite(out, f, sep = "\t")
    meta[[nm]] <- data.table(trait = nm, file = f, neff = n_tot, K = K_eff(c(Kf[[v]], K_mvp), c(nf[[v]], n_mvp)),
                             n_het_1e6 = sum(z$het_p < 1e-6), n_snps_both = nrow(z))
  }
}
meta <- rbindlist(meta)
old <- setwd(out_dir)
for (i in seq_len(nrow(meta))) if (!file.exists(paste0(meta$trait[i], ".sumstats.gz")))
  munge(files = meta$file[i], hm3 = hm3, trait.names = meta$trait[i], N = meta$neff[i], info.filter = 0.9, maf.filter = 0.01,
        log.name = paste0(meta$trait[i], "_munge"))
res <- ldsc(traits = paste0(meta$trait, ".sumstats.gz"), sample.prev = rep(0.5, nrow(meta)), population.prev = meta$K,
            ld = ld, wld = ld, trait.names = meta$trait, stand = TRUE, ldsc.log = "pilot_pooling")
setwd(old)
unlink(meta$file)
saveRDS(res, file.path(out_dir, "pilot_pooling_ldsc.rds"))

tn <- meta$trait; k <- length(tn)
R <- res$S_Stand; dimnames(R) <- list(tn, tn)
low <- which(lower.tri(matrix(0, k, k), diag = TRUE), arr.ind = TRUE)
SE <- matrix(NA_real_, k, k, dimnames = list(tn, tn)); SE[low] <- sqrt(diag(res$V_Stand)); SE[low[, 2:1]] <- SE[low]
h2se <- sqrt(diag(res$V))[low[, 1] == low[, 2]]
signal <- function(tr) { x <- fread(file.path(out_dir, paste0(tr, ".sumstats.gz"))); c(n = nrow(x), mean_chi2 = mean(x$Z^2), gws = sum(abs(x$Z) > qnorm(1 - 2.5e-8))) }
all_tr <- c("I9_AF_FG", "I9_AF_FGcorr", "I9_AF_MVP", "I9_AF_pooled", "I9_AF_pooledcorr", "I9_IHD_FG", "I9_IHD_MVP", "I9_IHD_pooled",
            "T2D_FG", "T2D_MVP", "T2D_pooled", "M13_GOUT_FG", "M13_GOUT_MVP", "M13_GOUT_pooled")
sig <- rbindlist(lapply(all_tr, function(tr) as.data.table(as.list(c(trait = tr, signal(tr))))))
sig[, c("n", "mean_chi2", "gws") := .(as.integer(n), round(as.numeric(mean_chi2), 2), as.integer(gws))]
h2old <- fread(file.path(out_dir, "pilot_h2.tsv"))[, .(trait, h2_z = round(h2_z, 1), intercept = round(intercept, 3))]
h2new <- data.table(trait = tn, h2_z = round(diag(res$S) / h2se, 1), intercept = round(diag(res$I), 3))
sig <- merge(sig, rbind(h2old, h2new), by = "trait", all.x = TRUE, sort = FALSE)
cat("\n== signal per GWAS (HapMap3 SNPs after QC) ==\n"); print(sig)
sh <- function(x, y) sprintf("%.3f (%.3f)", R[x, y], SE[x, y])
cat("\n== genetic correlations among pooled GWAS ==\n")
print(data.table(pair = c("AF - IHD", "AF - T2D", "AF - gout", "IHD - T2D"),
                 pooled_as_released = c(sh("I9_AF_pooled", "I9_IHD_pooled"), sh("I9_AF_pooled", "T2D_pooled"), sh("I9_AF_pooled", "M13_GOUT_pooled"), sh("I9_IHD_pooled", "T2D_pooled")),
                 pooled_AF_corrected = c(sh("I9_AF_pooledcorr", "I9_IHD_pooled"), sh("I9_AF_pooledcorr", "T2D_pooled"), sh("I9_AF_pooledcorr", "M13_GOUT_pooled"), "")))
print(meta[, .(trait, neff = round(neff), K_eff = round(K, 3), n_snps_both, n_het_1e6)])
fwrite(sig, file.path(out_dir, "pilot_pooling_signal.tsv"), sep = "\t")
