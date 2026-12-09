#!/usr/bin/env Rscript
# Pilot for PLAN.md section 3: LD-score regression of a few endpoints in each cohort separately
# (FinnGen R12, MVP European, UKB), from the HapMap3 extracts made by fetch_slim.sh.
# Answers two questions before any real run:
#   1. Do FinnGen and MVP measure the same genetics for an endpoint (cross-cohort rg)?
#   2. Do within-cohort genetic correlations differ between cohorts in the way FinnGen's
#      control exclusions predict?
#
# Run from the GSEM repository root so its renv library (GenomicSEM) is active:
#   cd /mnt/sdg/robert/ardmr/GSEM && Rscript /mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb/scripts/pilot_cross_cohort_rg.R
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({ library(data.table); library(GenomicSEM) })

plan_dir <- "/mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb"
gsem_dir <- "/mnt/sdg/robert/ardmr/GSEM"
slim_dir <- file.path(plan_dir, "pilot", "slim_hm3")
out_dir  <- file.path(plan_dir, "pilot", "ldsc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
hm3 <- file.path(gsem_dir, "reference", "w_hm3.snplist")
ld  <- file.path(gsem_dir, "reference", "eur_w_ld_chr")

endpoints <- sub("\\.hm3\\.tsv\\.gz$", "", list.files(slim_dir, pattern = "\\.hm3\\.tsv\\.gz$"))
map <- fread(file.path(plan_dir, "refs", "FinnGen_R12_MVP_UKBB_mapping.tsv"))
cohorts <- list(
  FG  = list(beta = "fg_beta",      se = "fg_sebeta",      af = "fg_af_alt",      info = NA,
             cases = "fg_n_cases",      controls = "fg_n_controls"),
  MVP = list(beta = "MVP_EUR_beta", se = "MVP_EUR_sebeta", af = "MVP_EUR_af_alt", info = "MVP_EUR_r2",
             cases = "MVP_EUR_n_cases", controls = "MVP_EUR_n_controls"),
  UKB = list(beta = "ukbb_beta",    se = "ukbb_sebeta",    af = "ukbb_af_alt",    info = NA,
             cases = "ukbb_n_cases",    controls = "ukbb_n_controls"))

meta <- list()
for (ep in endpoints) {
  d <- fread(file.path(slim_dir, paste0(ep, ".hm3.tsv.gz")), na.strings = c("NA", ""))
  row <- map[fg_phenotype == ep]
  for (co in names(cohorts)) {
    cc <- cohorts[[co]]
    n_ca <- as.numeric(row[[cc$cases]]); n_co <- as.numeric(row[[cc$controls]])
    if (is.na(n_ca) || is.na(n_co)) next
    x <- d[!is.na(get(cc$beta)) & !is.na(get(cc$se)) & get(cc$se) > 0,
           .(SNP = rsid, A1 = ALT, A2 = REF, effect = get(cc$beta), SE = get(cc$se), af = get(cc$af),
             INFO = if (is.na(cc$info)) 1 else get(cc$info))]
    x[, MAF := pmin(af, 1 - af)][, af := NULL]
    x[, P := 2 * pnorm(-abs(effect / SE))]
    x <- x[is.finite(P) & P > 0 & !is.na(MAF)]
    neff <- 4 * n_ca * n_co / (n_ca + n_co)
    x[, N := neff]
    nm <- paste(ep, co, sep = "_")
    f <- file.path(out_dir, paste0(nm, ".premunge.tsv"))
    fwrite(x, f, sep = "\t")
    meta[[nm]] <- data.table(trait = nm, endpoint = ep, cohort = co, n_cases = n_ca, n_controls = n_co,
                             neff = neff, K = n_ca / (n_ca + n_co), n_snps_in = nrow(x), file = f)
  }
}
meta <- rbindlist(meta)
print(meta[, .(trait, n_cases, n_controls, neff = round(neff), K = round(K, 4), n_snps_in)])

old <- setwd(out_dir)
for (i in seq_len(nrow(meta))) {
  if (file.exists(paste0(meta$trait[i], ".sumstats.gz"))) next
  munge(files = meta$file[i], hm3 = hm3, trait.names = meta$trait[i], N = meta$neff[i],
        info.filter = 0.9, maf.filter = 0.01, log.name = paste0(meta$trait[i], "_munge"))
}
res <- ldsc(traits = paste0(meta$trait, ".sumstats.gz"), sample.prev = rep(0.5, nrow(meta)),
            population.prev = meta$K, ld = ld, wld = ld, trait.names = meta$trait, stand = TRUE,
            ldsc.log = "pilot")
setwd(old)
saveRDS(res, file.path(out_dir, "pilot_ldsc.rds"))

k <- nrow(meta); tn <- meta$trait
S <- res$S; dimnames(S) <- list(tn, tn)
R <- res$S_Stand; dimnames(R) <- list(tn, tn)
I <- res$I; dimnames(I) <- list(tn, tn)
low <- which(lower.tri(matrix(0, k, k), diag = TRUE), arr.ind = TRUE)   # column-major vech order
se_std <- sqrt(diag(res$V_Stand)); se_raw <- sqrt(diag(res$V))
tab <- data.table(a = tn[low[, 2]], b = tn[low[, 1]], est = R[low], se = se_std, cov = S[low], cov_se = se_raw,
                  intercept = I[low])
h2 <- tab[a == b, .(trait = a, h2_liab = cov, h2_se = cov_se, h2_z = cov / cov_se, intercept)]
h2 <- merge(meta[, .(trait, endpoint, cohort, neff = round(neff), K = round(K, 4))], h2, by = "trait", sort = FALSE)
rg <- tab[a != b, .(a, b, rg = est, se, intercept)]
rg[, c("ep_a", "co_a") := tstrsplit(a, "_(?=[^_]+$)", perl = TRUE)]
rg[, c("ep_b", "co_b") := tstrsplit(b, "_(?=[^_]+$)", perl = TRUE)]
fwrite(h2, file.path(out_dir, "pilot_h2.tsv"), sep = "\t")
fwrite(rg, file.path(out_dir, "pilot_rg.tsv"), sep = "\t")

cat("\n== heritability (liability scale, K = cohort case fraction) ==\n")
print(h2[, .(trait, neff, K, h2 = round(h2_liab, 4), se = round(h2_se, 4), z = round(h2_z, 1), intercept = round(intercept, 3))])
cat("\n== same endpoint, different cohorts (should be near 1; intercept near 0) ==\n")
print(rg[ep_a == ep_b, .(endpoint = ep_a, pair = paste(co_a, co_b, sep = "-"), rg = round(rg, 3), se = round(se, 3),
                         intercept = round(intercept, 3))][order(endpoint, pair)])
cat("\n== different endpoints, same cohort (compare across cohorts) ==\n")
w <- rg[ep_a != ep_b & co_a == co_b, .(pair = paste(pmin(ep_a, ep_b), pmax(ep_a, ep_b), sep = " ~ "), cohort = co_a,
                                       txt = sprintf("%.3f (%.3f)", rg, se), icpt = round(intercept, 3))]
print(dcast(w, pair ~ cohort, value.var = "txt"))
cat("\ncross-trait LDSC intercepts within cohort (phenotypic overlap):\n")
print(dcast(w, pair ~ cohort, value.var = "icpt"))
