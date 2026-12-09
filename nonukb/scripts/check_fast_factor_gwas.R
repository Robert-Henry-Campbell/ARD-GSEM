#!/usr/bin/env Rscript
# Check for PLAN.md section 5.4: does a closed-form estimator reproduce GenomicSEM::userGWAS
# (fix_measurement = TRUE, DWLS, GC = "standard") for SNP effects on the factors?
#
# With the measurement model fixed, cov(SNP, trait_k) = sum_f lambda_kf * gamma_f * var(SNP), so the
# DWLS estimate of the SNP effects gamma is a weighted regression of the k standardised SNP effects
# on the loading matrix, and the sandwich standard error uses the LDSC intercept matrix:
#   gamma_hat = (L' D L)^-1 L' D b,          D = diag(1 / (se_k^2 * I_kk))
#   Var       = (L' D L)^-1 L' D V D L (L' D L)^-1,   V_kl = se_k se_l I_kl sqrt(I_kk I_ll)
#
# Uses only stored outputs of the 2026 UKB run: the first GWAS chunk (25,000 SNPs fitted by
# userGWAS), the SNP table, the LDSC object and the bifactor measurement model. No new GWAS.
#   cd /mnt/sdg/robert/ardmr/GSEM && Rscript --vanilla <this file>
suppressPackageStartupMessages(library(data.table))
gsem <- "/mnt/sdg/robert/ardmr/GSEM"
out  <- "/mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb/pilot/fast_gwas_check"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

chunk <- readRDS(file.path(gsem, "output/bothsex/gwas/chunks/bothsex_chunk_00001.rds"))
spec  <- readRDS(file.path(gsem, "output/bothsex/gwas/bothsex_model_spec.rds"))
ld    <- readRDS(file.path(gsem, "output/bothsex/ldsc/ldsc_full.rds"))
fit   <- readRDS(file.path(gsem, "output/bothsex/cfa/model_bifactor_full.rds"))
factors <- spec$factors
traits_all <- colnames(ld$S)
traits <- traits_all[traits_all %in% spec$general_traits]          # covstruc order, as the GWAS used
k <- length(traits)

res <- as.data.table(fit$results)
L <- matrix(0, k, length(factors), dimnames = list(traits, factors))
for (i in which(res$op == "=~")) L[res$rhs[i], res$lhs[i]] <- as.numeric(res$Unstand_Est[i])

I <- ld$I; dimnames(I) <- list(traits_all, traits_all); I <- I[traits, traits]
diag(I) <- pmax(diag(I), 1)                                           # GenomicSEM floors intercepts at 1
Rm <- I * sqrt(outer(diag(I), diag(I))); diag(Rm) <- diag(I)          # GC = "standard"

ref <- chunk[[1]]
cache <- file.path(out, "chunk1_inputs.rds")        # the 25,000 SNPs' standardised effects, cached
if (file.exists(cache)) {
  inp <- readRDS(cache); B <- inp$B; SE <- inp$SE
} else {
  cat("reading the SNP table (about 3 minutes) ...\n"); t0 <- Sys.time()
  snps <- readRDS(file.path(gsem, "output/bothsex/sumstats/bothsex_snp_sumstats.rds"))
  cat(sprintf("read in %.1f min; %d SNPs\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), nrow(snps)))
  idx <- match(ref$SNP, snps$SNP)
  stopifnot(!anyNA(idx))
  B  <- as.matrix(snps[idx, paste0("beta.", traits)])
  SE <- as.matrix(snps[idx, paste0("se.", traits)])
  rm(snps); invisible(gc())
  saveRDS(list(B = B, SE = SE), cache)
}

t1 <- Sys.time()
n <- nrow(B); m <- ncol(L)
est <- matrix(NA_real_, n, m); se <- matrix(NA_real_, n, m); q <- matrix(NA_real_, n, m)
ind <- lapply(seq_len(m), function(f) which(L[, f] != 0))     # each factor's indicators
for (j in seq_len(n)) {
  s <- SE[j, ]; d <- 1 / (s^2 * diag(I))
  LD <- L * d                                   # D L
  A <- solve(crossprod(L, LD))                  # (L' D L)^-1
  g <- A %*% crossprod(LD, B[j, ])
  V <- Rm * outer(s, s)
  est[j, ] <- g
  se[j, ] <- sqrt(diag(A %*% crossprod(LD, V %*% LD) %*% A))
  # Q_SNP as GenomicSEM 0.0.5 computes it: for each factor, the residual SNP-indicator
  # covariances of that factor's indicators against their sampling covariance (var(SNP) cancels)
  r <- B[j, ] - as.numeric(L %*% g)
  for (f in seq_len(m)) q[j, f] <- sum(r[ind[[f]]] * solve(V[ind[[f]], ind[[f]]], r[ind[[f]]]))
}
secs <- as.numeric(difftime(Sys.time(), t1, units = "secs"))
cat(sprintf("closed form: %d SNPs x %d factors in %.1f s on one core (%.2e core-seconds per SNP, unvectorised R)\n",
            n, m, secs, secs / n))

tab <- rbindlist(lapply(seq_along(factors), function(f) {
  x <- chunk[[f]]; ok <- is.finite(x$est) & is.finite(x$SE)
  z_ref <- x$est[ok] / x$SE[ok]; z_new <- est[ok, f] / se[ok, f]
  data.table(factor = factors[f], n = sum(ok),
             slope_est = coef(lm(est[ok, f] ~ x$est[ok]))[2], r_est = cor(est[ok, f], x$est[ok]),
             median_se_ratio = median(se[ok, f] / x$SE[ok]),
             slope_z = coef(lm(z_new ~ z_ref))[2], r_z = cor(z_new, z_ref),
             max_abs_z_diff = max(abs(z_new - z_ref)),
             n_p_lt_1e5_ref = sum(abs(z_ref) > qnorm(1 - 5e-6)), n_p_lt_1e5_new = sum(abs(z_new) > qnorm(1 - 5e-6)),
             q_df = x$Q_SNP_df[1], slope_q = coef(lm(q[ok, f] ~ x$Q_SNP[ok]))[2], r_q = cor(q[ok, f], x$Q_SNP[ok]),
             max_rel_q_diff = max(abs(q[ok, f] - x$Q_SNP[ok]) / pmax(x$Q_SNP[ok], 1)),
             n_q_p_lt_1e4_ref = sum(x$Q_SNP_pval[ok] < 1e-4),
             n_q_p_lt_1e4_new = sum(pchisq(q[ok, f], x$Q_SNP_df[1], lower.tail = FALSE) < 1e-4))
}))
print(t(tab))
fwrite(tab, file.path(out, "fast_vs_userGWAS_chunk1.tsv"), sep = "\t")
