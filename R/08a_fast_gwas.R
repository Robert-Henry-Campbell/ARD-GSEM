# Fast factor GWAS (plan section 5.4). With the measurement model fixed, a SNP's effects on the factors are the only free parameters that its
# trait effects inform, so the DWLS estimate is a weighted regression of the SNP's effects on the traits on the loadings. A SNP also adds a
# little to the covariances between the traits, which the model fits only approximately; a few Newton steps from the regression account for
# that, as userGWAS does. The standard error is a sandwich from the LDSC intercept matrix, and Q_SNP the residuals of a factor's indicators
# against their sampling covariance. userGWAS gives the same numbers at hundreds of times the cost; it is run on gwas$validation_snps to
# show that. A bifactor model's general factor is estimated alone (decision 39): estimated beside the domains, it is told apart from them
# mainly by the few diseases that belong to no domain. The domains keep the joint estimate, and the joint fit's heterogeneity across all
# diseases (Q_SNP_joint_pval) clears them of SNPs that act on one disease (decision 34).

# SNP effect on each trait per unit effect on each factor (trait x factor, unstandardized loadings of the locked model). In a
# second-order model the effect runs through the domains.
snp_loadings <- function(fit, spec, traits) {
  r <- as.data.table(fit$results)[op == "=~"][, est := as.numeric(Unstand_Est)]; d <- r[rhs %in% traits]
  L <- matrix(0, length(traits), uniqueN(d$lhs), dimnames = list(traits, unique(d$lhs))); L[as.matrix(d[, .(rhs, lhs)])] <- d$est
  if (spec$model_type == "hierarchical") { h <- r[lhs == spec$general_name & rhs %in% colnames(L)]; L <- L[, h$rhs, drop = FALSE] %*% matrix(h$est, dimnames = list(NULL, spec$general_name)) }
  L[, spec$factors, drop = FALSE]
}

# The covariances between the traits that the locked model implies (latent residual variances are 1, as in the model).
implied_cov <- function(fit, traits) {
  r <- as.data.table(fit$results)[, est := as.numeric(Unstand_Est)]; x <- c(traits, unique(r[op == "=~"]$lhs)); A <- P <- matrix(0, length(x), length(x), dimnames = list(x, x)); diag(P)[!x %in% traits] <- 1
  l <- r[op == "=~"]; A[as.matrix(l[, .(rhs, lhs)])] <- l$est; p <- r[op == "~~" & lhs %in% x & rhs %in% x]; P[as.matrix(p[, .(lhs, rhs)])] <- P[as.matrix(p[, .(rhs, lhs)])] <- p$est
  M <- solve(diag(length(x)) - A); (M %*% P %*% t(M))[traits, traits]
}

# B, SE: SNPs x traits (GenomicSEM::sumstats scale); v: SNP variances; L: snp_loadings(); cov: covstruc of the traits; implied: implied_cov().
# Returns est, se, q (SNPs x factors) and df.
closed_form_gwas <- function(B, SE, v, L, cov, implied) {
  B <- as.matrix(B); SE <- as.matrix(SE); I <- cov$I; ii <- pmax(diag(I), 1); R <- I * sqrt(outer(ii, ii)); diag(R) <- ii     # GC = "standard"; intercepts below 1 count as 1
  W <- matrix(0, ncol(B), ncol(B)); W[lower.tri(W, TRUE)] <- 1 / diag(cov$V); W <- W + t(W); diag(W) <- 0; C <- W * unname(cov$S - implied)      # DWLS weights, and weighted misfit, of the covariances
  n <- nrow(B); m <- ncol(L); est <- se <- q <- matrix(NA_real_, n, m, dimnames = list(NULL, colnames(L)))
  for (j in seq_len(n)) {
    s <- SE[j, ]; d <- 1 / (s^2 * ii); LW <- L * d; A <- solve(crossprod(L, LW)); g <- drop(A %*% crossprod(LW, B[j, ])); u <- v[j]
    for (k in 1:20) {
      a <- drop(L %*% g); wa <- drop(W %*% a^2); H <- crossprod(L, (diag(d) - u * C + u^2 * (diag(wa) + 2 * tcrossprod(a) * W)) %*% L)
      step <- drop(solve(H, crossprod(L, d * (B[j, ] - a) + u * drop(C %*% a) - u^2 * a * wa))); g <- g + step; if (max(abs(step)) < 1e-8) break
    }
    if (max(abs(step)) < 1e-8) est[j, ] <- g
    M <- LW * s; se[j, ] <- sqrt(diag(A %*% crossprod(M, R %*% M) %*% A))
  }
  U <- (B - est %*% t(L)) / SE; ind <- lapply(colnames(L), function(f) which(L[, f] != 0))
  for (f in seq_len(m)) q[, f] <- rowSums((U[, ind[[f]], drop = FALSE] %*% solve(R[ind[[f]], ind[[f]]])) * U[, ind[[f]], drop = FALSE])
  list(est = est, se = se, q = q, df = lengths(ind) - 1L)
}

# SNPs for which userGWAS has to smooth: the covariance matrix of the SNP and the traits is not positive definite.
needs_smoothing <- function(B, maf, S) { B <- as.matrix(B); 2 * maf * (1 - maf) * rowSums((B %*% solve(S)) * B) >= 1 }

# What userGWAS then fits (Matrix::nearPD of that matrix): the SNP's effects, its standard errors, and Z_smooth, the largest change in a
# trait's Z. SNPs that need no smoothing pass through unchanged. S: positive definite (userGWAS smooths it first if it is not).
smooth_snps <- function(B, SE, maf, S, I) {
  B <- as.matrix(B); SE <- as.matrix(SE); z <- numeric(nrow(B)); v <- 2 * maf * (1 - maf); ii <- pmax(diag(I), 1)
  for (j in which(needs_smoothing(B, maf, S))) {
    P <- as.matrix(Matrix::nearPD(rbind(c(v[j], v[j] * B[j, ]), cbind(v[j] * B[j, ], S)), corr = FALSE)$mat)
    z[j] <- max(abs(P[1, -1] / v[j] - B[j, ]) / (SE[j, ] * sqrt(ii))); B[j, ] <- P[1, -1] / P[1, 1]; SE[j, ] <- SE[j, ] * v[j] / P[1, 1]
  }
  list(B = B, SE = SE, z_smooth = z)
}

# Closed form against userGWAS on the same SNPs, one row per factor, with the plan's criteria: slope 1 +- 0.02, Z correlated above
# 0.999, and the same SNPs past 5e-8 for Q_SNP, apart from any whose two P values are within 10% of each other.
compare_gwas <- function(fast, ref, factors) rbindlist(lapply(factors, function(f) {
  i <- match(f, factors); x <- ref[[i]]; ok <- which(is.finite(x$est) & is.finite(x$SE)); z <- x$est / x$SE; zf <- fast$est[, f] / fast$se[, f]
  pq <- pchisq(x$Q_SNP, x$Q_SNP_df, lower.tail = FALSE); pf <- pchisq(fast$q[, f], fast$df[[i]], lower.tail = FALSE)
  t <- data.table(factor = f, snps = length(ok), not_fitted = nrow(x) - length(ok), slope = unname(coef(lm(fast$est[ok, f] ~ x$est[ok]))[2]), r_z = cor(z[ok], zf[ok]),
                  median_se_ratio = median(fast$se[ok, f] / x$SE[ok]), largest_z_difference = max(abs(z - zf)[ok]), q_snp_r = if (any(is.finite(pq))) cor(x$Q_SNP[ok], fast$q[ok, f], use = "complete") else NA_real_,
                  q_hits_usergwas = sum(pq[ok] < 5e-8, na.rm = TRUE), q_hits_closed_form = if (any(is.finite(pq))) sum(pf[ok] < 5e-8) else NA_integer_,
                  q_hits_disagree = sum((pq < 5e-8) != (pf < 5e-8) & abs(pq / pf - 1) > 0.1, na.rm = TRUE))
  t[, pass := abs(slope - 1) <= 0.02 & r_z > 0.999 & q_hits_disagree == 0L][]
}))

run_gwas_closed_form <- function(config, sex, ldsc_output, snp_sumstats, spec) {
  out_dir <- file.path(config$paths$output_dir, sex, "gwas"); chunk_dir <- file.path(out_dir, "chunks"); dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)
  cov <- subset_covstruc(ldsc_output, spec$general_traits); traits <- colnames(cov$S); I <- cov$I; dimnames(I) <- list(traits, traits); cores <- config$parallel$n_workers
  fit <- readRDS(file.path(config$paths$output_dir, sex, "cfa", "model_locked_full.rds")); L <- snp_loadings(fit, spec, traits); implied <- implied_cov(fit, traits)
  alone <- if (identical(spec$model_type, "bifactor")) spec$general_name
  snps <- subset_snps(snp_sumstats, traits); rm(snp_sumstats); n <- nrow(snps); b <- paste0("beta.", traits); s <- paste0("se.", traits)
  size <- as.integer(config$gwas$chunk_size); starts <- seq(1L, n, by = size); rows_of <- function(a) a:min(a + size - 1L, n)
  log_info("gwas", sprintf("closed form: %s SNPs x %d factor(s) [%s] over %d indicators", format(n, big.mark = ","), ncol(L), paste(colnames(L), collapse = ", "), length(traits)))
  S <- cov$S; if (!check_psd(S - diag(1e-12, nrow(S)))) { S <- as.matrix(Matrix::nearPD(S, corr = FALSE)$mat); log_warn("gwas", "the genetic covariance matrix is not positive definite; smoothed as userGWAS does") }
  used <- list(S = S, V = cov$V, I = I)
  parts <- parallel::mclapply(starts, mc.cores = cores, FUN = function(a) {
    r <- rows_of(a); x <- smooth_snps(snps[r, b], snps[r, s], snps$MAF[r], S, I); v <- 2 * snps$MAF[r] * (1 - snps$MAF[r])
    c(closed_form_gwas(x$B, x$SE, v, L, used, implied), list(z_smooth = x$z_smooth), if (length(alone)) list(alone = closed_form_gwas(x$B, x$SE, v, L[, alone, drop = FALSE], used, implied)))
  })
  if (any(bad <- !vapply(parts, is.list, NA))) log_fatal("gwas", paste("closed form failed:", parts[bad][[1]]))
  fast <- lapply(setNames(nm = c("est", "se", "q")), function(x) do.call(rbind, lapply(parts, `[[`, x))); fast$df <- parts[[1]]$df
  gen <- if (length(alone)) c(lapply(setNames(nm = c("est", "se", "q")), function(x) do.call(rbind, lapply(parts, function(p) p$alone[[x]]))), list(df = parts[[1]]$alone$df))
  z_smooth <- unlist(lapply(parts, `[[`, "z_smooth")); rm(parts); if (anyNA(fast$est) || anyNA(gen$est)) log_warn("gwas", sprintf("no solution for %d SNPs", sum(!complete.cases(cbind(fast$est, gen$est)))))
  log_info("gwas", sprintf("%d SNPs smoothed (%.2f%%), %d of them with a change in Z above 1.96", sum(z_smooth > 0), 100 * mean(z_smooth > 0), sum(z_smooth > 1.96)))

  set.seed(17122026); top <- config$gwas$validation_snps$strongest; strongest <- order(-do.call(pmax, as.data.frame(abs(fast$est / fast$se))))[seq_len(min(top, n))]
  random <- sample.int(n, min(config$gwas$validation_snps$random, n)); rows <- union(strongest, random); log_info("gwas", sprintf("validation: userGWAS on %d SNPs, %d of them smoothed", length(rows), sum(z_smooth[rows] > 0)))
  ref <- run_userGWAS_chunked(cov, snps[rows, ], spec$gwas_model, spec$sub, 5000L, file.path(out_dir, "validation"), "validation", cores, estimation = config$cfa$estimator,
                              std.lv = config$gwas$std_lv, GC = config$gwas$genomic_control)
  if (!identical(as.character(ref[[1]]$SNP), as.character(snps$SNP[rows]))) log_fatal("gwas", "gwas/validation holds another run's SNPs; delete it and rerun")
  v <- compare_gwas(list(est = fast$est[rows, , drop = FALSE], se = fast$se[rows, , drop = FALSE], q = fast$q[rows, , drop = FALSE], df = fast$df), ref, spec$factors)
  v[, `:=`(model = "all factors at once", z_smooth_largest_difference = max(abs(ref[[1]]$Z_smooth - z_smooth[rows]), na.rm = TRUE))]
  if (length(alone)) {        # the same random SNPs, and the strongest for the general factor alone
    ra <- union(order(-abs(gen$est[, 1] / gen$se[, 1]))[seq_len(min(top, n))], random); log_info("gwas", sprintf("validation of %s alone: userGWAS on %d SNPs", alone, length(ra)))
    ref <- run_userGWAS_chunked(cov, snps[ra, ], paste(spec$measurement_model, paste(alone, "~ SNP"), sep = "\n"), paste(alone, "~ SNP"), 5000L, file.path(out_dir, "validation_alone"), "validation_alone", cores,
                                estimation = config$cfa$estimator, std.lv = config$gwas$std_lv, GC = config$gwas$genomic_control)
    if (!identical(as.character(ref[[1]]$SNP), as.character(snps$SNP[ra]))) log_fatal("gwas", "gwas/validation_alone holds another run's SNPs; delete it and rerun")
    va <- compare_gwas(list(est = gen$est[ra, , drop = FALSE], se = gen$se[ra, , drop = FALSE], q = gen$q[ra, , drop = FALSE], df = gen$df), ref, alone)
    v <- rbind(v, va[, `:=`(model = paste(alone, "alone"), z_smooth_largest_difference = max(abs(ref[[1]]$Z_smooth - z_smooth[ra]), na.rm = TRUE))])
  }
  fwrite(v, file.path(out_dir, "closed_form_validation.csv"))
  for (i in seq_len(nrow(v))) log_info("gwas", with(v[i], sprintf("  %s (%s): slope %.4f, Z correlation %.6f, Q_SNP hits %d and %s, %d disagree: %s", factor, model, slope, r_z, q_hits_usergwas, q_hits_closed_form, q_hits_disagree, if (pass) "agrees" else "DOES NOT AGREE")))
  if (!all(v$pass)) log_fatal("gwas", "the closed form does not reproduce userGWAS on the locked model; see closed_form_validation.csv (plan 5.4: fall back to userGWAS)")

  # the same tables userGWAS returns, for the stages that follow; the general factor from its own fit
  info <- snps[, 1:6]; rm(snps)
  if (length(alone)) { q_joint <- pchisq(fast$q[, alone], fast$df[[match(alone, spec$factors)]], lower.tail = FALSE); for (x in c("est", "se", "q")) fast[[x]][, alone] <- gen[[x]][, 1] }
  parallel::mclapply(seq_along(starts), function(ci) {
    r <- rows_of(starts[ci]); res <- lapply(spec$factors, function(f) {
      i <- match(f, spec$factors); z <- fast$est[r, f] / fast$se[r, f]
      data.frame(info[r, ], lhs = f, op = "~", rhs = "SNP", est = fast$est[r, f], SE = fast$se[r, f], Z_Estimate = z, Pval_Estimate = 2 * pnorm(-abs(z)), Q_SNP = fast$q[r, f],
                      Q_SNP_df = fast$df[[i]], Q_SNP_pval = pchisq(fast$q[r, f], fast$df[[i]], lower.tail = FALSE), error = "0", warning = "0", Z_smooth = z_smooth[r],
                      Q_SNP_joint_pval = if (length(alone)) q_joint[r] else NA_real_)
    })
    f <- file.path(chunk_dir, sprintf("%s_chunk_%05d.rds", sex, ci)); saveRDS(res, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f)
  }, mc.cores = cores)
  if (length(list.files(chunk_dir, "\\.rds$")) != length(starts)) log_fatal("gwas", "not every chunk was written")
  saveRDS(spec, file.path(out_dir, paste0(sex, "_model_spec.rds")))
  write_stage_manifest("gwas", sex, config, list.files(out_dir, full.names = TRUE))
  log_info("gwas", sprintf("factor GWAS complete: %s SNPs", format(n, big.mark = ",")))
  invisible(v)
}
