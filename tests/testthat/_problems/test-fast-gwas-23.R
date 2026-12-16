# Extracted from test-fast-gwas.R:23

# prequel ----------------------------------------------------------------------
source(file.path(project_root, "R/04_cfa.R"))
source(file.path(project_root, "R/08a_fast_gwas.R"))
k <- 9L
nm <- paste0("T", 1:k)
dom <- list(F1 = nm[1:3], F2 = nm[4:6], F3 = nm[7:9])
g <- rep(c(.7, .5, .6), 3)
d <- rep(c(.4, .5, .3), 3)
S <- (tcrossprod(g) + tcrossprod(d) * kronecker(diag(3), matrix(1, 3, 3))) * .05
diag(S) <- .05
colnames(S) <- nm
set.seed(4)
I <- diag(k) * .97 + .05 + outer(1:k, 1:k) / 2000
I[1, 1] <- .9
covs <- list(V = diag(rep(5e-4^2, k * (k + 1) / 2)), S = S, I = I, N = matrix(1e5, 1, k * (k + 1) / 2), m = 1e6)
n <- 14L
maf <- runif(n, .05, .5)
se <- sapply(1:k, function(i) 1 / sqrt(2 * maf * (1 - maf) * 5e4 * i))
fe <- rnorm(n, 0, .06)
beta <- outer(fe, g * sqrt(.05)) + matrix(rnorm(n * k), n) * se
beta[2, 5] <- beta[2, 5] + .08
snps <- data.frame(SNP = paste0("rs", 1:n), CHR = 1L, BP = 1:n, MAF = maf, A1 = "A", A2 = "G")
snps[paste0("beta.", nm)] <- beta
snps[paste0("se.", nm)] <- se
spec_of <- function(type) list(model_type = type, general_name = "ARD", general_traits = nm, factors = model_factors(type, dom), gwas_model = build_candidate_model(type, nm, dom, add_snp = TRUE),
                               sub = paste0(model_factors(type, dom), " ~ SNP"))

# test -------------------------------------------------------------------------
skip_if_not_installed("GenomicSEM")
for (type in c("common", "correlated", "hierarchical", "bifactor")) {
    spec <- spec_of(type); quiet <- function(x) { capture.output(r <- suppressWarnings(x)); r }
    fit <- quiet(GenomicSEM::usermodel(covs, "DWLS", build_candidate_model(type, nm, dom), std.lv = TRUE)); L <- snp_loadings(fit, spec, nm)
    ref <- quiet(GenomicSEM::userGWAS(covs, snps, "DWLS", spec$gwas_model, sub = spec$sub, parallel = FALSE, smooth_check = TRUE, std.lv = TRUE, Q_SNP = TRUE, printwarn = TRUE)); if (is.data.frame(ref)) ref <- list(ref)
    fast <- closed_form_gwas(snps[paste0("beta.", nm)], snps[paste0("se.", nm)], L, I)
    for (i in seq_along(spec$factors)) {
      expect_equal(fast$est[, i], ref[[i]]$est, tolerance = .005, info = paste(type, spec$factors[i])); expect_equal(fast$se[, i], ref[[i]]$SE, tolerance = .005, info = type)
      if (type != "hierarchical") { expect_equal(fast$q[, i], ref[[i]]$Q_SNP, tolerance = .01, info = type); expect_equal(unname(fast$df[i]), ref[[i]]$Q_SNP_df[1], info = type) }
    }
    if (type != "hierarchical") expect_lt(pchisq(fast$q[2, 1], fast$df[1], lower.tail = FALSE), 1e-6 + (type != "common"))    # the SNP with an effect on one trait only
    expect_true(all(compare_gwas(fast, ref, spec$factors)$pass), info = type)
  }
