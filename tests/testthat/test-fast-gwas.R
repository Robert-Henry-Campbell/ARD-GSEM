# The closed-form factor GWAS against GenomicSEM::userGWAS (R/08a_fast_gwas.R; plan section 5.4).
source(file.path(project_root, "R/04_cfa.R")); source(file.path(project_root, "R/08a_fast_gwas.R"))

# A covariance structure with a general factor and three domains, sample overlap, and SNPs with effects on factors and on single traits.
k <- 9L; nm <- paste0("T", 1:k); dom <- list(F1 = nm[1:3], F2 = nm[4:6], F3 = nm[7:9]); g <- rep(c(.7, .5, .6), 3); d <- rep(c(.4, .5, .3), 3)
S <- (tcrossprod(g) + tcrossprod(d) * kronecker(diag(3), matrix(1, 3, 3))) * .05; diag(S) <- .05; colnames(S) <- nm
set.seed(4); I <- diag(k) * .97 + .05 + outer(1:k, 1:k) / 2000; I[1, 1] <- .9                  # one intercept below 1
covs <- list(V = diag(rep(5e-4^2, k * (k + 1) / 2)), S = S, I = I, N = matrix(1e5, 1, k * (k + 1) / 2), m = 1e6)
n <- 14L; maf <- runif(n, .05, .5); se <- sapply(1:k, function(i) 1 / sqrt(2 * maf * (1 - maf) * 5e4 * i)); fe <- rnorm(n, 0, .06)
beta <- outer(fe, g * sqrt(.05)) + matrix(rnorm(n * k), n) * se; beta[2, 5] <- beta[2, 5] + .08
snps <- data.frame(SNP = paste0("rs", 1:n), CHR = 1L, BP = 1:n, MAF = maf, A1 = "A", A2 = "G"); snps[paste0("beta.", nm)] <- beta; snps[paste0("se.", nm)] <- se
spec_of <- function(type) list(model_type = type, general_name = "ARD", general_traits = nm, factors = model_factors(type, dom), gwas_model = build_candidate_model(type, nm, dom, add_snp = TRUE),
                               sub = paste0(model_factors(type, dom), " ~ SNP"))

test_that("the closed form reproduces userGWAS for every model type", {
  skip_if_not_installed("GenomicSEM")
  for (type in c("common", "correlated", "hierarchical", "bifactor")) {
    spec <- spec_of(type); quiet <- function(x) { capture.output(r <- suppressWarnings(x)); r }
    fit <- quiet(GenomicSEM::usermodel(covs, "DWLS", build_candidate_model(type, nm, dom), std.lv = TRUE)); L <- snp_loadings(fit, spec, nm)
    ref <- quiet(GenomicSEM::userGWAS(covs, snps, "DWLS", spec$gwas_model, sub = spec$sub, parallel = FALSE, smooth_check = TRUE, std.lv = TRUE, Q_SNP = TRUE, printwarn = TRUE)); if (is.data.frame(ref)) ref <- list(ref)
    fast <- closed_form_gwas(snps[paste0("beta.", nm)], snps[paste0("se.", nm)], L, I)
    for (i in seq_along(spec$factors)) {
      expect_equal(fast$est[, i], ref[[i]]$est, tolerance = .02, info = paste(type, spec$factors[i])); expect_equal(fast$se[, i], ref[[i]]$SE, tolerance = .02, info = type)
      if (type != "hierarchical") { expect_equal(fast$q[, i], ref[[i]]$Q_SNP, tolerance = .02, info = type); expect_equal(unname(fast$df[i]), ref[[i]]$Q_SNP_df[1], info = type) }
    }
    if (type != "hierarchical") expect_lt(pchisq(fast$q[2, 1], fast$df[1], lower.tail = FALSE), 1e-6 + (type != "common"))    # the SNP with an effect on one trait only
    expect_true(all(compare_gwas(fast, ref, spec$factors)$pass), info = type)
  }
})

test_that("the comparison with userGWAS fails when it should", {
  fast <- list(est = cbind(ARD = fe), se = cbind(ARD = rep(.01, n)), q = cbind(ARD = rep(5, n)), df = c(8L)); ref <- list(data.frame(est = fe, SE = .01, Q_SNP = 5, Q_SNP_df = 8))
  ref[[1]] <- ref[[1]][rep(1, n), ]; ref[[1]]$est <- fe; expect_true(compare_gwas(fast, ref, "ARD")$pass)
  bad <- fast; bad$est <- fast$est * 1.03; expect_false(compare_gwas(bad, ref, "ARD")$pass)                                  # slope
  bad <- fast; bad$est[3] <- -1; expect_false(compare_gwas(bad, ref, "ARD")$pass)                                          # one wrong SNP
  bad <- fast; bad$q[3] <- 200; expect_equal(compare_gwas(bad, ref, "ARD")[, .(q_hits_disagree, pass)], data.table(q_hits_disagree = 1L, pass = FALSE))
  e <- qchisq(c(4.9e-8, 5.1e-8), 8, lower.tail = FALSE); bad$q[3] <- e[1]; r2 <- ref; r2[[1]]$Q_SNP[3] <- e[2]; expect_true(compare_gwas(bad, r2, "ARD")$pass)      # a hair either side of the line
})

test_that("SNPs whose matrix userGWAS would smooth are found", {
  B <- beta; B[4, ] <- 3; full <- function(j) { v <- 2 * maf[j] * (1 - maf[j]); rbind(c(v, v * B[j, ]), cbind(v * B[j, ], S)) }
  truth <- vapply(1:n, function(j) min(eigen(full(j), symmetric = TRUE, only.values = TRUE)$values) <= 0, NA)
  expect_equal(needs_smoothing(B, maf, S), truth); expect_true(truth[4]); expect_false(all(truth))
  bad <- S; bad[1, 2] <- bad[2, 1] <- .2; expect_true(all(needs_smoothing(B, maf, bad)))
})

test_that("the GWAS stage validates, fills in smoothed SNPs and writes what the later stages read", {
  skip_if_not_installed("GenomicSEM"); source(file.path(project_root, "R/08_gwas.R")); source(file.path(project_root, "R/13_qc_filters.R"))
  cfg <- read_config(file.path(project_root, "config/pipeline.yaml")); cfg$paths$output_dir <- tempfile("gw_"); cfg$parallel$n_workers <- 2L; cfg$gwas$chunk_size <- 5L; cfg$gwas$validation_snps <- list(random = 6L, strongest = 3L)
  out <- function(...) file.path(cfg$paths$output_dir, "bothsex_meta", ...); for (s in c("ldsc", "cfa", "sumstats")) dir.create(out(s), recursive = TRUE)
  spec <- spec_of("bifactor"); capture.output(fit <- suppressWarnings(GenomicSEM::usermodel(covs, "DWLS", build_candidate_model("bifactor", nm, dom), std.lv = TRUE)))
  x <- snps; x[4, paste0("beta.", nm)] <- .9; saveRDS(covs, out("ldsc/ldsc_full.rds")); saveRDS(fit, out("cfa/model_locked_full.rds")); saveRDS(spec, out("cfa/model_spec.rds")); saveRDS(x, out("sumstats/bothsex_meta_snp_sumstats.rds"))
  capture.output(v <- suppressWarnings(run_gwas(cfg, "bothsex_meta"))); expect_true(all(v$pass)); expect_equal(v$factor, spec$factors)
  g <- read_factor_gwas(cfg, "bothsex_meta", spec$factors, c("ARD", "F2"), workers = 1L); expect_equal(g$info$SNP, snps$SNP); expect_equal(names(g$factors), c("ARD", "F2"))
  s4 <- readRDS(list.files(out("gwas/smoothed/chunks"), full.names = TRUE))[[1]]; expect_equal(s4$SNP, "rs4"); expect_equal(g$factors$ARD$est[4], s4$est); expect_gt(abs(g$factors$ARD$Z_smooth[4]), 0)
  unlink(cfg$paths$output_dir, recursive = TRUE)
})
