# The closed-form factor GWAS against GenomicSEM::userGWAS (R/08a_fast_gwas.R; plan section 5.4).
source(file.path(project_root, "R/04_cfa.R")); source(file.path(project_root, "R/08a_fast_gwas.R"))

# A covariance structure with a general factor and three domains, sample overlap, and SNPs with effects on factors and on single traits.
k <- 9L; nm <- paste0("T", 1:k); dom <- list(F1 = nm[1:3], F2 = nm[4:6], F3 = nm[7:9]); g <- rep(c(.7, .5, .6), 3); d <- rep(c(.4, .5, .3), 3)
S <- (tcrossprod(g) + tcrossprod(d) * kronecker(diag(3), matrix(1, 3, 3))) * .05; diag(S) <- .05; colnames(S) <- nm
set.seed(4); I <- diag(k) * .97 + .05 + outer(1:k, 1:k) / 2000; I[1, 1] <- .9                  # one intercept below 1
covs <- list(V = diag(rep(5e-4^2, k * (k + 1) / 2)), S = S, I = I, N = matrix(1e5, 1, k * (k + 1) / 2), m = 1e6)
n <- 14L; maf <- runif(n, .05, .5); var_snp <- 2 * maf * (1 - maf); se <- sapply(1:k, function(i) 1 / sqrt(2 * maf * (1 - maf) * 5e4 * i)); fe <- rnorm(n, 0, .06)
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
    fast <- closed_form_gwas(snps[paste0("beta.", nm)], snps[paste0("se.", nm)], var_snp, L, covs, implied_cov(fit, nm))
    for (i in seq_along(spec$factors)) {
      expect_equal(fast$est[, i], ref[[i]]$est, tolerance = .02, info = paste(type, spec$factors[i])); expect_equal(fast$se[, i], ref[[i]]$SE, tolerance = .02, info = type)
      if (type != "hierarchical") { expect_equal(fast$q[, i], ref[[i]]$Q_SNP, tolerance = .02, info = type); expect_equal(unname(fast$df[i]), ref[[i]]$Q_SNP_df[1], info = type) }
    }
    if (type != "hierarchical") expect_lt(pchisq(fast$q[2, 1], fast$df[1], lower.tail = FALSE), 1e-6 + (type != "common"))    # the SNP with an effect on one trait only
    expect_true(all(compare_gwas(fast, ref, spec$factors)$pass), info = type)
  }
})

test_that("the closed form reproduces userGWAS when a disease belongs to two domains", {
  skip_if_not_installed("GenomicSEM"); quiet <- function(x) { capture.output(r <- suppressWarnings(x)); r }
  two <- list(F1 = nm[1:4], F2 = nm[4:6], F3 = nm[7:9]); l <- sapply(two, function(x) d * (nm %in% x)); cv <- covs; cv$S <- (tcrossprod(g) + tcrossprod(l)) * .05; diag(cv$S) <- .05; colnames(cv$S) <- nm
  for (type in c("correlated", "bifactor")) {
    spec <- list(model_type = type, general_name = "ARD", general_traits = nm, factors = model_factors(type, two), gwas_model = build_candidate_model(type, nm, two, add_snp = TRUE), sub = paste0(model_factors(type, two), " ~ SNP"))
    fit <- quiet(GenomicSEM::usermodel(cv, "DWLS", build_candidate_model(type, nm, two), std.lv = TRUE)); L <- snp_loadings(fit, spec, nm); expect_true(all(L["T4", c("F1", "F2")] != 0))
    ref <- quiet(GenomicSEM::userGWAS(cv, snps, "DWLS", spec$gwas_model, sub = spec$sub, parallel = FALSE, smooth_check = TRUE, std.lv = TRUE, Q_SNP = TRUE, printwarn = TRUE)); m <- smooth_snps(snps[paste0("beta.", nm)], snps[paste0("se.", nm)], maf, cv$S, I)
    fast <- closed_form_gwas(m$B, m$SE, var_snp, L, cv, implied_cov(fit, nm))
    for (i in seq_along(spec$factors)) { expect_equal(fast$est[, i], ref[[i]]$est, tolerance = .02, info = type); expect_equal(fast$se[, i], ref[[i]]$SE, tolerance = .02, info = type); expect_equal(fast$q[, i], ref[[i]]$Q_SNP, tolerance = .02, info = type); expect_equal(unname(fast$df[i]), ref[[i]]$Q_SNP_df[1]) }
    expect_true(all(compare_gwas(fast, ref, spec$factors)$pass), info = type)
  }
})

test_that("the fast GWAS reproduces userGWAS when the model fits only approximately, which needs the disease covariances", {
  skip_if_not_installed("GenomicSEM"); quiet <- function(x) { capture.output(r <- suppressWarnings(x)); r }
  for (type in c("bifactor", "correlated", "hierarchical", "common")) {
    set.seed(8); e <- matrix(0, k, k); e[lower.tri(e)] <- rnorm(k * (k - 1) / 2, 0, .003); cv <- covs; cv$S <- cv$S + e + t(e); spec <- spec_of(type)        # gaps of 0.06 in the genetic correlations
    fit <- quiet(GenomicSEM::usermodel(cv, "DWLS", build_candidate_model(type, nm, dom), std.lv = TRUE)); L <- snp_loadings(fit, spec, nm); imp <- implied_cov(fit, nm)
    r <- as.data.table(fit$results); res <- setNames(as.numeric(r[op == "~~" & lhs == rhs & lhs %in% nm]$Unstand_Est), r[op == "~~" & lhs == rhs & lhs %in% nm]$lhs); expect_equal(unname(diag(imp)), unname(diag(cv$S)), tolerance = .01); expect_length(res, k)
    small <- snps; small[paste0("beta.", nm)] <- small[paste0("beta.", nm)] / 3; m <- smooth_snps(small[paste0("beta.", nm)], small[paste0("se.", nm)], maf, cv$S, I); expect_equal(sum(m$z_smooth), 0)     # effects of a realistic size
    ref <- quiet(GenomicSEM::userGWAS(cv, small, "DWLS", spec$gwas_model, sub = spec$sub, parallel = FALSE, smooth_check = TRUE, std.lv = TRUE, Q_SNP = TRUE, printwarn = TRUE)); if (is.data.frame(ref)) ref <- list(ref)
    fast <- closed_form_gwas(m$B, m$SE, var_snp, L, cv, imp); without <- closed_form_gwas(m$B, m$SE, var_snp, L, modifyList(cv, list(V = cv$V * 1e8)), imp); expect_false(anyNA(fast$est)); est <- sapply(ref, `[[`, "est"); ok <- which(!is.na(est[, 1])); expect_gte(length(ok), n - 1L)
    # the DWLS discrepancy that userGWAS minimises, for one SNP: the fast solution is never worse than userGWAS's, which stops at a loose tolerance, and better than without the term
    W <- matrix(0, k, k); W[lower.tri(W, TRUE)] <- 1 / diag(cv$V); W <- W + t(W); diag(W) <- 0; ii <- pmax(diag(I), 1)
    F <- function(g) vapply(ok, function(j) { a <- drop(L %*% g[j, ]); sum((m$B[j, ] - a)^2 / (m$SE[j, ]^2 * ii)) + sum((W * (cv$S - imp - var_snp[j] * tcrossprod(a))^2)[lower.tri(W)]) }, 0)
    expect_true(all(F(fast$est) <= F(est) + 1e-6), info = type); expect_true(all(F(fast$est) <= F(without$est) + 1e-6), info = type); gap <- function(x) max(abs(x$est - est)[ok, ] / fast$se[ok, ])
    if (type == "bifactor") { expect_gt(max(F(without$est) - F(fast$est)), .001); expect_lt(gap(fast), .15) } else { expect_lt(gap(fast), .001); expect_gt(gap(without), 10 * gap(fast)) }       # in standard errors; userGWAS converges less closely for the bifactor
  }
})

test_that("a bifactor model's general factor alone reproduces userGWAS with only the general factor regressed on the SNP", {
  skip_if_not_installed("GenomicSEM"); quiet <- function(x) { capture.output(r <- suppressWarnings(x)); r }; spec <- spec_of("bifactor")
  set.seed(8); e <- matrix(0, k, k); e[lower.tri(e)] <- rnorm(k * (k - 1) / 2, 0, .003); approx <- modifyList(covs, list(S = covs$S + e + t(e)))
  small <- snps; small[paste0("beta.", nm)] <- small[paste0("beta.", nm)] / 3
  for (cv in list(covs, approx)) {                                                                   # a model that fits exactly, and one that fits only approximately
    fit <- quiet(GenomicSEM::usermodel(cv, "DWLS", build_candidate_model("bifactor", nm, dom), std.lv = TRUE)); L <- snp_loadings(fit, spec, nm); m <- smooth_snps(small[paste0("beta.", nm)], small[paste0("se.", nm)], maf, cv$S, I)
    ref <- quiet(GenomicSEM::userGWAS(cv, small, "DWLS", paste(build_candidate_model("bifactor", nm, dom), "ARD ~ SNP", sep = "\n"), sub = "ARD ~ SNP", parallel = FALSE, smooth_check = TRUE, std.lv = TRUE, Q_SNP = TRUE, printwarn = TRUE)); if (is.data.frame(ref)) ref <- list(ref)
    fast <- closed_form_gwas(m$B, m$SE, var_snp, L[, "ARD", drop = FALSE], cv, implied_cov(fit, nm)); joint <- closed_form_gwas(m$B, m$SE, var_snp, L, cv, implied_cov(fit, nm))
    expect_equal(fast$est[, 1], ref[[1]]$est, tolerance = .02); expect_equal(fast$se[, 1], ref[[1]]$SE, tolerance = .02); expect_equal(fast$q[, 1], ref[[1]]$Q_SNP, tolerance = .02); expect_equal(unname(fast$df), ref[[1]]$Q_SNP_df[1])
    expect_true(compare_gwas(fast, ref, "ARD")$pass); expect_gt(max(abs(fast$est[, 1] - joint$est[, "ARD"]) / fast$se[, 1]), .5)     # and it is not the joint estimate
    expect_true(all(fast$se[, 1] < joint$se[, "ARD"]))                                                # alone, it borrows strength from every disease
  }
})

test_that("a SNP that acts on one disease moves the other domains of a bifactor model, which only the general factor's Q_SNP shows", {
  source(file.path(project_root, "R/13_qc_filters.R")); spec <- spec_of("bifactor"); L <- cbind(ARD = g, sapply(dom, function(x) d * (nm %in% x))) * sqrt(.05); rownames(L) <- nm; s <- rep(.005, k)
  one <- closed_form_gwas(rbind(c(.1, rep(0, k - 1L))), rbind(s), .4, L, covs, tcrossprod(L) + diag(.05 - rowSums(L^2)))                          # acts on T1, of domain F1, at 20 standard errors
  z <- (one$est / one$se)[1, ]; p <- pchisq(one$q[1, ], one$df, lower.tail = FALSE); expect_gt(z[["ARD"]], 4); expect_true(all(z[c("F2", "F3")] < -4)); expect_true(all(p[c("F2", "F3")] > 5e-8)); expect_lt(p[["ARD"]], 5e-8)
  alone <- closed_form_gwas(rbind(c(.1, rep(0, k - 1L))), rbind(s), .4, L[, "ARD", drop = FALSE], covs, tcrossprod(L) + diag(.05 - rowSums(L^2))); expect_lt(pchisq(alone$q[1, 1], alone$df, lower.tail = FALSE), 5e-8)
  expect_equal(filter_hits("a", "F2", spec, c("a", "b")), c("a", "b")); expect_equal(filter_hits("a", "ARD", spec, "a"), "a"); expect_equal(filter_hits("a", "F2", spec_of("correlated"), "b"), "a")
  snp <- c("a", "b", "c", "d"); keep <- c(TRUE, TRUE, FALSE, TRUE)
  expect_equal(joint_hits(data.table(Q_SNP_joint_pval = c(1e-9, .3, 1e-10, NA)), keep, snp, "own", 5e-8), "a")                   # the joint fit's heterogeneity, among the SNPs kept
  expect_equal(joint_hits(data.table(Q_SNP = 1), keep, snp, "own", 5e-8), "own"); expect_equal(joint_hits(data.table(Q_SNP_joint_pval = NA_real_), keep, snp, "own", 5e-8), "own")
})

test_that("the comparison with userGWAS fails when it should", {
  fast <- list(est = cbind(ARD = fe), se = cbind(ARD = rep(.01, n)), q = cbind(ARD = rep(5, n)), df = c(8L)); ref <- list(data.frame(est = fe, SE = .01, Q_SNP = 5, Q_SNP_df = 8))
  ref[[1]] <- ref[[1]][rep(1, n), ]; ref[[1]]$est <- fe; expect_true(compare_gwas(fast, ref, "ARD")$pass)
  bad <- fast; bad$est <- fast$est * 1.03; expect_false(compare_gwas(bad, ref, "ARD")$pass)                                  # slope
  bad <- fast; bad$est[3] <- -1; expect_false(compare_gwas(bad, ref, "ARD")$pass)                                          # one wrong SNP
  bad <- fast; bad$q[3] <- 200; expect_equal(compare_gwas(bad, ref, "ARD")[, .(q_hits_disagree, pass)], data.table(q_hits_disagree = 1L, pass = FALSE))
  e <- qchisq(c(4.9e-8, 5.1e-8), 8, lower.tail = FALSE); bad$q[3] <- e[1]; r2 <- ref; r2[[1]]$Q_SNP[3] <- e[2]; expect_true(compare_gwas(bad, r2, "ARD")$pass)      # a hair either side of the line
})

# T2 made all but the same disease as T1 (rg 0.995), or impossibly alike (1.01): the two ways a SNP with ordinary effects needs smoothing.
alike <- function(rg) { cv <- covs; cv$S[2, 3:k] <- cv$S[3:k, 2] <- cv$S[1, 3:k]; cv$S[1, 2] <- cv$S[2, 1] <- rg * .05; cv }
opposite <- snps; opposite[4, paste0("beta.T", 1:2)] <- c(.05, -.05); opposite[9, paste0("beta.T", 1:2)] <- c(-.03, .04)

test_that("SNPs that userGWAS smooths are found and treated the same way, also when the genetic covariance matrix itself is smoothed", {
  skip_if_not_installed("GenomicSEM"); spec <- spec_of("bifactor"); quiet <- function(x) { capture.output(r <- suppressWarnings(x)); r }; B <- as.matrix(opposite[paste0("beta.", nm)])
  for (rg in c(.995, 1.01)) {
    cv <- alike(rg); pd <- check_psd(cv$S - diag(1e-12, k)); expect_equal(pd, rg < 1); S1 <- if (pd) cv$S else as.matrix(Matrix::nearPD(cv$S, corr = FALSE)$mat)
    truth <- vapply(1:n, function(j) { v <- 2 * maf[j] * (1 - maf[j]); min(eigen(rbind(c(v, v * B[j, ]), cbind(v * B[j, ], S1)), symmetric = TRUE, only.values = TRUE)$values) <= 0 }, NA)
    expect_equal(unname(needs_smoothing(B, maf, S1)), truth); expect_true(all(truth[c(4, 9)])); if (pd) expect_false(all(truth))
    fit <- quiet(GenomicSEM::usermodel(cv, "DWLS", build_candidate_model("bifactor", nm, dom), std.lv = TRUE)); L <- snp_loadings(fit, spec, nm)
    ref <- quiet(GenomicSEM::userGWAS(cv, opposite, "DWLS", spec$gwas_model, sub = spec$sub, parallel = FALSE, smooth_check = TRUE, std.lv = TRUE, Q_SNP = TRUE, printwarn = TRUE))
    m <- smooth_snps(B, opposite[paste0("se.", nm)], maf, S1, I); fast <- closed_form_gwas(m$B, m$SE, var_snp, L, modifyList(cv, list(S = S1)), implied_cov(fit, nm))
    expect_equal(m$z_smooth, ref[[1]]$Z_smooth, tolerance = .001); expect_true(all(m$z_smooth[c(4, 9)] > 0))
    for (i in seq_along(spec$factors)) { expect_equal(fast$est[, i], ref[[i]]$est, tolerance = .02); expect_equal(fast$se[, i], ref[[i]]$SE, tolerance = .02); expect_equal(fast$q[, i], ref[[i]]$Q_SNP, tolerance = .02) }
  }
})

test_that("the GWAS stage validates and writes what the later stages read", {
  skip_if_not_installed("GenomicSEM"); source(file.path(project_root, "R/08_gwas.R")); source(file.path(project_root, "R/13_qc_filters.R"))
  cfg <- read_config(file.path(project_root, "config/pipeline.yaml")); cfg$paths$output_dir <- tempfile("gw_"); cfg$parallel$n_workers <- 2L; cfg$gwas$chunk_size <- 5L
  cfg$gwas$validation_snps <- list(random = 6L, strongest = 3L)
  out <- function(...) file.path(cfg$paths$output_dir, "bothsex_meta", ...); for (s in c("ldsc", "cfa", "sumstats")) dir.create(out(s), recursive = TRUE)
  spec <- spec_of("bifactor"); cv <- alike(.95); capture.output(fit <- suppressWarnings(GenomicSEM::usermodel(cv, "DWLS", build_candidate_model("bifactor", nm, dom), std.lv = TRUE)))
  x <- opposite; x[-c(4, 9), paste0("beta.", nm)] <- x[-c(4, 9), paste0("beta.", nm)] / 3                                  # effects of a realistic size
  x[c(4, 9), paste0("beta.T", 1:2)] <- 1.5 * x[c(4, 9), paste0("beta.T", 1:2)]                                               # large and opposite for two alike diseases: these need smoothing
  saveRDS(cv, out("ldsc/ldsc_full.rds")); saveRDS(fit, out("cfa/model_locked_full.rds")); saveRDS(spec, out("cfa/model_spec.rds")); saveRDS(x, out("sumstats/bothsex_meta_snp_sumstats.rds"))
  spec$measurement_model <- build_candidate_model("bifactor", nm, dom); saveRDS(spec, out("cfa/model_spec.rds"))
  capture.output(v <- suppressWarnings(run_gwas(cfg, "bothsex_meta"))); expect_true(all(v$pass)); expect_equal(v$factor, c(spec$factors, "ARD")); expect_lt(max(v$z_smooth_largest_difference), .01)
  expect_equal(v$model, c(rep("all factors at once", 4), "ARD alone")); expect_true(dir.exists(out("gwas/validation_alone")))
  g <- read_factor_gwas(cfg, "bothsex_meta", spec$factors, c("ARD", "F2"), workers = 1L); expect_equal(g$info$SNP, snps$SNP); expect_equal(names(g$factors), c("ARD", "F2"))
  m <- smooth_snps(x[paste0("beta.", nm)], x[paste0("se.", nm)], x$MAF, cv$S, I); L <- snp_loadings(fit, spec, nm); imp <- implied_cov(fit, nm)
  a <- closed_form_gwas(m$B, m$SE, 2 * x$MAF * (1 - x$MAF), L[, "ARD", drop = FALSE], cv, imp); j <- closed_form_gwas(m$B, m$SE, 2 * x$MAF * (1 - x$MAF), L, cv, imp)
  expect_equal(g$factors$ARD$est, unname(a$est[, 1])); expect_equal(g$factors$ARD$Q_SNP, unname(a$q[, 1])); expect_equal(g$factors$F2$est, unname(j$est[, "F2"]))      # the general factor alone, the domains jointly
  expect_equal(g$factors$F2$Q_SNP_joint_pval, pchisq(unname(j$q[, "ARD"]), j$df[1], lower.tail = FALSE)); expect_equal(g$factors$ARD$Q_SNP_joint_pval, g$factors$F2$Q_SNP_joint_pval)
  expect_true(all(g$factors$ARD$Z_smooth[c(4, 9)] > 0)); expect_true(any(g$factors$ARD$Z_smooth == 0))
  unlink(cfg$paths$output_dir, recursive = TRUE)
})
