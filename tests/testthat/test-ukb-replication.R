# UK Biobank replication (R/34_ukb_replication.R): REGENIE inputs from a made-up extract, the reader of REGENIE results, the two-sample model
# and its local SRMD on simulated covariance matrices, and B4's counts.
for (f in c("R/31_prs_eval_pheno.R", "R/codemap_lib.R", "R/33_benchmark_outcomes.R", "R/33_benchmarks.R", "R/04_cfa.R", "R/04b_refits.R", "R/34_ukb_replication.R"))
  source(file.path(project_root, f))

ph <- data.table(eid = as.character(1:8), age = c("60", "50", "70", NA, "55", "65", "45", "62"), sex = c("1", "0", "1", "0", "0", "1", "1", "0"),
                 genetic_sex = c("1", "0", "1", "0", "1", "1", "1", "0"), white_british = c("1", "1", "1", "1", "1", NA, "1", "1"), aneuploidy = NA, het_miss = c(NA, NA, NA, NA, NA, NA, "1", NA),
                 relatives = c("0", "1", "-1", "0", "0", "0", "0", "10"))
for (k in 1:10) set(ph, j = paste0("gpc", k), value = as.character(k / 10))
ph[eid == "8", gpc3 := NA]

test_that("the GWAS sample is the benchmarks' QC with relatives kept and complete covariates", {
  s <- rep_sample(ph, as.character(1:8))
  expect_equal(s$d$eid, c("1", "2", "3"))                     # 4 no age, 5 sex mismatch, 6 not White British, 7 outlier, 8 no PC3; 2 and 3 have relatives or were not assessed
  expect_equal(unlist(s$steps), c(in_pgen = 8L, white_british = 7L, sex_match = 6L, no_aneuploidy_or_outlier = 5L, complete_covariates = 3L))
  expect_equal(rep_sample(ph, c("1", "2"))$d$eid, c("1", "2"))
  expect_equal(bm_europeans(ph, as.character(1:8), 1L, 0)$steps$no_aneuploidy_or_outlier, 5L)        # the shared QC is unchanged for the benchmarks
})

test_that("cases have a code of the list in any source, everyone else is a control, and a one-sex disease is missing in the other sex", {
  d <- ph[1:3]; rec <- data.table(eid = c("1", "2", "3", "9"), cause_id = c("T2D", "T2D", "N14_PROSTHYPERPLA", "T2D"))
  e <- data.table(endpoint = c("T2D", "N14_PROSTHYPERPLA", "I9_AF"), sex = c("both", "male", "both"))
  p <- rep_phenotypes(d, rec, e)
  expect_equal(names(p), c("FID", "IID", "T2D", "N14_PROSTHYPERPLA", "I9_AF")); expect_equal(p$IID, c("1", "2", "3"))
  expect_equal(p$T2D, c(1L, 1L, 0L)); expect_equal(p$N14_PROSTHYPERPLA, c(0L, NA, 1L)); expect_equal(p$I9_AF, c(0L, 0L, 0L))
  expect_equal(rep_phenotypes(d, rec, data.table(endpoint = "T2D", sex = "female"))$T2D, c(NA, 1L, NA))
})

test_that("covariates are the cause-count GWAS's: centred age, its square, sex terms in the both-sex run only, 10 components", {
  cv <- rep_covariates(ph[1:3], TRUE); a <- c(60, 50, 70) - 60
  expect_equal(cv$age_c, a); expect_equal(cv$age_c2, a^2); expect_equal(cv$sex, c(1L, 0L, 1L)); expect_equal(cv$age_sex, a * c(1, 0, 1)); expect_equal(cv$PC10, rep(1, 3))
  expect_equal(names(rep_covariates(ph[c(1, 3)], FALSE)), c("FID", "IID", "age_c", "age_c2", paste0("PC", 1:10)))
})

test_that("REGENIE results are read over chromosomes with the effect on ALLELE1, P from LOG10P and the minor allele frequency", {
  dir <- tempfile("regenie_"); dir.create(dir)
  w <- function(chr, ids, f) fwrite(data.table(CHROM = chr, GENPOS = seq_along(ids), ID = ids, ALLELE0 = "A", ALLELE1 = "G", A1FREQ = c(0.2, 0.9, 0.5)[seq_along(ids)], INFO = 0.95, N = 1000L, TEST = "ADD",
                                                BETA = c(0.1, -0.2, NA)[seq_along(ids)], SE = 0.05, CHISQ = 4, LOG10P = c(2, 3, 1)[seq_along(ids)], EXTRA = NA), file.path(dir, f), sep = " ", na = "NA")
  w(1L, c("rs1", "rs2", "rs3"), "r_chr1_T2D.regenie.gz"); w(2L, "rs4", "r_chr2_T2D.regenie.gz")
  x <- rep_read_regenie(Sys.glob(file.path(dir, "r_chr*_T2D.regenie.gz")))
  expect_equal(x$SNP, c("rs1", "rs2", "rs4")); expect_equal(x$A1, rep("G", 3)); expect_equal(x$effect, c(0.1, -0.2, 0.1)); expect_equal(x$P, c(0.01, 0.001, 0.01)); expect_equal(x$MAF, c(0.2, 0.1, 0.2))
  expect_equal(rep_read_regenie(Sys.glob(file.path(dir, "*.regenie.gz")), keep = "rs4")$CHR, 2L)
})

nm <- paste0("T", 1:10); dom <- list(F1 = nm[1:3], F2 = nm[4:6], F3 = nm[7:9]); spec <- list(model_type = "bifactor", general_name = "ARD", general_traits = nm, domains = dom)
quiet <- function(x) { capture.output(r <- suppressWarnings(x)); r }

test_that("the two-sample model ties each factor and each disease to its counterpart and nothing else across samples", {
  m <- strsplit(rep_two_sample_model(spec), "\n")[[1]]
  expect_true(all(c("ARD =~ T1 + T2 + T3 + T4 + T5 + T6 + T7 + T8 + T9 + T10", "F1_ukb =~ T1_ukb + T2_ukb + T3_ukb", "ARD ~~ c_ARD*ARD_ukb", "F2 ~~ c_F2*F2_ukb", "c_F3 < 1",
                    "T3 ~~ T3_ukb", "ARD ~~ 0*F1_ukb", "F1 ~~ 0*F2", "F1_ukb ~~ 0*F3_ukb", "rvv_T10_ukb > 0.001") %in% m))
  expect_false(any(grepl("^ARD ~~ F1$|^F1 ~~ F1$", m))); expect_equal(sum(grepl(" ~~ 0\\*", m)), choose(8, 2) - 4L)
  e <- strsplit(rep_two_sample_model(spec, equal = TRUE), "\n")[[1]]
  expect_true(all(c("F3 =~ l_F3_T7*T7 + l_F3_T8*T8 + l_F3_T9*T9", "F3_ukb =~ l_F3_T7*T7_ukb + l_F3_T8*T8_ukb + l_F3_T9*T9_ukb") %in% e))
  expect_error(rep_two_sample_model(modifyList(spec, list(model_type = "correlated"))))
})

# Two samples of one genetic architecture, seven diseases each (two domains of three; T7 on the general factor only): each factor correlates
# 0.95 with its counterpart, each disease's own genetic part 0.9. The model with equal loadings takes minutes at 19 diseases a sample.
nm7 <- paste0("T", 1:7); spec7 <- list(model_type = "bifactor", general_name = "ARD", general_traits = nm7, domains = list(F1 = nm7[1:3], F2 = nm7[4:6]))
two_sample <- function(g_u, d_u, g_d = c(.7, .5, .35, .7, .5, .35, .6), d_d = c(.3, .5, .6, .3, .5, .6, 0), h = .05) {
  f <- c(1, 1, 1, 2, 2, 2, 3); res <- function(g, d) pmax(1 - g^2 - d^2, .02); k <- length(f)
  blk <- function(ga, da, gb, db, r = 1, rf = 1) rf * (tcrossprod(ga, gb) + tcrossprod(da, db) * outer(f, f, "==")) + r * diag(sqrt(res(ga, da) * res(gb, db)))
  S <- rbind(cbind(blk(g_d, d_d, g_d, d_d), blk(g_d, d_d, g_u, d_u, .9, .95)), cbind(blk(g_u, d_u, g_d, d_d, .9, .95), blk(g_u, d_u, g_u, d_u))) * h
  colnames(S) <- c(nm7, paste0(nm7, "_ukb")); p <- nrow(S) * (nrow(S) + 1) / 2
  list(V = diag(rep(1e-7, p)), S = S, I = diag(nrow(S)), N = matrix(1, 1, p), m = 1)          # GenomicSEM reads V and S by position
}

test_that("the local SRMD is near 0 when the samples share their loadings and grows when they do not", {
  skip_if_not_installed("GenomicSEM")
  same <- quiet(rep_local_srmd(two_sample(c(.7, .5, .35, .7, .5, .35, .6), c(.3, .5, .6, .3, .5, .6, 0)), spec7))
  expect_lt(same$value, 0.01); expect_equal(same$factor_correlation$correlation, rep(.95, 3), tolerance = 0.01)
  diff <- quiet(rep_local_srmd(two_sample(c(.3, .7, .6, .5, .2, .6, .3), c(.3, .5, .6, .3, .5, .6, 0)), spec7))
  expect_gt(diff$value, 5 * same$value); expect_gt(diff$value, 0.05)
})

test_that("the refit returns its fitted model for the locus test", {
  skip_if_not_installed("GenomicSEM")
  x <- two_sample(c(.7, .5, .35, .7, .5, .35, .6), c(.3, .5, .6, .3, .5, .6, 0)); one <- subset_covstruc(x, nm7)
  frozen <- quiet(GenomicSEM::usermodel(one, "DWLS", build_candidate_model("bifactor", nm7, spec7$domains), std.lv = TRUE)); r <- quiet(refit_frozen(one, spec7, frozen))
  expect_false(is.null(r$model$results)); expect_gt(r$fit$loading_r, .999)
})

test_that("B4 counts the loci whose UK Biobank effect keeps the discovery sign, and those past one-sided P < 0.05", {
  x <- data.table(factor = "ARD", group = rep(c("multivariate only", "other"), c(4, 3)), disc_est = c(.1, -.1, .1, .1, .2, .2, -.2), ukb_est = c(.05, -.05, -.01, .2, .1, .1, -.1), ukb_se = .02)
  r <- rep_b4(x)
  expect_equal(r[group == "multivariate only", c(loci, same_sign, one_sided_p_below_05)], c(4, 3, 3)); expect_equal(r[group == "multivariate only", p_sign], binom.test(3, 4, alternative = "greater")$p.value)
  expect_equal(r[group == "other", share_same_sign], 1); expect_equal(r[group == "other", share_p_below_05], 1)
  expect_equal(rep_b4(rbind(x, data.table(factor = "ARD", group = "other", disc_est = .1, ukb_est = NA, ukb_se = .02)))[group == "other", loci], 3L)    # a lead missing in UK Biobank
})
