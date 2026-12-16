source(file.path(project_root, "R/01a_meta.R"))

fg <- data.table(CHR = "1", POS = c(10L, 20L, 30L, 40L, 50L, 60L, 70L), REF = c("A", "A", "A", "AT", "A", "C", "G"),
                 ALT = c("G", "G", "G", "A", "T", "T", "T"), rsid = c("rs1,rs1b", paste0("rs", 2:7)),
                 beta = rep(0.1, 7), se = rep(0.1, 7), af_alt = rep(0.3, 7))
gwas <- function(POS, REF, ALT, ea, beta = 0.2, se = 0.1, p = 0.05, af = 0.3)
  data.table(CHR = "1", POS = as.integer(POS), REF, ALT, ea, beta, se, p, af)

test_that("alignment expresses every effect for FinnGen's alternate allele", {
  x <- rbind(gwas(10, "A", "G", "G"),                  # same alleles, same effect allele
             gwas(20, "G", "A", "A", af = 0.7),         # REF/ALT swapped, effect allele is FinnGen's REF
             gwas(30, "T", "C", "C"),                   # other strand
             gwas(40, "AT", "A", "AT", af = 0.7),       # indel, effect allele is REF
             gwas(50, "T", "A", "T"),                   # palindromic, swapped, effect allele named T = FinnGen's ALT
             gwas(60, "C", "A", "A"))                   # different variant at the position
  a <- align_to_fg(fg, x)
  expect_equal(a$row, 1:5)
  expect_equal(a$beta, c(0.2, -0.2, 0.2, -0.2, 0.2))
  expect_equal(a$af_alt, rep(0.3, 5))
  expect_equal(attr(a, "counts")[["flipped"]], 2)
  expect_equal(attr(a, "counts")[["other_strand"]], 1)
})

test_that("alignment never strand-flips indels, prefers the exact match and drops frequency outliers", {
  expect_equal(nrow(align_to_fg(fg, gwas(40, "TA", "T", "T"))), 0L)
  two <- rbind(gwas(10, "G", "A", "G", beta = 9), gwas(10, "A", "G", "G", beta = 0.2))
  expect_equal(align_to_fg(fg, two)$beta, 0.2)
  a <- align_to_fg(fg, rbind(gwas(10, "A", "G", "G", af = 0.51), gwas(20, "A", "G", "G", af = 0.49)))
  expect_equal(a$row, 2L)
  expect_equal(attr(a, "counts")[["af_dropped"]], 1)
  expect_equal(nrow(align_to_fg(fg, gwas(10, "A", "G", "G", se = 0))), 0L)     # no usable standard error
})

test_that("the meta-analysis gives hand-worked answers", {
  m <- ivw_meta(rbind(c(0.1, 0.3, NA), c(0.1, 0.4, NA), c(0.5, NA, NA), c(NA, NA, NA), c(1, 2, 3)),
                rbind(c(0.1, 0.1, NA), c(0.1, 0.2, NA), c(0.2, NA, NA), c(NA, NA, NA), c(1, 1, 1)))
  expect_equal(m$beta, c(0.2, (0.1 / 0.01 + 0.4 / 0.04) / (1 / 0.01 + 1 / 0.04), 0.5, NA, 2))
  expect_equal(m$se, c(0.1 / sqrt(2), 1 / sqrt(125), 0.2, NA, 1 / sqrt(3)))
  expect_equal(m$n_cohorts, c(2, 2, 1, 0, 3))
  expect_equal(m$het_p[1], pchisq(2, 1, lower.tail = FALSE))                     # Q = 100*(0.01 + 0.01)
  expect_equal(m$het_p[5], pchisq(2, 2, lower.tail = FALSE))
  expect_true(is.na(m$het_p[3]))
  expect_equal(m$pval[1], 2 * pnorm(-0.2 * sqrt(2) / 0.1))
  expect_gt(ivw_meta(matrix(50), matrix(0.1))$pval, 0)                           # underflow stays above 0
})

test_that("combining keeps every FinnGen variant and leaves out a dropped cohort", {
  mvp <- align_to_fg(fg, gwas(10, "A", "G", "G", beta = 0.3)); aou <- align_to_fg(fg, gwas(20, "A", "G", "G", beta = 0.3))
  both <- combine_cohorts(fg, list(mvp = mvp, aou = aou))
  expect_equal(nrow(both), 7L)
  expect_equal(both$n_cohorts, c(2, 2, 1, 1, 1, 1, 1))
  expect_equal(both$beta[1:3], c(0.2, 0.2, 0.1))
  expect_equal(both$rsid[1], "rs1")                                              # first of several rsIDs
  expect_true(all(is.na(combine_cohorts(fg, list(mvp = mvp))$aou_beta)))
  expect_false(any(grepl("ukb", names(both), ignore.case = TRUE)))
  expect_error(combine_cohorts(fg, list(ukbb = mvp)))
})

test_that("the combined file and manifest are what the munge stage reads", {
  cfg <- read_config(file.path(project_root, "config/pipeline.yaml"), root = project_root)$bothsex_meta
  out <- combine_cohorts(fg)
  expect_true(all(unlist(cfg$columns) %in% names(out)))
  expect_setequal(vapply(cfg$af_cohorts, `[[`, "", "name"), c("fg", "mvp", "aou"))
  row <- meta_manifest_row("T2D", "Type 2 diabetes", list(fg = c(100, 900), aou = c(50, 950)))
  for (co in cfg$af_cohorts) {
    expect_true(all(c(co$af_col, co$beta_col) %in% names(out)))
    expect_true(all(c(co$manifest_n_cases, co$manifest_n_controls) %in% names(row)))
  }
  expect_equal(c(row$n_cases, row$n_controls, row$mvp_n_cases), c(150, 1850, 0))
  expect_equal(row$neff, 4 * 100 * 900 / 1000 + 4 * 50 * 950 / 1000); expect_true(is.na(row$age_trend_tau))
  expect_equal(meta_manifest_row("T2D", "Type 2 diabetes", list(fg = c(100, 900)), 0.94)$age_trend_tau, 0.94)
  # summed effective sample size, the number that enters LD-score regression
  expect_equal(unique(per_snp_neff(out[, `:=`(aou_beta = 0.1)], cfg$af_cohorts, as.list(row))), 4 * 100 * 900 / 1000 + 4 * 50 * 950 / 1000)
})

test_that("large reads refuse the server's system disk", {
  expect_error(assert_tempdir("/tmp/RtmpX"), "system disk"); expect_error(assert_tempdir("/var/tmp"), "system disk")
  expect_silent(assert_tempdir("/mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb/data/tmp/RtmpX"))
})

test_that("run_meta goes from cohort files to the munge stage's files, ignoring UK Biobank columns", {
  root <- tempfile("meta_"); for (d in c("data/slim", "data/mvp_aligned", "data/aou_aligned")) dir.create(file.path(root, d), recursive = TRUE)
  w <- function(d, f) fwrite(d, file.path(root, f), sep = "\t", na = "NA", compress = "gzip")
  key <- data.table(`#CHR` = c("1", "23"), POS = c(10L, 20L), REF = "A", ALT = "G")
  w(cbind(key, rsid = c("rs1", "rs2"), fg_beta = 0.1, fg_sebeta = 0.1, fg_pval = 0.3, fg_af_alt = 0.3, ukbb_beta = 99, ukbb_sebeta = 0.001), "data/slim/EP1.all.tsv.gz")
  w(cbind(key[1], MVP_EUR_beta = 0.3, MVP_EUR_sebeta = 0.1, MVP_EUR_af_alt = 0.3), "data/mvp_aligned/EP1.Phe_250_2.GIA.tsv.gz")
  w(cbind(key[2], AOU_EUR_beta = 0.5, AOU_EUR_sebeta = 0.1, AOU_EUR_af_alt = 0.3), "data/aou_aligned/EP1.EM_202.2.tsv.gz")
  co <- data.table(indicator = "Disease 1", age_trend_tau = 0.9, finngen_endpoint = "EP1", fg_cases = 100, fg_controls = 900, mvp_phecode = "250.2", mvp_cases_EUR = 200,
                   mvp_controls_EUR = 800, allofus_phecodeX = "EM_202.2", allofus_delivered = "yes", allofus_cases_EUR = 50, allofus_controls_EUR = 950)
  m <- run_meta(co, root)
  f <- file.path(root, "data/meta/bothsex_meta/EP1_meta_out.tsv.gz"); d <- fread(f)
  expect_equal(d$beta, c(0.2, 0.3)); expect_equal(d$n_cohorts, c(2, 2))        # UK Biobank's 99 plays no part
  expect_silent(assert_no_ukb_columns(names(d), f))
  expect_equal(c(m$n_cases, m$n_controls, m$age_trend_tau), c(350, 2650, 0.9))
  expect_equal(get_case_control(list(paths = list(manifest_dir = file.path(root, "data/meta"))), "bothsex_meta", "EP1")$n_cases, 350)
  m2 <- run_meta(co, root, data.table(finngen_endpoint = "EP1", cohort = "aou"))
  expect_equal(c(m2$aou_n_cases, m2$n_cases), c(0, 300)); expect_equal(fread(f)$beta, c(0.2, 0.1))
  w(cbind(key[1][, POS := 11L], MVP_EUR_beta = 0.3, MVP_EUR_sebeta = 0.1, MVP_EUR_af_alt = 0.3), "data/mvp_aligned/EP1.Phe_250_2.GIA.tsv.gz")
  expect_error(run_meta(co, root), "not in the FinnGen file")
})

test_that("the tracked cohort table has every column the meta-analysis reads, and a missing count stops it", {
  co <- read_cohorts(file.path(project_root, "nonukb/map_draft/candidate_cohorts.tsv")); r <- co[meets_floor == "yes"]
  used <- c("indicator", "age_trend_tau", "finngen_endpoint", "fg_cases", "fg_controls", "mvp_phecode", "mvp_cases_EUR", "mvp_controls_EUR",
            "allofus_phecodeX", "allofus_delivered", "allofus_cases_EUR", "allofus_controls_EUR")
  expect_true(all(used %in% names(co))); expect_equal(nrow(r), 41L); expect_true(all(r$fg_controls > 0))
  expect_error(meta_manifest_row("X", "x", list(fg = c(100, NULL))), "missing"); expect_error(meta_manifest_row("X", "x", list(fg = c(100, NA))), "missing")
  expect_error(meta_manifest_row("X", "x", list(fg = c(100, 900), mvp = c(0, 10))), "missing")
})

test_that("a genetic correlation and its standard error follow from the LD-score regression", {
  S <- matrix(c(.04, .01, .01, .09), 2, dimnames = list(NULL, c("fg", "mvp"))); V <- matrix(c(4, 1, .5, 1, 9, 2, .5, 2, 16), 3) * 1e-6   # order: h2 of fg, covariance, h2 of mvp
  t <- genetic_correlations(list(S = S, V = V, I = diag(2) * .9 + .1)); expect_equal(t$rg, .01 / .06); expect_equal(t$intercept, .1)
  set.seed(2); x <- MASS::mvrnorm(4e5, c(.04, .01, .09), V); expect_equal(t$se, sd(x[, 2] / sqrt(x[, 1] * x[, 3])), tolerance = .01)
  expect_equal(t$z_below, (.01 - .8 * .06) / sd(x[, 2] - .8 * sqrt(x[, 1] * x[, 3])), tolerance = .01)
  S[1, 1] <- -.01; t <- genetic_correlations(list(S = S, V = V, I = diag(2))); expect_true(all(is.na(t[, .(rg, se, z_below)]))); expect_false(disagrees(t$z_below))
})

test_that("a cohort is left out only when its correlation with FinnGen is confidently below 0.8", {
  expect_equal(disagrees(c(-3, -1.97, -1.95, 2, NA)), c(TRUE, TRUE, FALSE, FALSE, FALSE))
  # the limit keeps its level at the boundary even when one cohort is weak (h2 Z of 5 and 2; true correlation 0.8): about 2.5% left out
  set.seed(3); k <- 1 / 5000; t1 <- 10; t2 <- 25; V <- k * matrix(c(2 * t1^2, 2 * t1 * .8, 1.28, 2 * t1 * .8, t1 * t2 + .64, 2 * t2 * .8, 1.28, 2 * t2 * .8, 2 * t2^2), 3)
  e <- MASS::mvrnorm(4000, c(1, .8, 1), V); out <- apply(e, 1, function(v) disagrees(genetic_correlations(list(S = matrix(v[c(1, 2, 2, 3)], 2, dimnames = list(NULL, 1:2)), V = V, I = diag(2)))$z_below))
  expect_lt(mean(out), .035); expect_gt(mean(out), .015)
})

test_that("agreement at lead variants counts each region once and weights the slope", {
  fg2 <- data.table(CHR = "1", POS = c(1e5, 2e5, 3e6, 5e6, 7e6), beta = c(.5, .6, .4, .3, .01), se = .05)
  x <- data.table(row = 1:5, beta = c(9, .3, .2, -.15, 9), se = c(.1, .1, .1, .2, .1))
  l <- lead_agreement(fg2, x); expect_equal(c(l$n_lead, l$same_sign), c(3, 2))                      # the weaker of two neighbours and the null variant are out
  expect_equal(lead_agreement(copy(fg2)[, se := 1], x), data.table(n_lead = 0L, same_sign = 0L, slope = NA_real_, slope_se = NA_real_))
  w <- 1 / c(.1, .1, .2)^2; b <- c(.6, .4, .3); expect_equal(l$slope, sum(w * b * c(.3, .2, -.15)) / sum(w * b^2))
})
