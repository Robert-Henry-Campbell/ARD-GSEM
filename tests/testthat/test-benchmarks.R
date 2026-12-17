# Benchmarks of the score (plan 9.5): outcomes from a made-up extract, and the models on simulated data.
for (f in c("R/31_prs_eval_pheno.R", "R/31_prs_eval_stats.R", "R/codemap_lib.R", "R/33_benchmark_outcomes.R")) source(file.path(project_root, f))
map <- data.table(code = c("I21", "I219", "E11", "E119", "C61", "C509", "D868"), unit_id = c("ihd", "ihd", "t2d", "t2d", "prostate", "breast", "cardio|endo"))
causes <- data.table(cause_id = c("ihd", "t2d", "prostate", "breast", "cardio", "endo"), organ_system = c("CVD", "Diabetes", "Neoplasms", "Neoplasms", "CVD", "Other"))
ph <- data.table(eid = c("1", "2", "3", "4"), age = c("60", "55", "70", "65"), sex = c("1", "0", "1", "0"), assess = "2008-01-01",
  death_date = c(NA, NA, "2015-06-01", "2023-05-01"), icd = c("I219|E119|S720", "E11|D868", "I21", NA), icd_dates = c("2005-03-01|2012-01-01|2010-01-01", "2009-01-01|2019-01-01", "2014-01-01", NA),
  cancer = c(NA, "C509", "C61", NA), death_cause_1 = c(NA, NA, "C61", "I219"), death_cause_2 = c(NA, NA, "E119", NA))

test_that("causes are found in hospital records, the undated cancer registry and death records, each with its first date", {
  rec <- bm_cause_records(ph, map, c19_codes = map$code)
  first <- function(e, k) rec[eid == e & cause_id == k, first_date]
  expect_equal(first("1", "ihd"), as.IDate("2005-03-01")); expect_equal(first("1", "t2d"), as.IDate("2012-01-01"))
  expect_true(is.na(first("2", "breast"))); expect_false(rec[eid == "2" & cause_id == "breast", dated])                  # cancer registry: no date
  expect_equal(first("3", "prostate"), as.IDate("2015-06-01")); expect_equal(first("3", "t2d"), as.IDate("2015-06-01"))     # from the death record
  expect_equal(nrow(rec[eid == "4"]), 0L)                                                                                  # died after the death censor
  expect_true(all(c("cardio", "endo") %in% rec[eid == "2", cause_id]))                                                     # a code shared by two causes
  expect_false("S720" %in% rec$cause_id)
})

test_that("counts, organ systems, new causes after baseline, injuries and death per participant", {
  rec <- bm_cause_records(ph, map, c19_codes = map$code); o <- bm_outcomes(ph, rec, causes)
  expect_equal(o$n_causes, c(2L, 4L, 3L, 0L)); expect_equal(o$n_systems, c(2L, 4L, 3L, 0L))
  expect_equal(o$n_new_causes, c(1L, 3L, 3L, 0L))                     # participant 1: IHD in 2005 was before baseline; 2: E11 2009 and D868 2019 (two causes); undated breast not new
  expect_equal(o$injury_count, c(1L, 0L, 0L, 0L)); expect_equal(o$death, c(0L, 0L, 1L, 0L))
  expect_equal(o$fu_years[3], as.numeric(as.IDate("2015-06-01") - as.IDate("2008-01-01")) / 365.25)
})

test_that("incident diagnoses leave out people who had the cause at baseline or only in the undated registry", {
  rec <- bm_cause_records(ph, map, c19_codes = map$code); o <- bm_outcomes(ph, rec, causes)
  ihd <- bm_incident(o, rec, "ihd"); expect_equal(ihd$eid, c("2", "3", "4")); expect_equal(ihd$event, c(0L, 1L, 0L))       # 1 had IHD before baseline
  expect_equal(ihd[eid == "3", exit], 70 + as.numeric(as.IDate("2014-01-01") - as.IDate("2008-01-01")) / 365.25)
  br <- bm_incident(o, rec, "breast", sex_only = 0L); expect_equal(br$eid, "4")                                            # 2 only in the undated registry
})

source(file.path(project_root, "R/33_benchmark_models.R"))

test_that("counts with follow-up as an offset estimate a rate, and the joint models tell which score adds to the other", {
  set.seed(1); n <- 6000; ours <- rnorm(n); comp <- 0.6 * ours + 0.8 * rnorm(n); X <- data.frame(age = rnorm(n)); yrs <- runif(n, 2, 14)
  y <- rnbinom(n, mu = yrs * exp(-2 + 0.3 * ours), size = 2); r <- fit_count(y, ours, X, offset = log(yrs)); expect_equal(r$model, "nb"); expect_equal(log(r$effect), 0.3, tolerance = 0.05)   # overdispersed, like disease counts
  expect_gt(abs(log(fit_count(y, ours, X)$effect) - 0.3), 0)                                                     # runs without the offset too
  j <- bm_joint("count", ours, comp, X, y = y, offset = log(yrs))
  expect_lt(j[direction == "ours given comparator", lr_p], 1e-10); expect_gt(j[direction == "comparator given ours", lr_p], 0.001)
  entry <- runif(n, 40, 70); t <- rexp(n, 0.02 * exp(0.4 * ours)); exit <- entry + pmin(t, 12); ev <- as.integer(t < 12)
  jc <- bm_joint("cox", ours, comp, X, entry = entry, exit = exit, event = ev)
  expect_equal(jc[direction == "ours given comparator", estimate], 0.4, tolerance = 0.06); expect_gt(jc[direction == "comparator given ours", lr_p], 0.001)
})

test_that("breadth counts causes predicted at FDR 5% in the risk direction and gives the median hazard ratio with an interval", {
  res <- data.table(cause_id = 1:20, role = "x", estimate = c(rep(0.3, 8), rep(-0.2, 2), rep(0, 10)), p = c(rep(1e-8, 8), rep(1e-6, 2), rep(0.6, 10)))
  b <- bm_breadth(res); expect_equal(b$causes, 20L); expect_equal(b$predicted, 8L); expect_equal(b$median_hr, 1)
  expect_true(b$ci_low <= 1 && b$ci_high >= 1); expect_equal(bm_breadth(res[0])$causes, 0L)
})

test_that("full siblings are told from parent and child, one pair per family, and the within-pair effect resists family confounding", {
  king <- data.table(ID1 = c("a", "a", "b", "x", "u"), ID2 = c("b", "c", "c", "y", "v"), KINSHIP = c(0.25, 0.24, 0.26, 0.25, 0.12), IBS0 = c(0.004, 0.005, 0.0045, 0.0001, 0.02))
  p <- bm_sibling_pairs(king); expect_equal(nrow(p), 2L); expect_true(all(p$eid %in% c("a", "b", "c"))); expect_false(any(c("x", "y", "u", "v") %in% p$eid))
  set.seed(2); np <- 3000; fam <- rnorm(np); s <- rep(fam, each = 2) + rnorm(2 * np, 0, 0.7)                      # scores share a family component
  y <- 0.2 * s + 0.8 * rep(fam, each = 2) + rnorm(2 * np)                                                         # and the family raises the outcome too
  d <- data.table(pair_id = rep(seq_len(np), each = 2), z = s, y = y, age = rnorm(2 * np), age2 = 0, sex = rbinom(2 * np, 1, 0.5))
  w <- bm_siblings(d, "y", "z", covs = c("age", "sex"))
  expect_equal(w[model == "within pairs", estimate], 0.2, tolerance = 0.05); expect_gt(w[model == "population (same people)", estimate], 0.5)
})

test_that("Europeans: genetically White British, sex agreeing, no outlier, no relatives; those with relatives kept apart; a reproducible split", {
  source(file.path(project_root, "R/31_prs_eval.R")); source(file.path(project_root, "R/33_benchmarks.R"))
  e <- data.table(eid = as.character(1:12), white_british = c(rep("1", 10), NA, "1"), sex = "1", genetic_sex = c(rep("1", 9), "0", "1", "1"),
                  aneuploidy = c(NA, NA, NA, NA, NA, NA, NA, "1", NA, NA, NA, NA), het_miss = NA, relatives = c("0", "0", "0", "0", "1", "10", "-1", "0", "0", "0", "0", "0"))
  r <- bm_europeans(e, in_pgen = as.character(1:11), seed = 1L, tuning_share = 0.25)
  expect_equal(sort(r$relatives), c("5", "6")); expect_equal(sort(c(r$test, r$tuning)), as.character(c(1:4, 9)))          # 7 not assessed; 8 aneuploid; 10 sex mismatch; 11 not White British; 12 not in the PGEN
  expect_length(r$tuning, 1L); expect_identical(bm_europeans(e, as.character(1:11), 1L, 0.25)$tuning, r$tuning)
  expect_equal(r$steps$in_pgen, 11L); expect_equal(r$steps$no_relatives, 5L)
})

test_that("hospital contact counts distinct dates of a first inpatient diagnosis up to the censoring date", {
  rec <- bm_cause_records(ph, map, c19_codes = map$code); o <- bm_outcomes(ph, rec, causes)
  expect_equal(o$n_hes_dates, c(3L, 2L, 1L, 0L))
  o2 <- bm_outcomes(ph, rec, causes, censor = list(hes = "2011-01-01", death = "2022-12-19")); expect_equal(o2$n_hes_dates, c(2L, 1L, 0L, 0L))
})

test_that("each factor's own diseases are counted once per participant, by the discovery definitions", {
  out <- data.table(eid = c("1", "2", "3")); rec <- data.table(eid = c("1", "1", "1", "2", "9"), cause_id = c("T2D", "I9_IHD", "T2D", "C_STROKE", "T2D"))
  o <- bm_own_counts(out, rec, list(ARD = c("T2D", "I9_IHD", "C_STROKE"), F1 = c("T2D", "N14_CHRONKIDNEYDIS")))
  expect_equal(o$own_ARD, c(2L, 1L, 0L)); expect_equal(o$own_F1, c(1L, 0L, 0L))
})

source(file.path(project_root, "R/31_prs_eval.R")); source(file.path(project_root, "R/33_benchmarks.R"))

test_that("participant characteristics are aggregates, and a count of 1 to 9 is written <10 with no percentage", {
  set.seed(4); n <- 200; d <- data.table(age = rnorm(n, 57, 8), sex = rep(0:1, n / 2), fu_years = runif(n, 10, 14), death = c(rep(1L, 3), rep(0L, n - 3)), n_causes = rpois(n, 1), n_hes_dates = rpois(n, 4))
  x <- bm_characteristics(d, "test")
  expect_equal(x$participants, "200"); expect_equal(x$women, "100 (50.0%)"); expect_equal(x$deaths, "<10"); expect_false(any(grepl("(1.5%)", unlist(x), fixed = TRUE)))
  expect_equal(x$age_mean_sd, sprintf("%.1f (%.1f)", mean(d$age), sd(d$age))); expect_match(x$hospital_dates_median_iqr, "^[0-9.]+ \\([0-9.]+ to [0-9.]+\\)$")
})

test_that("the C+T threshold is the one that predicts best in the tuning set, per source", {
  set.seed(5); n <- 3000; g <- rnorm(n); X <- data.frame(age = rnorm(n)); y <- rnbinom(n, mu = exp(0.2 + 0.25 * g), size = 2)
  d <- data.table(n_causes = y, A__ct__p1 = g + rnorm(n, 0, 3), A__ct__p2 = g + rnorm(n, 0, .5), A__ct__p3 = g + rnorm(n, 0, 1.5), A__ldpred2_auto = g, B__ct__p1 = rnorm(n), B__ct__p2 = g)
  sets <- list(list(name = "A", method = "ct", threshold = "p1", prs_id = "A__ct__p1"), list(name = "A", method = "ct", threshold = "p2", prs_id = "A__ct__p2"),
               list(name = "A", method = "ct", threshold = "p3", prs_id = "A__ct__p3"), list(name = "A", method = "ldpred2_auto", threshold = NA, prs_id = "A__ldpred2_auto"),
               list(name = "B", method = "ct", threshold = "p1", prs_id = "B__ct__p1"), list(name = "B", method = "ct", threshold = "p2", prs_id = "B__ct__p2"),
               list(name = "C", method = "ct", threshold = "p1", prs_id = "C__ct__p1"))                                                     # not scored: ignored
  s <- bm_ct_select(d, sets, X, 20L)
  expect_equal(s[order(source)]$threshold, c("p2", "p2")); expect_equal(s$n_tuning, c(n, n)); expect_false("C" %in% s$source)
})

test_that("South Asian and Black results pool by inverse variance, with Cochran's Q", {
  x <- data.table(group = rep(c("Europeans", "SouthAsian", "Black"), each = 2), source = rep(c("ARD", "mvAge"), 3), outcome = "causes",
                  estimate = c(.5, .4, .2, .1, .3, NA), se = c(.01, .01, .05, .05, .1, .1))
  p <- bm_pool(x); w <- c(1 / .05^2, 1 / .1^2)
  expect_equal(p$source, "ARD"); expect_equal(p$estimate, sum(w * c(.2, .3)) / sum(w)); expect_equal(p$effect, exp(p$estimate)); expect_true(is.finite(p$q_p))
  expect_null(bm_pool(x[group != "Black"]))
})

test_that("one group runs end to end: own-disease counts, hospital contact, deciles and the C+T flag join the benchmarks", {
  set.seed(6); n <- 1500; codes <- c("I219", "E119", "C61", "C509", "D868", "S720")
  icd <- vapply(seq_len(n), function(i) { k <- rpois(1, 1.2); if (!k) NA_character_ else paste(sample(codes, k, TRUE), collapse = "|") }, "")
  dts <- vapply(icd, function(s) if (is.na(s)) NA_character_ else paste(format(as.Date("2003-01-01") + sample(0:6500, length(strsplit(s, "|", fixed = TRUE)[[1]])), "%Y-%m-%d"), collapse = "|"), "")
  phx <- data.table(eid = as.character(seq_len(n)), age = as.character(round(runif(n, 40, 70))), sex = as.character(rbinom(n, 1, .5)), assess = "2008-01-01",
                    death_date = ifelse(runif(n) < .08, format(as.Date("2009-01-01") + sample(0:4500, n, TRUE), "%Y-%m-%d"), NA), icd = unname(icd), icd_dates = unname(dts), cancer = NA_character_)
  rec <- bm_cause_records(phx, map, c19_codes = map$code); o <- bm_outcomes(phx, rec, causes)
  o <- bm_own_counts(o, data.table(eid = rec$eid, cause_id = rec$cause_id), list(ARD = c("ihd", "t2d", "prostate"), F1 = c("ihd", "t2d")))
  z <- as.numeric(scale(o$n_causes + rnorm(n))); d <- cbind(o, PC1 = rnorm(n), PC2 = rnorm(n), ARD__ldpred2_auto = z, F1__ldpred2_auto = z + rnorm(n), mvAge__ldpred2_auto = rnorm(n),
                                                                  ARD__ct__p1 = z + rnorm(n), ARD__ct__p2 = rnorm(n))
  sets <- list(list(name = "ARD", kind = "factor", method = "ldpred2_auto", threshold = NA, prs_id = "ARD__ldpred2_auto"), list(name = "F1", kind = "factor", method = "ldpred2_auto", threshold = NA, prs_id = "F1__ldpred2_auto"),
               list(name = "mvAge", kind = "comparator", method = "ldpred2_auto", threshold = NA, prs_id = "mvAge__ldpred2_auto"),
               list(name = "ARD", kind = "factor", method = "ct", threshold = "p1", prs_id = "ARD__ct__p1"), list(name = "ARD", kind = "factor", method = "ct", threshold = "p2", prs_id = "ARD__ct__p2"))
  cz <- data.table(cause_id = c("ihd", "t2d", "prostate", "breast"), cause = c("Ischemic heart disease", "Diabetes", "Prostate cancer", "Breast cancer"), role = "in the model", organ_system = c("CVD", "Diabetes", "Neoplasms", "Neoplasms"))
  prim <- list(ARD = "ARD__ldpred2_auto", F1 = "F1__ldpred2_auto", mvAge = "mvAge__ldpred2_auto")
  r <- suppressWarnings(bm_group("SouthAsian", d, rec, cz, prim, sets, list(min_events = 20L, n_boot = 50L, seed = 1L, sex_specific_causes = list(male = "Prostate cancer", female = "Breast cancer")),
                                 factors = list(ARD = c("ihd", "t2d", "prostate"), F1 = c("ihd", "t2d")), ct = data.table(source = "ARD", prs_id = "ARD__ct__p1")))
  expect_true(all(c("b1_own", "b1_contact", "b1_deciles") %in% names(r)))
  expect_equal(sort(unique(r$b1_own$source)), c("ARD", "F1")); expect_equal(sort(unique(r$b1_own$adjustment)), c("hospital contact", "primary"))
  expect_equal(unique(r$b1_own[source == "F1"]$outcome), "own diseases (2)"); expect_gt(r$b1_own[source == "ARD" & adjustment == "primary", effect], 1)
  expect_equal(nrow(r$b1_contact), 3L); expect_equal(nrow(r$b1_deciles), 30L); expect_equal(sum(r$b1_deciles[source == "ARD"]$n), n)
  expect_equal(r$b1_methods[selected_in_tuning == TRUE, prs_id], "ARD__ct__p1"); expect_true(all(r$b1_deciles[source == "ARD"][order(decile), diff(range(mean))] > 0))
})
