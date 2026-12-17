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
