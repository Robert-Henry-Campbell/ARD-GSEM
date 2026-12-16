# UK Biobank is used only to replicate and evaluate the frozen model (Robert, 15 Dec 2026).

cfg <- read_config(file.path(project_root, "config/pipeline.yaml"), root = project_root)

test_that("the pipeline config keeps UK Biobank and the earlier model out of discovery", {
  expect_silent(assert_no_ukb_discovery(cfg, "bothsex_meta"))
  raw <- yaml::read_yaml(file.path(project_root, "config/pipeline.yaml"))
  expect_equal(raw$project$root, "/mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb")
  expect_equal(cfg$ldsc$h2_z_source, "computed")
  expect_null(cfg$ldsc$published_h2_z_min)
  expect_false(any(grepl("ukb|published", readLines(file.path(project_root, "R/02_ldsc.R")), ignore.case = TRUE)))   # prevalences come from the cohorts
  expect_null(cfg$paths$neale_h2_topline)
  expect_null(cfg$bothsex_meta$het_p_min)
  expect_null(cfg$cfa$domains)
  expect_equal(cfg$cfa$min_indicators_per_factor, 3L)
  expect_false(isTRUE(cfg$prs_eval$finngen$run))
  expect_equal(cfg$prs_eval$weights$primary_method, "ldpred2_auto")
  expect_length(unlist(cfg$postgwas$factors), 0L)
  expect_null(cfg$postgwas$qsnp_df_override)
  text <- readLines(file.path(project_root, "config/pipeline.yaml"))
  # FinnGen's UK Biobank columns and the 2026 model's factor names (PRS-CS's public ldblk_ukbb_eur LD panel is allowed)
  expect_false(any(grepl("all_inv_var|leave_fg|leave_mvp|ukbb_(af|beta|n_)|Cardiometabolic|UpperGI", text, ignore.case = TRUE)))
})

test_that("the guard refuses UK Biobank GWAS sets, the earlier analysis's folder and UK Biobank columns", {
  expect_error(assert_no_ukb_discovery(cfg, c("bothsex_meta", "bothsex")), "UK Biobank GWAS")
  expect_error(assert_no_ukb_discovery(cfg, "male"), "UK Biobank GWAS")
  old <- cfg; old$project$root <- "/mnt/sdg/robert/ardmr/GSEM"
  expect_error(assert_no_ukb_discovery(old, "bothsex_meta"), "2026 UK Biobank analysis")
  leak <- cfg; leak$bothsex_meta$columns$beta <- "all_inv_var_meta_beta"
  expect_error(assert_no_ukb_discovery(leak, "bothsex_meta"), "all_inv_var_meta_beta")
  leak2 <- cfg; leak2$bothsex_meta$af_cohorts <- list(list(name = "uk", af_col = "UKBB_af_alt"))
  expect_error(assert_no_ukb_discovery(leak2, "bothsex_meta"), "UKBB_af_alt")
})

test_that("assert_no_ukb_columns passes clean headers and names every UK Biobank column", {
  expect_silent(assert_no_ukb_columns(c("#CHR", "POS", "fg_beta", "mvp_beta", "aou_beta"), "x"))
  expect_error(assert_no_ukb_columns(c("SNP", "ukbb_beta", "leave_MVP_beta"), "f.tsv.gz"),
               "f.tsv.gz holds UK Biobank column\\(s\\): ukbb_beta, leave_MVP_beta")
})

test_that("filters and the Pan-UKB replication block are as configured", {
  expect_equal(cfg$munge$info_threshold, 0.8)
  expect_equal(cfg$sumstats$info_filter, 0.6)
  expect_equal(cfg$panukb$ancestry, "EUR")
})
