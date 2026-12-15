# Structure discovery and model choice on the new data (03_efa, 04_cfa; plan section 5.3).

test_that("parallel analysis finds two factors in a two-block matrix and none in pure noise", {
  k <- 8L; R <- diag(k); R[1:4, 1:4] <- 0.7; R[5:8, 5:8] <- 0.7; diag(R) <- 1
  p <- k * (k + 1L) / 2L
  pa <- n_factors_pa(R, diag(1e-4, p), reps = 200L, seed = 1L)
  expect_equal(pa$k, 2L)
  expect_length(pa$observed, k)
  expect_length(pa$null_quantile, k)
  expect_equal(n_factors_pa(R, diag(4, p), reps = 200L, seed = 1L)$k, 0L)   # noise swamps the structure
  expect_equal(n_factors_pa(R, diag(1e-4, p), reps = 200L, seed = 1L)$null_quantile, pa$null_quantile)  # seeded
})

test_that("select_model keeps the simplest acceptable model unless a more complex one is clearly better", {
  fits <- data.table(model = c("common", "correlated", "bifactor"), admissible = TRUE,
                     CFI = c(0.92, 0.935, 0.95), SRMR = c(0.08, 0.07, 0.06),
                     chisq = c(5000, 4000, 3000), df = c(90L, 87L, 80L))
  expect_equal(select_model(fits), "bifactor")
  expect_equal(select_model(copy(fits)[, CFI := c(0.92, 0.925, 0.928)]), "common")        # CFI gains < 0.01
  expect_equal(select_model(copy(fits)[model == "bifactor", admissible := FALSE]), "correlated")
  expect_equal(select_model(copy(fits)[, chisq := c(5000, 4999, 4998)]), "common")         # no significant gain
  expect_equal(select_model(copy(fits)[model == "common", SRMR := 0.12]), "bifactor")      # start from correlated, then bifactor
  expect_true(is.na(select_model(copy(fits)[, CFI := 0.85])))                              # nothing acceptable
  expect_true(is.na(select_model(data.table(model = "common", converged = FALSE, admissible = FALSE))))
})

test_that("candidate models share one indicator set and put the SNP paths on the right factors", {
  ind <- paste0("T", 1:7)
  dom <- list(F1 = c("T1", "T2", "T3"), F2 = c("T4", "T5", "T6"))
  L <- matrix(c(.6, .5, .7, .1, .2, .1, .35,
                .1, .1, .0, .6, .7, .5, .30), ncol = 2L, dimnames = list(ind, c("F1", "F2")))
  full <- complete_domains(dom, L, ind)
  expect_equal(full$F1, c("T1", "T2", "T3", "T7"))        # T7 goes where it loads most
  expect_equal(full$F2, dom$F2)
  for (type in c("common", "correlated", "hierarchical", "bifactor")) {
    lines <- strsplit(build_candidate_model(type, ind, dom, full, add_snp = TRUE), "\n")[[1]]
    for (tr in ind) expect_true(any(grepl(sprintf("=~.*\\b%s\\b", tr), lines)), info = paste(type, tr))
    snp <- sub(" ~ SNP$", "", grep(" ~ SNP$", lines, value = TRUE))
    expect_setequal(snp, model_factors(type, dom, full))
  }
  bif <- strsplit(build_candidate_model("bifactor", ind, dom, full), "\n")[[1]]
  expect_false(grepl("T7", grep("^F1 =~", bif, value = TRUE)))     # bifactor: T7 on the general factor only
  expect_true(any(grepl("^ARD ~~ 0\\*F1$", bif)))                    # orthogonal specific factors
  cor <- strsplit(build_candidate_model("correlated", ind, dom, full), "\n")[[1]]
  expect_match(grep("^F1 =~", cor, value = TRUE), "T7")
  hier <- strsplit(build_candidate_model("hierarchical", ind, dom, full), "\n")[[1]]
  expect_true("ARD =~ F1 + F2" %in% hier)
  expect_equal(model_factors("common", dom, full), "ARD")
  expect_equal(model_factors("hierarchical", dom, full), "ARD")
  expect_equal(model_factors("correlated", dom, full), c("F1", "F2"))
  expect_equal(model_factors("bifactor", dom, full), c("ARD", "F1", "F2"))
  expect_false(grepl("SNP", build_candidate_model("common", ind, dom, full)))
  expect_true(all(sprintf("rvv_%s > 0.001", ind) %in% strsplit(build_candidate_model("common", ind, dom, full), "\n")[[1]]))
  expect_error(build_candidate_model("exotic", ind, dom, full), "unknown model type")
})
