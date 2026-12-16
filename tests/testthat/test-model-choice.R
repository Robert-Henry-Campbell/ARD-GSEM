# Structure discovery and model choice on the new data (03_efa, 04_cfa; plan section 5.3).
source(file.path(project_root, "R/04_cfa.R"))

cov_struc <- function(S, se = 0.001) {   # covstruc in GenomicSEM's element order, independent errors
  k <- nrow(S); p <- k * (k + 1L) / 2L; dimnames(S) <- list(NULL, colnames(S) %||% paste0("T", seq_len(k)))
  list(V = diag(rep_len(se, p)^2, p), S = S, I = diag(k), N = matrix(1e5, 1L, p), m = 1e6)
}

test_that("diseases enter at the heritability cut, and only with a positive estimate in both halves", {
  S <- diag(c(.05, .04, .03, .02)); odd <- cov_struc(S); even <- cov_struc(S); z <- setNames(c(9, 4, 3.99, 12), paste0("T", 1:4))
  expect_equal(entry_set(z, list(odd, even)), c("T1", "T2", "T4"))
  even$S[4, 4] <- -0.001
  expect_equal(entry_set(z, list(odd, even)), c("T1", "T2"))
  expect_equal(entry_set(z, list(odd, even), z_min = 6), "T1")
})

test_that("the disease with the lowest Z leaves while making the matrix valid moves a covariance beyond its error", {
  S <- diag(4) * .05; S[1, 2] <- S[2, 1] <- .049; S[1, 3] <- S[3, 1] <- .049; S[2, 3] <- S[3, 2] <- -.02      # impossible triple
  z <- setNames(c(9, 8, 5, 7), paste0("T", 1:4)); expect_false(check_psd(S))
  expect_equal(entry_set(z, list(cov_struc(S, se = .001))), c("T1", "T2", "T4"))              # T3 is the weakest of the three
  expect_equal(entry_set(z, list(cov_struc(S, se = 1))), paste0("T", 1:4))                    # within error: nobody leaves
})

test_that("of two near-duplicates the stronger age trend stays, then the larger sample, worst pair first", {
  n <- letters[1:4]; rg <- matrix(.3, 4, 4, dimnames = list(n, n)); diag(rg) <- 1; pair <- function(a, b, v) { rg[a, b] <<- rg[b, a] <<- v }
  tau <- setNames(c(1, .8, .9, 1), n); neff <- setNames(c(10, 90, 50, 20), n)
  expect_equal(drop_near_duplicates(rg, tau, neff), n)
  pair("a", "b", .95); expect_equal(drop_near_duplicates(rg, tau, neff), c("a", "c", "d"))    # b has the weaker trend, though the larger sample
  pair("a", "d", .93); expect_equal(drop_near_duplicates(rg, tau, neff), c("c", "d"))         # then a and d tie on trend: the larger sample stays
  pair("b", "c", .99); expect_equal(drop_near_duplicates(rg, tau, neff), c("c", "d"))         # b goes in the worst pair, with c
  expect_equal(drop_near_duplicates(rg, tau, neff, max_rg = .999), n)
})

test_that("diseases that share too little with the others leave, in one pass", {
  rg <- matrix(.3, 4, 4, dimnames = list(letters[1:4], letters[1:4])); diag(rg) <- 1
  rg["d", c("a", "b", "c")] <- rg[c("a", "b", "c"), "d"] <- c(.10, .05, .15)
  expect_equal(related_set(rg), c("a", "b", "c"))                                             # mean .10 is not above .10
  expect_equal(related_set(rg, 0.09), letters[1:4])
  expect_length(related_set(diag(5) |> `dimnames<-`(list(1:5, 1:5))), 0L)                     # unrelated diseases: nothing to model
})

test_that("each disease joins the factor it loads on most, at the cut or above, and small domains go", {
  L <- matrix(c(.6, .5, -.7, .1, .29, .2, .35,  .2, .55, .1, .6, .1, .30, .8), ncol = 2L, dimnames = list(paste0("T", 1:7), c("F1", "F2")))
  expect_equal(assign_domains(L, min_traits = 2L), list(F1 = c("T1", "T3"), F2 = c("T2", "T4", "T6", "T7")))
  expect_equal(names(assign_domains(L)), "F2")
  expect_length(assign_domains(L, smin = .9), 0L)
})

test_that("a disease whose residual hits its bound leaves its domain and the model is refitted", {
  ind <- paste0("T", 1:7); dom <- list(F1 = ind[1:4], F2 = ind[5:7]); seen <- list()
  fake <- function(bad) function(d) {                                                         # `bad` sits on its bound while in a domain
    seen[[length(seen) + 1L]] <<- d
    list(results = data.frame(lhs = ind, op = "~~", rhs = ind, Unstand_Est = ifelse(ind %in% bad & ind %in% unlist(d), 0.001, 0.4)), modelfit = data.frame(CFI = 1))
  }
  r <- refit_bifactor(fake("T2"), ind, dom); expect_equal(r$domains, list(F1 = c("T1", "T3", "T4"), F2 = ind[5:7])); expect_length(seen, 2L)
  expect_equal(bound_traits(r$fit, ind), character(0))
  expect_equal(refit_bifactor(fake("T6"), ind, dom)$domains, dom["F1"])                       # F2 falls below three and goes
  expect_null(refit_bifactor(fake(c("T1", "T2", "T6")), ind, dom)$fit)                        # no domain left: one-factor model
  always <- function(d) list(results = data.frame(lhs = "T1", op = "~~", rhs = "T1", Unstand_Est = 0.001))
  expect_equal(bound_traits(refit_bifactor(always, ind, list(F2 = ind[5:7]))$fit, ind), "T1") # not in a domain: stays inadmissible
  expect_equal(bound_traits(NULL, ind), character(0))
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

test_that("the EFA and CFA stages recover a known structure, lock it, and stop when too few diseases are related", {
  skip_if_not_installed("GenomicSEM"); source(file.path(project_root, "R/03_efa.R"), local = TRUE)
  cfg <- read_config(file.path(project_root, "config/pipeline.yaml")); cfg$paths$output_dir <- tempfile("stages_"); on.exit(unlink(cfg$paths$output_dir, recursive = TRUE))
  out <- function(...) file.path(cfg$paths$output_dir, "bothsex_meta", ...); dir.create(out("ldsc"), recursive = TRUE)
  put <- function(rg) {
    for (h in c("odd", "even", "full")) saveRDS(cov_struc(rg * .05, se = 5e-4), out("ldsc", sprintf("ldsc_%s.rds", h)))
    fwrite(data.table(trait = colnames(rg), pass = TRUE), out("ldsc", "h2_qc.csv"))
  }
  # truth: a general factor, three domains of three, T10 on the general factor only, T11 unrelated to everything
  g <- c(rep(c(.7, .5, .35), 3), .6, 0); d <- c(rep(c(.3, .5, .7), 3), 0, 0); f <- c(rep(1:3, each = 3), 4, 5)
  rg <- tcrossprod(g) + tcrossprod(d) * outer(f, f, "=="); diag(rg) <- 1; colnames(rg) <- paste0("T", 1:11)
  put(rg); e <- run_efa(cfg, "bothsex_meta")
  expect_equal(e$broad, paste0("T", 1:10))
  expect_equal(unname(lapply(e$domains, setdiff, "T10"))[order(vapply(e$domains, `[`, "", 1L))], list(c("T1", "T2", "T3"), c("T4", "T5", "T6"), c("T7", "T8", "T9")))
  expect_equal(nrow(fread(out("efa", "eigenvalues.csv"))), 10L)
  m <- run_cfa(cfg, "bothsex_meta")
  expect_equal(m$spec$model_type, "bifactor"); expect_equal(m$spec$general_traits, paste0("T", 1:10))
  expect_equal(m$fit_comparison$model, c("common", "correlated", "hierarchical", "bifactor")); expect_true(all(file.exists(out("cfa", c("model_spec.rds", "model_locked_full.rds")))))
  l <- as.data.table(readRDS(out("cfa", "model_locked_full.rds"))$results); l <- l[op == "=~" & lhs == "ARD"]
  expect_equal(abs(as.numeric(l$STD_All[match(paste0("T", 1:10), l$rhs)])), g[1:10], tolerance = .05)

  rg[6:11, ] <- 0; rg[, 6:11] <- 0; diag(rg) <- 1; put(rg)                                    # only five diseases are related
  expect_error(run_efa(cfg, "bothsex_meta"), "6 needed")
})
