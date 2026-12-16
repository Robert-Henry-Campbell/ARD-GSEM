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

test_that("each disease joins every factor it loads on at the cut or above, and small domains go", {
  L <- matrix(c(.6, .5, -.7, .1, .29, .2, .35,  .2, .55, .1, .6, .1, .30, .8), ncol = 2L, dimnames = list(paste0("T", 1:7), c("F1", "F2")))
  expect_equal(assign_domains(L), list(F1 = c("T1", "T2", "T3", "T7"), F2 = c("T2", "T4", "T6", "T7")))         # T2 and T7 are in both; T3's loading is negative; T5 is in neither
  expect_length(assign_domains(L, smin = .56), 0L)                                                               # two each: too few for a domain
  expect_equal(assign_domains(L, smin = .56, min_traits = 2L), list(F1 = c("T1", "T3"), F2 = c("T4", "T7")))
  expect_length(assign_domains(L, smin = .9), 0L)
})

test_that("a disease that belongs to two domains is recovered as such, and leaving out its second loading inflates the general factor", {
  ind <- paste0("T", 1:9); dom <- list(F1 = ind[1:4], F2 = ind[4:6], F3 = ind[7:9]); one <- list(F1 = ind[1:4], F2 = ind[5:6], F3 = ind[7:9])
  g <- rep(.5, 9); l <- matrix(0, 9, 3); l[1:4, 1] <- c(.6, .5, .55, .45); l[4:6, 2] <- c(.5, .6, .55); l[7:9, 3] <- c(.5, .6, .4)
  rg <- tcrossprod(g) + tcrossprod(l); diag(rg) <- 1; dimnames(rg) <- list(ind, ind); x <- cov_struc(rg * .05, se = 5e-4)
  fit <- function(d) { f <- suppressWarnings(fit_usermodel(x, build_candidate_model("bifactor", ind, d, d))); r <- as.data.table(f$results)[op == "=~"]; list(row = fit_row(f, "bifactor", ind), l = setNames(abs(as.numeric(r$STD_All)), paste(r$lhs, r$rhs))) }
  a <- fit(dom); expect_true(a$row$admissible); expect_gt(a$row$CFI, .999); expect_equal(unname(a$l[paste("ARD", ind)]), g, tolerance = .02); expect_equal(unname(a$l[c("F1 T4", "F2 T4")]), c(.45, .5), tolerance = .03)
  b <- fit(one["F1"] |> c(one["F3"])); expect_lt(b$row$CFI, a$row$CFI); expect_gt(b$l[["ARD T4"]], a$l[["ARD T4"]] + .05)
})

test_that("a disease whose residual hits its bound leaves its domain and the model is refitted", {
  ind <- paste0("T", 1:7); dom <- list(F1 = ind[1:4], F2 = ind[5:7]); seen <- list()
  one <- function(bad, d) list(results = data.frame(lhs = ind, op = "~~", rhs = ind, Unstand_Est = ifelse(ind %in% bad & ind %in% unlist(d), 0.001, 0.4)), modelfit = data.frame(CFI = 1))
  fake <- function(bad, bad_full = NULL) function(d) { seen[[length(seen) + 1L]] <<- d; list(even = one(bad, d), full = one(bad_full, d)) }   # `bad` sits on its bound while in a domain
  r <- refit_bifactor(fake("T2"), ind, dom); expect_equal(r$domains, list(F1 = c("T1", "T3", "T4"), F2 = ind[5:7])); expect_length(seen, 2L)
  expect_equal(bound_traits(r$fits$even, ind), character(0))
  expect_equal(refit_bifactor(fake("T2", "T6"), ind, dom)$domains, list(F1 = c("T1", "T3", "T4")))     # a bound on the full genome counts too
  expect_equal(refit_bifactor(fake("T6"), ind, dom)$domains, dom["F1"])                       # F2 falls below three and goes
  expect_null(refit_bifactor(fake(c("T1", "T2", "T6")), ind, dom)$fits)                       # no domain left: one-factor model
  always <- function(d) list(even = list(results = data.frame(lhs = "T1", op = "~~", rhs = "T1", Unstand_Est = 0.001)))
  expect_equal(bound_traits(refit_bifactor(always, ind, list(F2 = ind[5:7]))$fits$even, ind), "T1") # not in a domain: stays inadmissible
  expect_equal(bound_traits(NULL, ind), character(0))
})

test_that("select_model keeps the simplest acceptable model unless a more complex one gains 0.01 in CFI", {
  fits <- data.table(model = c("common", "correlated", "bifactor"), admissible = TRUE,
                     CFI = c(0.92, 0.935, 0.95), SRMR = c(0.08, 0.07, 0.06), df = c(90L, 87L, 80L))
  pick <- function(d) select_model(d)$model
  expect_equal(select_model(fits), list(model = "bifactor", index = "CFI"))
  expect_equal(pick(copy(fits)[, CFI := c(0.92, 0.925, 0.928)]), "common")                 # CFI gains < 0.01
  expect_equal(pick(copy(fits)[, CFI := c(0.92, 0.925, 0.931)]), "bifactor")               # the gain is over the model held, not the one before
  expect_equal(pick(copy(fits)[model == "bifactor", admissible := FALSE]), "correlated")
  expect_equal(pick(copy(fits)[, chisq := c(5000, 4999, 4998)]), "bifactor")               # chi-square decides nothing
  expect_equal(pick(copy(fits)[model == "common", SRMR := 0.12]), "bifactor")              # start from correlated, then bifactor
  expect_equal(pick(copy(fits)[, `:=`(CFI = c(0.85, 0.92, 0.94), df = c(90L, 87L, 87L))]), "correlated")   # equal df: not more complex
  expect_equal(select_model(copy(fits)[, CFI := 0.85]), list(model = NA_character_, index = NA_character_))
  expect_true(is.na(pick(data.table(model = "common", converged = FALSE, admissible = FALSE, CFI = NA_real_, SRMR = NA_real_, df = NA_integer_))))
})

test_that("the corrected CFI is used only when no model meets the published limits, and never excuses SRMR", {
  fits <- data.table(model = c("common", "bifactor"), admissible = TRUE, CFI = c(0.80, 0.88), CFI_corrected = c(0.84, 0.93), SRMR = c(0.09, 0.07), df = c(90L, 80L))
  expect_equal(select_model(fits), list(model = "bifactor", index = "CFI_corrected"))
  expect_equal(select_model(copy(fits)[, `:=`(CFI = c(0.80, 0.91), CFI_corrected = c(0.95, 0.96))]), list(model = "bifactor", index = "CFI"))
  expect_true(is.na(select_model(copy(fits)[, SRMR := 0.11])$model))
  expect_true(is.na(select_model(copy(fits)[, admissible := FALSE])$model))
})

test_that("the CFI correction divides both chi-squares by their expected inflation", {
  # 4 traits: 10 entries, null df 6; 113 blocks: inflation 112 / 101. Model chi-square 50 on 2 df, null 1,000.
  expect_equal(corrected_cfi(50, 2, 1 - 48 / 994, 4, 113), 1 - (50 * 101 / 112 - 2) / (1000 * 101 / 112 - 6))
  expect_equal(corrected_cfi(50, 2, 1 - 48 / 994, 4, 1e9), 1 - 48 / 994, tolerance = 1e-6)        # many blocks: nothing to correct
  expect_equal(corrected_cfi(c(2.1, 1, NA), 2, c(0.9999, 1, NA), 4, 113), c(1, 1, NA))            # within its noise; perfect; not fitted
  # it undoes the noise: an inverse estimated from B draws inflates a quadratic form by (B - 1) / (B - p - 2)
  set.seed(1); p <- 55; B <- 200; x <- rnorm(p)
  q <- mean(replicate(300, sum(x * solve(cov(matrix(rnorm(B * p), B)), x)))); expect_equal(q * (B - p - 2) / (B - 1), sum(x^2), tolerance = 0.03)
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

# An output folder holding what the LDSC stage leaves: three regressions with genetic covariance rg x 0.05 and h2 standard errors se.
stage_fixture <- function(envir = parent.frame()) {
  for (f in c("R/02_ldsc.R", "R/03_efa.R")) source(file.path(project_root, f))
  cfg <- read_config(file.path(project_root, "config/pipeline.yaml")); root <- tempfile("stages_"); withr::defer(unlink(root, recursive = TRUE), envir = envir)
  cfg$paths$output_dir <- file.path(root, "out"); cfg$paths$manifest_dir <- file.path(root, "meta"); cfg$cfa$selection <- list(cfi_min = .90, srmr_max = .10, delta_cfi_min = .01)     # limits of the test, not of the analysis
  out <- function(...) file.path(cfg$paths$output_dir, "bothsex_meta", ...); dir.create(out("ldsc"), recursive = TRUE); dir.create(cfg$paths$manifest_dir)
  put <- function(rg, se = 5e-4, even = rg, neff = 1e5) {
    for (h in c("odd", "even", "full")) {
      x <- cov_struc((if (h == "even") even else rg) * .05, se = 5e-4); diag(x$V)[vech_diag_index(nrow(rg))] <- se^2
      saveRDS(x, out("ldsc", sprintf("ldsc_%s.rds", h)))
    }
    manifest <- data.frame(phenotype = colnames(rg), n_cases = 1, n_controls = 1, age_trend_tau = 1, neff = neff)
    save(manifest, file = file.path(cfg$paths$manifest_dir, "bothsex_meta_manifest.rda"))
    run_entry(cfg, "bothsex_meta", cfg$ldsc$h2_z_threshold)
  }
  list(cfg = cfg, out = out, put = put)
}
# Truth: a general factor, three domains of three, T10 on the general factor only, T11 unrelated to everything
loads <- list(g = c(rep(c(.7, .5, .35), 3), .6, 0), d = c(rep(c(.3, .5, .7), 3), 0, 0), f = c(rep(1:3, each = 3), 4, 5))
truth <- with(loads, tcrossprod(g) + tcrossprod(d) * outer(f, f, "==")); diag(truth) <- 1; colnames(truth) <- paste0("T", 1:11)

test_that("a disease taken off the list after the regressions ran does not enter", {
  x <- stage_fixture(); x$put(truth); f <- file.path(x$cfg$paths$manifest_dir, "bothsex_meta_manifest.rda"); load(f); manifest <- manifest[manifest$phenotype != "T4", ]; save(manifest, file = f)
  expect_equal(run_entry(x$cfg, "bothsex_meta", 4), paste0("T", c(1:3, 5:11))); expect_equal(fread(x$out("ldsc", "h2_qc.csv"))$trait, paste0("T", c(1:3, 5:11)))
})

test_that("the entry table says who enters and why the others do not", {
  x <- stage_fixture(); rg <- truth; rg[1, 2] <- rg[2, 1] <- .95; even <- rg; even[4, 4] <- -.1
  expect_equal(x$put(rg, se = .05 / c(50, 40, 3.9, 30, rep(20, 7)), even = even, neff = c(1e5, 2e5, rep(1e5, 9))), paste0("T", c(2, 5:11)))
  h <- fread(x$out("ldsc", "h2_qc.csv")); expect_equal(h$z, c(50, 40, 3.9, 30, rep(20, 7))); expect_equal(h[pass == TRUE]$trait, paste0("T", c(2, 5:11)))
  expect_equal(h$outcome[c(1:5)], c("out: near-duplicate of another", "enters", "out: Z below the cut", "out: not positive in both halves", "enters"))
  expect_equal(unique(h$h2_z_cut), 4)
})

test_that("the EFA and CFA stages recover a known structure, lock it, and stop when too few diseases are related", {
  skip_if_not_installed("GenomicSEM"); x <- stage_fixture(); cfg <- x$cfg; out <- x$out; g <- loads$g
  x$put(truth); e <- run_efa(cfg, "bothsex_meta")
  expect_equal(e$broad, paste0("T", 1:10))
  expect_equal(unname(lapply(e$domains, setdiff, "T10"))[order(vapply(e$domains, `[`, "", 1L))], list(c("T1", "T2", "T3"), c("T4", "T5", "T6"), c("T7", "T8", "T9")))
  expect_equal(nrow(fread(out("efa", "eigenvalues.csv"))), 10L)
  m <- run_cfa(cfg, "bothsex_meta")
  expect_equal(m$spec$model_type, "bifactor"); expect_equal(m$spec$general_traits, paste0("T", 1:10))
  expect_equal(m$fit_comparison$model, c("common", "correlated", "hierarchical", "bifactor")); expect_equal(unique(m$fit_comparison$h2_z_cut), 4)
  fit <- m$fit_comparison[match(c("correlated", "hierarchical"), model)]                    # with three domains these are the same model
  expect_equal(fit$CFI[1], fit$CFI[2], tolerance = 1e-4); expect_equal(fit$admissible, c(TRUE, TRUE))
  expect_equal(m$fit_comparison[chosen == TRUE]$chosen_on, "CFI"); expect_true(all(file.exists(out("cfa", c("model_spec.rds", "model_locked_full.rds")))))
  expect_false(file.exists(out("cfa", "first_attempt_h2_qc.csv")))                          # it fits at once: no retry
  l <- as.data.table(readRDS(out("cfa", "model_locked_full.rds"))$results); l <- l[op == "=~" & lhs == "ARD"]
  expect_equal(abs(as.numeric(l$STD_All[match(paste0("T", 1:10), l$rhs)])), g[1:10], tolerance = .05)

  rg <- truth; rg[6:11, ] <- 0; rg[, 6:11] <- 0; diag(rg) <- 1; x$put(rg)                   # only five diseases are related
  expect_error(run_efa(cfg, "bothsex_meta"), "6 needed")
})

test_that("a fit that Genomic SEM gives up on for numerical reasons is recovered, with its own statistics", {
  skip_if_not_installed("GenomicSEM"); quiet <- function(x) { capture.output(r <- suppressWarnings(x)); r }; nm <- paste0("T", 1:10); dom <- list(F1 = nm[1:3], F2 = nm[4:6], F3 = nm[7:10])
  S <- truth[1:10, 1:10] * .05; num <- function(f, v) as.numeric(f$results[[v]]); model <- function(type) build_candidate_model(type, nm, dom)
  # where Genomic SEM converges, the scaled refit gives the same estimates, standard errors and fit
  set.seed(6); noisy <- cov_struc(S, se = 2e-3); e <- matrix(0, 10, 10); e[lower.tri(e, TRUE)] <- rnorm(55, 0, 2e-3); noisy$S <- S + e + t(e) - diag(diag(e))
  for (type in c("common", "correlated", "bifactor")) {
    a <- quiet(GenomicSEM::usermodel(noisy, "DWLS", model(type), std.lv = TRUE)); b <- quiet(refit_scaled(noisy, model(type)))
    for (v in c("chisq", "df", "AIC", "CFI", "SRMR", "p_chisq")) expect_equal(b$modelfit[[v]], a$modelfit[[v]], tolerance = .005, info = paste(type, v))
    i <- which(a$results$op == "=~"); sgn <- sign(num(a, "Unstand_Est")[i] * num(b, "Unstand_Est")[i]); expect_equal(sgn * num(b, "STD_All")[i], num(a, "STD_All")[i], tolerance = .01, info = type)
    expect_equal(num(b, "Unstand_SE")[i], num(a, "Unstand_SE")[i], tolerance = .01, info = type)
  }
  # very precise data: Genomic SEM returns nothing for the second-order model, which with three domains is the correlated model
  sharp <- cov_struc(S, se = 3e-4); expect_null(quiet(GenomicSEM::usermodel(sharp, "DWLS", model("hierarchical"), std.lv = TRUE))$modelfit)
  h <- quiet(fit_usermodel(sharp, model("hierarchical"))); co <- quiet(fit_usermodel(sharp, model("correlated")))
  for (v in c("chisq", "df", "CFI", "SRMR")) expect_equal(h$modelfit[[v]], co$modelfit[[v]], tolerance = .01, info = v)
  expect_true(fit_row(h, "hierarchical", nm)$admissible)
})

test_that("a model must be admissible on the full genome as well as where it is chosen", {
  skip_if_not_installed("GenomicSEM"); x <- stage_fixture(); cfg <- x$cfg; out <- x$out; quiet <- function(v) { capture.output(r <- suppressWarnings(v)); r }
  # on the full genome the third domain is nothing but the general factor: the second-order model has no valid solution there
  second <- function(b) { l <- c(.8, .7, .75, .8, .7, .75, .8, .7, .75, .7); f <- c(1, 1, 1, 2, 2, 2, 3, 3, 3, 3); R <- tcrossprod(l) * (tcrossprod(b[f]) * outer(f, f, "!=") + outer(f, f, "==")); diag(R) <- 1; colnames(R) <- paste0("T", 1:10); R }
  ok <- second(c(.8, .7, .75)); edge <- second(c(.8, .7, 1)); quiet(x$put(ok)); for (h in c("odd", "even", "full")) { z <- readRDS(p <- out("ldsc", sprintf("ldsc_%s.rds", h))); z$V <- z$V * 25; if (h == "full") z$S[] <- edge * .05; saveRDS(z, p) }
  quiet(run_efa(cfg, "bothsex_meta")); m <- quiet(run_cfa(cfg, "bothsex_meta")); f <- m$fit_comparison
  expect_true(f[model == "hierarchical", admissible_even]); expect_false(f[model == "hierarchical", admissible_full]); expect_false(f[model == "hierarchical", admissible]); expect_true(f[model == "correlated", admissible])
  expect_false(m$spec$model_type == "hierarchical"); expect_true(fread(out("cfa", "model_locked_full_fit.csv"))$admissible)
  r <- data.frame(lhs = c("ARD", "F1", "T1"), op = c("=~", "=~", "~~"), rhs = c("F1", "T1", "T1"), Unstand_Est = c(9, .5, .4), STD_All = c(.9997, .6, .5)); fit <- list(results = r, modelfit = data.frame(chisq = 1, df = 1, CFI = 1, SRMR = 0, AIC = 1))
  expect_true(fit_row(fit, "hierarchical", "T1")$residual_on_bound); fit$results$STD_All[1] <- .98; expect_true(fit_row(fit, "hierarchical", "T1")$admissible)
})

test_that("when nothing fits, entry is tightened once; then there is no model", {
  skip_if_not_installed("GenomicSEM"); x <- stage_fixture(); cfg <- x$cfg; out <- x$out
  # two weak diseases (Z = 5) whose correlations in the even half contradict the odd half
  rg <- rbind(cbind(truth[1:10, 1:10], .3, .3), .3, .3); diag(rg) <- 1; colnames(rg) <- paste0("T", 1:12); even <- rg
  even[11, 1:10] <- even[1:10, 11] <- rep(c(.6, -.4), 5); even[12, 1:10] <- even[1:10, 12] <- rep(c(-.4, .6), 5)
  even <- as.matrix(Matrix::nearPD(even, corr = TRUE)$mat); colnames(even) <- colnames(rg); se <- .05 / c(rep(50, 10), 5, 5)
  cfg$ldsc$max_smoothing_se <- Inf
  expect_length(x$put(rg, se = se, even = even), 12L); run_efa(cfg, "bothsex_meta")
  m <- run_cfa(cfg, "bothsex_meta"); fits <- fread(out("cfa", "fit_comparison.csv"))
  expect_equal(fits[, .(n = unique(n_indicators), chosen = sum(chosen)), by = h2_z_cut], data.table(h2_z_cut = c(4L, 6L), n = c(12L, 10L), chosen = c(0L, 1L)))
  expect_equal(m$spec$general_traits, paste0("T", 1:10)); expect_equal(fread(out("ldsc", "h2_qc.csv"))[pass == TRUE]$trait, paste0("T", 1:10))
  expect_equal(sum(fread(out("cfa", "first_attempt_h2_qc.csv"))$pass), 12L); expect_length(readRDS(out("cfa", "first_attempt_structures.rds"))$broad, 12L)

  unlink(out("cfa"), recursive = TRUE); x$put(rg, se = .05 / 50, even = even); run_efa(cfg, "bothsex_meta")     # now both are strong: a stricter cut changes nothing
  expect_error(run_cfa(cfg, "bothsex_meta"), "no model fits")
  expect_equal(sort(unique(fread(out("cfa", "fit_comparison.csv"))$h2_z_cut)), c(4, 6)); expect_false(file.exists(out("cfa", "model_spec.rds")))
})
