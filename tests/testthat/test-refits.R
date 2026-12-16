# Refits of the frozen model on other versions of the data (R/04b_refits.R; plan section 5.3).
for (f in c("R/01a_meta.R", "R/04_cfa.R", "R/04b_refits.R")) source(file.path(project_root, f))

toy <- function(root) {
  for (d in c("data/slim", "data/mvp_aligned", "data/aou_aligned")) dir.create(file.path(root, d), recursive = TRUE)
  w <- function(d, f) fwrite(d, file.path(root, f), sep = "\t", na = "NA", compress = "gzip"); key <- data.table(`#CHR` = "1", POS = c(10L, 20L, 30L), REF = "A", ALT = "G")
  w(cbind(key, rsid = c("rs1,rs9", "rs2", "rs3"), fg_beta = c(.1, .2, .3), fg_sebeta = .1, fg_af_alt = c(.3, .4, .5), leave_ukbb_inv_var_meta_beta = c(.7, .8, .9), leave_ukbb_inv_var_meta_sebeta = .05,
          ukbb_beta = 99), "data/slim/EP1.all.tsv.gz")
  w(cbind(key[2:3], MVP_EUR_beta = c(.4, .5), MVP_EUR_sebeta = .1, MVP_EUR_af_alt = .4, MVP_EUR_r2 = c(.95, .7)), "data/mvp_aligned/EP1.Phe_1_5.GIA.tsv.gz")
  w(cbind(key[c(1, 3)], AOU_EUR_beta = c(.6, .9), AOU_EUR_sebeta = .2, AOU_EUR_af_alt = .5), "data/aou_aligned/EP1.X_1.tsv.gz")
}
row <- data.table(indicator = "D", finngen_endpoint = "EP1", fg_cases = 100, fg_controls = 900, mvp_phecode = "1.5", mvp_overlap = "0.80", mvp_cases_EUR = 200, mvp_controls_EUR = 800, allofus_phecodeX = "X_1",
                  allofus_overlap = "0.60", allofus_delivered = "yes", allofus_cases_EUR = 50, allofus_controls_EUR = 950)
none <- data.table(finngen_endpoint = character(), cohort = character())
pair <- data.table(fg_n_cases = 100, fg_n_controls = 900, MVP_EUR_n_cases = 210, MVP_EUR_n_controls = 790, MVP_AFR_n_cases = 20, MVP_AFR_n_controls = 80, MVP_AMR_n_cases = NA, MVP_AMR_n_controls = NA)

test_that("every version of a disease's GWAS is built from the right cohorts", {
  root <- tempfile("refit_"); toy(root); x <- hm3_table(row, root, c("rs1", "rs3"), none, pair)
  expect_equal(x$snps$SNP, c("rs1", "rs3")); expect_equal(x$snps$mvp_beta, c(NA, .5)); expect_equal(x$snps$mvp_r2, c(NA, .7)); expect_equal(x$snps$aou_beta, c(.6, .9)); expect_equal(x$snps$ready_made_beta, c(.7, .9))
  g <- function(d, r = row) refit_gwas(x, r, d); N <- function(a, b) 4 * a * b / (a + b)
  expect_equal(g("fg")$gwas$effect, c(.1, .3)); expect_equal(g("fg")$neff, N(100, 900)); expect_equal(g("fg")$K, .1)
  expect_equal(g("mvp")$gwas$SNP, "rs3"); expect_equal(g("mvp")$neff, N(200, 800))
  expect_equal(g("close")$gwas$effect, c(.1, (.3 + .5) / 2)); expect_equal(g("close")$neff, N(100, 900) + N(200, 800))                                          # All of Us's match is partial
  expect_equal(g("mvp_r2")$gwas$effect[2], (.3 / .01 + .9 / .04) / (1 / .01 + 1 / .04)); expect_equal(g("mvp_r2")$neff, N(100, 900) + N(200, 800) + N(50, 950))      # MVP's variant fails r2 0.9
  r <- g("ready_made"); expect_equal(r$gwas$effect[1], (.7 / .0025 + .6 / .04) / (1 / .0025 + 1 / .04)); expect_equal(r$neff, N(100, 900) + N(210, 790) + N(20, 80) + N(50, 950))
  expect_equal(r$K, (100 + 210 + 20 + 50) / (1000 + 1000 + 100 + 1000)); expect_equal(g("fg")$gwas$MAF, c(.3, .5)); expect_false(any(grepl("ukb", names(r$gwas), ignore.case = TRUE)))
  y <- hm3_table(row, root, c("rs1", "rs3"), data.table(finngen_endpoint = "EP1", cohort = "aou")); expect_equal(names(y$counts), c("fg", "mvp")); expect_equal(refit_gwas(y, row, "ready_made")$gwas$effect, c(.1, .4))     # left out; not FinnGen's pair
})

test_that("a refit on the same data returns the frozen loadings, and copes with missing diseases", {
  skip_if_not_installed("GenomicSEM"); nm <- paste0("T", 1:10); g <- c(rep(c(.7, .5, .35), 3), .6); d <- c(rep(c(.3, .5, .6), 3), 0); f <- c(rep(1:3, each = 3), 4)
  S <- (tcrossprod(g) + tcrossprod(d) * outer(f, f, "==")) * .05; diag(S) <- .05; colnames(S) <- nm; cs <- function(S) { p <- nrow(S) * (nrow(S) + 1) / 2; list(V = diag(rep(1e-7, p)), S = S, I = diag(nrow(S)), N = matrix(1, 1, p), m = 1) }
  dom <- list(F1 = nm[1:3], F2 = nm[4:6], F3 = nm[7:9]); spec <- list(model_type = "bifactor", general_name = "ARD", general_traits = nm, domains = dom); quiet <- function(x) { capture.output(r <- suppressWarnings(x)); r }
  frozen <- quiet(GenomicSEM::usermodel(cs(S), "DWLS", build_candidate_model("bifactor", nm, dom), std.lv = TRUE))
  r <- quiet(refit_frozen(cs(S), spec, frozen)); expect_true(r$fit$admissible); expect_gt(r$fit$CFI, .999); expect_gt(r$fit$loading_r, .999); expect_lt(r$fit$loading_largest_diff, .01); expect_equal(r$fit$n_indicators, 10L)
  r <- quiet(refit_frozen(cs(S), spec, frozen, "ML")); expect_gt(r$fit$loading_r, .99)
  r <- quiet(refit_frozen(cs(S[-9, -9]), spec, frozen)); expect_equal(r$fit$n_indicators, 9L); expect_setequal(r$loadings$factor, c("ARD", "F1", "F2")); expect_gt(r$fit$loading_r, .9)       # F3 is down to two and goes
  bad <- S; bad[10, 10] <- -.01; expect_equal(quiet(refit_frozen(cs(bad), spec, frozen))$fit$n_indicators, 9L)                                                           # no positive heritability there
  for (type in c("correlated", "hierarchical", "common")) { sp <- modifyList(spec, list(model_type = type, domains = c(dom[1:2], list(F3 = nm[7:10])))); fz <- quiet(fit_usermodel(cs(S), build_candidate_model(type, nm, sp$domains)))
    r <- quiet(refit_frozen(cs(S), sp, fz)); expect_gt(r$fit$loading_r, .999); expect_equal(r$fit$n_indicators, 10L) }
})

test_that("the refits' regressions can use the main regression's number of blocks", {
  skip_if_not_installed("GenomicSEM"); f <- ldsc_with_blocks(991); expect_true(any(grepl("n.blocks <- 991L", deparse(body(f)), fixed = TRUE))); expect_false(any(grepl("n.traits > 18", deparse(body(f)), fixed = TRUE)))
  expect_equal(length(body(f)), length(body(GenomicSEM::ldsc))); expect_true(any(grepl("n.traits > 18", deparse(body(GenomicSEM::ldsc)), fixed = TRUE)))        # nothing else changes, and the package is untouched
})

test_that("a cohort that does not have a disease leaves it out, and the contested diseases are on the list", {
  x <- list(snps = data.table(SNP = "rs1", A1 = "G", A2 = "A", fg_beta = .1, fg_se = .1, fg_af = .3), counts = list(fg = c(100, 900))); expect_null(refit_gwas(x, row, "mvp")); expect_equal(refit_gwas(x, row, "fg")$gwas$effect, .1)
  co <- read_cohorts(file.path(project_root, "nonukb/map_draft/candidate_cohorts.tsv")); expect_true(all(CONTESTED %in% co[meets_floor == "yes"]$finngen_endpoint)); expect_length(CONTESTED, 4L)
})
