#!/usr/bin/env Rscript
# How many diseases can the factor model carry, and do our rules recover a structure we know? Simulated data only.
# Truth: one general factor and five domains (three quarters of the diseases have one), plus six small factors no model
# includes. SNP effects are sparse (1% of 113,000 independent SNPs), set so that sampling error and the spread of h2 Z
# resemble LD-score regression in the pilots. h2 (median 5%) and loadings are assumed, not measured.
#   set   cand: the 44 candidate diseases at their real effective sample sizes, then cut at h2 Z >= 0, 4, 6 and 8
#         s20, s30, s43: that many diseases, all well powered (Neff 300,000)
#   load  base: general loadings 0.25 to 0.70; high: 0.45 to 0.80
# Structure is found on one half of the genome and fitted on the other, as in the pipeline, with Genomic SEM.
#   Rscript nonukb/scripts/sim_disease_number.R <set> <load> <replicate> <candidate_cohorts.tsv> <output folder>
#   Rscript nonukb/scripts/sim_disease_number.R summary <output folder> <table.tsv>
suppressPackageStartupMessages({library(data.table); library(GenomicSEM); library(psych)}); setDTthreads(1L)
source("R/utils.R"); source("R/04_cfa.R"); assert_tempdir(); a <- commandArgs(TRUE)

if (a[1] == "summary") {
  d <- rbindlist(lapply(list.files(a[2], "^sim_.*csv$", full.names = TRUE), fread)); med <- function(x, n) round(median(x, na.rm = TRUE), n)
  fwrite(d[, .(runs = .N, diseases = med(k, 0), median_h2_Z = med(medZ, 0), rg_noise = med(noise, 2), domains = med(ndom, 0), recovered = med(recovered, 2), CFI = med(CFI, 2),
               CFI_noise_corrected = med(CFIc, 2), SRMR = med(SRMR, 3), admissible_pct = round(100 * mean(admissible)), pass_pct = round(100 * mean(admissible & CFI >= .9 & SRMR <= .1)),
               pass_noise_corrected_pct = round(100 * mean(admissible & CFIc >= .9 & SRMR <= .1))),
           keyby = .(set, loadings = load, h2_Z_cut = thr, model)], a[3], sep = "\t")
  quit(save = "no")
}

set <- a[1]; load <- a[2]; rep <- as.integer(a[3])
set.seed(7919L * rep + match(set, c("cand", "s15", "s20", "s30", "s43")) * 101L + (load == "high") * 17L)
M <- 113000L; PI <- 0.0106; strong <- set != "cand"; re <- 0.08      # re: correlation of sampling errors (shared participants)
cc <- fread(a[4])[meets_floor == "yes" & !indicator %in% c("Bacterial skin diseases", "Fungal skin diseases", "Endocarditis", "Pulmonary Arterial Hypertension")]
k <- if (strong) as.integer(sub("s", "", set)) else nrow(cc); N <- if (strong) rep(3e5, k) else as.numeric(cc$neff_all_cohorts); nm <- paste0("T", seq_len(k))

# --- The truth ---
h2 <- pmin(pmax(exp(rnorm(k, log(0.05), 0.6)), 0.012), 0.25); if (strong) h2 <- pmax(h2, 0.04)
dom <- ifelse(runif(k) < 0.75, sample(rep_len(1:5, k)), 0L)
lg <- if (load == "high") runif(k, 0.45, 0.80) else runif(k, 0.25, 0.70); ld <- ifelse(dom > 0, runif(k, 0.30, 0.55), 0); th <- pmax(1 - lg^2 - ld^2, 0.08)
sparse <- function() { x <- numeric(M); i <- which(runif(M) < PI); x[i] <- rnorm(length(i)); x / sqrt(sum(x^2)) }
G <- sparse(); D <- sapply(1:5, function(i) sparse()); minor <- sapply(1:6, function(i) sparse())
B <- sapply(seq_len(k), function(i) { m <- rnorm(6, 0, 0.06)
  sqrt(h2[i]) * (lg[i] * G + (if (dom[i]) ld[i] * D[, dom[i]] else 0) + drop(minor %*% m) + sqrt(max(th[i] - sum(m^2), 0.05)) * sparse()) })
Z <- B + sweep(sqrt(1 - re) * matrix(rnorm(M * k), M) + sqrt(re) * rnorm(M), 2, sqrt(N), "/"); rm(B)

# --- Genetic covariance and its block-jackknife error matrix, with Genomic SEM's number of blocks for k traits ---
half <- rep_len(1:2, 1000L)[ceiling(seq_len(M) / (M / 1000))]; nb <- if (k > 18) (k + 1) * (k + 2) / 2 + 1 else 200
ij <- which(lower.tri(diag(k), TRUE), arr.ind = TRUE); dg <- ij[, 1] == ij[, 2]
est <- function(idx) {
  z <- Z[idx, ]; m <- nrow(z); b <- ceiling(seq_len(m) / (m / nb)); Y <- matrix(0, nb, nrow(ij))
  for (j in seq_len(k)) { r <- which(ij[, 2] == j); Y[, r] <- rowsum(z[, ij[r, 1], drop = FALSE] * z[, j], b) }
  s <- colSums(Y) - m * ifelse(dg, 1, re) / sqrt(N[ij[, 1]] * N[ij[, 2]]); V <- crossprod(scale(Y, scale = FALSE)) * nb / (nb - 1)
  S <- matrix(0, k, k, dimnames = list(NULL, nm)); S[ij] <- s; S[ij[, 2:1]] <- s; d <- sqrt(pmax(diag(S), 1e-8)); sc <- 1 / (d[ij[, 1]] * d[ij[, 2]])
  list(V = V, S = S, I = diag(k), N = matrix(N[1], 1, nrow(ij)), m = m, V_Stand = V * tcrossprod(sc), S_Stand = S * tcrossprod(1 / d))
}
full <- est(seq_len(M)); odd <- est(which(half == 1L)); even <- est(which(half == 2L))
z2 <- diag(full$S) / sqrt(diag(full$V)[dg]); pos <- diag(odd$S) > 0 & diag(even$S) > 0

# Diseases to domains: those loading >= smin, on their largest factor only (and ratio times the next) or on every such factor
assign_domains <- function(L, smin, cross, ratio) {
  if (is.null(L)) return(list()); A <- abs(L); top <- apply(A, 1, which.max); nxt <- apply(A, 1, function(x) sort(x, TRUE)[2])
  d <- lapply(seq_len(ncol(A)), function(f) rownames(A)[A[, f] >= smin & (cross | (top == f & A[, f] >= ratio * nxt))])
  names(d) <- colnames(A); d[lengths(d) >= 3]
}
res <- list()
for (thr in if (strong) 0 else c(0, 4, 6, 8)) {
  keep <- pos & z2 >= thr; if (sum(keep) > 43L) keep <- keep & rank(-z2) <= 43L; if (sum(keep) < 8) next
  t <- nm[keep]; o <- subset_covstruc(odd, t); e <- subset_covstruc(even, t); kk <- length(t); p <- kk * (kk + 1) / 2; low <- which(lower.tri(diag(kk), TRUE), arr.ind = TRUE)
  infl <- (nb - 1) / (nb - p - 2)                                   # mean inflation of a quadratic form in an inverse estimated from nb blocks
  rg <- as.matrix(Matrix::nearPD(cov2cor(o$S), corr = TRUE)$mat); dimnames(rg) <- list(t, t)
  efa <- function(n) if (n < 2) NULL else { f <- tryCatch(fa(rg, nfactors = n, rotate = "promax", fm = "minres", n.obs = 1e5), error = function(x) NULL)
    if (!is.null(f)) matrix(as.numeric(f$loadings), kk, dimnames = list(t, paste0("F", seq_len(n)))) }
  pa <- efa(min(n_factors_pa(o$S_Stand, o$V_Stand, reps = 200L)$k, 8L)); kaiser <- efa(min(sum(eigen(rg, only.values = TRUE)$values > 1), 8L))
  truth <- split(t[dom[keep] > 0], dom[keep][dom[keep] > 0]); truth <- truth[lengths(truth) >= 3]; names(truth) <- paste0("D", names(truth))
  models <- list(one_factor = list(), truth = truth, rule_now = assign_domains(pa, .40, FALSE, 1.3), parallel_030 = assign_domains(pa, .30, FALSE, 1),
                 kaiser_030 = assign_domains(kaiser, .30, FALSE, 1), kaiser_030_cross = assign_domains(kaiser, .30, TRUE, 1),
                 kaiser_030_refit = assign_domains(kaiser, .30, FALSE, 1))
  for (m in names(models)) {
    d <- models[[m]]; refits <- 0L
    repeat {
      f <- tryCatch(suppressWarnings(usermodel(covstruc = e, model = if (length(d)) build_bifactor_model(t, d) else build_candidate_model("common", t, list(), list()),
                                               estimation = "DWLS", std.lv = TRUE)), error = function(x) NULL)
      r <- fit_row(f, m, t); if (m != "kaiser_030_refit" || !r$converged || r$admissible || refits >= 8L) break
      # a disease whose residual sits on its bound leaves its domain (it keeps the general factor), and the model is refitted
      u <- as.data.table(f$results); setnames(u, tolower(names(u))); bad <- u[op == "~~" & lhs == rhs & lhs %in% t & abs(as.numeric(unstand_est) - 0.001) < 1e-5]$lhs
      new <- lapply(d, setdiff, bad); new <- new[lengths(new) >= 3]; if (identical(new, d)) break; d <- new; refits <- refits + 1L
    }
    null <- (r$chisq - r$df) / (1 - r$CFI) + p - kk                 # chi-square of the no-correlation model, from the CFI
    hit <- if (length(d)) sum(sapply(d, function(v) { u <- dom[match(v, nm)]; max(table(u[u > 0]), 0) })) / max(1, sum(dom[keep] > 0)) else 0
    res[[length(res) + 1]] <- data.table(set, load, rep, thr, k = kk, medZ = median(z2[keep]), noise = sqrt(mean(diag(e$V_Stand)[low[, 1] != low[, 2]])), model = m, ndom = length(d), recovered = min(hit, 1),
      admissible = r$admissible, CFI = r$CFI, SRMR = r$SRMR, CFIc = if (r$converged) 1 - max(r$chisq / infl - r$df, 0) / max(null / infl - (p - kk), r$chisq / infl - r$df, 1e-9) else NA_real_)
  }
}
fwrite(rbindlist(res), file.path(a[5], sprintf("sim_%s_%s_%d.csv", set, load, rep)))
