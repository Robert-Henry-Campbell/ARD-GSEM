#!/usr/bin/env Rscript
# Known-answer check of the whole discovery chain (agreement, meta-analysis, munge, LD-score regression, EFA, CFA, factor GWAS): writes an
# analysis folder of made-up GWAS whose factor structure we know, in the layout of the real one, then compares the result.
# Z scores follow the LD-score model at 500,000 real HapMap3 variants (position, alleles, frequency and LD score are real,
# every effect is simulated). Each disease is split over three cohorts with independent errors.
#   Rscript nonukb/scripts/check_pipeline_known_answer.R make <folder> <a slimmed FinnGen file, for the variants> <config/pipeline.yaml>
#   Rscript nonukb/scripts/check_pipeline_known_answer.R compare <folder>
suppressPackageStartupMessages(library(data.table)); source("R/utils.R"); source("R/01a_meta.R"); assert_tempdir()
a <- commandArgs(TRUE); root <- a[2]; ep <- sprintf("X%02d_DISEASE", 1:13)
# Truth: a general factor; three domains of three; X10 on the general factor only; X11 unrelated to the rest; X12 too weak to enter;
# X13 a near-duplicate of X01 with the weaker age trend. In MVP, X02's phenotype is another disease (genetic correlation 0.3).
g <- c(rep(c(.7, .5, .4), 3), .6, 0, .5, .7); d <- c(rep(c(.35, .5, .7), 3), 0, 0, 0, .35); f <- c(rep(1:3, each = 3), 4:6, 1)
rg <- tcrossprod(g) + tcrossprod(d) * outer(f, f, "=="); diag(rg) <- 1; rg[1, 13] <- rg[13, 1] <- .97
h2 <- c(rep(.06, 11), .0005, .06)                                    # liability scale is not needed: correlations are compared
n <- rbind(fg = c(25000, 450000), mvp = c(60000, 380000), aou = c(12000, 160000))

if (a[1] == "make") {
  cfg <- yaml::read_yaml(a[4]); P <- cfg$paths; set.seed(16122026)
  ld <- rbindlist(lapply(1:22, function(i) fread(file.path(P$ld_scores, paste0(i, ".l2.ldscore.gz")), select = c("SNP", "L2"))))
  M <- sum(vapply(1:22, function(i) as.numeric(readLines(file.path(P$ld_scores, paste0(i, ".l2.M_5_50")))), 0))
  v <- read_fg(a[3])[, SNP := sub(",.*", "", rsid)][af_alt > .01 & af_alt < .99 & nchar(REF) == 1L & nchar(ALT) == 1L & !duplicated(SNP)]
  v <- merge(v, ld, by = "SNP"); v <- v[sort(sample(.N, 5e5))]
  extra <- read_fg(a[3])[rsid %in% c("rs429358", "rs1421085")][, `:=`(SNP = rsid, L2 = 50)]; v <- unique(rbind(v, extra), by = "SNP")[order(as.integer(CHR), POS)]
  root_of <- function(S) { e <- eigen(S, symmetric = TRUE); e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors)) }
  G <- matrix(rnorm(nrow(v) * 13), ncol = 13) %*% root_of(rg * tcrossprod(sqrt(h2))) * sqrt(pmax(v$L2, 0) / M)        # per-allele-SD effect, LD included
  other <- .3 * G[, 2] + sqrt(1 - .09) * sqrt(h2[2]) * rnorm(nrow(v)) * sqrt(pmax(v$L2, 0) / M)
  for (s in c("data/slim", "data/mvp_aligned", "data/aou_aligned", "map_draft")) dir.create(file.path(root, s), recursive = TRUE, showWarnings = FALSE)
  neff <- apply(n, 1, function(x) compute_neff(x[1], x[2])); sd_snp <- sqrt(2 * v$af_alt * (1 - v$af_alt))
  for (i in 1:13) for (co in rownames(n)) {
    b <- if (i == 2 && co == "mvp") other else G[, i]; se <- 1 / (sd_snp * sqrt(neff[[co]] / 4))
    beta <- signif((b * sqrt(neff[[co]]) + rnorm(nrow(v))) * se, 6); se <- signif(se, 6); key <- v[, .(`#CHR` = CHR, POS, REF, ALT)]
    if (co == "fg") fwrite(cbind(key, rsid = v$rsid, fg_beta = beta, fg_sebeta = se, fg_af_alt = v$af_alt, ukbb_beta = 1), file.path(root, "data/slim", paste0(ep[i], ".all.tsv.gz")), sep = "\t")
    if (co == "mvp") fwrite(cbind(key, MVP_EUR_beta = beta, MVP_EUR_sebeta = se, MVP_EUR_af_alt = v$af_alt), file.path(root, "data/mvp_aligned", paste0(ep[i], ".Phe_1.GIA.tsv.gz")), sep = "\t")
    if (co == "aou") fwrite(cbind(key, AOU_EUR_beta = beta, AOU_EUR_sebeta = se, AOU_EUR_af_alt = v$af_alt), file.path(root, "data/aou_aligned", paste0(ep[i], ".A_1.tsv.gz")), sep = "\t")
  }
  fwrite(data.table(indicator = ep, age_trend_tau = c(rep(1, 12), .9), finngen_endpoint = ep, fg_cases = n[1, 1], fg_controls = n[1, 2], mvp_phecode = "1", mvp_cases_EUR = n[2, 1],
                    mvp_controls_EUR = n[2, 2], allofus_phecodeX = "A_1", allofus_delivered = "yes", allofus_cases_EUR = n[3, 1], allofus_controls_EUR = n[3, 2], meets_floor = "yes"),
         file.path(root, "map_draft/candidate_cohorts.tsv"), sep = "\t")
  fwrite(v[, .(SNP, a1 = ALT, g = drop(G[, 1:10] %*% g[1:10]))], file.path(root, "truth_snps.tsv.gz"), sep = "\t")      # a SNP's average effect over the diseases, by loading
  cfg$project$root <- root; cfg$gwas$validation_snps <- list(random = 400L, strongest = 200L); yaml::write_yaml(cfg, file.path(root, "pipeline.yaml"), precision = 15)
} else {
  out <- function(...) file.path(root, "output/bothsex_meta", ...); ag <- fread(file.path(root, "data/agreement/cohort_agreement.tsv")); q <- fread(out("ldsc/h2_qc.csv"))
  # X12 has no signal, so its cohorts cannot agree or disagree except by chance (the rule drops such a cohort about 1% of the time)
  cat("left out by the agreement rule:", ag[left_out == TRUE, paste(indicator, b, collapse = ", ")], "(X02 mvp expected; X12, which has no signal, is not judged)\n"); ag <- ag[indicator != ep[12]]
  cat(sprintf("same disease in two cohorts: median rg %.3f (1 expected); X02 in MVP %.2f (0.3 expected)\n", ag[!(indicator == ep[2]), median(rg)], ag[indicator == ep[2] & a == "fg" & b == "mvp", rg]))
  S <- readRDS(out("ldsc/ldsc_full.rds")); k <- match(ep[1:11], colnames(S$S)); R <- cov2cor(S$S[k, k]); t <- rg[1:11, 1:11]; low <- lower.tri(R)
  cat(sprintf("genetic correlations between diseases: slope on the truth %.3f, r %.4f, largest difference %.3f\n", coef(lm(R[low] ~ t[low]))[2], cor(R[low], t[low]), max(abs(R - t))))
  print(q[, .(trait, h2 = round(h2, 4), z = round(z, 1), outcome)])
  cat("expected: X12 below the cut, X13 a near-duplicate, the rest enter\n")
  s <- readRDS(out("cfa/model_spec.rds")); cat("model:", s$model_type, "| diseases:", paste(s$general_traits, collapse = " "), "(X01 to X10 expected)\n"); str(s$domains, give.attr = FALSE, no.list = TRUE)
  print(fread(out("cfa/fit_comparison.csv"))[, .(h2_z_cut, model, admissible, CFI = round(CFI, 3), CFI_corrected = round(CFI_corrected, 3), SRMR = round(SRMR, 3), chosen, chosen_on)])
  l <- as.data.table(readRDS(out("cfa/model_locked_full.rds"))$results)[op == "=~" & lhs == "ARD"]; l <- as.numeric(l$STD_All[match(ep[1:10], l$rhs)]); l <- l * sign(sum(l))
  cat("loadings on the general factor, estimated:", sprintf("%.2f", l), "\n                                    truth:", sprintf("%.2f", g[1:10]), "\n")
  stopifnot(identical(ag[left_out == TRUE, paste(indicator, b)], paste(ep[2], "mvp")), setequal(s$general_traits, ep[1:10]), s$model_type == "bifactor", max(abs(l - g[1:10])) < .1,
            q[trait == ep[12], outcome] == "out: Z below the cut", q[trait == ep[13], outcome] == "out: near-duplicate of another")
  # the factor GWAS: effects on the general factor follow the simulated ones, and the closed form agrees with userGWAS
  w <- rbindlist(lapply(list.files(out("gwas/chunks"), full.names = TRUE), function(f) as.data.table(readRDS(f)[[1]]))); tr <- fread(file.path(root, "truth_snps.tsv.gz"))
  w <- merge(w, tr, by = "SNP")[, g := fifelse(A1 == a1, g, -g) * sign(sum(as.numeric(as.data.table(readRDS(out("cfa/model_locked_full.rds"))$results)[op == "=~" & lhs == "ARD"]$Unstand_Est)))]
  top <- w[order(-abs(g))][1:2000]; cat(sprintf("factor GWAS: %d SNPs; Z against the simulated effect r %.3f; same sign at %.0f%% of the 2,000 largest\n", nrow(w), cor(w$Z_Estimate, w$g), 100 * top[, mean(sign(Z_Estimate) == sign(g))]))
  print(fread(out("gwas/closed_form_validation.csv"))[, .(factor, snps, slope = round(slope, 4), r_z = round(r_z, 6), q_hits_disagree, pass)])
  stopifnot(cor(w$Z_Estimate, w$g) > .3, top[, mean(sign(Z_Estimate) == sign(g))] > .9, all(fread(out("gwas/closed_form_validation.csv"))$pass))
  cat("PASSED\n")
}
