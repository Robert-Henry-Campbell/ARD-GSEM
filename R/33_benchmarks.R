# Benchmarks of the score in UK Biobank (plan 9.5: B1 to B3 and B6), run only after the freeze. Europeans from the imputed PGEN (genetically
# White British, no relatives found; split 20/80, the 80% tested), then the South Asian and Black participants (pe_sample_qc, as in 2026).
# Every source (five factors, seven comparators) is scored by the same four methods; LDpred2-auto is primary. Effects per s.d. of score.

# Genotyped White British participants passing UK Biobank's QC flags (sex check, aneuploidy, heterozygosity or missingness outlier).
ukb_qc <- function(ph, in_pgen) {
  s <- function(x) suppressWarnings(as.integer(round(as.numeric(x)))); d <- ph[eid %in% in_pgen]; st <- list(in_pgen = nrow(d))
  d <- d[s(white_british) %in% 1L]; st$white_british <- nrow(d)
  d <- d[!is.na(genetic_sex) & s(sex) == s(genetic_sex)]; st$sex_match <- nrow(d)
  d <- d[is.na(aneuploidy) & is.na(het_miss)]; st$no_aneuploidy_or_outlier <- nrow(d)
  list(d = d, steps = st)
}

# European samples from the extract: QC flags, relatives kept apart for the sibling analysis, then the split.
bm_europeans <- function(ph, in_pgen, seed, tuning_share) {
  s <- function(x) suppressWarnings(as.integer(round(as.numeric(x)))); q <- ukb_qc(ph, in_pgen); d <- q$d; st <- q$steps
  rel <- d[s(relatives) %in% c(1L, 10L), eid]; d <- d[s(relatives) %in% 0L]; st$no_relatives <- nrow(d); st$with_relatives <- length(rel)   # 22021: -1 = not assessed, in neither set
  set.seed(seed); tun <- sample(d$eid, round(tuning_share * nrow(d))); st$tuning <- length(tun); st$test <- nrow(d) - length(tun)
  list(test = setdiff(d$eid, tun), tuning = tun, relatives = rel, steps = st)
}

# LD-pruned hard calls of common HapMap3 variants for `ids`, merged over chromosomes (imputed PGEN; long-range LD regions excluded).
bm_pruned <- function(config, ids, work, tag) {
  out <- file.path(work, paste0(tag, "_pruned")); if (file.exists(paste0(out, ".pgen"))) return(out)
  keep <- .pe_write_keep(ids, file.path(work, paste0(tag, "_keep.txt"))); hm3 <- file.path(work, "hm3.snps"); writeLines(fread(config$paths$hm3_snplist, select = "SNP")$SNP, hm3)
  lrld <- file.path(work, "lrld_hg19.bed"); fwrite(LONG_RANGE_LD_HG19[, .(CHR, START = as.integer(START), END = as.integer(END), LABEL = paste0("lrld", .I))], lrld, sep = "\t", col.names = FALSE)
  parts <- unlist(parallel::mclapply(1:22, mc.cores = as.integer(config$prs_eval$score_parallel_chr %||% 4L), FUN = function(c) {
    pre <- file.path(work, sprintf("%s_chr%d", tag, c)); src <- file.path(config$refs$ukb_pgen_dir, sprintf("UKB_chr%d", c))
    if (!file.exists(paste0(pre, ".pgen"))) {
      pe_plink2(config, c("--pfile", src, "--keep", keep, "--extract", hm3, "--exclude", "bed1", lrld, "--maf", "0.05", "--geno", "0.02", "--hwe", "1e-6", "--hard-call-threshold", "0.1",
                          "--indep-pairwise", "1000kb", "1", "0.1", "--out", pre), "benchmarks", paste0(pre, ".prune.log"), expect = paste0(pre, ".prune.in"))
      pe_plink2(config, c("--pfile", src, "--keep", keep, "--extract", paste0(pre, ".prune.in"), "--hard-call-threshold", "0.1", "--make-pgen", "erase-dosage", "--out", pre),
                "benchmarks", paste0(pre, ".make.log"), expect = paste0(pre, ".pgen"))
    }
    pre }))
  ml <- file.path(work, paste0(tag, "_merge.txt")); writeLines(parts, ml)
  pe_plink2(config, c("--pmerge-list", ml, "pfile", "--make-pgen", "--out", out), "benchmarks", paste0(out, ".merge.log"), expect = paste0(out, ".pgen")); out
}

# All models of one group. d: outcomes with covariates and standardised scores (columns named by prs_id); prim: primary prs_id per source.
# Participants of one group, aggregates only: a count of 1 to 9 is written <10, with no percentage from which it could be recovered.
bm_characteristics <- function(d, group) {
  n <- nrow(d); cnt <- function(k) if (k >= 1 && k <= 9) "<10" else sprintf("%s (%.1f%%)", format(k, big.mark = ","), 100 * k / n)
  q <- function(x) sprintf("%.1f (%.1f to %.1f)", stats::median(x), stats::quantile(x, .25), stats::quantile(x, .75))
  data.table(group = group, participants = if (n >= 1 && n <= 9) "<10" else format(n, big.mark = ","), age_mean_sd = sprintf("%.1f (%.1f)", mean(d$age), stats::sd(d$age)),
             women = cnt(sum(d$sex == 0L)), follow_up_years_median_iqr = q(d$fu_years), deaths = cnt(sum(d$death)), causes_mean_sd = sprintf("%.2f (%.2f)", mean(d$n_causes), stats::sd(d$n_causes)),
             at_least_one_cause = cnt(sum(d$n_causes > 0)), hospital_dates_median_iqr = q(d$n_hes_dates))
}

# C+T: per source, the threshold with the largest likelihood-ratio statistic for the count of causes in the European tuning set.
bm_ct_select <- function(d, sets, X, me) {
  x <- rbindlist(lapply(Filter(function(s) s$method == "ct" && s$prs_id %in% names(d), sets), function(s)
    cbind(data.table(source = s$name, threshold = s$threshold, prs_id = s$prs_id), fit_count(d$n_causes, d[[s$prs_id]], X, me)[, .(n_tuning = n, lr_chisq_tuning = lr_chisq)])))
  if (!nrow(x)) return(x); x[is.finite(lr_chisq_tuning), .SD[which.max(lr_chisq_tuning)], by = source]
}

# South Asian and Black participants pooled: fixed-effect inverse-variance meta-analysis of the two groups' log estimates, with Cochran's Q.
bm_pool <- function(x, by = c("source", "outcome"), groups = c("SouthAsian", "Black")) {
  k <- function(g) x[group == g & is.finite(estimate) & is.finite(se), c(by, "estimate", "se"), with = FALSE]
  m <- merge(k(groups[1]), k(groups[2]), by = by, suffixes = c("_1", "_2")); if (!nrow(m)) return(NULL)
  cbind(m[, by, with = FALSE], ivw_meta(m$estimate_1, m$se_1, m$estimate_2, m$se_2))[, `:=`(effect = exp(estimate), ci_low = exp(estimate - 1.96 * se), ci_high = exp(estimate + 1.96 * se))][]
}

bm_group <- function(g, d, rec, causes, prim, sets, bc, sib = NULL, factors = list(), ct = NULL) {
  pcs <- grep("^PC[0-9]+$", names(d), value = TRUE); X <- as.data.frame(d[, c("age", "age2", "sex", pcs), with = FALSE]); Xc <- X[, c("sex", pcs), drop = FALSE]
  me <- as.integer(bc$min_events %||% 20L); ours <- prim[["ARD"]]; comps <- prim[names(prim) %in% vapply(Filter(function(s) s$kind == "comparator", sets), `[[`, "", "name")]
  lab <- function(x, ...) cbind(data.table(group = g, ...), x)
  b1 <- rbindlist(lapply(names(prim), function(n) { z <- d[[prim[[n]]]]
    rbind(lab(fit_count(d$n_causes, z, X, me), source = n, outcome = "causes"), lab(fit_cox_age(d$age, d$age_exit_death, d$death, z, Xc, me), source = n, outcome = "death"),
          lab(fit_count(d$injury_count, z, X, me), source = n, outcome = "injuries (negative control)")) }))
  joint <- function(outcome) rbindlist(lapply(names(comps), function(n) { a <- d[[ours]]; b <- d[[comps[[n]]]]
    j <- switch(outcome, causes = bm_joint("count", a, b, X, y = d$n_causes, min_events = me), death = bm_joint("cox", a, b, Xc, entry = d$age, exit = d$age_exit_death, event = d$death, min_events = me),
                systems = bm_joint("count", a, b, X, y = d$n_systems, min_events = me), new_causes = bm_joint("count", a, b, X, y = d$n_new_causes, offset = log(d$fu_years), min_events = me))
    lab(j, comparator = n, outcome = outcome) }))
  b1j <- rbind(joint("causes"), joint("death"))
  methods <- rbindlist(lapply(sets, function(s) if (s$prs_id %in% names(d)) lab(fit_count(d$n_causes, d[[s$prs_id]], X, me), prs_id = s$prs_id, source = s$name, method = s$method, threshold = s$threshold)))
  if (nrow(methods)) methods[, selected_in_tuning := method == "ct" & prs_id %in% ct$prs_id]
  Xh <- cbind(X, log_hospital_dates = log1p(d$n_hes_dates))           # robustness: hospital contact
  own <- rbindlist(lapply(intersect(names(factors), names(prim)), function(f) { y <- d[[paste0("own_", f)]]; o <- sprintf("own diseases (%d)", length(factors[[f]]))
    rbind(lab(fit_count(y, d[[prim[[f]]]], X, me), source = f, outcome = o, adjustment = "primary"), lab(fit_count(y, d[[prim[[f]]]], Xh, me), source = f, outcome = o, adjustment = "hospital contact")) }))
  contact <- rbindlist(lapply(names(prim), function(n) lab(fit_count(d$n_causes, d[[prim[[n]]]], Xh, me), source = n, outcome = "causes", adjustment = "hospital contact")))
  dec <- rbindlist(lapply(names(prim), function(n) lab(decile_table(d[[prim[[n]]]], d$n_causes), source = n, outcome = "causes")))
  sx <- bc$sex_specific_causes; per <- rbindlist(lapply(seq_len(nrow(causes)), function(i) { k <- causes[i]; so <- if (k$cause %in% sx$male) 1L else if (k$cause %in% sx$female) 0L else NA_integer_
    inc <- bm_incident(d, rec, k$cause_id, so); Xi <- as.data.frame(inc[, c(if (is.na(so)) "sex", pcs), with = FALSE])
    rbindlist(lapply(names(prim), function(n) lab(fit_cox_age(inc$age, inc$exit, inc$event, inc[[prim[[n]]]], Xi, me), source = n, cause_id = k$cause_id, cause = k$cause, role = k$role))) }))
  sets_of <- list(`all 58` = causes$role, `not in the model (39)` = causes$role[causes$role != "in the model"], `analysed, not in the model (22)` = "analysed, not in the model", `never in discovery (17)` = "never in discovery")
  b2 <- rbindlist(lapply(names(prim), function(n) rbindlist(lapply(names(sets_of), function(k) lab(bm_breadth(per[source == n & role %in% sets_of[[k]]], as.integer(bc$n_boot %||% 2000L), as.integer(bc$seed)), source = n, causes_set = k)))))
  b3 <- rbindlist(lapply(names(prim), function(n) { z <- d[[prim[[n]]]]
    rbind(lab(fit_count(d$n_systems, z, X, me), source = n, outcome = "organ systems"), lab(fit_count(d$n_new_causes, z, X, me, offset = log(d$fu_years)), source = n, outcome = "new causes per year")) }))
  b3j <- rbind(joint("systems"), joint("new_causes"))
  b6 <- if (!is.null(sib) && nrow(sib)) rbindlist(lapply(names(prim), function(n) { s <- copy(sib); s[, z := s[[prim[[n]]]]]
    rbind(lab(bm_siblings(s, "n_causes", "z"), source = n, outcome = "causes"), lab(bm_siblings(s, "death", "z"), source = n, outcome = "death (linear)")) }))
  list(b1 = b1, b1_joint = b1j, b1_methods = methods, b1_own = own, b1_contact = contact, b1_deciles = dec, b2_per_cause = per, b2_breadth = b2, b3 = b3, b3_joint = b3j, b6 = b6)
}

run_benchmarks <- function(config, sex) {
  stage <- "benchmarks"; bc <- config$benchmarks; refs <- config$refs; cfg <- config$prs_eval; out_dir <- stage_dir(config, sex, stage); work <- file.path(out_dir, "work")
  dir.create(work, recursive = TRUE, showWarnings = FALSE); log_info(stage, sprintf("=== Benchmarks in UK Biobank: %s ===", sex))
  frozen <- "nonukb/checks/frozen_scores.sha256"            # committed at the freeze; runs use a snapshot of the committed code
  if (!file.exists(frozen)) log_fatal(stage, "the score weights are not frozen (nonukb/checks/frozen_scores.sha256 missing): UK Biobank may not be read yet")
  map <- fread("nonukb/map_draft/ukb_outcome_map.tsv", colClasses = "character")[, .(code, unit_id = cause_id)]; causes <- fread("nonukb/map_draft/ukb_outcome_causes.tsv", colClasses = list(character = "cause_id"))
  c19 <- build_coding19(refs$ukb_codings_csv)$code; ph <- bm_read_extract(refs$ukb_pheno_extract)
  rec <- bm_cause_records(ph, map, c19, censor = cfg$censor); outc <- bm_outcomes(ph, rec, causes, censor = cfg$censor, injury_chapters = unlist(cfg$injury_chapters %||% "S"))
  spec <- readRDS(file.path(config$paths$output_dir, sex, "cfa", "model_spec.rds")); factors <- c(setNames(list(spec$general_traits), spec$general_name), spec$domains)
  imap <- fread("nonukb/map_draft/ukb_indicator_map.tsv", colClasses = "character")[, .(code, unit_id = cause_id)]
  outc <- bm_own_counts(outc, bm_cause_records(ph, imap, c19, censor = cfg$censor), factors)          # each factor's own diseases, as defined in discovery
  sets <- pe_load_weight_sets(config, sex, cfg); target <- pe_target_variants(config, out_dir); covt <- pe_build_score_matrix(sets, target, out_dir)
  v <- function(dir) fread(file.path(dir, "UKB_chr22.pvar"), skip = "#CHROM", select = 3)[[1]]                 # one score matrix serves both genotype sets
  if (!identical(v(refs$ukb_pgen_dir), v(refs$ukb_asian_black_pgen_dir))) log_fatal(stage, "the European and the South Asian/Black PGEN have different variants")
  prim <- setNames(paste0(unique(vapply(sets, `[[`, "", "name")), "__", bc$primary_method), unique(vapply(sets, `[[`, "", "name"))); prim <- prim[prim %in% covt$prs_id]
  eu <- bm_europeans(ph, fread(file.path(refs$ukb_pgen_dir, "UKB_chr22.psam"), colClasses = "character")[[2]], as.integer(bc$seed), bc$tuning_share)
  pr <- bm_pruned(config, c(eu$test, eu$tuning, eu$relatives), work, "eur")
  pca <- file.path(work, "eur_pca"); if (!file.exists(paste0(pca, ".eigenvec"))) pe_plink2(config, c("--pfile", pr, "--keep", .pe_write_keep(c(eu$test, eu$tuning), file.path(work, "eur_unrel.txt")), "--pca", "approx", "10", "--out", pca), stage, paste0(pca, ".log"), expect = paste0(pca, ".eigenvec"))
  kin <- file.path(work, "eur_king"); if (!file.exists(paste0(kin, ".kin0"))) pe_plink2(config, c("--pfile", pr, "--keep", .pe_write_keep(eu$relatives, file.path(work, "eur_rel.txt")), "--make-king-table", "--king-table-filter", "0.177", "--out", kin), stage, paste0(kin, ".log"), expect = paste0(kin, ".kin0"))
  k0 <- fread(paste0(kin, ".kin0"), colClasses = list(character = c("IID1", "IID2"))); setnames(k0, c("IID1", "IID2"), c("ID1", "ID2")); pairs <- bm_sibling_pairs(k0, as.integer(bc$seed))
  raw_eu <- pe_score(config, out_dir, unique(c(eu$test, pairs$eid)), nrow(covt), pgen = refs$ukb_pgen_dir, sub = "scores_europeans")
  ev <- fread(paste0(pca, ".eigenvec"), colClasses = list(character = 1:2)); pcs_eu <- data.table(eid = ev[[2]], ev[, -(1:2)]); setnames(pcs_eu, -1, paste0("PC", seq_len(ncol(pcs_eu) - 1)))
  zs <- function(raw, ids, ref_ids = ids) { r <- raw[eid %in% ids]; for (p in setdiff(names(r), "eid")) { m <- mean(raw[eid %in% ref_ids][[p]]); v <- stats::sd(raw[eid %in% ref_ids][[p]]); set(r, j = p, value = (r[[p]] - m) / v) }; r }
  d_eu <- merge(merge(outc[eid %in% eu$test], pcs_eu, by = "eid"), zs(raw_eu, eu$test), by = "eid")
  sib <- merge(merge(outc[eid %in% pairs$eid], pairs, by = "eid"), zs(raw_eu, pairs$eid, eu$test), by = "eid")
  raw_tun <- pe_score(config, out_dir, eu$tuning, nrow(covt), pgen = refs$ukb_pgen_dir, sub = "scores_tuning")              # the 20% kept for tuning: C+T threshold
  d_tun <- merge(merge(outc[eid %in% eu$tuning], pcs_eu, by = "eid"), zs(raw_tun, eu$tuning), by = "eid"); pcs <- grep("^PC[0-9]+$", names(d_tun), value = TRUE)
  ct <- bm_ct_select(d_tun, sets, as.data.frame(d_tun[, c("age", "age2", "sex", pcs), with = FALSE]), as.integer(bc$min_events %||% 20L)); fwrite(ct, file.path(out_dir, "ct_selected.tsv"), sep = "\t")
  qc <- pe_sample_qc(config, ph, out_dir); raw_ab <- pe_score(config, out_dir, unique(unlist(lapply(qc, `[[`, "keep"))), nrow(covt), sub = "scores_asian_black")
  groups <- c(list(Europeans = list(d = d_eu, sib = sib)), lapply(qc, function(q) list(d = merge(merge(outc[eid %in% q$keep], q$pcs, by = "eid"), zs(raw_ab, q$keep), by = "eid"), sib = NULL)))
  res <- lapply(names(groups), function(g) { log_info(stage, sprintf("%s: %d participants", g, nrow(groups[[g]]$d))); bm_group(g, groups[[g]]$d, rec, causes, as.list(prim), sets, bc, groups[[g]]$sib, factors, ct) })
  for (k in names(res[[1]])) fwrite(rbindlist(lapply(res, `[[`, k), fill = TRUE), file.path(out_dir, paste0(k, ".tsv")), sep = "\t")
  tab <- function(k) rbindlist(lapply(res, `[[`, k), fill = TRUE)
  fwrite(rbindlist(list(b1 = bm_pool(tab("b1")), b1_own = bm_pool(tab("b1_own"), c("source", "outcome", "adjustment")), b3 = bm_pool(tab("b3"))), idcol = "table", fill = TRUE),
         file.path(out_dir, "pooled_south_asian_black.tsv"), sep = "\t")
  fwrite(rbindlist(c(list(bm_characteristics(d_eu, "Europeans, test"), bm_characteristics(d_tun, "Europeans, tuning")), if (nrow(sib)) list(bm_characteristics(sib, "Europeans, sibling pairs")),
                     lapply(names(qc), function(g) bm_characteristics(groups[[g]]$d, g)))), file.path(out_dir, "characteristics.tsv"), sep = "\t")
  jsonlite::write_json(c(list(europeans = eu$steps, sibling_pairs = nrow(pairs) / 2), lapply(qc, `[[`, "steps")), file.path(out_dir, "samples.json"), auto_unbox = TRUE, pretty = TRUE)
  write_stage_manifest(stage, sex, config, list.files(out_dir, pattern = "\\.tsv$|\\.json$", full.names = TRUE)); invisible(res)
}
