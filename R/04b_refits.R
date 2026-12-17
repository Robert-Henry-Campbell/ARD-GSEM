# Refits of the frozen model (plan section 5.3): in FinnGen alone and in MVP alone, which are consistency checks and not replications,
# and under the sensitivity analyses. They share participants with discovery, and none can change the model.

# fg, mvp: that cohort alone (not All of Us, where 13 of 40 GWAS reach h2 Z 4). close: only phenotype matches with overlap >= 0.8.
# ready_made: FinnGen's published meta-analysis with MVP's European, African and Hispanic groups, in place of our FinnGen and MVP, for
# the diseases FinnGen paired itself. mvp_r2: MVP variants with imputation r2 >= 0.9 only.
REFIT_DATA <- c("fg", "mvp", "close", "ready_made", "mvp_r2")
# Diseases a reviewer may not accept as chronic diseases of ageing: intestinal obstruction, psoriasis, kidney stones, thyroid cancer. Agreed
# with Robert on 16 Dec 2026, before any model was seen, together with pressure ulcer, which has since left the list under the exposure rule.
CONTESTED <- c("K11_ILEUS", "L12_PSORIASIS", "N14_CALCUKIDUR", "C3_THYROID_GLAND_EXALLC")

# One disease's HapMap3 variants with every cohort side by side, so that each version of its GWAS is built from one small table.
# r: a row of candidate_cohorts.tsv; pair: FinnGen's row for its MVP pair (group sizes), or NULL where our pair is not FinnGen's.
hm3_table <- function(r, root, snps, left_out, pair = NULL) {
  x <- read_disease(r, root, left_out[finngen_endpoint == r$finngen_endpoint, cohort]); x$fg[, SNP := sub(",.*", "", rsid)]; i <- which(x$fg$SNP %in% snps)
  t <- x$fg[i, .(SNP, A1 = ALT, A2 = REF, fg_beta = beta, fg_se = se, fg_af = af_alt)]; counts <- x$counts
  for (co in names(x$others)) t[, paste0(co, c("_beta", "_se", "_af")) := x$others[[co]][match(i, row), .(beta, se, af_alt)]]
  if (!is.null(x$others$mvp)) {
    q <- read_gz(file.path(root, "data/mvp_aligned", sprintf("%s.Phe_%s.GIA.tsv.gz", r$finngen_endpoint, gsub(".", "_", r$mvp_phecode, fixed = TRUE))), "MVP_EUR_r2")[[1]]
    t[, mvp_r2 := q[match(i, x$others$mvp$row)]]
  }
  col <- paste0("leave_ukbb_inv_var_meta_", c("beta", "sebeta")); f <- file.path(root, "data/slim", paste0(r$finngen_endpoint, ".all.tsv.gz"))
  if (!is.null(pair) && all(col %in% names(fread(cmd = paste("zcat", shQuote(f), "2>/dev/null | head -n 2"))))) {
    t[, c("ready_made_beta", "ready_made_se") := read_gz(f, col)[i]][, ready_made_af := fg_af]
    g <- c("fg", "MVP_EUR", "MVP_AFR", "MVP_AMR"); n <- lapply(g, function(p) as.numeric(unlist(pair[, paste0(p, c("_n_cases", "_n_controls")), with = FALSE])))
    counts$ready_made <- n[vapply(n, function(v) all(is.finite(v)), NA)]          # a list of groups: each has its own effective sample size
  }
  list(snps = t, counts = counts)
}

# A disease's GWAS in one version of the data: table for GenomicSEM::munge, effective sample size, case fraction. NULL if it has none there.
refit_gwas <- function(x, r, data) {
  has <- setdiff(names(x$counts), "ready_made"); good <- function(v) isTRUE(suppressWarnings(as.numeric(v)) >= 0.795)
  use <- switch(data, fg = , mvp = intersect(data, has), close = intersect(c("fg", if (good(r$mvp_overlap)) "mvp", if (good(r$allofus_overlap)) "aou"), has),
                ready_made = if (is.null(x$counts$ready_made)) has else c("ready_made", intersect("aou", has)), mvp_r2 = has)
  if (!length(use)) return(NULL)
  t <- copy(x$snps); if (data == "mvp_r2" && "mvp" %in% use) t[!(mvp_r2 %in% mvp_r2[which(mvp_r2 >= 0.9)]), c("mvp_beta", "mvp_se") := NA_real_]
  groups <- unlist(lapply(x$counts[use], function(n) if (is.list(n)) n else list(n)), recursive = FALSE); tot <- vapply(x$counts[use], function(n) sum(unlist(n)), 0)
  m <- ivw_meta(as.matrix(t[, paste0(use, "_beta"), with = FALSE]), as.matrix(t[, paste0(use, "_se"), with = FALSE])); af <- suppressMessages(nweighted_meta_af(as.matrix(t[, paste0(use, "_af"), with = FALSE]), tot))
  list(gwas = cbind(t[, .(SNP, A1, A2)], m[, .(effect = beta, SE = se, P = pval)], MAF = pmin(af, 1 - af))[is.finite(effect)],
       neff = sum(vapply(groups, function(n) compute_neff(n[1], n[2]), 0)), K = sum(vapply(groups, `[`, 0, 1)) / sum(unlist(groups)))
}

# GenomicSEM::ldsc with a set number of jackknife blocks. Above 18 traits it takes the number from theirs: 211 for 19 diseases against 991 in the
# main regression, too few for the 190 entries, so that the CFI of a refit could not be compared with the main model's.
ldsc_with_blocks <- function(n) {
  f <- GenomicSEM::ldsc; i <- which(vapply(as.list(body(f)), function(x) is.call(x) && identical(x[[1]], as.name("if")) && identical(deparse(x[[2]]), "n.traits > 18"), NA))
  stopifnot(length(i) == 1L); body(f)[[i]] <- bquote(n.blocks <- .(as.integer(n))); f
}

# Refit the frozen structure to another covariance matrix, with the indicators it has. One row: fit, and how the standardized loadings
# compare with the frozen ones. A domain needs three of its diseases (two where domains correlate).
refit_frozen <- function(ld, spec, frozen, estimation = "DWLS") {
  ind <- intersect(spec$general_traits, colnames(ld$S)[diag(ld$S) > 0]); dom <- lapply(spec$domains, intersect, ind)
  dom <- dom[lengths(dom) >= (if (spec$model_type == "bifactor") 3L else 2L)]; if (spec$model_type %in% c("correlated", "hierarchical")) ind <- intersect(ind, unlist(dom))
  fit <- fit_usermodel(subset_covstruc(ld, ind), build_candidate_model(spec$model_type, ind, dom, dom), estimation)
  std <- function(x) as.data.table(x$results)[op == "=~", .(factor = lhs, trait = rhs, loading = as.numeric(STD_All))]
  row <- fit_row(fit, spec$model_type, ind)[, n_indicators := length(ind)]
  if (!row$converged) return(list(fit = row, loadings = NULL, model = NULL))
  l <- merge(std(frozen), std(fit), by = c("factor", "trait"), suffixes = c("", "_refit"))[, loading_refit := loading_refit * sign(sum(loading * loading_refit)), by = factor]
  g <- if (spec$general_name %in% l$factor) l[factor == spec$general_name] else l
  row[, `:=`(loading_r = cor(g$loading, g$loading_refit), loading_mean_abs_diff = mean(abs(g$loading - g$loading_refit)), loading_largest_diff = max(abs(g$loading - g$loading_refit)))]
  list(fit = row, loadings = l, model = fit)
}
