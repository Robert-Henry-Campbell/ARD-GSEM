# Models of the benchmarks (plan 9.5). Scores are standardised within group; effects are per standard deviation.

# Ours against a comparator in one model, both directions: does each add to the other? type "count" (negative binomial) or "cox" (age scale).
bm_joint <- function(type, ours, comp, X, y = NULL, entry = NULL, exit = NULL, event = NULL, offset = NULL, min_events = 20L) {
  one <- function(a, b) { Xb <- cbind(X, other_score = b)
    if (type == "count") fit_count(y, a, Xb, min_events, offset = offset) else fit_cox_age(entry, exit, event, a, Xb, min_events) }
  rbind(cbind(direction = "ours given comparator", one(ours, comp)), cbind(direction = "comparator given ours", one(comp, ours)))
}

# Breadth (B2) from per-cause results of one score (columns cause_id, role, estimate = log hazard ratio, p): causes predicted in the risk
# direction at FDR 5% across the causes given, and the median hazard ratio with a 95% interval from resampling the causes.
bm_breadth <- function(res, n_boot = 2000L, seed = 20261217L) {
  r <- res[is.finite(estimate) & is.finite(p)]; if (!nrow(r)) return(data.table(causes = 0L, predicted = NA_integer_, median_hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_))
  q <- stats::p.adjust(r$p, "BH"); set.seed(seed); b <- replicate(n_boot, stats::median(sample(r$estimate, replace = TRUE)))
  data.table(causes = nrow(r), predicted = sum(q < 0.05 & r$estimate > 0), median_hr = exp(stats::median(r$estimate)),
             ci_low = exp(stats::quantile(b, 0.025, names = FALSE)), ci_high = exp(stats::quantile(b, 0.975, names = FALSE)))
}

# Full-sibling pairs from a KING table (ID1, ID2, KINSHIP, IBS0): first-degree kinship with IBS0 above the parent-offspring level; one pair per
# family (connected set of siblings), chosen at random.
bm_sibling_pairs <- function(king, seed = 20261217L, kin = c(0.177, 0.354), ibs0_min = 0.0012) {
  p <- king[KINSHIP > kin[1] & KINSHIP <= kin[2] & IBS0 > ibs0_min, .(a = as.character(ID1), b = as.character(ID2))]
  if (!nrow(p)) return(data.table(pair_id = integer(), eid = character()))
  ids <- unique(c(p$a, p$b)); root <- setNames(ids, ids); find <- function(x) { while (root[[x]] != x) x <- root[[x]]; x }
  for (i in seq_len(nrow(p))) { ra <- find(p$a[i]); rb <- find(p$b[i]); if (ra != rb) root[[rb]] <- ra }
  p[, fam := vapply(a, find, "")]; set.seed(seed); p <- p[sample(.N)][!duplicated(fam)]
  data.table(pair_id = rep(seq_len(nrow(p)), each = 2), eid = as.vector(rbind(p$a, p$b)))
}

# Within siblings (B6): effect of the score with a fixed effect per pair (within) and without (population), in the same people; linear models.
bm_siblings <- function(d, y, score, covs = c("age", "age2", "sex")) {
  f <- function(extra) { m <- stats::lm(stats::as.formula(paste(y, "~", score, "+", paste(c(covs, extra), collapse = " + "))), data = d)
    cf <- summary(m)$coefficients[score, ]; data.table(estimate = cf[[1]], se = cf[[2]], p = cf[[4]]) }
  rbind(cbind(model = "within pairs", n_pairs = uniqueN(d$pair_id), f("factor(pair_id)")), cbind(model = "population (same people)", n_pairs = uniqueN(d$pair_id), f(character(0))))
}
