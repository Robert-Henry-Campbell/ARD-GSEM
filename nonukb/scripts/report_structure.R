#!/usr/bin/env Rscript
# Tables and figures of the factor structure, for results.md (plan section 5.3). Reads the pipeline's output; decides nothing. If no model
# was locked, the tables describe the first attempt (entry at Z >= 4) and the correlation figure shows every disease that entered.
#   Rscript nonukb/scripts/report_structure.R <config> <folder for the figures> > <tables in markdown>
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
for (f in c("utils", "01a_meta", "04_cfa")) source(sprintf("R/%s.R", f)); source("~/.claude/skills/nature-analysis/scripts/nature_theme.R"); nature_set_defaults()
a <- commandArgs(TRUE); cfg <- read_config(a[1]); out <- function(...) file.path(cfg$paths$output_dir, "bothsex_meta", ...)
lab <- fread("nonukb/map_draft/disease_labels.tsv"); name <- function(x) fifelse(x %in% lab$finngen_endpoint, lab$label[match(x, lab$finngen_endpoint)], x)
locked <- file.exists(out("cfa/model_spec.rds")); from <- function(now, first) if (locked) out(now) else out(first)
h2 <- fread(from("ldsc/h2_qc.csv", "cfa/first_attempt_h2_qc.csv")); ld <- readRDS(out("ldsc/ldsc_full.rds")); cand <- readRDS(from("efa/candidate_structures.rds", "cfa/first_attempt_structures.rds")); fits <- fread(out("cfa/fit_comparison.csv")); p3 <- function(p) ifelse(p < .001, sprintf("%.1e", p), sprintf("%.3f", p))
man <- fread(file.path(cfg$paths$manifest_dir, "bothsex_meta_manifest.tsv"))

# --- Table 1: every disease, its heritability and what became of it
h2[, `:=`(neff = man$neff[match(trait, man$phenotype)], intercept = diag(ld$I)[match(trait, colnames(ld$S))])]
h2[, what := fcase(!pass, sub("^out: ", "", outcome), trait %in% cand$broad, if (locked) "in the model" else "in the candidate models", default = "mean genetic correlation 0.10 or less")]
cat("**Table 1. Heritability of the diseases, and which are in the model.**\n\n| Disease | Effective sample size | Heritability (95% CI) | *Z* | LD-score intercept | |\n|---|---|---|---|---|---|\n")
invisible(h2[order(-z), cat(sprintf("| %s | %s | %.3f (%.3f to %.3f) | %.1f | %.3f | %s |\n", name(trait), format(round(neff), big.mark = ",", trim = TRUE), h2, h2 - 1.96 * se, h2 + 1.96 * se, z, intercept, what), sep = "")])

# --- Table 2: the candidate models
cat("\n**Table 2. Candidate models, fitted to the same diseases on the even chromosomes.**\n\n| Model | Entry at *Z* | Diseases | CFI | CFI, noise-corrected | SRMR | χ² | d.f. | Admissible | Chosen |\n|---|---|---|---|---|---|---|---|---|---|\n")
invisible(fits[, cat(sprintf("| %s | %g | %d | %s | %s | %s | %s | %s | %s | %s |\n", c(common = "One factor", correlated = "Correlated factors", hierarchical = "Hierarchical", bifactor = "Bifactor")[model], h2_z_cut, n_indicators,
  fifelse(is.na(CFI), "no valid solution", sprintf("%.3f", CFI)), fifelse(is.na(CFI), "", sprintf("%.3f", CFI_corrected)), fifelse(is.na(SRMR), "", sprintf("%.3f", SRMR)), fifelse(is.na(chisq), "", format(round(chisq), big.mark = ",")), fifelse(is.na(df), "", as.character(df)), fifelse(admissible, "yes", "no"), fifelse(chosen, paste("yes, on", sub("_corrected", ", noise-corrected", chosen_on)), "")), sep = "")])
if (locked) {
# --- Table 3 and figure: standardized loadings of the locked model, full genome
spec <- readRDS(out("cfa/model_spec.rds")); r <- as.data.table(readRDS(out("cfa/model_locked_full.rds"))$results)[op == "=~"]
L <- r[, .(factor = lhs, trait = rhs, loading = as.numeric(STD_All), se = as.numeric(STD_Genotype_SE))][, `:=`(flip = sign(sum(loading))), by = factor][, loading := loading * flip][, `:=`(lo = loading - 1.96 * se, hi = loading + 1.96 * se, p = 2 * pnorm(-abs(loading / se)))]
dom <- rbindlist(lapply(names(spec$domains), function(d) data.table(domain = d, trait = spec$domains[[d]]))); if (!nrow(dom)) dom <- data.table(domain = character(), trait = character()); ord <- data.table(trait = spec$general_traits)[, domain := dom$domain[match(trait, dom$trait)]]
key <- if ("ARD" %in% L$factor) L[factor == "ARD", .(trait, k = loading)] else L[, .(k = max(loading)), by = trait]; ord <- merge(ord, key, by = "trait", all.x = TRUE)[order(domain, -k, na.last = TRUE)]
fac <- c(intersect("ARD", L$factor), setdiff(unique(L$factor), "ARD")); fname <- function(f) factor_label(cfg, f); wrap <- function(x) vapply(gsub("-(?=[A-Z])", "- ", x, perl = TRUE), function(s) gsub("- *\n", "-\n", gsub("-( |$)", "-", paste(strwrap(s, 15), collapse = "\n"))), "")
cat("\n**Table 3. Standardized loadings of the locked model (95% CI), full genome.**\n\n| Disease |", paste(fname(fac), collapse = " | "), "|\n|---|", strrep("---|", length(fac)), "\n", sep = "")
for (t in ord$trait) cat("|", name(t), "|", paste(vapply(fac, function(f) { x <- L[trait == t & factor == f]; if (nrow(x)) sprintf("%.2f (%.2f to %.2f)", x$loading, x$lo, x$hi) else "" }, ""), collapse = " | "), "|\n")
sec <- L[factor == "ARD" & !trait %in% spec$general_traits]; if (nrow(sec)) invisible(sec[, cat(sprintf("| %s (domain) | %.2f (%.2f to %.2f) |\n", fname(trait), loading, lo, hi), sep = "")])

d <- L[trait %in% spec$general_traits][, `:=`(disease = factor(name(trait), levels = rev(name(ord$trait))), Factor = factor(fname(factor), levels = fname(fac)), group = fname(fifelse(is.na(ord$domain[match(trait, ord$trait)]), "none", ord$domain[match(trait, ord$trait)])))]
g <- ggplot(d, aes(loading, disease)) + geom_vline(xintercept = 0, linewidth = nature_lw(.5), colour = "grey60") + geom_pointrange(aes(xmin = lo, xmax = hi), size = .15, linewidth = nature_lw(.75), colour = "#0072B2") +
  facet_grid(cols = vars(Factor), labeller = as_labeller(wrap)) + scale_x_continuous(breaks = c(0, .5, 1), labels = c("0", "0.5", "1")) + labs(x = "Standardized loading", y = NULL) + theme_nature() + theme(strip.background = element_blank(), strip.text = element_text(vjust = 0), panel.spacing = unit(4, "mm"), plot.margin = margin(1, 3, 1, 1, "mm"))
save_nature_figure(g, "factor_loadings", data = d[order(Factor, disease), .(factor = Factor, disease, loading, ci95_low = lo, ci95_high = hi, se, p_two_sided = p)], width = "double", height_mm = min(170, 18 + 4.2 * nrow(ord)), dir = a[2],
  legend = sprintf("Standardized loadings of the diseases on the genetic factors. One column per factor of the locked %s model, estimated on the full genome in European-ancestry participants of FinnGen, the Million Veteran Program and All of Us; n = %d diseases. Points show standardized loadings and error bars 95%% confidence intervals from block-jackknife standard errors. The vertical line marks a loading of zero. Diseases are ordered by domain, then by loading.", c(common = "one-factor", correlated = "correlated-factors", hierarchical = "hierarchical", bifactor = "bifactor")[spec$model_type], nrow(ord)))
} else {
  cat("\nNo model was locked.\n"); in_domain <- unlist(cand$domains, use.names = FALSE); ord <- data.table(trait = c(in_domain, setdiff(cand$broad, in_domain), setdiff(cand$retained, cand$broad)))
}

# --- Figure: genetic correlations between the diseases
cs <- subset_covstruc(ld, ord$trait); R <- genetic_correlations(cs)[, `:=`(p = 2 * pnorm(-abs(rg / se)))]; lv <- name(ord$trait); R[, `:=`(x = match(name(a), lv), y = match(name(b), lv))][, `:=`(i = pmin(x, y), j = pmax(x, y))]
R[, `:=`(disease_1 = factor(lv[i], levels = lv), disease_2 = factor(lv[j], levels = rev(lv)))]; big <- .05 / nrow(R)
g <- ggplot(R, aes(disease_1, disease_2, fill = rg)) + geom_tile(colour = "white", linewidth = nature_lw(.25)) + geom_point(data = R[p < big], aes(shape = sprintf("P < %.1e", big)), size = .25, colour = "black") + scale_shape_manual(values = 16, name = NULL) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", limits = c(-1, 1), oob = scales::squish, name = "Genetic\ncorrelation") + labs(x = NULL, y = NULL) + theme_nature() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5), legend.position = "inside", legend.position.inside = c(.88, .82)) + coord_fixed()
m <- length(cand$broad) + .5; top <- nrow(ord) - length(cand$broad) + .5; if (!locked) g <- g + annotate("segment", x = c(m, .5), xend = m, y = c(.5, top), yend = top, linewidth = nature_lw(.75))
which <- if (locked) "of the model" else "with a heritability Z of at least 4"
order_text <- if (locked) "Diseases are in the order of the loadings figure: by domain, then by loading." else sprintf("Lines separate the %d diseases of the candidate models, ordered by the domains found on the odd chromosomes, from the %d whose mean genetic correlation with the others is 0.10 or less.", length(cand$broad), nrow(ord) - length(cand$broad))
save_nature_figure(g, "genetic_correlations", data = R[order(i, j), .(disease_1, disease_2, genetic_correlation = rg, se, ci95_low = rg - 1.96 * se, ci95_high = rg + 1.96 * se, p_two_sided = p)], width = "double", height_mm = min(170, 45 + 4.4 * nrow(ord)), dir = a[2], small_counts = "off",
  legend = sprintf("Genetic correlations between the diseases %s. Each square is the genetic correlation between two diseases by LD-score regression, from -1 (blue) through 0 (white) to 1 (vermillion); values beyond 1 are drawn at 1. Black dots mark correlations that differ from zero at P < %.1e (two-sided Wald test; Bonferroni correction for %d pairs). Each disease is a meta-analysis of European-ancestry participants of FinnGen, the Million Veteran Program and All of Us; n = %d diseases. %s", which, big, nrow(R), nrow(ord), order_text))
say <- function(r, what) invisible(r[, cat(sprintf("\nGenetic correlations between the %s: median %.2f (interquartile range %.2f to %.2f); %d of %d differ from zero at P < %.1e.\n", what, median(rg), quantile(rg, .25), quantile(rg, .75), sum(p < big), .N, big))])
say(R, sprintf("%d diseases %s", nrow(ord), which)); if (!locked) say(R[a %in% cand$broad & b %in% cand$broad], sprintf("%d diseases of the candidate models", length(cand$broad)))
