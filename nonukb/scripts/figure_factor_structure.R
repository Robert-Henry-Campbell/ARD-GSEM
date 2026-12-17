#!/usr/bin/env Rscript
# Figure factor_structure: the locked bifactor model as a path diagram, with standardized loadings from the full genome. Reads the pipeline's
# output and decides nothing. Before drawing it checks that the paths are exactly the model's, that each disease's standardized loadings and
# residual variance sum to 1, and that the numbers equal those of the loadings figure.
#   Rscript nonukb/scripts/figure_factor_structure.R <config> <folder for the figure>
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source("R/utils.R"); source("~/.claude/skills/nature-analysis/scripts/nature_theme.R"); nature_set_defaults()
a <- commandArgs(TRUE); cfg <- read_config(a[1]); out <- function(...) file.path(cfg$paths$output_dir, "bothsex_meta", ...)
lab <- fread("nonukb/map_draft/disease_labels.tsv"); name <- function(x) lab$label[match(x, lab$finngen_endpoint)]
spec <- readRDS(out("cfa/model_spec.rds")); r <- as.data.table(readRDS(out("cfa/model_locked_full.rds"))$results); fit <- fread(out("cfa/model_locked_full_fit.csv"))
L <- r[op == "=~", .(factor = lhs, trait = rhs, loading = as.numeric(STD_All), se = as.numeric(STD_Genotype_SE))]
U <- r[op == "~~" & lhs == rhs & lhs %in% spec$general_traits, .(trait = lhs, residual = as.numeric(STD_All))]

# --- checks
want <- rbind(data.table(factor = spec$general_name, trait = spec$general_traits), rbindlist(lapply(names(spec$domains), function(d) data.table(factor = d, trait = spec$domains[[d]]))))
stopifnot(spec$model_type == "bifactor", nrow(fsetdiff(L[, .(factor, trait)], want)) == 0L, nrow(fsetdiff(want, L[, .(factor, trait)])) == 0L, !anyNA(name(spec$general_traits)),
          nrow(U) == length(spec$general_traits), all(L$loading > 0))
tot <- merge(L[, .(s = sum(loading^2)), by = trait], U, by = "trait")[, s + residual]; stopifnot(all(abs(tot - 1) < 0.005))
old <- file.path(a[2], "factor_loadings.data.csv")
if (file.exists(old)) { o <- fread(old); m <- merge(L[, .(Factor = factor_label(cfg, factor), disease = name(trait), loading)], o[, .(Factor = factor, disease, l2 = loading)], by = c("Factor", "disease"))
  stopifnot(nrow(m) == nrow(L), max(abs(m$loading - m$l2)) < 1e-9) }

# --- layout (millimetres): factors as ellipses, diseases as boxes; domains ordered so that shared diseases sit between their two domains
W <- 183; H <- 128; pitch <- 6.2; bh <- 4.4; x0 <- 64; x1 <- 119; dom_order <- c("F2", "F1", "F3", "F4")
fac_col <- c(setNames("#000000", spec$general_name), setNames(c("#0072B2", "#D55E00", "#009E73", "#E69F00"), c("F1", "F2", "F3", "F4")))
key <- vapply(spec$general_traits, function(t) { d <- names(spec$domains)[vapply(spec$domains, function(x) t %in% x, NA)]; if (length(d)) mean(match(d, dom_order)) else 99 }, 0)
gl <- L[factor == spec$general_name][match(spec$general_traits, trait), loading]
D <- data.table(trait = spec$general_traits, k = key, gl = gl)[order(k, -gl)][, `:=`(row = .I, disease = name(trait))][, y := H - 6 - (row - 1) * pitch]
E <- rbind(data.table(factor = spec$general_name, cx = 17, cy = mean(D$y), a = 14, b = 7),
           rbindlist(lapply(dom_order, function(d) data.table(factor = d, cx = 165, cy = mean(D[trait %in% spec$domains[[d]], y]), a = 16.5, b = 8.5))))
stopifnot(all(diff(sort(E[factor != spec$general_name, cy])) > 2 * 8.5 + 2))
P <- merge(L, D[, .(trait, disease, y, row)], by = "trait")[, `:=`(general = factor == spec$general_name)]
P[!(general), off := if (.N > 1) (rank(-E$cy[match(factor, E$factor)]) - (.N + 1) / 2) * -2.4 else 0, by = trait]; P[(general), off := 0]   # two domains: arrows 2.4 mm apart
P[, `:=`(xe = fifelse(general, x0 - 0.2, x1 + 0.2), ye = y + off)][E, on = "factor", `:=`(cx = i.cx, cy = i.cy, ea = i.a, eb = i.b)]
P[, `:=`(dx = xe - cx, dy = ye - cy)][, s := 1 / sqrt((dx / ea)^2 + (dy / eb)^2)][, `:=`(xs = cx + s * dx, ys = cy + s * dy)]
# Each label at the first point along its arrow that clears the labels placed so far and lies at least 5 mm from where its arrow crosses another.
cross <- function(i) { k <- which(!P$general & seq_len(nrow(P)) != i); if (P$general[i]) return(matrix(numeric(), 0, 2))
  r <- lapply(k, function(j) { d1 <- c(P$xe[i] - P$xs[i], P$ye[i] - P$ys[i]); d2 <- c(P$xe[j] - P$xs[j], P$ye[j] - P$ys[j]); den <- d1[1] * d2[2] - d1[2] * d2[1]; if (abs(den) < 1e-9) return(NULL)
    w <- c(P$xs[j] - P$xs[i], P$ys[j] - P$ys[i]); u <- (w[1] * d2[2] - w[2] * d2[1]) / den; v <- (w[1] * d1[2] - w[2] * d1[1]) / den
    if (u > 0 && u < 1 && v > 0 && v < 1) c(P$xs[i] + u * d1[1], P$ys[i] + u * d1[2]) })
  do.call(rbind, c(list(matrix(numeric(), 0, 2)), r)) }
P[, `:=`(xl = NA_real_, yl = NA_real_)]; ok <- function(x, y, X) all(abs(P$xl - x) >= 7 | abs(P$yl - y) >= 3.2, na.rm = TRUE) && all(sqrt((X[, 1] - x)^2 + (X[, 2] - y)^2) >= 5)
for (i in P[, order(!general, row)]) { X <- cross(i)
  for (t in if (P$general[i]) 0.80 else c(0.72, 0.60, 0.84, 0.50, 0.40)) { x <- P$xs[i] + t * (P$xe[i] - P$xs[i]); y <- P$ys[i] + t * (P$ye[i] - P$ys[i]); if (ok(x, y, X)) break }
  if (!ok(x, y, X)) stop("no room for the label of ", P$trait[i], " on ", P$factor[i]); set(P, i, c("xl", "yl"), list(x, y)) }
ell <- E[, .(th = seq(0, 2 * pi, length.out = 181)), by = .(factor, cx, cy, a, b)][, `:=`(x = cx + a * cos(th), y = cy + b * sin(th))]
wrap <- c(setNames("General\nfactor", spec$general_name), F1 = "Cardio-Renal-\nMetabolic", F2 = "Smoking-\nrelated", F3 = "Structural &\nArrhythmic\nCardiac", F4 = "Other")
stopifnot(identical(unname(gsub("\n", " ", sub("-\n", "-", wrap[names(spec$domains)]))), unname(factor_label(cfg, names(spec$domains)))))
ts <- nature_text_size(7)

g <- ggplot() +
  geom_segment(data = P, aes(xs, ys, xend = xe, yend = ye, colour = factor), linewidth = nature_lw(0.5), arrow = arrow(length = unit(1.3, "mm"), angle = 20, type = "closed")) +
  geom_polygon(data = ell, aes(x, y, group = factor, colour = factor), fill = "white", linewidth = nature_lw(0.75)) +
  geom_text(data = E, aes(cx, cy, label = wrap[factor]), size = ts, lineheight = 0.9) +
  geom_rect(data = D, aes(xmin = x0, xmax = x1, ymin = y - bh / 2, ymax = y + bh / 2), fill = "white", colour = "black", linewidth = nature_lw(0.5)) +
  geom_text(data = D, aes((x0 + x1) / 2, y, label = disease), size = ts) +
  geom_label(data = P, aes(xl, yl, label = sprintf("%.2f", loading)), size = ts, linewidth = 0, label.padding = unit(0.25, "mm"), fill = "white") +
  scale_colour_manual(values = fac_col, guide = "none") + coord_fixed(xlim = c(0, W), ylim = c(0, H), expand = FALSE) + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))

data <- rbind(P[order(match(factor, c(spec$general_name, names(spec$domains))), row), .(path = "loading", factor = factor_label(cfg, factor), disease, standardized_estimate = loading, se,
                                                                                         ci95_low = loading - 1.96 * se, ci95_high = loading + 1.96 * se)],
              merge(U, D[, .(trait, disease, row)], by = "trait")[order(row), .(path = "residual variance", factor = "", disease, standardized_estimate = residual, se = NA_real_, ci95_low = NA_real_, ci95_high = NA_real_)])
legend <- paste0("Genetic factor structure of 19 age-related diseases. Path diagram of the locked bifactor model, estimated with Genomic SEM on the full genome from ",
  "European-ancestry GWAS of FinnGen, the Million Veteran Program and All of Us (n = 19 diseases). Ellipses are genetic factors and boxes are diseases; arrows run from ",
  "each factor to the diseases that load on it. Every disease loads on the general factor (black). Seventeen also load on one or two of four domains: Cardio-Renal-Metabolic ",
  "(blue), Smoking-related (vermillion), Structural & Arrhythmic Cardiac (bluish green) and Other (orange). Benign colorectal neoplasm and kidney cancer load on the general ",
  "factor only. Numbers are standardized loadings, the correlation between a disease's genetic liability and the factor. The factors have variance 1 and are uncorrelated ",
  "by design. Residual genetic variances are not drawn; they, and the standard errors and 95% confidence intervals of the loadings, are in the source data. Fit on the full ",
  sprintf("genome: chi-square %s on %d degrees of freedom, comparative fit index %.3f, standardized root mean square residual %.3f.", format(round(fit$chisq), big.mark = ","), fit$df, fit$CFI, fit$SRMR))
save_nature_figure(g, "factor_structure", data = data, legend = legend, width = "double", height_mm = H, dir = a[2], small_counts = "off")
cat("factor_structure:", nrow(L), "loadings,", nrow(D), "diseases; standardized variance sums", sprintf("%.4f to %.4f", min(tot), max(tot)), "\n")
