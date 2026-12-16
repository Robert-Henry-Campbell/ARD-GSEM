#!/usr/bin/env Rscript
# Tables and figure of the factor GWAS, for results.md (plan sections 5.4 and 5.5). Reads the pipeline's output; decides nothing.
#   Rscript nonukb/scripts/report_gwas.R <config> <folder for the figure and the list of loci> > <tables in markdown>
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
for (f in c("utils", "15_postgwas_common")) source(sprintf("R/%s.R", f)); source("~/.claude/skills/nature-analysis/scripts/nature_theme.R"); nature_set_defaults()
a <- commandArgs(TRUE); cfg <- read_config(a[1]); sex <- "bothsex_meta"; out <- function(...) file.path(cfg$paths$output_dir, sex, ...); count <- function(x) format(x, big.mark = ",", trim = TRUE)
fac <- postgwas_factors(cfg); name <- function(f) fifelse(f == "ARD", "General factor", sub("^F", "Domain ", f)); p_text <- function(lp) { e <- ceiling(lp); fifelse(lp < 3, sprintf("%.3f", 10^-lp), sprintf("%.1f × 10<sup>−%d</sup>", 10^(e - lp), e)) }

# --- Table 4: one row per factor
qc <- fread(out("qc_filters/qc_summary.csv")); ld <- fread(out("factor_ldsc/summary.csv"))[tier == "full"]; s <- fread(out("loci/loci_summary.csv")); reg <- fread(out("loci/regions.tsv"))
t4 <- merge(merge(qc, ld[, .(factor, intercept, intercept_se, h2_z)], by = "factor"), s[, .(factor, n_loci, n_heterogeneous, n_unique)], by = "factor", all.x = TRUE)[match(fac, factor)]
cat("**Table 4. Factor GWAS.**\n\n| Factor | Variants | Mean χ² | LD-score intercept (s.e.) | Loci at *P* < 5 × 10<sup>−8</sup> | of which heterogeneous (*Q*<sub>SNP</sub>) | of which not significant for any disease in the factor |\n|---|---|---|---|---|---|---|\n")
invisible(t4[, cat(sprintf("| %s | %s | %.2f | %.3f (%.3f) | %s | %s | %s |\n", name(factor), count(n_full), mean_chisq_full, intercept, intercept_se, fcoalesce(n_loci, 0L), fcoalesce(n_heterogeneous, 0L), fcoalesce(n_unique, 0L)), sep = "")])

# --- Table 5: the strongest loci of each factor whose lead passes the Q_SNP filter; every locus goes to a file
gene <- fread(out("annotate/lead_nearest_genes.tsv"))[, .(region_id, nearest_gene = nearest_tss_gene)]; reg <- merge(reg, gene, by = "region_id", all.x = TRUE)[order(match(factor, fac), chr, start)]
fwrite(reg[, .(factor = name(factor), chromosome = chr, start, end, lead_variant = lead_snp, position_GRCh37 = lead_bp, nearest_gene, effect = signif(lead_beta, 4), se = signif(lead_se, 4), minus_log10_p = round(lead_log10p, 2),
  minus_log10_p_qsnp = round(lead_q_log10p, 2), heterogeneous, not_significant_for_any_disease = unique, mhc)], file.path(a[2], "factor_loci.csv"))
cat("\n**Table 5. The five strongest loci of each factor without heterogeneity.**\n\n| Factor | Lead variant | Position (GRCh37) | Nearest gene | Effect per allele, s.d. of the factor (95% CI) | *P* | *P*, *Q*<sub>SNP</sub> |\n|---|---|---|---|---|---|---|\n")
invisible(reg[heterogeneous == FALSE][order(-lead_log10p), head(.SD, 5), by = factor][order(match(factor, fac))][, cat(sprintf("| %s | %s | %s:%s | *%s* | %.3f (%.3f to %.3f) | %s | %s |\n", name(factor), lead_snp, chr, count(lead_bp),
  nearest_gene, lead_beta, lead_beta - 1.96 * lead_se, lead_beta + 1.96 * lead_se, p_text(lead_log10p), p_text(lead_q_log10p)), sep = "")])

# --- Figure: one Manhattan panel per factor. Points that would print on top of one another are drawn once.
len <- fread(paste0(cfg$refs$hg19_fasta, ".fai"), header = FALSE, select = 1:2)[match(paste0("chr", c(1:22, "X")), V1), as.numeric(V2)]; off <- c(0, cumsum(len)[-23]); total <- sum(len); height <- min(170, 12 + 27 * length(fac)); cells <- c(1500, 8 * (height - 12) / length(fac))
draw <- function(f) {
  d <- load_postgwas(cfg, sex, f, "full", cols = c("SNP", "CHR", "BP", "LOG10P", "pass_qfilter")); clear_postgwas_cache(); top <- max(d$LOG10P); d <- d[order(-LOG10P)][, x := BP + off[CHR]]
  d <- unique(d[, `:=`(i = round(x / total * cells[1]), j = round(LOG10P / top * cells[2]))], by = c("i", "j"))
  d[, .(panel = letters[match(f, fac)], factor = name(f), variant = SNP, chromosome = CHR, position_GRCh37 = BP, minus_log10_p = round(LOG10P, 3), x, shade = fcase(LOG10P > -log10(5e-8) & !pass_qfilter, "Significant, heterogeneous (Q SNP)", LOG10P > -log10(5e-8), "Significant", CHR %% 2 == 1, "odd", default = "even"))]
}
d <- rbindlist(lapply(fac, draw)); colours <- c(odd = "grey55", even = "grey78", Significant = "#0072B2", `Significant, heterogeneous (Q SNP)` = "#D55E00"); ch <- c(1:12, 14, 16, 18, 20, 22, 23)
one <- function(f) ggplot(d[factor == name(f)][order(match(shade, names(colours)))], aes(x, minus_log10_p, colour = shade)) + geom_point(size = .2, shape = 16, show.legend = TRUE) + geom_hline(yintercept = -log10(5e-8), linetype = "dashed", linewidth = nature_lw(.5)) +
  scale_colour_manual(values = colours, breaks = names(colours)[3:4], limits = names(colours), name = NULL, guide = guide_legend(override.aes = list(size = 1.5))) + scale_x_continuous(breaks = (off + len / 2)[ch], labels = c(1:22, "X")[ch], expand = c(.005, 0)) +
  scale_y_continuous(expand = expansion(c(0, .06)), limits = c(0, NA)) + facet_wrap(~factor) + labs(x = if (f == tail(fac, 1)) "Chromosome", y = expression(-log[10]~italic(P))) + theme_nature() + theme(strip.text = element_text(hjust = 0, margin = margin(0, 0, 2, 12)))
g <- wrap_plots(lapply(fac, one), ncol = 1) + plot_layout(guides = "collect") + nature_panel_tags() & theme(legend.position = "bottom")
many <- if (length(fac) > 1) sprintf("%s, %s.", letters[seq_along(fac)], name(fac)) else sprintf("%s.", name(fac))
save_nature_figure(g, "factor_gwas", data = d[, .(panel, factor, variant, chromosome, position_GRCh37, minus_log10_p, shown_as = fifelse(shade %in% c("odd", "even"), "not significant", shade))], width = "double", height_mm = height, dir = a[2], small_counts = "off",
  legend = sprintf("Genome-wide association with the genetic factors. %s Each point is a variant; its height is the two-sided P value (Wald test) of its effect on the factor, on a -log10 scale, against its position in the genome (GRCh37). The dashed line marks genome-wide significance (P = 5 × 10⁻⁸). Blue, significant variants; vermillion, significant variants whose effects on the diseases are not explained by the factor (P < 5 × 10⁻⁸ in the Q SNP test of heterogeneity) or that are in linkage disequilibrium (r² > 0.1 within 1 Mb) with such a variant; light and dark grey, the other variants, by chromosome. Variants whose points would coincide are drawn once. n = %s variants; the diseases are meta-analyses of European-ancestry participants of FinnGen, the Million Veteran Program and All of Us.", paste(many, collapse = " "), count(max(qc$n_full))))
