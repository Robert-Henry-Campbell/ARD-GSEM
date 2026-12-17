#!/usr/bin/env Rscript
# Benchmark B4, first half (plan 9.5): loci without heterogeneity that only the multivariate model finds. A locus qualifies if none of its
# lead variants or their LD partners (r2 > 0.1 within 1 Mb, 1000 Genomes Europeans) is genome-wide significant in any of the factor's
# diseases (the loci stage's `unique`) or in any of the seven comparator GWAS. No UK Biobank data.
#   Rscript nonukb/scripts/benchmark_b4_loci.R <config>   -> output/bothsex_meta/benchmarks/b4_loci.tsv, nonukb/tables/benchmark_b4_loci.csv
suppressPackageStartupMessages(library(data.table)); for (f in c("utils", "15_postgwas_common", "29_prs_external")) source(sprintf("R/%s.R", f))
cfg <- read_config(commandArgs(TRUE)[1]); o <- function(...) file.path(cfg$paths$output_dir, "bothsex_meta", ...); out <- o("benchmarks"); dir.create(file.path(out, "work"), recursive = TRUE, showWarnings = FALSE)
reg <- fread(o("loci/regions.tsv"))[heterogeneous == FALSE & unique == TRUE]; gene <- fread(o("annotate/lead_nearest_genes.tsv"))[, .(region_id, nearest_gene = nearest_tss_gene)]; reg <- merge(reg, gene, by = "region_id", all.x = TRUE)
hits <- rbindlist(lapply(seq_len(nrow(reg)), function(i) data.table(region_id = reg$region_id[i], SNP = strsplit(reg$hits[i], ",")[[1]])))
pos <- rbindlist(lapply(unique(reg$factor), function(f) fread(o(sprintf("loci/%s_independent_hits.tsv", f)), select = c("SNP", "CHR", "BP"))))[!duplicated(SNP)]; hits <- merge(hits, pos, by = "SNP")
pre <- file.path(out, "work", "b4_partners"); invisible(plink_ld_partners(cfg, cfg$refs$ld_1000g_bfile, hits$SNP, 0.1, 1000L, pre, "benchmarks", threads = 4L))
ld <- fread(paste0(pre, ".ld"), select = c("SNP_A", "CHR_B", "BP_B")); setnames(ld, c("SNP", "CHR", "BP"))
tag <- unique(rbind(hits[, .(region_id, CHR, BP)], merge(hits[, .(region_id, SNP)], ld, by = "SNP", allow.cartesian = TRUE)[, .(region_id, CHR, BP)]))
ext <- read_external_manifest(cfg); gws <- list()
for (i in seq_len(nrow(ext))) {
  sp <- as.list(ext[i]); col <- function(nm) { v <- sp[[paste0("col_", nm)]]; if (is.null(v) || is.na(v) || !nzchar(v)) NULL else v }; sep <- switch(sp$sep, tab = "\t", comma = ",", space = " ", "auto")
  d <- fread(sp$file, sep = sep, select = c(col("chr"), col("bp"), col("p") %||% col("mlogp")), colClasses = "character", showProgress = FALSE); setnames(d, c("CHR", "BP", "P"))
  lp <- if (is.null(col("p"))) as.numeric(d$P) else -log10(as.numeric(d$P)); d <- d[which(lp > -log10(5e-8)), .(CHR = suppressWarnings(as.integer(sub("^chr", "", CHR))), BP = as.integer(BP))]
  gws[[sp$id]] <- d[, comparator := sp$id]; cat(sp$id, ":", nrow(d), "genome-wide significant variants\n")
}
hit <- unique(merge(tag, rbindlist(gws), by = c("CHR", "BP"))[, .(region_id, comparator)])[, .(comparators_gws = paste(sort(unique(comparator)), collapse = ";")), by = region_id]
reg <- merge(reg, hit, by = "region_id", all.x = TRUE); reg[, multivariate_only := is.na(comparators_gws)]
res <- reg[order(match(factor, c("ARD", "F1", "F2", "F3", "F4")), chr, start), .(factor = factor_label(cfg, factor), region_id, chromosome = chr, lead_variant = lead_snp, position_GRCh37 = lead_bp, nearest_gene,
  minus_log10_p = round(lead_log10p, 2), effect = signif(lead_beta, 4), se = signif(lead_se, 4), comparators_genome_wide_significant = fcoalesce(comparators_gws, ""), multivariate_only)]
fwrite(res, file.path(out, "b4_loci.tsv"), sep = "\t"); fwrite(res, "nonukb/tables/benchmark_b4_loci.csv"); print(res[, .(loci = .N, multivariate_only = sum(multivariate_only)), by = factor])
