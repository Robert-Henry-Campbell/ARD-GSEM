#!/usr/bin/env Rscript
# Does a locus of a factor rest on one disease? For every locus lead, the factor's Z with each of the factor's diseases left out in turn (the frozen
# loadings stay; a bifactor model's general factor estimated alone, as in the GWAS), and the disease whose absence weakens it most. Descriptive; it removes nothing.
#   Rscript nonukb/scripts/locus_drivers.R <config>     -> output/bothsex_meta/loci/locus_drivers.tsv
suppressPackageStartupMessages(library(data.table)); for (f in c("utils", "15_postgwas_common", "08a_fast_gwas")) source(sprintf("R/%s.R", f))
cfg <- read_config(commandArgs(TRUE)[1]); o <- function(...) file.path(cfg$paths$output_dir, "bothsex_meta", ...); spec <- readRDS(o("cfa/model_spec.rds")); fit <- readRDS(o("cfa/model_locked_full.rds")); cov <- subset_covstruc(readRDS(o("ldsc/ldsc_full.rds")), spec$general_traits); tr <- colnames(cov$S)
L <- snp_loadings(fit, spec, tr); imp <- implied_cov(fit, tr); reg <- fread(o("loci/regions.tsv")); s <- as.data.table(readRDS(o("sumstats/bothsex_meta_snp_sumstats.rds"))); s <- s[SNP %in% reg$lead_snp]; i <- match(reg$lead_snp, s$SNP)
B <- as.matrix(s[i, paste0("beta.", tr), with = FALSE]); SE <- as.matrix(s[i, paste0("se.", tr), with = FALSE]); v <- 2 * s$MAF[i] * (1 - s$MAF[i]); dimnames(B) <- dimnames(SE) <- list(NULL, tr)
z_of <- function(keep) { z1 <- function(l) { x <- closed_form_gwas(B[, keep], SE[, keep], v, l, subset_covstruc(cov, keep), imp[keep, keep]); x$est / x$se }
  z <- z1(L[keep, ]); if (identical(spec$model_type, "bifactor")) z[, spec$general_name] <- z1(L[keep, spec$general_name, drop = FALSE]); z }
pick <- function(z) z[cbind(seq_len(nrow(reg)), match(reg$factor, colnames(L)))]; all <- pick(z_of(tr)); loo <- vapply(tr, function(d) pick(z_of(setdiff(tr, d))), numeric(nrow(reg))); loo[L[, reg$factor] |> t() == 0] <- NA       # only the factor's own diseases
k <- max.col(-replace(loo * sign(all), is.na(loo), Inf), "first"); reg[, `:=`(z = all, weakest_without = tr[k], z_without = loo[cbind(seq_along(k), k)])]
reg[, `:=`(survives_nominal = z_without * sign(z) > qnorm(.975), survives_gws = z_without * sign(z) > qnorm(2.5e-8, lower.tail = FALSE))]
top <- apply(B / SE, 1, function(x) { j <- order(-abs(x))[1:3]; paste(sprintf("%s %.1f", tr[j], x[j]), collapse = "; ") }); reg[, strongest_diseases := top]
fwrite(reg[, .(region_id, factor, lead_snp, chr, lead_bp, z = round(z, 2), heterogeneous, lead_pass_own_q, weakest_without, z_without = round(z_without, 2), survives_nominal, survives_gws, strongest_diseases)], o("loci/locus_drivers.tsv"), sep = "\t")
print(reg[, .(loci = .N, pass_own_q = sum(lead_pass_own_q), pass = sum(!heterogeneous), survives_nominal = sum(!heterogeneous & survives_nominal), survives_gws = sum(!heterogeneous & survives_gws)), by = factor])
