#!/usr/bin/env Rscript
# Align one MVP European-ancestry GWAS file (dbGaP phs002453) to the variants of a slimmed FinnGen file,
# treating it the way FinnGen treated MVP for its published FinnGen-MVP files (refs/README_mvp_ukbb.txt):
#   - imputation r2 >= 0.6;
#   - effect = log odds ratio, standard error recomputed from the p-value and the effect.
#     Where the p-value underflowed to 0 (the strongest associations) FinnGen's files lose the variant;
#     here its standard error is taken from the published confidence interval instead, as MVP's own
#     metadata advises. --drop-p0 drops them, to reproduce FinnGen's columns exactly;
#   - matched to FinnGen's variant by GRCh38 position and alleles; exact match first, then reference and
#     alternate swapped, then (not for indels) the other strand;
#   - effect and frequency expressed for FinnGen's alternate allele.
# Not reproduced: FinnGen also dropped MVP variants whose frequency differed from gnomAD by more than 0.2.
# With --af-check the same threshold is applied against FinnGen's own frequency (used for the files we keep);
# the validation mode reports how many variants the difference affects.
#
#   Rscript mvp_align.R --fg data/slim/<EP>.all.tsv.gz --mvp data/mvp/Phe_<code>.EUR.txt.gz --out <file>
#   Rscript mvp_align.R --fg data/slim/M13_GOUT.all.tsv.gz --mvp data/mvp/Phe_274_1.EUR.txt.gz --validate
#
# --validate needs a FinnGen-MVP file (it has FinnGen's own MVP_EUR_* columns) and compares the two.
suppressPackageStartupMessages(library(data.table))
setDTthreads(as.integer(Sys.getenv("MVP_ALIGN_THREADS", "8")))

if (grepl("^/(var/)?tmp(/|$)", tempdir())) stop("set TMPDIR to the analysis folder's data/tmp: never the system disk")

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(paste0("--", name), args)
  if (is.na(i)) default else if (i == length(args) || startsWith(args[i + 1], "--")) TRUE else args[i + 1]
}
fg_file <- opt("fg"); mvp_file <- opt("mvp"); out_file <- opt("out")
validate <- isTRUE(opt("validate", FALSE)); af_check <- isTRUE(opt("af-check", FALSE)); drop_p0 <- isTRUE(opt("drop-p0", FALSE))
r2_min <- as.numeric(opt("r2", "0.6"))
stopifnot(!is.null(fg_file), !is.null(mvp_file), validate || !is.null(out_file))
say <- function(...) cat(format(Sys.time(), "%F %T"), sprintf(...), "\n")

hdr <- names(fread(cmd = paste("zcat", shQuote(fg_file), "| head -n 1"), sep = "\t"))
keep <- intersect(c("#CHR", "POS", "REF", "ALT", "fg_af_alt", if (validate) c("MVP_EUR_beta", "MVP_EUR_sebeta", "MVP_EUR_af_alt")), hdr)
fg <- fread(cmd = paste("zcat", shQuote(fg_file)), sep = "\t", na.strings = "NA", showProgress = FALSE, select = keep)
setnames(fg, "#CHR", "CHR")
fg[, CHR := as.character(CHR)]
fg[, row := .I]
say("FinnGen file: %d variants", nrow(fg))

mvp <- fread(cmd = paste("zcat", shQuote(mvp_file)), sep = "\t", na.strings = "NA", showProgress = FALSE,
             select = c("chrom", "pos", "ref", "alt", "ea", "af", "or", "ci", "pval", "r2", "num_cases", "num_controls"))
mvp[, chrom := as.character(chrom)]
n_all <- nrow(mvp)
n_cases <- mvp[1, num_cases]; n_controls <- mvp[1, num_controls]
mvp <- mvp[!is.na(r2) & r2 >= r2_min]
say("MVP file: %d variants, %d with r2 >= %.1f; cases %d, controls %d", n_all, nrow(mvp), r2_min, n_cases, n_controls)

mvp[, beta := log(or)]
mvp[, se := abs(beta) / qnorm(pval / 2, lower.tail = FALSE)]
ci_se <- function(x) (log(as.numeric(sub(".*,", "", x))) - log(as.numeric(sub(",.*", "", x)))) / (2 * qnorm(0.975))
i0 <- which(mvp$pval == 0)
n_p0 <- length(i0)
# how well the confidence interval reproduces the p-value-based standard error, at strong associations
chk <- mvp[pval > 0 & pval < 1e-30]
if (nrow(chk) > 0) say("standard error from the confidence interval / from the p-value, at %d variants with 0 < p < 1e-30: median %.4f, range %.4f to %.4f",
                       nrow(chk), chk[, median(ci_se(ci) / se)], chk[, min(ci_se(ci) / se)], chk[, max(ci_se(ci) / se)])
if (!drop_p0 && n_p0 > 0) set(mvp, i0, "se", ci_se(mvp$ci[i0]))
mvp[, ci := NULL]
mvp <- mvp[is.finite(beta) & is.finite(se) & se > 0]
say("standard errors recomputed from p-values: %d variants; %d had p = 0 and were %s", nrow(mvp), n_p0,
    if (drop_p0) "dropped" else "given the standard error of their confidence interval")

comp <- function(x) chartr("ACGT", "TGCA", x)
snv <- function(a, b) nchar(a) == 1 & nchar(b) == 1
# one row per (FinnGen variant, MVP variant at the same position)
m <- merge(fg[, .(row, CHR, POS, REF, ALT)], mvp, by.x = c("CHR", "POS"), by.y = c("chrom", "pos"), allow.cartesian = TRUE)
m[, how := fifelse(ref == REF & alt == ALT, 1L,
            fifelse(ref == ALT & alt == REF, 2L,
            fifelse(snv(ref, alt) & comp(ref) == REF & comp(alt) == ALT, 3L,
            fifelse(snv(ref, alt) & comp(ref) == ALT & comp(alt) == REF, 4L, NA_integer_))))]
m <- m[!is.na(how)]
setorder(m, row, how)
m <- m[!duplicated(row)]                    # exact match is preferred where several MVP variants share a position
# the allele the MVP effect refers to, expressed on FinnGen's strand
m[, ea_fg := fifelse(how >= 3L, comp(ea), ea)]
m[, flip := ea_fg != ALT]
stopifnot(m[, all(ea_fg == ALT | ea_fg == REF)])
m[, `:=`(MVP_EUR_beta = fifelse(flip, -beta, beta), MVP_EUR_sebeta = se, MVP_EUR_pval = pval,
         MVP_EUR_af_alt = fifelse(flip, 1 - af, af), MVP_EUR_r2 = r2)]
say("matched to FinnGen variants: %d (exact %d, swapped %d, other strand %d); effect allele was FinnGen's reference at %d",
    nrow(m), m[, sum(how == 1L)], m[, sum(how == 2L)], m[, sum(how >= 3L)], m[, sum(flip)])

fg_af <- fg$fg_af_alt[m$row]
m[, af_diff := abs(MVP_EUR_af_alt - fg_af)]
say("allele frequency against FinnGen: correlation %.4f; differs by more than 0.2 at %d variants (%.3f%%)",
    cor(m$MVP_EUR_af_alt, fg_af, use = "complete.obs"), m[, sum(af_diff > 0.2, na.rm = TRUE)],
    100 * m[, mean(af_diff > 0.2, na.rm = TRUE)])
if (af_check) m <- m[is.na(af_diff) | af_diff <= 0.2]

if (validate) {
  stopifnot("MVP_EUR_beta" %in% names(fg))
  cmp <- merge(fg[, .(row, fb = MVP_EUR_beta, fs = MVP_EUR_sebeta, fa = MVP_EUR_af_alt)],
               m[, .(row, mb = MVP_EUR_beta, ms = MVP_EUR_sebeta, ma = MVP_EUR_af_alt, af_diff)], by = "row", all = TRUE)
  both <- cmp[!is.na(fb) & !is.na(mb)]
  say("VALIDATION against FinnGen's own MVP columns")
  say("  variants with an MVP effect: FinnGen's file %d, this script %d, both %d", cmp[, sum(!is.na(fb))], cmp[, sum(!is.na(mb))], nrow(both))
  say("  only in FinnGen's file: %d; only from this script: %d (of which frequency differs from FinnGen's by > 0.2: %d)",
      cmp[, sum(!is.na(fb) & is.na(mb))], cmp[, sum(is.na(fb) & !is.na(mb))], cmp[is.na(fb) & !is.na(mb), sum(af_diff > 0.2, na.rm = TRUE)])
  say("  effect: correlation %.6f, slope %.5f, same sign %.4f%%, median |difference| %.2e, largest %.2e",
      both[, cor(fb, mb)], both[, coef(lm(mb ~ 0 + fb))], 100 * both[fb != 0, mean(sign(fb) == sign(mb))],
      both[, median(abs(fb - mb))], both[, max(abs(fb - mb))])
  say("  standard error: correlation %.6f, median ratio %.5f, 1st and 99th percentile of ratio %.4f, %.4f",
      both[, cor(fs, ms)], both[, median(ms / fs)], both[, quantile(ms / fs, 0.01)], both[, quantile(ms / fs, 0.99)])
  say("  allele frequency: correlation %.6f, largest difference %.4f", both[, cor(fa, ma)], both[, max(abs(fa - ma))])
}

if (!is.null(out_file) && !isTRUE(out_file)) {
  out <- m[, .(`#CHR` = CHR, POS, REF, ALT, MVP_EUR_beta = signif(MVP_EUR_beta, 6), MVP_EUR_sebeta = signif(MVP_EUR_sebeta, 6),
               MVP_EUR_pval, MVP_EUR_af_alt = signif(MVP_EUR_af_alt, 6), MVP_EUR_r2)]
  setattr(out, "n_cases", n_cases)
  fwrite(out, paste0(out_file, ".part"), sep = "\t", na = "NA", quote = FALSE, compress = "gzip")
  file.rename(paste0(out_file, ".part"), out_file)
  say("wrote %s: %d variants; MVP cases %d, controls %d", out_file, nrow(out), n_cases, n_controls)
}
