#!/usr/bin/env Rscript
# Put one All of Us European-group file on the variants of a slimmed FinnGen file (R/01a_meta.R, align_to_fg).
#   Rscript nonukb/scripts/aou_align.R <data/slim/EP.all.tsv.gz> <data/allofus/AoU_v8_EUR_CODE.tsv.bgz> <out.tsv.gz>
suppressPackageStartupMessages(library(data.table))
setDTthreads(as.integer(Sys.getenv("OMP_NUM_THREADS", "4")))
source("R/utils.R"); source("R/01a_meta.R"); assert_tempdir()
a <- commandArgs(TRUE); stopifnot(length(a) == 3L)
fg <- read_fg(a[1]); x <- read_aou_raw(a[2])
m <- align_to_fg(fg, x); n <- attr(m, "counts")
cat(sprintf("%s\n  All of Us %d variants, FinnGen %d; kept %d (exact %d, swapped %d, other strand %d; effect sign flipped %d; frequency differs by > 0.2 dropped %d)\n  allele frequency against FinnGen: r %.4f\n",
            basename(a[2]), n[["input"]], nrow(fg), n[["kept"]], n[["exact"]], n[["swapped"]], n[["other_strand"]], n[["flipped"]], n[["af_dropped"]],
            cor(m$af_alt, fg$af_alt[m$row])))
out <- fg[m$row, .(`#CHR` = CHR, POS, REF, ALT)][, `:=`(AOU_EUR_beta = m$beta, AOU_EUR_sebeta = m$se, AOU_EUR_pval = m$p, AOU_EUR_af_alt = signif(m$af_alt, 6))]
fwrite(out, paste0(a[3], ".part"), sep = "\t", na = "NA", quote = FALSE, compress = "gzip")
invisible(file.rename(paste0(a[3], ".part"), a[3]))
