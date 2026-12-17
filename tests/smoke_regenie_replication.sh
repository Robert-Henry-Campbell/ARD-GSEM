#!/usr/bin/env bash
# Smoke test of the UK Biobank replication GWAS without UK Biobank: the 503 1000 Genomes Europeans with made-up diseases (three in both sexes,
# one in men) go through the REGENIE input writers, nonukb/scripts/regenie_replication.sh and rep_read_regenie. A few minutes; writes only under
# data/tmp/regenie_smoke.   bash tests/smoke_regenie_replication.sh
set -euo pipefail
CODE=$(cd "$(dirname "$0")/.." && pwd); ROOT=$(dirname "$CODE"); W=$ROOT/data/tmp/regenie_smoke
export TMPDIR=$ROOT/data/tmp R_LIBS="$(ls -d "$CODE"/renv/library/*/*/* | head -1)" OMP_NUM_THREADS=1
PLINK2=/mnt/sdg/robert/miniforge3/envs/gsem-cli/bin/plink2; KG=/mnt/sdg/robert/ardmr/GSEM/reference/1000G_plink/EUR
rm -rf "${W:?}"; mkdir -p "$W/pgen" "$W/priv" "$W/run/nonukb/checks"
for c in $(seq 1 22); do "$PLINK2" --bfile "$KG" --chr "$c" --maf 0.05 --thin-count 1500 --seed 1 --make-pgen --out "$W/pgen/UKB_chr$c" > /dev/null; done
"$PLINK2" --bfile "$KG" --maf 0.05 --thin-count 30000 --seed 2 --make-pgen --out "$W/step1" > /dev/null
Rscript --vanilla - "$CODE" "$W" <<'EOF'
suppressMessages(library(data.table)); a <- commandArgs(TRUE); setwd(a[1]); source("R/34_ukb_replication.R"); W <- a[2]; set.seed(3)
ids <- fread(file.path(W, "step1.psam"))[[2]]; n <- length(ids)
d <- data.table(eid = ids, age = as.character(round(runif(n, 40, 70))), sex = as.character(rbinom(n, 1, 0.5))); for (k in 1:10) set(d, j = paste0("gpc", k), value = as.character(rnorm(n)))
ends <- data.table(endpoint = c("D1", "D2", "D3", "M1"), sex = c("both", "both", "both", "male"))
rec <- rbindlist(lapply(ends$endpoint, function(e) data.table(eid = sample(ids, 150), cause_id = e)))
for (r in c("bothsex", "male")) { x <- if (r == "male") d[sex == "1"] else d; e <- ends[sex == (if (r == "male") "male" else "both")]
  fwrite(rep_phenotypes(x, rec, e), file.path(W, "priv", sprintf("pheno_%s.txt", r)), sep = " ", na = "NA", quote = FALSE); fwrite(rep_covariates(x, r == "bothsex"), file.path(W, "priv", sprintf("covar_%s.txt", r)), sep = " ")
  fwrite(x[, .(eid, eid)], file.path(W, "priv", sprintf("keep_%s.txt", r)), sep = " ", col.names = FALSE) }
writeLines(c("REGENIE=/mnt/sdg/robert/miniforge3/envs/ard-gwas/bin/regenie", sprintf("STEP1_PGEN=%s/step1", W), sprintf("PGEN_DIR=%s/pgen", W), "RUNS='bothsex male'", "THREADS=4",
             "BSIZE1=1000", "BSIZE2=400", "MIN_MAC=20", "PTHRESH=0.01", "MEM_MIN_GB=1"), file.path(W, "priv", "settings.sh"))
EOF
(cd "$W/run" && ! bash "$CODE/nonukb/scripts/regenie_replication.sh" "$W/priv" "$W/gwas" > "$W/refused.log" 2>&1) && /usr/bin/grep -a -q "not frozen" "$W/refused.log" || { echo "FAIL: ran before the freeze"; exit 1; }
echo test > "$W/run/nonukb/checks/frozen_scores.sha256"
(cd "$W/run" && bash "$CODE/nonukb/scripts/regenie_replication.sh" "$W/priv" "$W/gwas") > "$W/regenie.log" 2>&1 || { tail -20 "$W/regenie.log"; echo "FAIL: REGENIE"; exit 1; }
(cd "$W/run" && bash "$CODE/nonukb/scripts/regenie_replication.sh" "$W/priv" "$W/gwas") > "$W/resume.log" 2>&1
[[ $(/usr/bin/grep -a -c "step " "$W/resume.log" || true) -eq 0 ]] || { echo "FAIL: a finished run was redone"; exit 1; }
Rscript --vanilla - "$CODE" "$W" <<'EOF'
suppressMessages(library(data.table)); a <- commandArgs(TRUE); setwd(a[1]); source("R/34_ukb_replication.R"); W <- a[2]
for (x in list(c("bothsex", "D1"), c("bothsex", "D3"), c("male", "M1"))) {
  r <- rep_read_regenie(Sys.glob(file.path(W, "gwas", x[1], "step2", sprintf("%s_chr*_%s.regenie.gz", x[1], x[2]))))
  lambda <- median(qchisq(r$P, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
  cat(sprintf("%s %s: %d variants, %d chromosomes, N %d, lambda %.2f\n", x[1], x[2], nrow(r), uniqueN(r$CHR), max(r$N), lambda))
  stopifnot(uniqueN(r$CHR) == 22L, nrow(r) > 20000, all(r$P > 0 & r$P <= 1), all(r$MAF <= 0.5), lambda > 0.5, lambda < 1.5, max(r$N) == if (x[1] == "male") sum(fread(file.path(W, "priv/keep_male.txt"), header = FALSE)[[1]] != "") else 503)
}
cat("smoke test passed\n")
EOF
