#!/usr/bin/env bash
# The discovery analysis, plan phases 3 to 8, as resumable steps:
#   agreement   does each cohort measure the same disease as FinnGen?   -> data/agreement/
#   meta        combine the cohorts                                     -> data/meta/
#   model       munge, LD-score regression, EFA, CFA, locked model      -> output/bothsex_meta/
#   structure   EFA, CFA and locked model again, from the saved regressions
#   gwas        SNP table and factor GWAS of the locked model           -> output/bothsex_meta/
#   refits      the locked model in FinnGen alone and MVP alone, and the sensitivity analyses -> output/bothsex_meta/refits/
#   loci        after the factor GWAS is checked: QC, loci, annotation
#   postgwas    VCF, factor LDSC, MAGMA, partitioned heritability, TWAS
#   release     per-factor VCFs and MR instruments
#   scores      score weights for the factors and the seven comparators (four methods each); before the freeze
#   scdrs       single-cell enrichment
#   plots       QQ plots and heterogeneity Manhattans of the factor GWAS; regional plots once fine-mapping exists
#   benchmarks  the score's benchmarks in UK Biobank (plan 9.5: B1-B3, B6); refuses to start before the freeze
#   replication_inputs, replication_gwas, replication   the UK Biobank replication GWAS of the model's diseases (REGENIE), the refit,
#               the local SRMD and B4's test (decision 29; plan 5.3, 9.5); each refuses to start before the freeze
# It copies the committed code aside and runs that copy, so later edits cannot touch a running job. A second start waits for the
# first to finish. Start it detached:
#   setsid nohup bash <code>/nonukb/scripts/run_discovery.sh agreement meta model > /dev/null 2>&1 < /dev/null &
set -uo pipefail
ROOT=/mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb; CORES=30
if [[ "$PWD" != "$ROOT"/data/run/* ]]; then
  SNAP="$ROOT/data/run/$(git -C "$ROOT/code" rev-parse --short HEAD)"; mkdir -p "$SNAP"
  git -C "$ROOT/code" archive HEAD | tar -x -C "$SNAP" && cd "$SNAP" && exec bash nonukb/scripts/run_discovery.sh "$@"
fi
LOG="$ROOT/data/logs/run_discovery.log"; exec >> "$LOG" 2>&1
export TMPDIR="$ROOT/data/tmp" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 ROOT
export R_LIBS="$(ls -d "$ROOT"/code/renv/library/*/*/* | head -1)"
say() { echo "$(date -u +%FT%TZ) $*"; }
fail() { say "FAILED: $*"; say "exit 1"; exit 1; }
exec 9> "$ROOT/data/logs/run_discovery.lock"; flock -n 9 || { say "queued: $* | commit $(basename "$PWD") | waiting for the run in progress"; flock 9; }
say "start: $* | commit $(basename "$PWD") | $CORES cores"
(cd "$ROOT" && sha256sum --quiet -c "$ROOT/code/nonukb/checks/frozen_map.sha256") || fail "the disease list is not the frozen one"

for step in "$@"; do
  say "step $step"
  case "$step" in
    agreement)
      mkdir -p "$ROOT/data/agreement"
      awk -F'\t' '{sub(/\r$/, "")} NR==1 {for (i=1; i<=NF; i++) c[$i]=i; next} $c["meets_floor"]=="yes" {print $c["finngen_endpoint"]}' "$ROOT/map_draft/candidate_cohorts.tsv" |
        while read -r ep; do [[ -s "$ROOT/data/agreement/$ep.rds" ]] || echo "$ep"; done |
        xargs -r -P "$CORES" -I{} sh -c 'nice -n 10 Rscript --vanilla nonukb/scripts/check_cohorts.R "$ROOT" {} > "$ROOT/data/agreement/{}.log" 2>&1 || echo "  failed: {}"'
      Rscript --vanilla nonukb/scripts/check_cohorts.R "$ROOT" summary || fail "$step" ;;
    meta)
      nice -n 10 Rscript --vanilla nonukb/scripts/run_meta.R "$ROOT" "$ROOT/data/agreement/left_out.tsv" 22 || fail "$step" ;;
    model)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage munge,ldsc,efa,cfa --threads "$CORES" || fail "$step" ;;
    structure)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage efa,cfa --threads "$CORES" || fail "$step" ;;
    refits)
      nice -n 10 Rscript --vanilla nonukb/scripts/refit_checks.R "$ROOT" tables 22 || fail "$step: tables"
      mkdir -p "$ROOT/output/bothsex_meta/refits"
      for d in fg mvp close ready_made mvp_r2; do [[ -s "$ROOT/output/bothsex_meta/refits/ldsc_$d.rds" ]] || echo "$d"; done |
        xargs -r -P 6 -I{} sh -c 'nice -n 10 Rscript --vanilla nonukb/scripts/refit_checks.R "$ROOT" {} > "$ROOT/output/bothsex_meta/refits/{}.log" 2>&1 || echo "  failed: {}"'
      nice -n 10 Rscript --vanilla nonukb/scripts/refit_checks.R "$ROOT" summary || fail "$step" ;;
    gwas)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage sumstats,gwas --threads "$CORES" || fail "$step" ;;
    postgwas)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage vcf,factor_ldsc,magma,sldsc,twas --threads "$CORES" || fail "$step" ;;
    release)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage split_vcf,mr_export --threads "$CORES" || fail "$step" ;;
    scores)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage prs --threads "$CORES" || fail "$step" ;;
    benchmarks)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage benchmarks --threads "$CORES" || fail "$step" ;;
    replication_inputs|replication)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage "$step" --threads "$CORES" || fail "$step" ;;
    replication_gwas)
      bash nonukb/scripts/regenie_replication.sh "$ROOT/data/ukb_replication/private" "$ROOT/data/ukb_replication/gwas" || fail "$step" ;;
    plots)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage postgwas_plots --threads "$CORES" || fail "$step" ;;
    scdrs)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage scdrs --threads "$CORES" || fail "$step" ;;
    loci)
      nice -n 10 Rscript --vanilla scripts/run_pipeline.R --sex bothsex_meta --stage qc_filters,loci,annotate --threads "$CORES" || fail "$step" ;;
    *) fail "unknown step $step" ;;
  esac
done
say "exit 0"
