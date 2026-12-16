#!/usr/bin/env bash
# Align every delivered All of Us file in use (map_draft/candidate_cohorts.tsv). Finished files are skipped.
#   aou_align_all.sh [parallel jobs, default 3; each uses 3 threads]
set -euo pipefail
export ROOT="$(cd "$(dirname "$0")/.." && pwd)"
export TMPDIR="$ROOT/data/tmp"; mkdir -p "$TMPDIR"      # never the system disk: R unpacks each GWAS there
JOBS="${1:-3}"
mkdir -p "$ROOT/data/aou_aligned" "$ROOT/data/logs"
python3 -I -c '
import csv, sys
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if r["allofus_delivered"] == "yes" and r["meets_floor"] == "yes": print(r["finngen_endpoint"], r["allofus_phecodeX"])
' "$ROOT/map_draft/candidate_cohorts.tsv" | while read -r ep code; do [[ -s "$ROOT/data/aou_aligned/$ep.$code.tsv.gz" ]] || echo "$ep $code"; done |
  xargs -r -P "$JOBS" -n 2 bash -c 'cd "$ROOT/code" && OMP_NUM_THREADS=3 R_LIBS="$(ls -d renv/library/*/*/* | head -1)" nice -n 10 Rscript --vanilla nonukb/scripts/aou_align.R "$ROOT/data/slim/$0.all.tsv.gz" "$ROOT/data/allofus/AoU_v8_EUR_$1.tsv.bgz" "$ROOT/data/aou_aligned/$0.$1.tsv.gz" > "$ROOT/data/logs/aou_align_$0.$1.log" 2>&1 || echo "FAILED $0 $1" >> "$ROOT/data/logs/aou_align_failed.txt"'
echo "$(date '+%F %T') aou_align_all finished: $(ls "$ROOT/data/aou_aligned"/*.tsv.gz 2>/dev/null | wc -l) aligned files" | tee -a "$ROOT/data/logs/aou_align_all.log"
