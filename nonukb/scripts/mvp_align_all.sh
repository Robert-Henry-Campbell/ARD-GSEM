#!/usr/bin/env bash
# Align every MVP file in use (map_draft/candidate_cohorts.tsv: the MVP phecode of each indicator, MVP's
# published analysis) to the variants of its FinnGen endpoint. Finished files are skipped.
#
#   mvp_align_all.sh [parallel jobs, default 2; each uses 4 threads]
set -euo pipefail
export ROOT="$(cd "$(dirname "$0")/.." && pwd)"
export GSEM="${GSEM:-/mnt/sdg/robert/ardmr/GSEM}"      # R library (renv) lives there
export REL="${REL:-GIA}"
JOBS="${1:-2}"
mkdir -p "$ROOT/data/mvp_aligned" "$ROOT/data/logs"
python3 -I -c '
import csv, sys
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if r["mvp_phecode"]:
        print(r["finngen_endpoint"], "Phe_" + r["mvp_phecode"].replace(".", "_"))
' "$ROOT/map_draft/candidate_cohorts.tsv" | while read -r ep trait; do
  in="$ROOT/data/mvp/$trait.EUR.$REL.txt.gz"; out="$ROOT/data/mvp_aligned/$ep.$trait.$REL.tsv.gz"
  fg="$ROOT/data/slim/$ep.all.tsv.gz"      # absent for extended-model diseases until their files are fetched
  if [[ -s "$in" && -s "$fg" && ! -s "$out" ]]; then echo "$ep $trait $REL"; fi
done | xargs -r -P "$JOBS" -n 3 bash -c 'cd "$GSEM" && MVP_ALIGN_THREADS=4 nice -n 10 Rscript "$ROOT/scripts/mvp_align.R" --fg "$ROOT/data/slim/$0.all.tsv.gz" --mvp "$ROOT/data/mvp/$1.EUR.$2.txt.gz" --out "$ROOT/data/mvp_aligned/$0.$1.$2.tsv.gz" --af-check > "$ROOT/data/logs/mvp_align_$0.$1.$2.log" 2>&1 || echo "FAILED $0 $1 $2" >> "$ROOT/data/logs/mvp_align_failed.txt"'
echo "$(date '+%F %T') mvp_align_all finished: $(ls "$ROOT/data/mvp_aligned"/*."$REL".tsv.gz 2>/dev/null | wc -l) aligned $REL files" | tee -a "$ROOT/data/logs/mvp_align_all.log"
