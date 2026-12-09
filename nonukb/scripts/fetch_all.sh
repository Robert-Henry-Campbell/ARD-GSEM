#!/usr/bin/env bash
# Stream every file of data/manifest.tsv (one row per candidate indicator) with fetch_slim.sh, a few at a
# time. Finished files are skipped, so it can be rerun after an interruption.
#
#   fetch_all.sh [parallel streams, default 3]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
JOBS="${1:-3}"
mkdir -p "$ROOT/data/slim" "$ROOT/data/logs"
tail -n +2 "$ROOT/data/manifest.tsv" | cut -f2,3 | while IFS=$'\t' read -r ep kind; do printf '%s %s\n' "$ep" "$kind"; done |
  xargs -P "$JOBS" -n 2 bash -c 'nice -n 10 bash "'"$ROOT"'/scripts/fetch_slim.sh" "$0" "'"$ROOT"'/data/slim" all "$1" > "'"$ROOT"'/data/logs/fetch_$0.log" 2>&1 || echo "FAILED $0 $1" >> "'"$ROOT"'/data/logs/failed.txt"'
echo "$(date '+%F %T') fetch_all finished: $(ls "$ROOT/data/slim"/*.all.tsv.gz 2>/dev/null | wc -l) of $(($(wc -l < "$ROOT/data/manifest.tsv") - 1)) files present" | tee -a "$ROOT/data/logs/fetch_all.log"
