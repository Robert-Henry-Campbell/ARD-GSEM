#!/usr/bin/env bash
# UK Biobank replication GWAS (decision 29): REGENIE step 1 and step 2 for each run that the replication_inputs stage wrote (both sexes; men
# only), binary traits with Firth correction. Resumable by run and chromosome; refuses before the freeze. Called by run_discovery.sh:
#   bash nonukb/scripts/regenie_replication.sh <private dir> <output dir>
set -euo pipefail
PRIV=${1:?private dir}; OUT=${2:?output dir}
[[ -s nonukb/checks/frozen_scores.sha256 ]] || { echo "not frozen: UK Biobank may not be read yet"; exit 3; }
source "$PRIV/settings.sh"   # REGENIE STEP1_PGEN PGEN_DIR RUNS THREADS BSIZE1 BSIZE2 MIN_MAC PTHRESH MEM_MIN_GB
mkdir -p "$OUT"; chmod 700 "$OUT"
cols() { head -1 "$1" | tr ' ' '\n' | tail -n +3 | paste -sd, -; }
done_log() { /usr/bin/grep -a -q "Elapsed time" "$1" 2>/dev/null; }
for run in $RUNS; do
  P=$PRIV/pheno_$run.txt; C=$PRIV/covar_$run.txt; K=$PRIV/keep_$run.txt; S1=$OUT/$run/step1; S2=$OUT/$run/step2; mkdir -p "$S1" "$S2"
  PH=$(cols "$P"); CV=$(cols "$C"); NP=$(tr ',' '\n' <<< "$PH" | wc -l)
  if ! done_log "$S1/$run.log"; then
    avail=$(awk '/MemAvailable/ {print int($2 / 1048576)}' /proc/meminfo)
    (( avail >= MEM_MIN_GB )) || { echo "step 1 $run: $avail GB of memory available, $MEM_MIN_GB needed"; exit 4; }
    echo "$(date -u +%FT%TZ) step 1 $run: $NP traits"
    nice -n 10 "$REGENIE" --step 1 --pgen "$STEP1_PGEN" --keep "$K" --phenoFile "$P" --phenoColList "$PH" --covarFile "$C" --covarColList "$CV" \
      --bt --bsize "$BSIZE1" --threads "$THREADS" --gz --out "$S1/$run" > "$S1/$run.stdout" 2>&1 || { tail -5 "$S1/$run.stdout"; exit 2; }
  fi
  [[ $(wc -l < "$S1/${run}_pred.list") -eq $NP ]] || { echo "step 1 $run: $(wc -l < "$S1/${run}_pred.list") predictions for $NP traits"; exit 2; }
  for c in $(seq 1 22); do
    pre=$S2/${run}_chr$c; done_log "$pre.log" && continue
    echo "$(date -u +%FT%TZ) step 2 $run chr$c"
    nice -n 10 "$REGENIE" --step 2 --pgen "$PGEN_DIR/UKB_chr$c" --keep "$K" --phenoFile "$P" --phenoColList "$PH" --covarFile "$C" --covarColList "$CV" \
      --bt --firth --approx --pThresh "$PTHRESH" --pred "$S1/${run}_pred.list" --bsize "$BSIZE2" --minMAC "$MIN_MAC" --threads "$THREADS" --gz --out "$pre" > "$pre.stdout" 2>&1 \
      || { tail -5 "$pre.stdout"; exit 2; }
    n=$(ls "$pre"_*.regenie.gz | wc -l); [[ $n -eq $NP ]] || { echo "step 2 $run chr$c: $n result files for $NP traits"; exit 2; }
  done
done
echo "$(date -u +%FT%TZ) REGENIE done: $RUNS"
