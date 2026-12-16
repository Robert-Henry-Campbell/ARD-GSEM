#!/usr/bin/env bash
# Stream one FinnGen release 12 summary-statistics file from the public FinnGen bucket and keep only the
# columns the plan uses. The raw file (0.8 to 2.2 GB) is never written to disk.
#
#   fetch_slim.sh <FinnGen endpoint> <output dir> [hm3|all] [fg_mvp|fg_ukb|fg|fg_r13]
#
#   hm3  keep HapMap3 SNPs only (LD-score regression pilots; about 70 MB per endpoint)
#   all  keep variants with FinnGen minor-allele frequency >= 0.5% (the pipeline; about 0.6 GB)
#
#   fg_mvp  FinnGen + MVP + UKB file (330 endpoints): per-cohort results (FinnGen; MVP European, African and
#           Hispanic ancestry; UKB) and FinnGen's own leave-UKB-out meta-analysis (leave_ukbb_*)
#   fg_ukb  FinnGen + UKB file (864 endpoints): FinnGen and UKB columns
#   fg      FinnGen's own file: FinnGen columns only (the kind for every new download; no UKB column)
#   fg_r13  the same from release 13
#
# Never kept: all_inv_var_meta_* and the other leave-one-out columns, all of which contain UKB.
# The ukbb_* columns are kept for replication only and must not enter discovery.
set -euo pipefail

EP="$1"
OUT="$2"
MODE="${3:-all}"
KIND="${4:-fg_mvp}"
HM3="${HM3:-/mnt/sdg/robert/ardmr/GSEM/reference/w_hm3.snplist}"
BASE="https://storage.googleapis.com/finngen-public-data-r12"
MIN_FREE_GB="${MIN_FREE_GB:-300}"
OPT=""

case "$KIND" in
  fg_mvp)
    URL="${BASE}/meta_analysis/mvp_ukbb/summary_stats_filtered/${EP}_meta_out_filtered.tsv.gz"
    SRC="#CHR POS REF ALT rsid fg_beta fg_sebeta fg_pval fg_af_alt MVP_EUR_beta MVP_EUR_sebeta MVP_EUR_pval MVP_EUR_af_alt MVP_EUR_r2 ukbb_beta ukbb_sebeta ukbb_pval ukbb_af_alt MVP_AFR_beta MVP_AFR_sebeta MVP_HIS_beta MVP_HIS_sebeta leave_ukbb_N leave_ukbb_inv_var_meta_beta leave_ukbb_inv_var_meta_sebeta leave_ukbb_inv_var_meta_p leave_ukbb_inv_var_meta_het_p"
    DST="$SRC"
    # MVP ran no African- or Hispanic-ancestry GWAS for some phenotypes (11 of our 37 files have no
    # Hispanic columns); those columns are written as NA. Every other column must be present.
    OPT="MVP_AFR_beta MVP_AFR_sebeta MVP_HIS_beta MVP_HIS_sebeta" ;;
  fg_ukb)
    URL="${BASE}/meta_analysis/ukbb/summary_stats/finngen_R12_${EP}_meta_out.tsv.gz"
    SRC="#CHR POS REF ALT rsid FINNGEN_beta FINNGEN_sebeta FINNGEN_pval FINNGEN_af_alt UKBB_beta UKBB_sebeta UKBB_pval UKBB_af_alt"
    DST="#CHR POS REF ALT rsid fg_beta fg_sebeta fg_pval fg_af_alt ukbb_beta ukbb_sebeta ukbb_pval ukbb_af_alt" ;;
  fg)
    URL="${BASE}/summary_stats/release/finngen_R12_${EP}.gz"
    SRC="#chrom pos ref alt rsids beta sebeta pval af_alt"
    DST="#CHR POS REF ALT rsid fg_beta fg_sebeta fg_pval fg_af_alt" ;;
  fg_r13)
    URL="https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_${EP}.gz"
    SRC="#chrom pos ref alt rsids beta sebeta pval af_alt"
    DST="#CHR POS REF ALT rsid fg_beta fg_sebeta fg_pval fg_af_alt" ;;
  *) echo "unknown kind: $KIND" >&2; exit 2 ;;
esac

mkdir -p "$OUT"
free_gb=$(df -BG --output=avail "$OUT" | tail -1 | tr -dc '0-9')
if (( free_gb < MIN_FREE_GB )); then
  echo "refusing to download: only ${free_gb} GB free under $OUT (need ${MIN_FREE_GB})" >&2
  exit 3
fi

final="$OUT/${EP}.${MODE}.tsv.gz"
part="${final}.part"
[[ -s "$final" ]] && { echo "$final exists; skipping"; exit 0; }

# output columns 5 and 9 are always the rsid and the FinnGen alternative-allele frequency
# LOCAL_TSV=<uncompressed file> reads a local copy instead of the bucket (used to test the column mapping)
reader() { if [[ -n "${LOCAL_TSV:-}" ]]; then cat "$LOCAL_TSV"; else curl -sS --fail --retry 5 --retry-delay 15 "$URL" | zcat; fi; }
reader | awk -F'\t' -v OFS='\t' -v mode="$MODE" -v hm3="$HM3" -v src="$SRC" -v dst="$DST" -v opt="${OPT:-}" '
  BEGIN {
    if (mode == "hm3") while ((getline l < hm3) > 0) { split(l, a, /[ \t]+/); keep[a[1]] = 1 }
    n = split(src, want, " "); split(dst, name, " ")
    m = split(opt, o, " "); for (i = 1; i <= m; i++) optional[o[i]] = 1
  }
  NR == 1 {
    for (i = 1; i <= NF; i++) col[$i] = i
    for (j = 1; j <= n; j++) {
      if (want[j] in col) idx[j] = col[want[j]]
      else if (want[j] in optional) { idx[j] = 0; print "not in this file, written as NA: " want[j] > "/dev/stderr" }
      else { print "missing column: " want[j] > "/dev/stderr"; exit 2 }
    }
    line = name[1]; for (j = 2; j <= n; j++) line = line OFS name[j]
    print line; next
  }
  {
    if (mode == "hm3") { if (!($(idx[5]) in keep)) next }
    else { af = $(idx[9]); if (af == "NA" || af == "" || af + 0 < 0.005 || af + 0 > 0.995) next }
    line = $(idx[1]); for (j = 2; j <= n; j++) line = line OFS (idx[j] ? $(idx[j]) : "NA")
    print line
  }' | gzip -c > "$part"

mv "$part" "$final"
echo "$(date '+%F %T') $EP $KIND $MODE: $(zcat "$final" | wc -l) lines, $(du -h "$final" | cut -f1)"
