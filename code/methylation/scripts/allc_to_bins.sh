#!/usr/bin/env bash
# Takes one allc file, keeps the CG context and counts methylated and total basecalls in windows of a fixed size.
#
#   ./allc_to_bins.sh /path/to/data/allc_PFC-2T-Exc-DL-1.tsv.gz bins
#
# Writes <name>.CG.tsv.gz with a tabix index and <name>.bins100.tsv.gz with the columns
# chrom, start, end, mC, cov. BIN changes the window size, CG=0 skips the indexed CG file.

set -euo pipefail

input="${1:?allc .tsv.gz file}"
out_dir="${2:?output directory}"
bin_size="${BIN:-100}"
make_cg="${CG:-1}"
tmp_dir="${TMP:-$out_dir}"

mkdir -p "$out_dir" "$tmp_dir"
name="$(basename "$input" .tsv.gz)"
bins_file="$out_dir/$name.bins$bin_size.tsv.gz"

if [ -s "$bins_file" ]; then
    echo "[skip] $name"
    exit 0
fi
if [ "$make_cg" = 1 ] && ! { command -v bgzip >/dev/null && command -v tabix >/dev/null; }; then
    echo "bgzip and tabix are needed, or run with CG=0" >&2
    exit 1
fi

cg_file="$tmp_dir/$name.CG.tmp.tsv"
trap 'rm -f "$cg_file"' EXIT

echo "[$(date +%T)] $name: keeping the CG context"
gzip -dc "$input" | awk -F'\t' '$4 ~ /^CG/' > "$cg_file"
if [ ! -s "$cg_file" ]; then
    echo "no CG rows in $input, check the file format" >&2
    exit 1
fi

echo "[$(date +%T)] $name: counting in $bin_size bp windows"
awk -F'\t' -v OFS='\t' -v B="$bin_size" '
    { start = int(($2 - 1) / B) * B
      if ($1 == prev_chrom && $2 < prev_pos) {
          print "allc is not sorted at " $1 ":" $2 > "/dev/stderr"; exit 1 }
      prev_pos = $2
      if ($1 != chrom || start != window) {
          if (started) print chrom, window, window + B, mc, cov
          chrom = $1; window = start; mc = 0; cov = 0; started = 1 }
      prev_chrom = $1; mc += $5; cov += $6 }
    END { if (started) print chrom, window, window + B, mc, cov }' "$cg_file" | gzip > "$bins_file.tmp"

if [ "$make_cg" = 1 ]; then
    echo "[$(date +%T)] $name: bgzip and tabix"
    bgzip -c "$cg_file" > "$out_dir/$name.CG.tsv.gz.tmp"
    mv "$out_dir/$name.CG.tsv.gz.tmp" "$out_dir/$name.CG.tsv.gz"
    tabix -f -s1 -b2 -e2 "$out_dir/$name.CG.tsv.gz"
fi

mv "$bins_file.tmp" "$bins_file"
echo "[$(date +%T)] $name: done"
