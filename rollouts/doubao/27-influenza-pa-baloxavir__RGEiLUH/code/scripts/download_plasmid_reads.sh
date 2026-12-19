#!/bin/bash
set -u
cd /app
for run in SRR35949763 SRR35949762; do
  url=$(awk -F '\t' -v r="$run" '$1==r {split($7,a,";"); print "https://" a[1]}' analysis/data/ena_PRJNA1068360_runs.tsv)
  out="analysis/data/reads/PRJNA1068360/${run}_1.fastq.gz"
  echo "$run $url"
  curl -L --fail --retry 5 --retry-all-errors --max-time 1800 -sS "$url" -o "$out.tmp" && mv "$out.tmp" "$out"
  echo "DONE $run $(stat -c %s "$out")"
done
