#!/bin/sh
set -eu
in="$1"
out="$2"
gzip -dc "$in" | awk -F'\t' 'BEGIN{OFS="\t"; lo=9461209; hi=11491352} NR==1 || ($1=="19" && $2>=lo && $2<=hi)' > "$out"
