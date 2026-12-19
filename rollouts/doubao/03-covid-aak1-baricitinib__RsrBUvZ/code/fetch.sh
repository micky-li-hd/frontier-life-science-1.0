#!/bin/sh
set -eu
url=$1
out=$2
tmp="$out.tmp"
curl --http1.1 -A 'Mozilla/5.0' -L --retry 8 --retry-all-errors --retry-delay 2 --connect-timeout 20 --max-time 600 -sS "$url" -o "$tmp"
mv "$tmp" "$out"
