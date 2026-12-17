#!/bin/bash
# Run 05_build_orf_catalog_sr.py (short-read ORF table, as long-read
# 01_Build_urban_soil_orf_catalog.sh) as one queue job.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT=/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/Gene_Catalog
mkdir -p "$OUT"
mqsub --no-email --bg -t 4 -m 32 --hours 24 -- \
    bash -c "/home/n12228516/.conda/envs/kruthi/bin/python3 -u $HERE/05_build_orf_catalog_sr.py > $OUT/build_orf_catalog.log 2>&1"
