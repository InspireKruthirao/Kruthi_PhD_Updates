#!/bin/bash
# Submit 02_contig_stats.py (all 58 samples, long- and short-read) as one
# 16-CPU queue job, once 01_prodigal_sr.sh has finished for every sample.
#   bash submit_contig_stats.sh
# Results: /work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/contig_stats_{per_sample,summary}.tsv
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
PY="$HERE/../Pixi_Env/.pixi/envs/default/bin/python"
OUT=/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read
done=$(ls "$OUT"/Prodigal/*/*_orfs.fna.gz 2>/dev/null | wc -l)
[ "$done" -eq 58 ] || { echo "Prodigal finished for $done of 58 samples: wait"; exit 1; }
mqsub --no-email --bg -t 16 -m 64 --hours 6 -- \
    bash -c "cd $OUT && $PY -u $HERE/02_contig_stats.py --cpus 16 --out contig_stats > contig_stats.log 2>&1"
