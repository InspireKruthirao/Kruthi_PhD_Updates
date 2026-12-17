#!/bin/bash
# Run 04_smorf_resource_sr.py (short-read smORF resource, as long-read
# Create_resource_files.py via run_create_resource_pad9.pbs: 4 CPUs, 512 GB, 48 h)
# as one queue job. Needs /work/microbiome/shanghai_dogs visible in mqyolo
# (--ro-paths) for the fasta.py/lib.py helpers.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT=/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/GMSC_mapper/SMORF_resource
mkdir -p "$OUT"
mqsub --no-email --bg -t 4 -m 512 --hours 48 -- \
    bash -c "/home/n12228516/.conda/envs/kruthi/bin/python3 -u $HERE/04_smorf_resource_sr.py > $OUT/create_resource.log 2>&1"
