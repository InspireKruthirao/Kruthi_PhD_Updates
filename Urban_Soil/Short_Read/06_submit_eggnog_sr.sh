#!/bin/bash
# Submit 06_eggnog_array_sr.sh for the short-read samples as one array job
# (12 CPUs as long read; 64 GB, 72 h per sample: the long-read run took ~19 h
# per sample and short read has more genes). Run from inside mqyolo.
# Safe to rerun: finished samples (done.txt) are skipped.
#   bash 06_submit_eggnog_sr.sh            # all samples not yet done
#   bash 06_submit_eggnog_sr.sh s25        # only the listed samples
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
PRODIGAL=/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/Prodigal
OUT=/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/egg_nog
mkdir -p "$OUT/results" "$OUT/logs"

LIST="$OUT/protein_list.txt"
: > "$LIST"
for f in "$PRODIGAL"/*/*_proteins.faa.gz; do
    sample=$(basename "$f" _proteins.faa.gz)
    if [ $# -gt 0 ] && [[ ! " $* " == *" $sample "* ]]; then continue; fi
    [ -f "$OUT/results/$sample/done.txt" ] && continue
    echo "$f" >> "$LIST"
done
n=$(wc -l < "$LIST")
echo "$n samples to run"
[ "$n" -gt 0 ] || exit 0
if [ "$n" -eq 1 ]; then   # a PBS array needs >= 2 tasks; one sample runs as a plain job (index 1)
    mqsub --no-email --bg -t 12 -m 64 --hours 72 -- \
        bash -c "bash $HERE/06_eggnog_array_sr.sh > $OUT/logs/task_1.log 2>&1"
else
    mqsub --no-email --bg -t 12 -m 64 --hours 72 --array "$n" -- \
        bash -c "bash $HERE/06_eggnog_array_sr.sh > $OUT/logs/task_\${PBS_ARRAY_INDEX}.log 2>&1"
fi
