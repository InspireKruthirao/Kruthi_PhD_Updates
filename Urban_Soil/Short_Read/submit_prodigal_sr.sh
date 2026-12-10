#!/bin/bash
# Submit 01_prodigal_sr.sh for all 58 short-read assemblies, one 1-CPU queue
# job each (as the long-read array job: 1 CPU, 8 GB, 12 h). Run from inside
# mqyolo (needs --ro-paths /work/microbiome/urban_soil and --rw-paths
# /work/microbiome/users/kruthi). Safe to rerun: finished samples are skipped.
#   bash submit_prodigal_sr.sh
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SR=/work/microbiome/urban_soil/data/sr_contig
OUT=/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/Prodigal
mkdir -p "$OUT/logs"

CMDS="$OUT/logs/prodigal_commands.txt"
: > "$CMDS"
for f in "$SR"/*_final.contigs.fa.gz; do
    sr=$(basename "$f" _final.contigs.fa.gz)
    sample=${sr/#sample/s}   # sample1 -> s1, the long-read name; others unchanged
    [ -s "$OUT/$sample/${sample}_orfs.fna.gz" ] && continue
    echo "bash $HERE/01_prodigal_sr.sh $f $sample $OUT > $OUT/logs/$sample.log 2>&1" >> "$CMDS"
done
echo "$(wc -l < "$CMDS") samples to run"
[ -s "$CMDS" ] || exit 0
# array job: task i runs line i (--command-file chunking does not work inside mqyolo)
mqsub --no-email --bg -t 1 -m 8 --hours 12 --array "$(wc -l < "$CMDS")" -- \
    bash -c "eval \"\$(sed -n \"\${PBS_ARRAY_INDEX}p\" $CMDS)\""
