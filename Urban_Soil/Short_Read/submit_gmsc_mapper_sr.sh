#!/bin/bash
# Submit 03_gmsc_mapper_sr.sh for all 58 short-read assemblies as one array job
# (8 CPUs, 32 GB, 24 h per sample; the long-read run peaked at ~15 GB per
# sample). Run from inside mqyolo with --ro-paths /work/microbiome/urban_soil
# and --rw-paths /work/microbiome/users/kruthi. Safe to rerun: finished
# samples (done.txt) are skipped.
#   bash submit_gmsc_mapper_sr.sh            # all samples not yet done
#   bash submit_gmsc_mapper_sr.sh s25        # only the listed samples
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
SR=/work/microbiome/urban_soil/data/sr_contig
OUT=/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/GMSC_mapper
THREADS=8
mkdir -p "$OUT/logs"

CMDS="$OUT/logs/gmsc_commands.txt"
: > "$CMDS"
for f in "$SR"/*_final.contigs.fa.gz; do
    sr=$(basename "$f" _final.contigs.fa.gz)
    sample=${sr/#sample/s}   # sample1 -> s1, the long-read name; others unchanged
    if [ $# -gt 0 ] && [[ ! " $* " == *" $sample "* ]]; then continue; fi
    [ -f "$OUT/$sample/done.txt" ] && continue
    echo "bash $HERE/03_gmsc_mapper_sr.sh $f $sample $OUT $THREADS > $OUT/logs/$sample.log 2>&1" >> "$CMDS"
done
n=$(wc -l < "$CMDS")
echo "$n samples to run"
[ "$n" -gt 0 ] || exit 0
# array job: task i runs line i (--command-file chunking does not work inside mqyolo)
mqsub --no-email --bg -t $THREADS -m 32 --hours 24 --array "$n" -- \
    bash -c "eval \"\$(sed -n \"\${PBS_ARRAY_INDEX}p\" $CMDS)\""
