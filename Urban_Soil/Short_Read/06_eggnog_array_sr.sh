#!/bin/bash
# eggNOG-mapper on one short-read sample (array task i = line i of the protein
# list). Same as the long-read run (egg_nog/eggnog2_array.sh): emapper -m diamond,
# --itype proteins, --cpu 12, the same eggNOG database copied to local scratch,
# --resume. Only differences: short-read paths, and the Prodigal proteins are
# gzipped here, so they are unzipped to local scratch first (long read used
# plain .faa). Writes done.txt when finished; a sample with done.txt is skipped.
#   submitted by 06_submit_eggnog_sr.sh
set -euo pipefail
PROTEIN_LIST=/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/egg_nog/protein_list.txt
DATA_DIR_SHARED=/work/microbiome/users/kruthi/intermediate_results/egg_nog/databases
OUTPUT_DIR=/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/egg_nog/results
export PATH=/home/n12228516/.conda/envs/eggnog212/bin:$PATH

PROTEIN=$(sed -n "${PBS_ARRAY_INDEX:-1}p" "$PROTEIN_LIST")
if [ -z "$PROTEIN" ]; then
    echo "No protein file found for array index ${PBS_ARRAY_INDEX:-1}"
    exit 1
fi

SAMPLE=$(basename "$PROTEIN" _proteins.faa.gz)
SAMPLE_OUT="${OUTPUT_DIR}/${SAMPLE}"
if [ -f "$SAMPLE_OUT/done.txt" ]; then
    echo "$SAMPLE: already done"
    exit 0
fi
mkdir -p "$SAMPLE_OUT"

# copy DB to local scratch (as long read)
SCRATCH=${TMPDIR:?TMPDIR not set}
export EGGNOG_DATA_DIR="${SCRATCH}/eggnog_data"
mkdir -p "$EGGNOG_DATA_DIR"
echo "$(date) copying eggnog DB files to ${EGGNOG_DATA_DIR} ..."
for f in eggnog.db eggnog_proteins.dmnd eggnog.taxa.db eggnog.taxa.db.traverse.pkl; do
    cp "${DATA_DIR_SHARED}/$f" "$EGGNOG_DATA_DIR/"
done
echo "$(date) copy done"

INPUT="${SCRATCH}/${SAMPLE}_proteins.faa"
zcat "$PROTEIN" > "$INPUT"

echo "$(date) processing ${SAMPLE} ($(grep -c '>' "$INPUT") proteins)"
emapper.py \
    -m diamond \
    --itype proteins \
    --cpu 12 \
    --data_dir "$EGGNOG_DATA_DIR" \
    -i "$INPUT" \
    --output "$SAMPLE" \
    --output_dir "$SAMPLE_OUT" \
    --resume
gzip -f "$SAMPLE_OUT/$SAMPLE".emapper.* "$SAMPLE_OUT/$SAMPLE".log 2>/dev/null || true
touch "$SAMPLE_OUT/done.txt"
echo "$(date) finished ${SAMPLE}"
