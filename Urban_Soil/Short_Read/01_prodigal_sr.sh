#!/bin/bash
# Prodigal on one Urban Soil short-read (MEGAHIT) assembly, exactly as the
# long-read run (Urban_Soil/Gene_Catalog/run_prodigal.pbs: prodigal -p meta,
# GenBank coords + proteins + nucleotide ORFs), outputs gzipped like the
# long-read ones. Skips a sample that is already done.
#
#   bash 01_prodigal_sr.sh <assembly.fa.gz> <sample> <out_dir>
#   e.g. bash 01_prodigal_sr.sh .../sr_contig/sample1_final.contigs.fa.gz s1 .../Prodigal
#
# <sample> is the LONG-READ sample name (s1 for sample1, as in
# assembly_list.txt), so long- and short-read files pair by name.
# Output: <out_dir>/<sample>/<sample>_{coords.gbk,proteins.faa,orfs.fna}.gz
set -euo pipefail
ASSEMBLY=$1 SAMPLE=$2 OUT=$3/$2
PRODIGAL=/home/n12228516/.conda/envs/kruthi/bin/prodigal

if [ -s "$OUT/${SAMPLE}_orfs.fna.gz" ]; then
    echo "$SAMPLE: already done"
    exit 0
fi
WORK=$(mktemp -d "${TMPDIR:-/tmp}/prodigal_${SAMPLE}.XXXX")
trap 'rm -rf "$WORK"' EXIT
echo "$SAMPLE: $(date) start ($ASSEMBLY)"
gunzip -c "$ASSEMBLY" > "$WORK/$SAMPLE.fna"
"$PRODIGAL" -p meta -i "$WORK/$SAMPLE.fna" -o "$WORK/${SAMPLE}_coords.gbk" \
    -a "$WORK/${SAMPLE}_proteins.faa" -d "$WORK/${SAMPLE}_orfs.fna" -q
rm "$WORK/$SAMPLE.fna"
gzip "$WORK"/${SAMPLE}_*
mkdir -p "$OUT"
mv "$WORK"/${SAMPLE}_coords.gbk.gz "$WORK"/${SAMPLE}_proteins.faa.gz "$OUT/"
mv "$WORK"/${SAMPLE}_orfs.fna.gz "$OUT/"   # last: its presence marks the sample done
echo "$SAMPLE: $(date) done"
