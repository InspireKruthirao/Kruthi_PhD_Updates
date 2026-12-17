#!/bin/bash
# GMSC-mapper on one Urban Soil short-read (MEGAHIT) assembly, with the same
# settings as the long-read run (Urban_Soil/SmORF_Catalog/Run_GMSC_MAPPER.sh:
# --tool diamond, same GMSC 90AA database). Skips a sample that is already done.
#
#   bash 03_gmsc_mapper_sr.sh <assembly.fa.gz> <sample> <out_dir> [threads]
#   e.g. bash 03_gmsc_mapper_sr.sh .../sr_contig/sample25_final.contigs.fa.gz s25 .../GMSC_mapper 8
#
# <sample> is the LONG-READ sample name (s25 for sample25), as in step 1.
# Output: <out_dir>/<sample>/ (predicted.filterd.smorf.faa [GMSC-mapper's
# spelling], mapped.smorfs.faa, alignment/quality/habitat/taxonomy/domain
# .out.smorfs.tsv, summary.txt), done.txt when finished.
# GMSC-mapper already keeps only complete smORFs (all partial=00 in the
# headers, as in the long-read run), so no partial filter is needed later.
set -euo pipefail
ASSEMBLY=$1 SAMPLE=$2 OUT=$3/$2 THREADS=${4:-8}
ENV=/home/n12228516/.conda/envs/gmscmapper/bin
DB=/home/n12228516/tools/GMSC-mapper_git_version/db
export PATH="$ENV:$PATH"   # gmsc-mapper, diamond, prodigal from the gmscmapper env

if [ -f "$OUT/done.txt" ]; then
    echo "$SAMPLE: already done"
    exit 0
fi
rm -rf "$OUT"   # a half-finished earlier attempt
echo "$SAMPLE: $(date) start ($ASSEMBLY, $THREADS threads)"
gmsc-mapper -i "$ASSEMBLY" -o "$OUT" --dbdir "$DB" -t "$THREADS" --tool diamond
touch "$OUT/done.txt"
echo "$SAMPLE: $(date) done"
