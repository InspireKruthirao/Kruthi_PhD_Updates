#!/bin/bash
# "What if we only had the MAGs?" on Urban Soil: filter the smORF neighbourhood
# database to occurrences on MAG contigs (01_filter_db_to_mags.py), then run the
# main prediction rules with the same strict test as the long-read run
# (grouped 5-fold by 50% sequence clusters, saved ESM-2 embeddings, CPU only).
#   bash run_mag_predictions.sh all   # every SemiBin bin
#   bash run_mag_predictions.sh mq    # medium + high quality MAGs (7,949)
# Submits one queue job (16 CPUs, 100 GB). Outputs:
#   /work/microbiome/users/kruthi/intermediate_results/urban_soil_mags/<quality>/
#   (smorf_neighbourhoods_mags_<quality>.sqlite, combinations_results.csv, ...)
set -euo pipefail
Q=${1:?quality: all or mq}
HERE="$(cd "$(dirname "$0")" && pwd)"
ENV="$HERE/../Pixi_Env"
DB=/work/microbiome/users/kruthi/intermediate_results/urban_soil/Neighbourhood_Analysis_SQL/smorf_neighbourhoods.sqlite
FASTA=/work/microbiome/users/kruthi/GMSC_MAPPER_urbansoil/UrbanSoil_SMORF_resource/UrbanSoil_100AA_SMORFs_sequences.faa.gz
CLUSTERS=$ENV/transformer_run_seqgroup/smorf_sequence_clusters_50id.tsv
EMB=esm_embeddings_esm2_t33_650M_UR50D.npz
OUT=/work/microbiome/users/kruthi/intermediate_results/urban_soil_mags/$Q
# original method, neighbourhood ML, ESM-2 (+ cutoffs), stacked + ESM-2, switch rules
RULES=C027,C028,C559,C595,C597,C599,C601,C603,C605,C619,AX
mkdir -p "$OUT"

cat > "$OUT/job.sh" <<EOF
set -eo pipefail
cd "$OUT"
cp "$DB" "$FASTA" "\$TMPDIR/"   # eResearch rule: read databases from the node's local disk
"$ENV/.pixi/envs/default/bin/python" -u "$HERE/01_filter_db_to_mags.py" "\$TMPDIR/$(basename "$DB")" \
    "\$TMPDIR/smorf_neighbourhoods_mags_$Q.sqlite" --quality $Q \
    --esm "$ENV/transformer_run/$EMB" --esm-out "$OUT/$EMB" > filter.log 2>&1
cp "\$TMPDIR/smorf_neighbourhoods_mags_$Q.sqlite" "$OUT/"
"$ENV/.pixi/envs/transformer/bin/python" -u "$ENV/predict_function.py" "\$TMPDIR/smorf_neighbourhoods_mags_$Q.sqlite" \
    --save --only $RULES --fasta "\$TMPDIR/$(basename "$FASTA")" --clusters "$CLUSTERS" > predict.log 2>&1
EOF
mqsub --no-email --bg -t 16 -m 100 --hours 8 -- bash "$OUT/job.sh"
