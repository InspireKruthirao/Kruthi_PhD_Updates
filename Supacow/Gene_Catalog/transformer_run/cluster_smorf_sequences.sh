#!/bin/bash
# Supacow version of Urban_Soil/Pixi_Env/cluster_smorf_sequences.sh: clusters the
# 445,401 cow smORFs by sequence (MMseqs2, >= 50% identity over >= 80% coverage)
# for predict_function.py --clusters, so the grouped 5-fold split keeps similar
# sequences in the same fold. Every smORF of the FASTA is in the neighbourhood
# database, so no ID filter is needed (Urban Soil took the IDs from the ESM file).
#   mqsub --no-email -t 8 -m 32 --hours 4 -- bash cluster_smorf_sequences.sh
# Output: $OUT/smorf_sequence_clusters_50id.tsv (representative <TAB> member)
set -eo pipefail
W=/mnt/hpccs01/work/microbiome/users/kruthi/intermediate_results/supacow/Gene_Catalog
FASTA=$W/smorfs/COW_100AA_SMORFs_sequences.faa.gz
OUT=$W/transformer_run
MMSEQS=/home/n12228516/.conda/envs/mmseqs2/bin/mmseqs
T=${TMPDIR:-/tmp}/seqclust
MIN_ID=0.5
COV=0.8

mkdir -p "$OUT" "$T"
cp "$FASTA" "$T/smorfs.faa.gz"   # eResearch rule: read from the node's local disk
"$MMSEQS" easy-cluster "$T/smorfs.faa.gz" "$T/clu" "$T/tmp" --min-seq-id $MIN_ID -c $COV --cov-mode 0 \
    -s 7.5 --threads "${NCPUS:-8}" > "$OUT/mmseqs_cluster.log" 2>&1
cp "$T/clu_cluster.tsv" "$OUT/smorf_sequence_clusters_50id.tsv"
echo "clusters: $(cut -f1 "$OUT/smorf_sequence_clusters_50id.tsv" | sort -u | wc -l) for $(wc -l < "$OUT/smorf_sequence_clusters_50id.tsv") smORFs"
