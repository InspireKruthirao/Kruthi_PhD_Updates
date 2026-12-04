#!/bin/bash
# Clusters the 156,109 smORFs of the prediction runs by sequence (MMseqs2,
# >= 50% identity over >= 80% coverage), for predict_function.py --clusters:
# the grouped 5-fold split then also keeps similar sequences in the same fold,
# so the ESM-2 rules (AU, AV) cannot score by recognising a near-copy of a
# training smORF.
#   bash cluster_smorf_sequences.sh      (inside a PBS job: 8 CPUs, 32 GB)
# Output: transformer_run_seqgroup/smorf_sequence_clusters_50id.tsv
#         (representative <TAB> member, one line per smORF)
set -eo pipefail
ENV=/mnt/hpccs01/home/n12228516/Kruthi_PhD_Updates/Urban_Soil/Pixi_Env
FASTA=/work/microbiome/users/kruthi/GMSC_MAPPER_urbansoil/UrbanSoil_SMORF_resource/UrbanSoil_100AA_SMORFs_sequences.faa.gz
IDS_FROM=$ENV/transformer_run/esm_embeddings_esm2_t33_650M_UR50D.npz  # IDs of the smORFs in the runs
MMSEQS=/home/n12228516/.conda/envs/mmseqs2/bin/mmseqs
OUT=$ENV/transformer_run_seqgroup
T=${TMPDIR:-/tmp}/seqclust
MIN_ID=0.5
COV=0.8

mkdir -p "$OUT" "$T"
cp "$FASTA" "$T/all.faa.gz"   # eResearch rule: read from the node's local disk
"$ENV/.pixi/envs/default/bin/python" - "$IDS_FROM" "$T/all.faa.gz" "$T/smorfs.faa" <<'EOF'
import gzip, sys
import numpy as np
ids = set(np.load(sys.argv[1])["ids"].tolist())
n, keep = 0, False
with gzip.open(sys.argv[2], "rt") as fh, open(sys.argv[3], "w") as out:
    for line in fh:
        if line.startswith(">"):
            keep = line[1:].split(None, 1)[0] in ids
            n += keep
        if keep:
            out.write(line)
print(f"{n:,} of {len(ids):,} smORF sequences extracted", flush=True)
EOF
"$MMSEQS" easy-cluster "$T/smorfs.faa" "$T/clu" "$T/tmp" --min-seq-id $MIN_ID -c $COV --cov-mode 0 \
    -s 7.5 --threads "${NCPUS:-8}" > "$OUT/mmseqs_cluster.log" 2>&1
cp "$T/clu_cluster.tsv" "$OUT/smorf_sequence_clusters_50id.tsv"
echo "clusters: $(cut -f1 "$OUT/smorf_sequence_clusters_50id.tsv" | sort -u | wc -l) for $(wc -l < "$OUT/smorf_sequence_clusters_50id.tsv") smORFs"
