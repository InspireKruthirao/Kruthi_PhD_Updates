# Urban Soil: long-read vs short-read assemblies

The same 58 Urban Soil samples were assembled twice:

| | Long read (current results) | Short read |
|---|---|---|
| Assemblies | `/work/microbiome/urban_soil/data/UrbanSoilAssemblies/<s>_medaka_polypolish.fasta.PolcaCorrected.fa.gz` | `/work/microbiome/urban_soil/data/sr_contig/<s>_final.contigs.fa.gz` (MEGAHIT) |
| Sample names | `s1` ... `s30`, `cpsnj01` ..., `snj01` ... | `sample1` ... `sample30`, others the same |

Short-read outputs use the long-read sample names (`sample1` -> `s1`) so the two pair by name.

Goal: run the smORF function prediction on the short-read assemblies and compare it with long read on the same smORFs, to see how much the method depends on long contigs (most public metagenomes are short read).

## Step 1: contig statistics (this folder)

| Script | What it does |
|---|---|
| `01_prodigal_sr.sh` | Prodigal `-p meta` on one short-read assembly, as the long-read run (`Gene_Catalog/run_prodigal.pbs`); outputs reused in step 2 |
| `submit_prodigal_sr.sh` | all 58 samples as one array job (1 CPU, 8 GB, 12 h per sample); finished samples are skipped |
| `02_contig_stats.py` | per sample and assembly: contigs, N50, genes per contig, % genes with all 5 neighbours on both sides, mean neighbours (0-10), also for small genes (<= 100 aa) |
| `submit_contig_stats.sh` | runs `02_contig_stats.py` on all samples once Prodigal is done |

Outputs: `/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/` (`Prodigal/<s>/`, `contig_stats_per_sample.tsv`, `contig_stats_summary.tsv`).

## Next (after step 1)

2. Gene catalogue and smORFs for the short-read assemblies (GMSC-mapper; eggNOG reused from the long-read catalogue where genes match)
3. Neighbourhood database (smORFs in >= 6 samples) and the same prediction rules, grouped 5-fold by 50% sequence clusters
4. Match smORFs between long and short read by sequence: accuracy and coverage side by side
