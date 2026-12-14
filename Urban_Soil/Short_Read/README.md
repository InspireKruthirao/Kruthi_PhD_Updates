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
| `02_contig_stats.py` | per sample and assembly (long read, short read, and the long-read contigs in MAGs: all bins / medium + high quality, see `../MAGs/`): contigs, N50, genes per contig, % genes with all 5 neighbours on both sides, mean neighbours (0-10), also for small genes (<= 100 aa) |
| `submit_contig_stats.sh` | runs `02_contig_stats.py` on all samples once Prodigal is done |

Outputs: `/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/` (`Prodigal/<s>/`, `contig_stats_per_sample.tsv`, `contig_stats_summary.tsv`).

## Step 1 results (job 30599373, 14/12/2026)

Tables: `results/contig_stats_summary.tsv` (pooled), `results/contig_stats_per_sample.tsv`. Job 30137821 (10/12) hung: workers forked after polars started its threads; fixed by using spawn (s25 test 30599294: 2.4 min).

All 58 samples pooled:

| | Long read | Long-read MQ MAGs | Short read |
|---|---|---|---|
| contigs | 5.0 M | 0.2 M | 237 M |
| assembled | 233 Gb | 35 Gb | 144 Gb |
| N50 (median of samples) | 69.5 kb | 297.8 kb | 0.6 kb |
| genes | 265 M | 35 M | 313 M |
| genes per contig | 52.9 | 174.2 | 1.3 |
| % genes alone on their contig | 0.0 | 0.0 | 55.5 |
| % genes with all 5 neighbours on both sides | 81.3 | 94.3 | 0.3 |
| mean neighbours (of 10) | 9.43 | 9.83 | 0.68 |
| % genes partial | 2.4 | 0.7 | 91.6 |
| small genes (<= 100 aa): % with all 5 + 5 | 75.6 | 90.0 | 0.1 |

Per sample: short read 0.1-0.7% of genes with the full window (long read 71-88%), N50 0.5-0.8 kb (long read 42-116 kb), 0.3-4.5 Gb assembled (s25 smallest, 303 Mb; long read 2.8-5.9 Gb).

Short-read contigs carry almost no gene neighbourhood: half the genes are alone on their contig and 92% are cut by a contig end. The neighbourhood rules will have almost nothing to use, so short-read predictions would rest on ESM-2 (which the MAG test shows holds up when neighbours are lost, `../MAGs/`).

## Next (after step 1)

2. Gene catalogue and smORFs for the short-read assemblies (GMSC-mapper; eggNOG reused from the long-read catalogue where genes match)
3. Neighbourhood database (smORFs in >= 6 samples) and the same prediction rules, grouped 5-fold by 50% sequence clusters
4. Match smORFs between long and short read by sequence: accuracy and coverage side by side
