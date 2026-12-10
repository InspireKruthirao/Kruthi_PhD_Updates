# Urban Soil: whole assemblies vs MAGs

**Question:** if we only had MAGs (as for the cow data), how many smORFs and how much accuracy would we lose?

The Urban Soil MAGs are SemiBin bins of the **same long-read assemblies** used for the main results, so a MAG contig is exactly an assembly contig. Keeping only the smORF occurrences on MAG contigs therefore changes nothing else: each kept occurrence has the same neighbourhood, and smORFs only lose occurrences (or disappear if none are left). This separates the effect of binning from the effect of short contigs, which are mixed together in the cow MAGs.

## Data

| What | Where |
|---|---|
| MAG FASTA files (medium + high quality) | `/work/microbiome/urban_soil/data/UrbanSoilMAGs/<sample>/SemiBin_<n>.fa.gz` |
| Contig -> bin, every SemiBin bin | `/work/microbiome/urban_soil/data/UrbanSoilTables/all_mags_info/<s>_contig_bins.tsv` |
| MAG quality (CheckM2, GTDB, dRep) | `/work/microbiome/urban_soil/data/UrbanSoilTables/MQ_mags.tsv`: 7,949 MAGs (6,635 medium, 1,314 high quality) |

Two versions, so no data is left out:
- **all**: every SemiBin bin (any quality)
- **mq**: medium and high quality MAGs only (the usual MIMAG standard)

## Scripts

| Script | What it does |
|---|---|
| `mag_contigs.py` | which contigs are in a MAG (`all` or `mq`); `sample1` -> `s1` |
| `01_filter_db_to_mags.py` | copy of the smORF neighbourhood database with only occurrences on MAG contigs, plus the matching ESM-2 embeddings (no GPU needed) |
| `run_mag_predictions.sh all\|mq` | one queue job: filter, then predict with the same rules and strict test as the long-read run (C027, C028, C559, C595 + cutoffs, C619, switch rules AX) |

Checks done before the full run (300 smORFs of the real database): every kept occurrence matches its own contig's neighbours in the original database by side, distance and gap (1,327 of 1,327); the MAG lists match the MAG files (cpsnj01, sample1) and the bin numbers match the SemiBin file names.

Outputs: `/work/microbiome/users/kruthi/intermediate_results/urban_soil_mags/<all|mq>/` (filtered database, `filter.log`, `predict.log`, `combinations_results.csv`, `predictions_all_smorfs.tsv`). The contig statistics (`../Short_Read/02_contig_stats.py`) also report the MAG contigs (`long_read_MAGs_all`, `long_read_MAGs_mq`).

## Jobs

| Job | What | Date |
|---|---|---|
| 30137698 | filter + predict, all bins | 10/12/2026 |
| 30137700 | filter + predict, medium + high quality MAGs | 10/12/2026 |

## Early numbers (300-smORF test, medium + high quality MAGs)

31% of occurrences are on MAG contigs, but 89% of smORFs (and 89% of annotated smORFs) keep at least one occurrence. Full results to follow.
