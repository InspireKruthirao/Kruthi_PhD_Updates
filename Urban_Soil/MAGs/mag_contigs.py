"""Which Urban Soil long-read contigs are in a MAG (SemiBin bins of the
long-read assemblies, /work/microbiome/urban_soil/data/UrbanSoilMAGs).

    from mag_contigs import mag_contigs
    contigs = mag_contigs("mq")   # {sample: {contig, ...}}, long-read names

quality:
  "all" - every SemiBin bin (UrbanSoilTables/all_mags_info/<s>_contig_bins.tsv)
  "mq"  - medium or high quality MAGs only (UrbanSoilTables/MQ_mags.tsv,
          6,635 medium + 1,314 high = 7,949; the same bins as the .fa.gz
          files in UrbanSoilMAGs/<sample>/)
Contig names are as in the assemblies (contig_5334_polypolish); the smORF
neighbourhood database drops the suffix (contig_5334): use base=True.
Samples use the long-read names (s1, not sample1).
"""
from pathlib import Path

import polars as pl

TABLES = Path("/work/microbiome/urban_soil/data/UrbanSoilTables")


def lr_name(sample):
    """sample1 -> s1 (long-read name); others unchanged"""
    return f"s{sample[6:]}" if sample.startswith("sample") and sample[6:].isdigit() else sample


def mag_contigs(quality="all", base=False):
    bins = pl.concat([
        pl.read_csv(f, separator="\t", schema={"contig": pl.String, "bin": pl.Int64})
        .with_columns(sample=pl.lit(f.name.removesuffix("_contig_bins.tsv")))
        for f in sorted((TABLES / "all_mags_info").glob("*_contig_bins.tsv"))])
    if quality == "mq":
        mq = (pl.read_csv(TABLES / "MQ_mags.tsv", separator="\t", columns=["Sample", "Mag ID"])
              .select(sample=pl.col("Sample").map_elements(lr_name, return_dtype=pl.String),
                      bin=pl.col("Mag ID").str.extract(r"SemiBin_(\d+)$").cast(pl.Int64)))
        bins = bins.join(mq, on=["sample", "bin"], how="semi")
    elif quality != "all":
        raise ValueError(f"quality must be 'all' or 'mq', not {quality!r}")
    if base:
        bins = bins.with_columns(pl.col("contig").str.replace(r"_polypolish$", ""))
    return {s: set(g["contig"].to_list()) for (s,), g in bins.group_by("sample")}
