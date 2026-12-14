#!/usr/bin/env python3
"""
Long-read vs short-read Urban Soil assemblies of the same 58 samples: how
much gene neighbourhood does each keep?

Per sample and assembly (long read, short read, and the long-read contigs
that are in a MAG: every SemiBin bin, and medium/high-quality MAGs only):
  contigs, assembled Mb, N50 (kb), % of bp in contigs >= 10 kb
  genes (Prodigal -p meta), genes per contig, % genes alone on their contig,
  % genes with all 5 neighbours on BOTH sides (the window the smORF
  neighbourhood rules use), mean neighbours available (0-10), % partial genes
  and the same for small genes (<= 100 aa, a proxy for smORFs).

    Urban_Soil/Pixi_Env/.pixi/envs/default/bin/python 02_contig_stats.py [--cpus 16] [--out contig_stats]

Writes <out>_per_sample.tsv (one row per sample x assembly, raw counts) and
<out>_summary.tsv (all samples pooled). Gene order along a contig comes from
Prodigal's ID suffix (<contig>_<n>: n-th gene on the contig).
"""
import argparse
import subprocess
import sys
from multiprocessing import get_context
from pathlib import Path

import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "MAGs"))
from mag_contigs import mag_contigs  # noqa: E402

BIN = "/home/n12228516/.conda/envs/kruthi/bin"
LR_ASM = "/work/microbiome/urban_soil/data/UrbanSoilAssemblies/{s}_medaka_polypolish.fasta.PolcaCorrected.fa.gz"
SR_ASM = "/work/microbiome/urban_soil/data/sr_contig/{sr}_final.contigs.fa.gz"
LR_GENES = "/work/microbiome/users/kruthi/intermediate_results/urban_soil/{s}/{s}_orfs.fna.gz"
SR_GENES = "/work/microbiome/users/kruthi/intermediate_results/urban_soil_short_read/Prodigal/{s}/{s}_orfs.fna.gz"
ASSEMBLY_LIST = "/work/microbiome/users/kruthi/intermediate_results/urban_soil/assembly_list.txt"
WINDOW = 5          # genes per side used by the neighbourhood rules
SMALL_AA = 100      # small genes: <= 100 aa (smORF-sized)
LONG_CONTIG = 10_000


def samples():
    """Long-read sample names; the short-read name is sampleN for sN"""
    names = [Path(l.strip()).name.split("_medaka")[0] for l in open(ASSEMBLY_LIST) if l.strip()]
    return [(s, f"sample{s[1:]}" if s[1:].isdigit() and s.startswith("s") else s) for s in names]


def run(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True,
                          executable="/bin/bash").stdout


def contig_lengths(path):
    out = run(f"{BIN}/seqkit fx2tab -n -i -l -j 2 {path}")
    rows = [l.split("\t") for l in out.splitlines() if l]
    return pl.DataFrame({"contig": [r[0] for r in rows], "length": [int(r[1]) for r in rows]})


def genes(path):
    """One row per gene: contig, n (order on the contig), aa length, partial"""
    out = run(f"zcat {path} | grep '^>'")
    rows = [l[1:].split(" # ") for l in out.splitlines()]
    df = pl.DataFrame({"id": [r[0] for r in rows], "start": [int(r[1]) for r in rows],
                       "end": [int(r[2]) for r in rows], "attr": [r[4] for r in rows]})
    return df.select(
        contig=pl.col("id").str.replace(r"_\d+$", ""),
        n=pl.col("id").str.extract(r"_(\d+)$").cast(pl.Int64),
        aa=((pl.col("end") - pl.col("start") + 1) // 3 - 1),
        partial=pl.col("attr").str.extract(r"partial=(\d\d)") != "00")


def stats(task):
    """Rows for one assembly; for long read also its MAG subsets"""
    sample, assembly, asm_path, gene_path, mags = task   # mags: {quality: contigs of this sample}
    contigs, g = contig_lengths(asm_path), genes(gene_path)
    rows = [measure(sample, assembly, contigs, g)]
    if assembly == "long_read":
        for q, keep in mags.items():
            keep = pl.Series(sorted(keep), dtype=pl.String)
            rows.append(measure(sample, f"long_read_MAGs_{q}", contigs.filter(pl.col("contig").is_in(keep)),
                                g.filter(pl.col("contig").is_in(keep))))
    return rows


def measure(sample, assembly, contigs, g):
    row = {"sample": sample, "assembly": assembly}
    lengths = contigs["length"].sort(descending=True)
    total = int(lengths.sum())
    n50 = int(lengths.filter(lengths.cum_sum() >= total / 2)[0]) if total else 0
    row.update(contigs=len(lengths), bp=total, n50=n50,
               bp_in_long_contigs=int(lengths.filter(lengths >= LONG_CONTIG).sum()))
    g = g.with_columns(on_contig=pl.len().over("contig"))
    g = g.with_columns(up=pl.min_horizontal(pl.col("n") - 1, WINDOW),
                       down=pl.min_horizontal(pl.col("on_contig") - pl.col("n"), WINDOW))
    for prefix, sub in (("", g), ("small_", g.filter(pl.col("aa") <= SMALL_AA))):
        row.update({f"{prefix}genes": sub.height,
                    f"{prefix}alone": int((sub["on_contig"] == 1).sum()),
                    f"{prefix}full_window": int(((sub["up"] == WINDOW) & (sub["down"] == WINDOW)).sum()),
                    f"{prefix}neighbours": int((sub["up"] + sub["down"]).sum()),
                    f"{prefix}partial": int(sub["partial"].sum())})
    row["contigs_with_genes"] = g["contig"].n_unique()
    print(f"  {sample} {assembly}: {row['contigs']:,} contigs, N50 {n50:,} bp, {row['genes']:,} genes", flush=True)
    return row


def summarise(df):
    pct = lambda a, b: (pl.col(a) / pl.col(b) * 100).round(1)
    return df.select(
        "assembly", "samples" if "samples" in df.columns else pl.lit(None).alias("samples"),
        contigs="contigs", assembled_Mb=(pl.col("bp") / 1e6).round(0),
        **({"N50_kb_median": "n50_kb_median"} if "n50_kb_median" in df.columns else {}),
        pct_bp_in_contigs_ge_10kb=pct("bp_in_long_contigs", "bp"),
        genes="genes", genes_per_contig=(pl.col("genes") / pl.col("contigs_with_genes")).round(1),
        pct_genes_alone=pct("alone", "genes"), pct_genes_full_5_5_window=pct("full_window", "genes"),
        mean_neighbours_of_10=(pl.col("neighbours") / pl.col("genes")).round(2),
        pct_genes_partial=pct("partial", "genes"),
        small_genes="small_genes", pct_small_alone=pct("small_alone", "small_genes"),
        pct_small_full_5_5_window=pct("small_full_window", "small_genes"),
        small_mean_neighbours_of_10=(pl.col("small_neighbours") / pl.col("small_genes")).round(2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpus", type=int, default=16)
    ap.add_argument("--out", default="contig_stats")
    a = ap.parse_args()
    mags = {q: mag_contigs(q) for q in ("all", "mq")}
    tasks = []
    for s, sr in samples():
        tasks.append((s, "long_read", LR_ASM.format(s=s), LR_GENES.format(s=s),
                      {q: m.get(s, set()) for q, m in mags.items()}))
        tasks.append((s, "short_read", SR_ASM.format(sr=sr), SR_GENES.format(s=s), {}))
    missing = [p for t in tasks for p in t[2:4] if not Path(p).exists()]
    if missing:
        raise SystemExit(f"{len(missing)} input files missing, e.g. {missing[:3]}")
    print(f"{len(tasks)} assemblies ({len(tasks) // 2} samples), {a.cpus} at a time; MAG contigs: "
          + ", ".join(f"{q} {sum(map(len, m.values())):,}" for q, m in mags.items()), flush=True)
    # spawn, not fork: forking after polars has started its thread pool deadlocks the workers
    with get_context("spawn").Pool(a.cpus) as pool:
        per = pl.DataFrame([r for rows in pool.map(stats, tasks, chunksize=1) for r in rows]).sort("sample", "assembly")
    per.write_csv(f"{a.out}_per_sample.tsv", separator="\t")
    pooled = (per.group_by("assembly")
              .agg(pl.len().alias("samples"), pl.col("n50").median().alias("n50_kb_median") / 1000,
                   pl.exclude("sample", "n50").sum())
              .sort("assembly"))
    summary = summarise(pooled).with_columns(pl.col("N50_kb_median").round(1))
    summary.write_csv(f"{a.out}_summary.tsv", separator="\t")
    pl.Config.set_tbl_cols(-1); pl.Config.set_tbl_rows(-1); pl.Config.set_tbl_width_chars(250)
    print(summary.transpose(include_header=True, column_names="assembly"))


if __name__ == "__main__":
    main()
