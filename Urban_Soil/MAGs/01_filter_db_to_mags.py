#!/usr/bin/env python3
"""
Copy of the Urban Soil smORF neighbourhood database keeping only the smORF
occurrences on contigs that are in a MAG: "what if we only had the MAGs?"

The MAG contigs are the same long-read contigs (SemiBin bins of the long-read
assemblies), so each kept occurrence keeps exactly its neighbourhood; smORFs
only lose occurrences, and a smORF with none left is dropped.

    python 01_filter_db_to_mags.py <in.sqlite> <out.sqlite> --quality all|mq
                                   [--esm in.npz --esm-out out.npz]

Writes the tables predict_function.py reads: smorfs (occurrences_json
filtered; bin_name kept from the full database, so bins stay comparable),
occurrences (kept rows) and neighbours (target-gene rows of kept occurrences,
for the related-smORF grouping). --esm: the matching subset of the saved
ESM-2 embeddings, in the new database's smORF order, so no GPU is needed.

Occurrences pair with occurrences_json by order: the database was built with
one JSON entry per occurrences row, ordered by sample, contig, smORF start
(SmORF_Catalog/smorf_neighbourhoods_sqlite.py); checked per smORF.
"""
import argparse
import json
import sqlite3
import sys
from pathlib import Path

import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mag_contigs import mag_contigs  # noqa: E402

SCHEMA = """
CREATE TABLE smorfs (bin_name TEXT NOT NULL, smorf_id TEXT NOT NULL, n_occurrence_dirs INTEGER NOT NULL,
                     occurrences_json TEXT NOT NULL, PRIMARY KEY (bin_name, smorf_id));
CREATE TABLE occurrences (occ_id TEXT PRIMARY KEY, smorf_id TEXT NOT NULL, bin_name TEXT NOT NULL,
                          sample TEXT NOT NULL, contig TEXT NOT NULL, smorf_start INTEGER NOT NULL,
                          smorf_end INTEGER NOT NULL, anchor TEXT NOT NULL, n_genes INTEGER NOT NULL);
CREATE TABLE neighbours (occ_id TEXT NOT NULL, original_id TEXT NOT NULL, is_target INTEGER NOT NULL);
CREATE TABLE mag_filter (key TEXT PRIMARY KEY, value TEXT);
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db_in")
    ap.add_argument("db_out")
    ap.add_argument("--quality", choices=["all", "mq"], required=True)
    ap.add_argument("--esm")
    ap.add_argument("--esm-out")
    a = ap.parse_args()

    keep_contigs = mag_contigs(a.quality, base=True)
    print(f"MAG contigs ({a.quality}): {sum(map(len, keep_contigs.values())):,} in {len(keep_contigs)} samples",
          flush=True)
    src = sqlite3.connect(f"file:{a.db_in}?mode=ro", uri=True)
    occ = pl.DataFrame(src.execute("SELECT * FROM occurrences").fetchall(), orient="row",
                       schema=["occ_id", "smorf_id", "bin_name", "sample", "contig", "smorf_start", "smorf_end",
                               "anchor", "n_genes"]).sort("smorf_id", "sample", "contig", "smorf_start")
    pairs = pl.DataFrame([(s, c) for s, cs in keep_contigs.items() for c in cs], schema=["sample", "contig"],
                         orient="row").with_columns(in_mag=pl.lit(True))
    occ = occ.join(pairs, on=["sample", "contig"], how="left", maintain_order="left").with_columns(
        pl.col("in_mag").fill_null(False))
    print(f"occurrences on MAG contigs: {occ['in_mag'].sum():,} of {occ.height:,}", flush=True)
    by_smorf = {k[0]: g["in_mag"].to_list() for k, g in occ.group_by("smorf_id", maintain_order=True)}

    Path(a.db_out).unlink(missing_ok=True)
    out = sqlite3.connect(a.db_out)
    out.execute("PRAGMA journal_mode=OFF")
    out.executescript(SCHEMA)
    stats = {"smorfs": 0, "smorfs_kept": 0, "annotated": 0, "annotated_kept": 0}
    kept_ids, batch = [], []
    for bin_name, smorf_id, n, js in src.execute(
            "SELECT bin_name, smorf_id, n_occurrence_dirs, occurrences_json FROM smorfs ORDER BY bin_name, smorf_id"):
        occs, mask = json.loads(js), by_smorf.get(smorf_id, [])
        if len(occs) != len(mask) or n != len(occs):
            raise SystemExit(f"{smorf_id}: {len(occs)} JSON occurrences, {len(mask)} rows, n={n}")
        kept = [o for o, m in zip(occs, mask) if m]
        stats["smorfs"] += 1
        stats["annotated"] += any(o["target_categories"] for o in occs)
        if kept:
            stats["smorfs_kept"] += 1
            stats["annotated_kept"] += any(o["target_categories"] for o in kept)
            kept_ids.append(smorf_id)
            batch.append((bin_name, smorf_id, len(kept), json.dumps(kept)))
        if len(batch) >= 10_000:
            out.executemany("INSERT INTO smorfs VALUES (?, ?, ?, ?)", batch)
            batch = []
    out.executemany("INSERT INTO smorfs VALUES (?, ?, ?, ?)", batch)

    kept_occ = occ.filter("in_mag").drop("in_mag")
    out.executemany("INSERT INTO occurrences VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)", kept_occ.iter_rows())
    targets = pl.DataFrame(src.execute("SELECT occ_id, original_id, is_target FROM neighbours WHERE is_target = 1")
                           .fetchall(), orient="row", schema=["occ_id", "original_id", "is_target"])
    targets = targets.join(kept_occ.select("occ_id"), on="occ_id", how="semi")
    out.executemany("INSERT INTO neighbours VALUES (?, ?, ?)", targets.iter_rows())
    stats.update(occurrences=occ.height, occurrences_kept=kept_occ.height, quality=a.quality)
    out.executemany("INSERT INTO mag_filter VALUES (?, ?)", [(k, str(v)) for k, v in stats.items()])
    out.commit()

    order = [r[0] for r in out.execute("SELECT smorf_id FROM smorfs ORDER BY bin_name, smorf_id")]
    assert order == kept_ids, "smORF order changed"
    out.close()
    pct = lambda k: f"{stats[k + '_kept']:,} of {stats[k]:,} ({100 * stats[k + '_kept'] / max(stats[k], 1):.1f}%)"
    print(f"kept: smORFs {pct('smorfs')}, annotated smORFs {pct('annotated')}, occurrences {pct('occurrences')}",
          flush=True)

    if a.esm:
        z = np.load(a.esm)
        ids = z["ids"].tolist()
        index = {s: i for i, s in enumerate(ids)}
        rows = [index[s] for s in kept_ids]
        assert rows == sorted(rows), "ESM-2 file is not in the database order"
        np.savez(a.esm_out, ids=np.array(kept_ids), emb=z["emb"][rows])
        print(f"ESM-2 embeddings: {len(rows):,} of {len(ids):,} written to {a.esm_out}", flush=True)


if __name__ == "__main__":
    main()
