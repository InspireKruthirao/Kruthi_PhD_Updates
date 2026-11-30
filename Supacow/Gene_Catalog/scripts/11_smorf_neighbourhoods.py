#!/usr/bin/env python3
"""
Supacow smORF neighbourhoods -> smorf_neighbourhoods.sqlite, the input of
Urban_Soil/Pixi_Env/predict_function.py (unchanged).

Same output as Urban_Soil/SmORF_Catalog/smorf_neighbourhoods_sqlite.py, and
it reuses that script's neighbourhood code (anchor gene, WINDOW genes per side,
ranks, sides, distances, the smorfs JSON). Only the inputs differ for COW:
  - genes:   COW.ORF.orig.tsv.xz; the contig is the Prodigal ID without its
             last "_<n>" (contig_204_D01T6_1 -> contig_204_D01T6), the sample
             is the MAG (as "Sample ID" in the smORF origins file)
  - eggNOG:  one file, COW.95NT.emapper.annotations.gz, for the 95NT
             representatives only; every ORF gets the annotation of its 95NT
             representative (COW.clusters.tsv.xz)
  - smORFs:  every smORF is kept (MIN_OCCURRENCES = 1): only 5,053 COW smORFs
             are found in >= 6 MAGs. results_by_bin.csv shows accuracy per
             occurrence bin, so the >= 6 subset can still be read off.

    python3 11_smorf_neighbourhoods.py build        cow.db (skipped if complete)
    python3 11_smorf_neighbourhoods.py chunk I N    piece I of N -> parts/chunk_I_of_N.sqlite
    python3 11_smorf_neighbourhoods.py merge N      the N pieces -> smorf_neighbourhoods.sqlite
    python3 11_smorf_neighbourhoods.py all N        build, the N pieces in parallel (N processes), merge

e.g. mqsub -t 16 -m 64 -- python3 11_smorf_neighbourhoods.py all 16
"""

import gzip
import importlib.util
import json
import lzma
import sqlite3
import sys
import time
from multiprocessing import Pool
from pathlib import Path

HERE = Path(__file__).resolve().parent
US_SCRIPT = next(p for p in (HERE / "smorf_neighbourhoods_sqlite.py",  # a copy next to this one
                             HERE.parents[2] / "Urban_Soil/SmORF_Catalog/smorf_neighbourhoods_sqlite.py")
                 if p.is_file())
spec = importlib.util.spec_from_file_location("us_neighbourhoods", US_SCRIPT)
nb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nb)

CATALOG = Path("/mnt/hpccs01/work/microbiome/users/kruthi/intermediate_results/supacow/Gene_Catalog")
OUT_DIR = CATALOG / "Neighbourhoods"
SMORF_FILE = CATALOG / "smorfs/COW_100AA_SMORFs_origins.tsv.gz"
GENE_CATALOG = CATALOG / "COW.ORF.orig.tsv.xz"
CLUSTERS = CATALOG / "COW.clusters.tsv.xz"
EGGNOG = CATALOG / "COW.95NT.emapper.annotations.gz"
MIN_OCCURRENCES = 1

# the Urban Soil functions read these module globals
nb.SMORF_FILE = SMORF_FILE
nb.DB_PATH = OUT_DIR / "cow.db"
nb.OUT_DIR = OUT_DIR
nb.OUT_DB = OUT_DIR / "smorf_neighbourhoods.sqlite"
nb.MIN_OCCURRENCES = MIN_OCCURRENCES


def gene_rows():
    """(orf, sample, contig, original_id, start, end, strand, partial, rep_95nt)"""
    rep = {}
    with lzma.open(CLUSTERS, "rt") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 5:
                rep[parts[0]] = parts[4]
    print(f"  clusters: {len(rep):,} ORFs with a 95NT representative", flush=True)
    with lzma.open(GENE_CATALOG, "rt") as handle:
        header = next(handle).rstrip("\n").split("\t")
        col = {name: header.index(name) for name in
               ("ORF", "MAG", "Original_ID", "Start", "End", "Strand", "Partial")}
        for line in handle:
            p = line.rstrip("\n").split("\t")
            original = p[col["Original_ID"]]
            yield (p[col["ORF"]], p[col["MAG"]], original.rsplit("_", 1)[0], original,
                   int(p[col["Start"]]), int(p[col["End"]]), p[col["Strand"]], p[col["Partial"]],
                   rep.get(p[col["ORF"]], ""))


def eggnog_rows(header_box):
    with gzip.open(EGGNOG, "rt") as handle:
        for line in handle:
            if line.startswith("#query"):
                header_box.append(line.rstrip("\n"))
            elif line.strip() and not line.startswith("#"):
                yield line.split("\t", 1)[0], line.rstrip("\n")


def build():
    if nb.complete():
        print(f"Complete database already exists: {nb.DB_PATH}", flush=True)
        return
    if nb.DB_PATH.exists():
        sys.exit(f"Incomplete database exists: {nb.DB_PATH}; move it aside first")
    for path in (SMORF_FILE, GENE_CATALOG, CLUSTERS, EGGNOG):
        if not path.is_file():
            sys.exit(f"Missing input: {path}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    con = nb.connect()
    con.executescript("""
        CREATE TABLE smorf_occurrences (smorf_id TEXT NOT NULL, sample TEXT NOT NULL,
            base_contig TEXT NOT NULL, smorf_start INTEGER NOT NULL, smorf_end INTEGER NOT NULL);
        CREATE TABLE genes (orf TEXT NOT NULL, sample TEXT NOT NULL, base_contig TEXT NOT NULL,
            original_id TEXT NOT NULL, gene_start INTEGER NOT NULL, gene_end INTEGER NOT NULL,
            strand TEXT, partial TEXT, rep_95nt TEXT NOT NULL);
        CREATE TABLE eggnog (query_id TEXT PRIMARY KEY, annotation_line TEXT NOT NULL) WITHOUT ROWID;
        CREATE TABLE eggnog_metadata (annotation_header TEXT NOT NULL);
        CREATE TABLE build_status (completed INTEGER NOT NULL);
    """)
    print("Loading smORF occurrences...", flush=True)
    nb.insert_stream(con, "INSERT INTO smorf_occurrences VALUES (?, ?, ?, ?, ?)", nb.smorf_rows(), "smORFs")
    con.execute("CREATE TABLE smorf_summary AS SELECT smorf_id, COUNT(*) AS occurrence_count "
                "FROM smorf_occurrences GROUP BY smorf_id")
    con.execute("CREATE UNIQUE INDEX idx_summary ON smorf_summary(smorf_id)")
    con.execute("CREATE INDEX idx_occurrence ON smorf_occurrences(smorf_id)")
    print("Loading genes...", flush=True)
    nb.insert_stream(con, "INSERT INTO genes VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)", gene_rows(), "genes")
    con.execute("CREATE INDEX idx_gene_location ON genes(sample, base_contig, gene_start, gene_end)")
    print("Loading eggNOG...", flush=True)
    header = []
    nb.insert_stream(con, "INSERT OR REPLACE INTO eggnog VALUES (?, ?)", eggnog_rows(header), "eggNOG")
    con.execute("INSERT INTO eggnog_metadata VALUES (?)", (header[0] if header else "#query",))
    # sanity checks: do smORF contigs match gene contigs, and how many genes get eggNOG?
    occ, matched = con.execute(
        "SELECT COUNT(*), SUM(EXISTS (SELECT 1 FROM genes g WHERE g.sample = o.sample "
        "AND g.base_contig = o.base_contig)) FROM smorf_occurrences o").fetchone()
    genes, with_egg = con.execute(
        "SELECT COUNT(*), SUM(rep_95nt IN (SELECT query_id FROM eggnog)) FROM genes").fetchone()
    print(f"  smORF occurrences on a contig with genes: {matched:,} of {occ:,} ({100 * matched / occ:.1f}%)")
    print(f"  genes whose 95NT representative has eggNOG: {with_egg:,} of {genes:,} "
          f"({100 * with_egg / genes:.1f}%)", flush=True)
    if matched < 0.9 * occ:
        sys.exit("Fewer than 90% of smORF contigs match the gene catalogue; check the contig names")
    con.execute("INSERT INTO build_status VALUES (1)")
    con.commit()
    con.close()
    print("Database ready.", flush=True)


def run_chunk(i, n):
    """As the Urban Soil run_part, but eggNOG is looked up by 95NT representative"""
    con = nb.connect(read_only=True)
    smorfs = con.execute("SELECT smorf_id, occurrence_count FROM smorf_summary WHERE occurrence_count >= ? "
                         "ORDER BY smorf_id", (MIN_OCCURRENCES,)).fetchall()[i::n]
    label = f"chunk_{i}_of_{n}"
    part = OUT_DIR / "parts" / f"{label}.sqlite"
    if part.exists():
        print(f"[{label}] already done", flush=True)
        return
    part.parent.mkdir(parents=True, exist_ok=True)
    header = con.execute("SELECT annotation_header FROM eggnog_metadata LIMIT 1").fetchone()[0]
    tmp = part.with_suffix(".sqlite.part")
    tmp.unlink(missing_ok=True)
    out = sqlite3.connect(str(tmp))
    out.execute("PRAGMA journal_mode=OFF")
    out.execute("PRAGMA synchronous=OFF")
    out.executescript(nb.SCHEMA)
    print(f"[{label}] {len(smorfs):,} smORFs", flush=True)
    t0 = time.time()
    t = {"occurrences": 0, "written": 0, "no_genes": 0, "genes": 0, "with_eggnog": 0}
    for number, (smorf_id, count) in enumerate(smorfs, 1):
        bin_name = nb.bin_name(count)
        occurrences = con.execute(
            "SELECT sample, base_contig, smorf_start, smorf_end FROM smorf_occurrences "
            "WHERE smorf_id = ? ORDER BY sample, base_contig, smorf_start", (smorf_id,)).fetchall()
        occ_rows, gene_rows_, occ_json, file_rows = [], [], [], []
        for sample, contig, s_start, s_end in occurrences:
            genes = con.execute(
                "SELECT orf, gene_start, gene_end, strand, partial, original_id, rep_95nt FROM genes "
                "WHERE sample = ? AND base_contig = ? ORDER BY gene_start", (sample, contig)).fetchall()
            if not genes:
                t["no_genes"] += 1
                continue
            genes, anchor, note = nb.neighbourhood(genes, s_start, s_end, smorf_id)
            reps = {g[6] for g in genes if g[6]}
            lines = dict(con.execute(
                f"SELECT query_id, annotation_line FROM eggnog WHERE query_id IN ({','.join('?' * len(reps))})",
                tuple(reps))) if reps else {}
            annotations = {g[5]: lines[g[6]] for g in genes if g[6] in lines}  # keyed by Original_ID
            genes = [g[:6] for g in genes]
            occ_id = f"{smorf_id}|{sample}|{contig}|{s_start}"
            rows, occurrence = nb.occurrence_rows(occ_id, genes, anchor, annotations)
            occ_rows.append((occ_id, smorf_id, bin_name, sample, contig, s_start, s_end,
                             "overlap" if "overlaps" in note else "intergenic", len(genes)))
            gene_rows_.extend(rows)
            occ_json.append(occurrence)
            texts = nb.occurrence_files(sample, contig, smorf_id, s_start, s_end,
                                        genes, anchor, note, annotations, header)
            file_rows.append((occ_id, f"{contig}.gff", *map(nb.pack, texts)))
            t["genes"] += len(genes)
            t["with_eggnog"] += len(annotations)
        t["occurrences"] += len(occurrences)
        t["written"] += len(occ_rows)
        out.executemany("INSERT OR REPLACE INTO occurrences VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)", occ_rows)
        out.executemany("INSERT OR REPLACE INTO neighbours VALUES "
                        "(?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", gene_rows_)
        out.executemany("INSERT OR REPLACE INTO files VALUES (?, ?, ?, ?, ?)", file_rows)
        out.execute("INSERT OR REPLACE INTO smorfs VALUES (?, ?, ?, ?)",
                    (bin_name, smorf_id, len(occ_rows), json.dumps(occ_json)))
        if number % 5000 == 0 or number == len(smorfs):
            out.commit()
            print(f"[{label}] {number:,}/{len(smorfs):,} smORFs ({time.time() - t0:.0f}s)", flush=True)
    out.commit()
    out.close()
    tmp.replace(part)
    pct = 100 * t["with_eggnog"] / t["genes"] if t["genes"] else 0
    print(f"[{label}] DONE: {t['written']:,} of {t['occurrences']:,} occurrences written, "
          f"{t['no_genes']:,} without genes; {t['with_eggnog']:,} of {t['genes']:,} genes have eggNOG "
          f"({pct:.1f}%)", flush=True)


def main():
    cmd, args = (sys.argv[1] if len(sys.argv) > 1 else ""), sys.argv[2:]
    if cmd == "build" and not args:
        build()
    elif cmd == "chunk" and len(args) == 2:
        run_chunk(int(args[0]), int(args[1]))
    elif cmd == "merge" and len(args) == 1:
        nb.merge(int(args[0]))
    elif cmd == "all" and len(args) == 1:
        n = int(args[0])
        build()
        with Pool(n) as pool:
            pool.starmap(run_chunk, [(i, n) for i in range(n)])
        nb.merge(n)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
