"""Does the neighbourhood help where ESM-2 alone is wrong or unsure?

Reads predictions_all_smorfs.tsv of the seqgroup run (grouped 5-fold by 50%
sequence clusters) and compares, on the annotated smORFs:
  C595  ESM-2 only (MLP)
  C559  neighbourhood only (stacked ML + neighbour vote)
  C619  neighbourhood + ESM-2 (stacked ensemble)
  C631  neighbourhood transformer
A prediction is correct if it is one of the smORF's known COG categories
(as in predict_function.py evaluate()).
"""
import sys
import polars as pl

run = sys.argv[1]
NO_CALL = ["NO_EVIDENCE", "UNRESOLVED", "LOW_CONFIDENCE", "TOO_FEW_OCCURRENCES"]
# ESM-2 MLP, all categories: no cutoff, then >= 50/60/70/80/90% confidence
ESM_CUTS = [("C597", 50), ("C599", 60), ("C601", 70), ("C603", 80), ("C605", 90)]
rules = ["C595", "C559", "C619", "C631"] + [c for c, _ in ESM_CUTS]

df = (pl.read_csv(f"{run}/predictions_all_smorfs.tsv", separator="\t",
                  columns=["smorf_id", "annotated", "known_category"] + rules)
      .filter(pl.col("annotated") == "yes"))
known = pl.col("known_category").str.split(",")
df = df.with_columns([known.list.contains(pl.col(r)).alias(f"{r}_ok") for r in rules])

# ESM-2 confidence band: highest cutoff at which the ESM-2 MLP still predicts
band = pl.lit("<50%")
for c, cut in ESM_CUTS:
    band = pl.when(~pl.col(c).is_in(NO_CALL)).then(pl.lit(f">={cut}%")).otherwise(band)
df = df.with_columns(esm_conf=band)

# sequence novelty: size of the smORF's 50%-identity cluster (all 156,109 smORFs)
cl = pl.read_csv(f"{run}/smorf_sequence_clusters_50id.tsv", separator="\t",
                 has_header=False, new_columns=["rep", "smorf_id"])
size = cl.group_by("rep").agg(n=pl.len())
cl = cl.join(size, on="rep").select("smorf_id", "n")
df = df.join(cl, on="smorf_id", how="left").with_columns(
    novelty=pl.when(pl.col("n") == 1).then(pl.lit("1 (no relatives)"))
    .when(pl.col("n") <= 5).then(pl.lit("2-5"))
    .when(pl.col("n") <= 50).then(pl.lit("6-50")).otherwise(pl.lit(">50")))

n = df.height
pct = lambda e: (e.mean() * 100).round(1)
acc = [pct(pl.col(f"{r}_ok")).alias(f"{r} %") for r in ["C595", "C559", "C619", "C631"]]
pl.Config.set_tbl_rows(50); pl.Config.set_tbl_width_chars(200); pl.Config.set_tbl_hide_dataframe_shape(True)

print(f"Annotated smORFs: {n:,}\n")
print("1. Overall accuracy")
print(df.select(acc))

print("\n2. ESM-2 only (C595) vs neighbourhood + ESM-2 (C619)")
print(df.group_by(esm=pl.col("C595_ok"), combined=pl.col("C619_ok")).agg(n=pl.len())
      .with_columns(pct=(pl.col("n") / n * 100).round(1)).sort("esm", "combined"))

print("\n3. smORFs where ESM-2 alone is WRONG: who gets them right?")
print(df.filter(~pl.col("C595_ok")).select(n=pl.len(), *acc[1:]))

print("\n4. By ESM-2 confidence")
print(df.group_by("esm_conf").agg(n=pl.len(), *acc).sort("esm_conf"))

print("\n5. By sequence novelty (size of the 50%-identity cluster)")
print(df.group_by("novelty").agg(n=pl.len(), *acc).sort("novelty"))

print("\n6. Simple switch: neighbourhood-only C559 when ESM-2 confidence < cutoff, else C595")
for c, cut in ESM_CUTS:
    unsure = pl.col(c).is_in(NO_CALL)
    sw = pl.when(unsure).then(pl.col("C559_ok")).otherwise(pl.col("C595_ok"))
    print(f"  ESM-2 < {cut}%: {df.select(pct(sw)).item()}%  "
          f"({df.select(unsure.sum()).item():,} smORFs switched)")
