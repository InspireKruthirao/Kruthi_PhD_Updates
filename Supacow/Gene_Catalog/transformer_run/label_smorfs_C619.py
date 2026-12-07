#!/usr/bin/env python3
"""Label every smORF with the best full-coverage rule (default C619: stacked + ESM-2,
73.0% accuracy, 100% coverage on the cow smORFs).

Reads predictions_all_smorfs.tsv (smORF x rule, written by predict_function.py --save)
and writes:
  smorf_labels_<RULE>.tsv      smorf_id, bin, annotated, known_category, <RULE>_category
  <RULE>_category_counts.csv   smORFs per predicted category, annotated / unannotated / all

Usage:
  python3 label_smorfs_C619.py predictions_all_smorfs.tsv [OUT_DIR] [--rule C619]
"""
import csv
import os
import sys
from collections import Counter


def main(argv):
    rule = "C619"
    if "--rule" in argv:
        i = argv.index("--rule")
        rule = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    if not argv:
        sys.exit(__doc__)
    pred = argv[0]
    out_dir = argv[1] if len(argv) > 1 else "."
    os.makedirs(out_dir, exist_ok=True)
    labels_path = os.path.join(out_dir, f"smorf_labels_{rule}.tsv")
    counts_path = os.path.join(out_dir, f"{rule}_category_counts.csv")

    counts = {"yes": Counter(), "no": Counter()}
    n = 0
    with open(pred, newline="") as fin, open(labels_path, "w", newline="") as fout:
        r = csv.reader(fin, delimiter="\t")
        head = next(r)
        col = {c: i for i, c in enumerate(head)}
        if rule not in col:
            sys.exit(f"Rule {rule} is not a column of {pred}")
        ib, ii, ia, ik, ir = col["bin"], col["smorf_id"], col["annotated"], col["known_category"], col[rule]
        w = csv.writer(fout, delimiter="\t", lineterminator="\n")
        w.writerow(["smorf_id", "bin", "annotated", "known_category", f"{rule}_category"])
        for row in r:
            w.writerow([row[ii], row[ib], row[ia], row[ik], row[ir]])
            counts[row[ia]][row[ir]] += 1
            n += 1

    cats = sorted(set(counts["yes"]) | set(counts["no"]),
                  key=lambda c: -(counts["yes"][c] + counts["no"][c]))
    tot_yes, tot_no = sum(counts["yes"].values()), sum(counts["no"].values())
    with open(counts_path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["category", "annotated (n)", "annotated (%)", "unannotated (n)", "unannotated (%)",
                    "all (n)", "all (%)"])
        for c in cats:
            a, u = counts["yes"][c], counts["no"][c]
            w.writerow([c, a, f"{a / tot_yes * 100:.2f}" if tot_yes else "",
                        u, f"{u / tot_no * 100:.2f}" if tot_no else "",
                        a + u, f"{(a + u) / n * 100:.2f}"])
    print(f"{n:,} smORFs ({tot_yes:,} annotated, {tot_no:,} unannotated) labelled with {rule}")
    print(f"Wrote {labels_path} and {counts_path}")


if __name__ == "__main__":
    main(sys.argv[1:])
