#!/usr/bin/env python3
"""Compare the cow (Supacow) transformer run with the Urban Soil seqgroup run.
Both used the same predict_function.py rules (AU, AV, AW, C027, C028, C559, C570) and
the grouped 5-fold split by >= 50% identity sequence cluster.

Writes, next to this script:
  cow_vs_urbansoil_rules.csv    every rule: accuracy, coverage, rank in each, cow - soil
  cow_vs_urbansoil_summary.md   key rules and the best rules at full coverage
"""
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
COW = os.path.join(HERE, "combinations_results.csv")
SOIL = os.path.join(REPO, "Urban_Soil", "Pixi_Env", "transformer_run_seqgroup", "combinations_results.csv")
ACC, COV, EVAL = "Accuracy (%)", "Coverage (% of annotated smORFs evaluated)", "Evaluated (n)"
KEY = [("C027", "Original method (weighted vote, all categories)"),
       ("C028", "Original method (weighted vote, excluding S and R)"),
       ("C559", "Stacked ML + neighbour vote"),
       ("C595", "ESM-2 protein embedding, neural network"),
       ("C631", "Neighbourhood transformer, pre-trained"),
       ("C643", "Neighbourhood transformer, from scratch"),
       ("C619", "Stacked + ESM-2 (best at full coverage)")]


def load(path):
    with open(path, newline="") as f:
        return {r["ID"]: r for r in csv.DictReader(f)}


def f(x):
    return float(x) if x not in ("", None) else None


def diff(a, b):
    return f"{a - b:+.1f}" if a is not None and b is not None else ""


def main():
    cow, soil = load(COW), load(SOIL)
    ids = sorted(set(cow) | set(soil))
    rows = []
    for i in ids:
        c, s = cow.get(i, {}), soil.get(i, {})
        ca, sa, cc, sc = f(c.get(ACC)), f(s.get(ACC)), f(c.get(COV)), f(s.get(COV))
        rows.append({"ID": i, "Group": c.get("Group") or s.get("Group"), "Rule": c.get("Rule") or s.get("Rule"),
                     "Cow accuracy (%)": c.get(ACC, ""), "Soil accuracy (%)": s.get(ACC, ""),
                     "Accuracy cow - soil": diff(ca, sa),
                     "Cow coverage (%)": c.get(COV, ""), "Soil coverage (%)": s.get(COV, ""),
                     "Coverage cow - soil": diff(cc, sc),
                     "Cow rank": c.get("Accuracy rank", ""), "Soil rank": s.get("Accuracy rank", ""),
                     "Cow evaluated (n)": c.get(EVAL, ""), "Soil evaluated (n)": s.get(EVAL, "")})
    rows.sort(key=lambda r: int(r["Cow rank"] or 999))
    with open(os.path.join(HERE, "cow_vs_urbansoil_rules.csv"), "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    by = {r["ID"]: r for r in rows}
    md = ["# Supacow (cow) vs Urban Soil: smORF function prediction rules", "",
          "Same rules and grouped 5-fold split (by >= 50% identity sequence cluster) in both runs.",
          f"Cow: `{os.path.relpath(COW, REPO)}`; Urban Soil: `{os.path.relpath(SOIL, REPO)}`.", "",
          "## Key rules", "",
          "| ID | Method | Cow acc. (%) | Soil acc. (%) | Cow - soil | Cow cov. (%) | Soil cov. (%) |",
          "|---|---|---|---|---|---|---|"]
    for i, name in KEY:
        r = by.get(i)
        if r:
            md.append(f"| {i} | {name} | {r['Cow accuracy (%)']} | {r['Soil accuracy (%)']} | "
                      f"{r['Accuracy cow - soil']} | {r['Cow coverage (%)']} | {r['Soil coverage (%)']} |")
    for label, key in (("cow", "Cow"), ("Urban Soil", "Soil")):
        full = [r for r in rows if (f(r[f"{key} coverage (%)"]) or 0) >= 99.9 and r[f"{key} accuracy (%)"]]
        full.sort(key=lambda r: -f(r[f"{key} accuracy (%)"]))
        md += ["", f"## Best 5 rules at full coverage ({label})", "",
               "| ID | Group | Cow acc. (%) | Soil acc. (%) |", "|---|---|---|---|"]
        md += [f"| {r['ID']} | {r['Group']} | {r['Cow accuracy (%)']} | {r['Soil accuracy (%)']} |" for r in full[:5]]
    d = [f(r["Accuracy cow - soil"]) for r in rows if r["Accuracy cow - soil"]]
    md += ["", f"Over {len(d)} rules scored in both: cow is higher in {sum(x > 0 for x in d)}, "
           f"mean difference {sum(d) / len(d):+.1f} points.", ""]
    with open(os.path.join(HERE, "cow_vs_urbansoil_summary.md"), "w") as fo:
        fo.write("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
