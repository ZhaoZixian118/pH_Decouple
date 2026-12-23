#!/usr/bin/env python3
"""Parse KaML-CBtree mutant pKa CSVs into kaml_mutant_pka.tsv."""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ANALYSIS = HERE.parent
COHORT = ANALYSIS.parent / "02_cohort" / "exp2_golden_cohort_points.tsv"
OUT = HERE / "out"


def main():
    co = pd.read_csv(COHORT, sep="\t")
    muts = co[["pdb", "chain", "pos", "substitution"]].drop_duplicates()
    rows = []
    for r in muts.itertuples():
        mt = r.substitution[-1]
        if mt not in "DEHKCY":
            continue
        mid = f"{r.pdb}_{r.chain}_{int(r.pos)}_{r.substitution[0]}{mt}"
        csv = OUT / f"{mid}_pka.csv"
        pka = None
        status = "missing"
        res_label = ""
        if csv.exists():
            for line in csv.read_text().splitlines()[1:]:
                parts = [x.strip() for x in line.split(",")]
                if len(parts) < 2:
                    continue
                res, val = parts[0], parts[1]
                if res.endswith(f"-{int(r.pos)}"):
                    try:
                        pka = float(val)
                        res_label = res
                        status = "ok"
                    except ValueError:
                        pass
                    break
        rows.append({
            "pdb": r.pdb, "substitution": r.substitution,
            "pos": int(r.pos), "mutant": mt,
            "residue_label": res_label, "pka": pka,
            "status": status, "source_csv": str(csv),
        })
    df = pd.DataFrame(rows)
    df.to_csv(ANALYSIS / "kaml_mutant_pka.tsv", sep="\t", index=False)
    print(f"parsed {len(df)} ionizable mutants; ok={int((df.status=='ok').sum())}")


if __name__ == "__main__":
    main()
