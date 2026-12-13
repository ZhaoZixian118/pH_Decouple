#!/usr/bin/env python3
"""Table S13 from the mutant-state pKa ablation."""

import csv
import json
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"

LABELS = {
    "0": ("WT-only baseline", "model compound", "WT"),
    "1": ("Mutant-state pKa", "mutant PROPKA3", "WT"),
    "2": ("Mutant-state pKa + RSA", "mutant PROPKA3", "mutant"),
}
COLS = ["model", "pka_mt", "rsa", "dr_t", "dr_i", "dr_e", "dur_t",
        "rho_ion", "rho_ion_wo", "within", "paired_diff", "paired_diff_wo"]


def main():
    d = json.load(open(RES / "mutant_pka_ablation.json", encoding="utf-8"))
    rows = []
    for arm in ("0", "1", "2"):
        e = d["arms"][arm]["eval"]
        h = {b: e["h1"].get(f"{b}|extreme_ionizable", {}) for b in
             ("thermompnn", "esm_if1", "esm2")}
        h3 = e["h3"].get("thermompnn", {})
        w = e["within"].get("thermompnn", {}).get("full", {})
        p = d["arms"][arm]["probe"]["cv"]
        label, pka, rsa = LABELS[arm]
        rows.append({
            "model": label,
            "pka_mt": pka,
            "rsa": rsa,
            "dr_t": h["thermompnn"].get("dr_ridge"),
            "dr_i": h["esm_if1"].get("dr_ridge"),
            "dr_e": h["esm2"].get("dr_ridge"),
            "dur_t": e["neutral_ionizable"].get("thermompnn", {}).get("delta_r"),
            "rho_ion": h3.get("rho_ionizable"),
            "rho_ion_wo": h3.get("rho_ionizable_without_P00644"),
            "within": w.get("r"),
            "paired_diff": p.get("rho"),
            "paired_diff_wo": d["arms"][arm]["probe"]["without_snase"].get("rho"),
        })
    out = {
        "table": "S13",
        "title": "Mutant-state PROPKA3 pKa ablation",
        "columns": COLS,
        "rows": rows,
        "notes": [
            "The WT-only baseline is used in the main text.",
            "The mutant-pKa model replaces the model-compound pKa of the mutant residue with PROPKA3 on the FoldX pH-7 mutant model.",
            "The mutant-pKa+RSA model additionally replaces the WT site RSA with the mutant-residue RSA.",
            "dr = extreme-pH change in r (ridge minus base); negative values indicate pH degradation.",
            "rho_ion = cross-pH Spearman rho for ionizable mutations; paired_diff = paired-difference Ridge correlation.",
        ],
    }
    (RES / "tableS13.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    with open(RES / "tableS13.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
