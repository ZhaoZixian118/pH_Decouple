#!/usr/bin/env python3
"""Leave-SNase-Out endpoints on the corrected predictions.

Same endpoint functions as code/34, with every P00644 record removed. Used to
show how much of the H1/H3 conclusion depends on that single protein.

Output: results/lopo_snase.json
"""

import importlib.util
import json
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
spec = importlib.util.spec_from_file_location("c34", TOPIC / "code" / "34_endpoints.py")
c34 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c34)

BASES = ("thermompnn", "esm_if1", "esm2")


def main():
    preds = [r for r in c34.load_preds() if r["uniprot"] != "P00644"]
    pairs = [p for p in c34.load_pairs() if p["uniprot"] != "P00644"]
    out = {"h1_h2": c34.h1_h2(preds)}
    for b in BASES:
        out[f"h3_{b}"] = c34.h3(preds, pairs, b)
    (RES / "lopo_snase.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    for b in BASES:
        v = out["h1_h2"].get(f"{b}|extreme_ionizable")
        h = out[f"h3_{b}"]
        print(b, "H1 n", v["n"], "dr", round(v["dr_ridge"], 3),
              [round(x, 3) for x in v["dr_ridge_ci"]],
              "| H3", h["n_pairs"], round(h["rho_beta_ridge"], 3),
              [round(x, 3) for x in h["rho_beta_ridge_ci"]])


if __name__ == "__main__":
    raise SystemExit(main())
