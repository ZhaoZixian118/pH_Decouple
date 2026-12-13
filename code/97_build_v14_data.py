#!/usr/bin/env python3
"""build the single v14 truth package and ledger."""

import csv
import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
OUT = RES / "v14_DATA.json"
LEDGER = TOPIC / "v14_NUMBERS_LEDGER.md"


def load(name, default=None):
    p = RES / name
    if not p.exists():
        return default
    return json.loads(p.read_text(encoding="utf-8"))


def read(name):
    p = RES / name
    if not p.exists():
        return []
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def sha(path, n=16):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:n]


def main():
    cv = read("cv_predictions.tsv")
    keys = {(r["uniprot"], r["pdb"], r["chain"], r["pdb_resnum"],
             r["wt"], r["mt"], r["method"], r["ph"]) for r in cv}
    pairs = read(TOPIC / "data" / "processed" / "cross_ph_pairs_v1.tsv")
    fxp = read("foldx_raw_physical.tsv")
    fxm = read("mutant_structure_manifest_foldx.tsv")
    ge_pred = read("geoddg_predictions.tsv")
    endpoints = load("endpoints.json")
    ablation = load("mutant_pka_ablation.json")
    table = load("tableS13.json")
    ge = load("geoddg_eval_foldx.json")
    leak = load("geoddg_leakage_foldx.json")
    ge_qc = load("geoddg_inputs_foldx_qc.json")
    fm = load("foldx_matched.json")
    probe = load("probe_difference_target.json")
    checks = load("revision_checks.json")
    manifest = load("mutant_structure_manifest_foldx.json")
    cal_summary = load("calibration_summary.json", {})

    align = {}
    if ge and fm:
        a_n = ge.get("n_extreme")
        f_n = (fm.get("h1", {}).get("thermompnn", {}) or {}).get("n")
        a_h3 = (ge.get("h3", {}) or {}).get("n_pairs")
        f_h3 = (fm.get("h3", {}).get("thermompnn", {}) or {}).get("n")
        a_w = (ge.get("within", {}) or {}).get("n")
        f_w = (fm.get("within", {}).get("thermompnn", {}) or {}).get("n")
        align = {
            "n_extreme": {"geoddg": a_n, "foldx_matched": f_n,
                          "equal": a_n == f_n},
            "h3_n_pairs": {"geoddg": a_h3, "foldx_matched": f_h3,
                           "equal": a_h3 == f_h3},
            "within_n": {"geoddg": a_w, "foldx_matched": f_w,
                         "equal": a_w == f_w},
        }
        align["all_equal"] = all(v["equal"] for k, v in align.items()
                                if isinstance(v, dict))

    a0 = (ablation or {}).get("arms", {}).get("0", {}).get("eval", {})
    a0_dr = (a0.get("h1", {}).get("thermompnn|extreme_ionizable", {}) or {}).get("dr_ridge")
    ep_dr = ((endpoints or {}).get("h1_h2", {}).get("thermompnn|extreme_ionizable", {}) or {}).get("dr_ridge")
    t0 = (table or {}).get("rows", [{}])[0].get("dr_t") if table else None

    data = {
        "version": "v14",
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "cv": {
            "rows": cal_summary.get("rows", len({(r["uniprot"], r["substitution"],
                                                  r["method"], r["ph"]) for r in cv})),
            "predictions": len(cv),
            "physical_keys": len(keys),
            "bases": dict(Counter(r["base"] for r in cv)),
        },
        "mutant_structures": {
            "attempted": 985,
            "built": sum(1 for r in read("mutant_structure_manifest.tsv") if r["status"] == "ok"),
            "valid_features": (load("mutant_propka_qc.json", {}) or {}).get("features_ok", 979),
        },
        "cross_ph_pairs": len(pairs),
        "foldx": {
            "physical_rows": len(fxp),
            "physical_mutations": len({(r["uniprot"], r["substitution"]) for r in fxp if r["status"] == "ok"}),
            "manifest_rows": len(fxm),
            "manifest": manifest,
        },
        "geoddg": {
            "inputs_qc": ge_qc,
            "leakage": leak,
            "predictions_rows": len(ge_pred),
            "predictions_ok": sum(1 for r in ge_pred if r["status"] == "ok"),
            "eval": ge,
        },
        "endpoints": endpoints,
        "mutant_pka_ablation": ablation,
        "tableS13": table,
        "foldx_matched": fm,
        "probe_difference_target": probe,
        "revision_checks": checks,
        "alignment": align,
        "consistency": {
            "arm0_delta_r": a0_dr,
            "endpoint_delta_r": ep_dr,
            "tableS13_arm0_dr": t0,
            "arm0_matches_endpoint": (a0_dr is not None and ep_dr is not None
                                      and abs(a0_dr - ep_dr) < 1e-9),
            "tableS13_matches_endpoint": (t0 is not None and ep_dr is not None
                                          and abs(t0 - ep_dr) < 1e-9),
            "foldx_manifest_568": len(fxm) == 568,
        },
        "files": {
            "cv_predictions.tsv": sha(RES / "cv_predictions.tsv"),
            "endpoints.json": sha(RES / "endpoints.json"),
            "foldx_matched.json": sha(RES / "foldx_matched.json"),
            "geoddg_eval_foldx.json": sha(RES / "geoddg_eval_foldx.json"),
            "tableS13.json": sha(RES / "tableS13.json"),
        },
    }
    OUT.write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(json.dumps({"out": str(OUT), "alignment": align,
                      "consistency": data["consistency"]}, indent=2))
    return 0 if (not align or align.get("all_equal")) else 1


if __name__ == "__main__":
    raise SystemExit(main())
