#!/usr/bin/env python3
"""Post-process PypKa records whose site pKa fell outside the 1–12 pH window.

RC2 rules (pre-merge audit P0-3b):
  - When eps_in == 4 and the same structure has an eps_in == 10 pKa for the
    same site, use the cross-dielectric direction relative to Thurlkill pKa0:
    pKa(eps10) < pKa0 - 0.5  -> low limit  (acid -1, base 0)
    pKa(eps10) > pKa0 + 0.5  -> high limit (acid 0,  base +1)
    (lower dielectric raises an acid pKa and lowers a base pKa).
  - Otherwise fall back to chemistry:
      TYR/CYS -> high (0); ASP/GLU/CTR -> low (-1);
      LYS/ARG/NTR -> high (+1); HIS -> low (0).

Only q_folded is rebuilt from site_pKas (computed pKa: Henderson–Hasselbalch;
None pKa: inferred constant charge).  q_unfolded and site_pKas are preserved.
A backup is written next to the input curves before overwrite.
"""
import argparse
import json
import shutil
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

U = Path(__file__).resolve().parents[1]
DEFAULT_CURVES = U / "03_continuum_pb" / "pypka_out" / "pypka_curves.jsonl"
DEFAULT_BACKUP = U / "03_continuum_pb" / "pypka_out" / "pypka_curves_pre_nonefix.jsonl"
DEFAULT_AUDIT = U / "05_analysis_figs" / "pypka_none_site_resolution.tsv"

ACID = {"ASP", "GLU", "CYS", "TYR", "CTR"}
THURLKILL_PKA0 = {
    "ASP": 3.67, "GLU": 4.25, "CYS": 8.55, "TYR": 9.84, "CTR": 3.67,
    "HIS": 6.54, "NTR": 8.00, "LYS": 10.40, "ARG": 12.00,
}


def parse_key(k):
    parts = k.split("_", 2)
    if len(parts) != 3:
        return None, None, None
    chain, num, resn = parts
    try:
        num = int(num)
    except ValueError:
        return None, None, None
    return chain, num, resn.upper()


def hh_charge(resn, ph, pka):
    theta = 1.0 / (1.0 + 10.0 ** (ph - pka))
    return theta if resn not in ACID else -(1.0 - theta)


def resolve_none_limit(resname: str, stype: str, eps_in: float,
                       pka_e10: float | None) -> tuple[str, float]:
    """Return (inferred_limit, constant_charge) for site.pK is None."""
    pka0 = THURLKILL_PKA0.get(resname, 7.0)
    # 1. Cross-dielectric direction check (fixes 107L_S38D A_38_ASP where eps=10 pKa=1.12 < 3.67 -> low!)
    if eps_in == 4.0 and pka_e10 is not None:
        if pka_e10 < pka0 - 0.5:
            return ("low", -1.0 if stype == "a" else 0.0)
        if pka_e10 > pka0 + 0.5:
            return ("high", 0.0 if stype == "a" else 1.0)
    # 2. Chemistry fallback (fixes A_49_LYS: exposed/isolated Lys defaults to high +1.0, not low 0.0)
    if resname in ("TYR", "CYS"):
        return ("high", 0.0)
    if resname in ("ASP", "GLU", "CTR"):
        return ("low", -1.0)
    if resname in ("LYS", "ARG", "NTR"):
        return ("high", 1.0)
    if resname == "HIS":
        return ("low", 0.0)
    return ("low", -1.0 if stype == "a" else 0.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--curves", "--input", dest="curves", default=str(DEFAULT_CURVES))
    ap.add_argument("--backup", default=None)
    ap.add_argument("--output", default=None)
    ap.add_argument("--audit", "--audit-tsv", dest="audit", default=str(DEFAULT_AUDIT))
    args = ap.parse_args()
    curves = Path(args.curves)
    output = Path(args.output) if args.output else curves
    audit_path = Path(args.audit)

    # Plan-style --input/--output mode reads the input directly and preserves it;
    # legacy in-place mode uses a backup for idempotent repeated runs.
    if args.backup is not None:
        backup = Path(args.backup)
        if not backup.exists():
            shutil.copy2(curves, backup)
        recs = [json.loads(x) for x in open(backup) if x.strip()]
    elif output != curves:
        backup = None
        recs = [json.loads(x) for x in open(curves) if x.strip()]
    else:
        backup = Path(str(curves) + ".pre_nonefix.jsonl")
        if not backup.exists():
            shutil.copy2(curves, backup)
        recs = [json.loads(x) for x in open(backup) if x.strip()]
    by_key_eps = {}
    for r in recs:
        by_key_eps[(r["key"], round(float(r["eps_in"]), 1))] = r

    audit = []
    n_changed_records = 0
    n_none_sites = 0
    for r in recs:
        eps = round(float(r["eps_in"]), 1)
        rec_e10 = by_key_eps.get((r["key"], 10.0))
        ph_grid = np.asarray(r["ph_grid"], dtype=float)
        qf = np.zeros_like(ph_grid)
        for k, pk in r["site_pkas"].items():
            chain, num, resn = parse_key(k)
            if resn is None:
                continue
            stype = "a" if resn in ACID else "c"
            if pk is not None:
                qf += np.array([hh_charge(resn, p, float(pk)) for p in ph_grid])
            else:
                n_none_sites += 1
                pka_e10 = None
                if rec_e10 is not None:
                    v = rec_e10.get("site_pkas", {}).get(k)
                    if v is not None:
                        pka_e10 = float(v)
                limit, cq = resolve_none_limit(resn, stype, eps, pka_e10)
                qf += cq
                audit.append({
                    "key": r["key"], "eps_in": eps, "site": k,
                    "resname": resn, "stype": stype,
                    "pka_e10_same_site": pka_e10,
                    "pka0_thurlkill": THURLKILL_PKA0.get(resn),
                    "inferred_limit": limit, "constant_charge": cq,
                })
        old = np.asarray(r["q_folded"], dtype=float)
        if not np.allclose(old, qf, atol=1e-9):
            n_changed_records += 1
        r["q_folded"] = qf.tolist()
        r["q_folded_note"] = ("RC2 recomputed from site_pKas with eps10 cross-dielectric "
                              "None-limit inference (fix_pypka_charge_curves.py)")
    output.parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w") as f:
        for r in recs:
            f.write(json.dumps(r) + "\n")
    pd.DataFrame(audit).to_csv(audit_path, sep="\t", index=False)
    print(f"records={len(recs)}, changed={n_changed_records}, none_sites={n_none_sites}, audit={len(audit)}")
    print("limit counts", Counter((a["resname"], a["inferred_limit"]) for a in audit))


if __name__ == "__main__":
    main()
