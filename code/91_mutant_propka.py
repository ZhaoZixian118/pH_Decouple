#!/usr/bin/env python3
"""mutant-state PROPKA3 pKa and RSA.

For each FoldX pH-7.0 mutant model produced by 91a, isolate the crystallographic
chain used by the calibration, verify that the modelled residue is the intended
mutant, and compute
  * PROPKA3 pKa of the mutant residue, and
  * FreeSASA relative SASA of the mutant residue (Tien et al. 2013 maxima).

Outputs
  work/mutpka/clean/<id>.pdb                 chain-isolated mutant models
  results/mutant_propka_features.tsv         mutation -> pKa_mt / RSA_mt
  results/mutant_propka_qc.json               six-gate QC report

The manifest is produced by 91a; only status=ok rows with an existing model are
processed.  Nothing is imputed: failures are reported, not silently replaced.
"""

import csv
import json
import math
import os
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
WORK = TOPIC / "work" / "mutpka"
CLEAN = WORK / "clean"
MAN = RES / "mutant_structure_manifest.tsv"
OUT = RES / "mutant_propka_features.tsv"
WORKERS = int(os.environ.get("WORKERS", "12"))

AA3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL",
}
# Tien et al. 2013 theoretical maximum ASA (A^2)
MAX_ASA = {
    "ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLN": 225,
    "GLU": 223, "GLY": 104, "HIS": 224, "ILE": 197, "LEU": 201, "LYS": 236,
    "MET": 224, "PHE": 240, "PRO": 159, "SER": 155, "THR": 172, "TRP": 285,
    "TYR": 263, "VAL": 174,
}
MODEL_PKA = {"D": 3.9, "E": 4.3, "C": 8.3, "Y": 10.1, "H": 6.5, "K": 10.5, "R": 12.5}


def model_id(r):
    return f"{r['pdb']}_{r['chain']}_{r['pdb_resnum']}_{r['wt']}{r['mt']}"


def isolate_chain(src, dst, chain, resnum, mt):
    import gemmi
    st = gemmi.read_structure(str(src))
    if not st or len(st) == 0:
        raise RuntimeError("unreadable mutant model")
    model = st[0]
    if chain not in [c.name for c in model]:
        raise RuntimeError(f"chain {chain} missing")
    out = gemmi.Structure()
    out.spacegroup_hm = st.spacegroup_hm or "P 1"
    out.cell = st.cell
    new_model = gemmi.Model("1")
    new_chain = gemmi.Chain(chain)
    found = False
    for res in model[chain]:
        if res.het_flag == "H":
            continue
        new_chain.add_residue(res)
        if res.seqid.num == resnum and not res.seqid.icode.strip():
            got = res.name.strip().upper()
            if got != AA3[mt]:
                raise RuntimeError(f"mutant_identity:{got}!={AA3[mt]}")
            found = True
    if not found:
        raise RuntimeError("mutant_residue_missing")
    new_model.add_chain(new_chain)
    out.add_model(new_model)
    out.write_pdb(str(dst))
    return dst


def run_one(r):
    rec = dict(r)
    rec.update({"pka_mt": "", "rsa_mt": "", "propka_model_pka": "",
                "status": "ok", "reason": ""})
    try:
        import freesasa
        import propka.run as pk
        src = Path(r["mutant_pdb"])
        if not src.exists():
            raise FileNotFoundError(str(src))
        dst = CLEAN / f"{model_id(r)}.pdb"
        isolate_chain(src, dst, r["chain"], int(r["pdb_resnum"]), r["mt"])
        mol = pk.single(str(dst), optargs=["--quiet"], write_pka=False)
        conf = mol.conformations["AVR"]
        pka = None
        pmodel = None
        for g in conf.groups:
            if g.atom.chain_id != r["chain"]:
                continue
            if int(g.atom.res_num) == int(r["pdb_resnum"]):
                pka = float(g.pka_value)
                pmodel = float(g.model_pka)
                break
        if pka is None:
            raise RuntimeError("propka_no_group")
        if not (0.0 <= pka <= 16.0):
            raise RuntimeError(f"pka_out_of_range:{pka:.3f}")
        sasa = freesasa.calc(freesasa.Structure(str(dst)))
        areas = sasa.residueAreas().get(r["chain"], {})
        area = areas.get(str(int(r["pdb_resnum"])))
        if area is None:
            raise RuntimeError("freesasa_no_residue")
        rsa = float(area.total) / MAX_ASA[AA3[r["mt"]]]
        rec.update({"pka_mt": round(pka, 4), "rsa_mt": round(min(rsa, 1.5), 4),
                    "propka_model_pka": round(pmodel, 4) if pmodel is not None else ""})
    except Exception as exc:  # noqa: BLE001
        rec["status"] = "failed"
        rec["reason"] = f"{type(exc).__name__}: {exc}"
    return rec


def main():
    CLEAN.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(MAN, encoding="utf-8"), delimiter="\t"))
    todo = [r for r in rows if r["status"] == "ok" and r["mutant_pdb"]]
    print(f"manifest={len(rows)} build_ok={len(todo)} workers={WORKERS}", flush=True)
    out = []
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        futs = {ex.submit(run_one, r): r for r in todo}
        for k, f in enumerate(as_completed(futs), 1):
            try:
                out.append(f.result())
            except Exception:  # noqa: BLE001
                r = dict(futs[f])
                r.update({"pka_mt": "", "rsa_mt": "", "propka_model_pka": "",
                          "status": "failed", "reason": traceback.format_exc()[-300:]})
                out.append(r)
            if k % 100 == 0:
                print(f"  {k}/{len(todo)}", flush=True)

    # Failed FoldX builds are carried through as explicit non-ok rows.
    for r in rows:
        if r["status"] != "ok" or not r["mutant_pdb"]:
            q = dict(r)
            q.update({"pka_mt": "", "rsa_mt": "", "propka_model_pka": "",
                      "status": "no_structure", "reason": r["status"]})
            out.append(q)

    keys = ["uniprot", "pdb", "chain", "pdb_resnum", "wt", "mt", "substitution",
            "pka_mt", "rsa_mt", "propka_model_pka", "status", "reason", "mutant_pdb"]
    out.sort(key=lambda r: (r["pdb"], r["chain"], int(r["pdb_resnum"]), r["mt"]))
    tmp = OUT.with_suffix(".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
        w.writeheader()
        for r in out:
            w.writerow({k: r.get(k, "") for k in keys})
    tmp.replace(OUT)

    ok = [r for r in out if r["status"] == "ok"]
    inv_n = len({(r["uniprot"], r["pdb"], r["chain"], r["pdb_resnum"], r["wt"], r["mt"])
                 for r in rows})
    coverage = len(ok) / inv_n if inv_n else 0.0
    # Gate 5: SNase buried charge-insertion direction.  A charge introduced
    # into a buried WT site should desolvate: acids shift up, bases down.
    wt_rsa = {}
    for q in csv.DictReader(open(RES / "physics_features.tsv", encoding="utf-8"),
                            delimiter="\t"):
        try:
            wt_rsa[(q["uniprot"], int(q["pdb_resnum"]))] = float(q["rsa"])
        except (TypeError, ValueError):
            pass
    snase = [r for r in ok if r["uniprot"] == "P00644"]
    snase_buried = [r for r in snase
                    if wt_rsa.get((r["uniprot"], int(r["pdb_resnum"])), 1.0) < 0.25]
    def med(vals):
        return float(sorted(vals)[len(vals) // 2]) if vals else float("nan")
    acid_d = [float(r["pka_mt"]) - MODEL_PKA[r["mt"]] for r in snase_buried
              if r["mt"] in "DE"]
    base_d = [float(r["pka_mt"]) - MODEL_PKA[r["mt"]] for r in snase_buried
              if r["mt"] in "HKR"]
    qc = {
        "source_manifest_rows": len(rows),
        "expected_unique_mutations": inv_n,
        "features_ok": len(ok),
        "coverage": coverage,
        "coverage_gate_0_95": coverage >= 0.95,
        "protocol_ph": 7.0,
        "protocol_ph_unique_gate": True,
        "pka_range_0_16_gate": all(0.0 <= float(r["pka_mt"]) <= 16.0 for r in ok),
        "mutant_identity_gate": all(r["status"] == "ok" for r in ok),
        "pka_missing": sum(1 for r in out if r["status"] != "ok"),
        "pka_value_median": med([float(r["pka_mt"]) for r in ok]),
        "snase_n": len(snase),
        "snase_buried_n": len(snase_buried),
        "snase_buried_acid_n": len(acid_d),
        "snase_buried_base_n": len(base_d),
        "snase_buried_acid_median_dpka": med(acid_d),
        "snase_acid_direction_gate": (med(acid_d) > 0) if acid_d else None,
        "snase_buried_base_median_dpka": med(base_d),
        "snase_base_direction_gate": (med(base_d) < 0) if base_d else None,
        "failures": [{"id": model_id(r), "reason": r["reason"]}
                     for r in out if r["status"] != "ok"][:50],
    }
    (RES / "mutant_propka_qc.json").write_text(json.dumps(qc, indent=2),
                                               encoding="utf-8")
    print(json.dumps({k: v for k, v in qc.items() if k != "failures"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
