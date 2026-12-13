#!/usr/bin/env python3
"""per-residue PROPKA3 pKa and FreeSASA relative SASA
for the WT structures chosen in step 30.

Output: results/physics_features.tsv (one row per residue of the chosen chain)
        results/physics_features_summary.json
        data/structures/wt_clean/<uniprot>_<pdb>.pdb

Every structure that fails PROPKA/SASA is counted with a reason; nothing is
dropped silently.
"""

import csv
import json
import os
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
RAW = TOPIC / "data" / "structures" / "raw"
CLEAN = TOPIC / "data" / "structures" / "wt_clean"

# Tien et al. 2013 theoretical maximum ASA (A^2), used to normalise FreeSASA totals
MAX_ASA = {
    "ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLN": 225,
    "GLU": 223, "GLY": 104, "HIS": 224, "ILE": 197, "LEU": 201, "LYS": 236,
    "MET": 224, "PHE": 240, "PRO": 159, "SER": 155, "THR": 172, "TRP": 285,
    "TYR": 263, "VAL": 174,
}


def clean_structure(pdb, chain, out_path):
    import gemmi

    st = gemmi.read_structure(str(RAW / f"{pdb}.pdb"))
    if not st:
        raise RuntimeError("read_structure returned None")
    st.setup_entities()
    model = st[0]
    names = [c.name for c in model]
    if chain not in names:
        raise RuntimeError(f"chain {chain} not in {names}")
    # keep only the chosen chain, drop waters and hetero groups
    out = gemmi.Structure()
    out.spacegroup_hm = st.spacegroup_hm or "P 1"
    out.cell = st.cell
    new_model = gemmi.Model("1")
    src = model[chain]
    new_chain = gemmi.Chain(src.name)
    for res in src:
        if res.het_flag == "H":
            continue
        new_chain.add_residue(res)
    new_model.add_chain(new_chain)
    out.add_model(new_model)
    out.write_pdb(str(out_path))
    return out_path


def run_one(row):
    uniprot, pdb, chain = row["uniprot"], row["pdb"], row["chain"]
    out = {"uniprot": uniprot, "pdb": pdb, "chain": chain, "status": "ok",
           "reason": "", "residues": []}
    clean_path = CLEAN / f"{uniprot}_{pdb}.pdb"
    try:
        import freesasa
        import propka.run as pk

        if not clean_path.exists():
            clean_structure(pdb, chain, clean_path)

        mol = pk.single(str(clean_path), optargs=["--quiet"], write_pka=False)
        conf = mol.conformations["AVR"]
        pka = {}
        for g in conf.groups:
            if g.atom.chain_id != chain:
                continue
            pka[g.atom.res_num] = (g.pka_value, g.model_pka, g.atom.res_name.strip().upper())

        sasa = freesasa.calc(freesasa.Structure(str(clean_path)))
        areas = sasa.residueAreas().get(chain, {})

        # PROPKA only reports titratable groups; RSA is needed for every residue
        # (a mutation can introduce a charge at a non-titratable WT site, and the
        # control set needs burial values too), so iterate over the chain itself.
        import gemmi
        st = gemmi.read_structure(str(clean_path))
        resnames = {}
        for res in st[0][chain]:
            if res.het_flag != "H":
                resnames[res.seqid.num] = res.name.strip().upper()

        for resnum in sorted(resnames):
            resname = resnames[resnum]
            p3d, pmodel = pka.get(resnum, (None, None))[:2] if resnum in pka else (None, None)
            area = areas.get(str(resnum))
            total = area.total if area is not None else None
            rsa = (total / MAX_ASA[resname]) if (total is not None and resname in MAX_ASA) else None
            out["residues"].append({
                "pdb_resnum": resnum, "resname": resname,
                "pka_3d": None if p3d is None else round(p3d, 3),
                "pka_model": None if pmodel is None else round(pmodel, 3),
                "sasa_total": None if total is None else round(total, 2),
                "rsa": None if rsa is None else round(min(rsa, 1.5), 4),
            })
    except Exception as exc:  # noqa: BLE001
        out["status"] = "failed"
        out["reason"] = f"{type(exc).__name__}: {exc}"
    return out


def main():
    CLEAN.mkdir(parents=True, exist_ok=True)
    with open(RES / "structure_choice.tsv", encoding="utf-8") as fh:
        choices = [r for r in csv.DictReader(fh, delimiter="\t") if r["pdb"]]
    print(f"structures to process: {len(choices)}")

    results = []
    workers = min(10, os.cpu_count() or 4)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futs = {pool.submit(run_one, r): r for r in choices}
        for k, fut in enumerate(as_completed(futs), 1):
            try:
                results.append(fut.result())
            except Exception:  # noqa: BLE001
                r = futs[fut]
                results.append({"uniprot": r["uniprot"], "pdb": r["pdb"],
                                "chain": r["chain"], "status": "failed",
                                "reason": traceback.format_exc()[-200:], "residues": []})
            if k % 50 == 0:
                print(f"  {k}/{len(choices)}")

    rows = []
    for r in results:
        for res in r["residues"]:
            rows.append([r["uniprot"], r["pdb"], r["chain"], res["pdb_resnum"],
                         res["resname"], res["pka_3d"], res["pka_model"],
                         res["sasa_total"], res["rsa"]])

    with open(RES / "physics_features.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "pdb", "chain", "pdb_resnum", "resname",
                    "pka_3d", "pka_model", "sasa_total", "rsa"])
        w.writerows(rows)

    failed = [r for r in results if r["status"] != "ok"]
    n_res = len(rows)
    ion_res = sum(1 for r in rows if r[4] in ("ASP", "GLU", "HIS", "CYS", "TYR", "LYS", "ARG"))
    summary = {
        "structures_attempted": len(choices),
        "structures_ok": len(results) - len(failed),
        "structures_failed": len(failed),
        "failed_reasons": {r["uniprot"] + ":" + r["pdb"]: r["reason"] for r in failed[:40]},
        "residues_total": n_res,
        "ionizable_residues": ion_res,
        "rows_with_3d_pka": sum(1 for r in rows if r[5] not in ("", None)),
    }
    (RES / "physics_features_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
