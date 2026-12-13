#!/usr/bin/env python3
"""prepare GeoDDG-3D inputs (no model weights).

For every FoldX mutant model in the mutant-state pKa manifest, isolate the
crystallographic chain, drop hetero groups, and renumber residues 0..L-1 so
GeoDDG-3D's `pdb_reres -0` convention holds.  WT and mutant sequences must be
identical except at the mutation index; otherwise the row is rejected.

Outputs
  work/geoddg/<pdb>/wt.pdb, work/geoddg/<pdb>/<id>.pdb
  results/geoddg_inputs.tsv
  results/geoddg_inputs_qc.json

No ESM/GeoDDG weights are downloaded here.
"""

import csv
import json
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
WORK = TOPIC / "work" / "mutpka"
OUT = TOPIC / "work" / os.environ.get("GEO_WORK", "geoddg")
MAN = RES / os.environ.get("GEO_MANIFEST", "mutant_structure_manifest.tsv")
PDB_RERES = shutil.which("pdb_reres") or str(
    TOPIC / "work" / "geostab_venv" / "bin" / "pdb_reres")

AA3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL",
}
ONE = {v: k for k, v in AA3.items()}


def extract(path, chain, out):
    import gemmi
    st = gemmi.read_structure(str(path))
    if not st or len(st) == 0:
        raise RuntimeError("unreadable")
    model = st[0]
    if chain not in [c.name for c in model]:
        raise RuntimeError("chain_missing")
    tmp = out.with_suffix(".orig.pdb")
    new = gemmi.Structure()
    new.spacegroup_hm = st.spacegroup_hm or "P 1"
    new.cell = st.cell
    nm = gemmi.Model("1")
    nc = gemmi.Chain(chain)
    for res in model[chain]:
        if res.het_flag == "H":
            continue
        name = res.name.strip().upper()
        if name not in ONE:
            continue
        if not all(res.find_atom(a, "*") is not None for a in ("N", "CA", "C")):
            continue
        nc.add_residue(res)
    nm.add_chain(nc)
    new.add_model(nm)
    new.write_pdb(str(tmp))
    # GeoDDG expects continuous 0-based numbering.
    with open(out, "w", encoding="utf-8") as fh:
        p = subprocess.run([PDB_RERES, "-0", str(tmp)], stdout=fh,
                           stderr=subprocess.PIPE, check=True)
    if p.returncode != 0:
        raise RuntimeError("pdb_reres_failed")
    tmp.unlink(missing_ok=True)
    # Sequence from the renumbered, chain-isolated file.
    st2 = gemmi.read_structure(str(out))
    seq = []
    for res in st2[0][chain]:
        name = res.name.strip().upper()
        if name in ONE:
            seq.append(ONE[name])
    if not seq:
        raise RuntimeError("no_residues")
    return "".join(seq), {}


def prep_pdb(pdb, rows):
    outdir = OUT / pdb
    outdir.mkdir(parents=True, exist_ok=True)
    chain = rows[0]["chain"]
    wt_path = WORK / "wt" / f"{pdb}_{chain}" / "rep.pdb"
    if not wt_path.exists():
        wt_path = WORK / "wt" / pdb / "rep.pdb"
    wt_out = outdir / f"wt_{chain}.pdb"
    try:
        wt_seq, resmap = extract(wt_path, chain, wt_out)
    except Exception as exc:  # noqa: BLE001
        return [dict(r, status=f"wt_fail:{type(exc).__name__}:{exc}") for r in rows]
    results = []
    for r in rows:
        mid = f"{r['pdb']}_{r['chain']}_{r['pdb_resnum']}_{r['wt']}{r['mt']}"
        mut_out = outdir / f"{mid}.pdb"
        try:
            mut_seq, _ = extract(Path(r["mutant_pdb"]), chain, mut_out)
            pos = int(r["pdb_resnum"])
            # resmap is keyed by the new sequential index, so locate by
            # matching the WT/mutant sequence difference directly.
            diffs = [i for i, (a, b) in enumerate(zip(wt_seq, mut_seq)) if a != b]
            if len(wt_seq) != len(mut_seq):
                raise RuntimeError(f"length:{len(wt_seq)}!={len(mut_seq)}")
            if len(diffs) != 1:
                raise RuntimeError(f"diff_count:{len(diffs)}")
            idx = diffs[0]
            if wt_seq[idx] != r["wt"] or mut_seq[idx] != r["mt"]:
                raise RuntimeError(f"identity:{wt_seq[idx]}{idx}{mut_seq[idx]}")
            # The PDB residue number must map to the same index in WT.
            # resmap contains sequential indices; recover it from coordinate.pt
            # later if needed.  Here record the sequence-verified index.
            q = dict(r)
            q.update({"mut_pos": idx, "pdb_seq": wt_seq, "mut_pdb": str(mut_out),
                      "wt_pdb": str(wt_out), "status": "ok"})
            results.append(q)
        except Exception as exc:  # noqa: BLE001
            q = dict(r)
            q.update({"mut_pos": "", "pdb_seq": wt_seq, "mut_pdb": "",
                      "wt_pdb": str(wt_out),
                      "status": f"mut_fail:{type(exc).__name__}:{exc}"})
            results.append(q)
    return results


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = [r for r in csv.DictReader(open(MAN, encoding="utf-8"), delimiter="\t")
            if r["status"] == "ok" and r["mutant_pdb"]]
    by_pdb = defaultdict(list)
    for r in rows:
        by_pdb[r["pdb"]].append(r)
    out = []
    with ProcessPoolExecutor(max_workers=int(os.environ.get("WORKERS", "12"))) as ex:
        futs = {ex.submit(prep_pdb, pdb, rs): pdb for pdb, rs in by_pdb.items()}
        for k, f in enumerate(as_completed(futs), 1):
            try:
                out.extend(f.result())
            except Exception as exc:  # noqa: BLE001
                pdb = futs[f]
                out.extend([dict(r, status=f"pdb_fail:{type(exc).__name__}:{exc}")
                            for r in by_pdb[pdb]])
            if k % 20 == 0:
                print(f"  {k}/{len(futs)}", flush=True)
    keys = ["uniprot", "pdb", "chain", "pdb_resnum", "wt", "mt", "substitution",
            "mut_pos", "pdb_seq", "wt_pdb", "mut_pdb", "status"]
    out.sort(key=lambda r: (r["pdb"], r["chain"], int(r["pdb_resnum"]), r["mt"]))
    p = RES / os.environ.get("GEO_INPUT_OUT", "geoddg_inputs.tsv")
    tmp = p.with_suffix(".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
        w.writeheader()
        for r in out:
            w.writerow({k: r.get(k, "") for k in keys})
    tmp.replace(p)
    ok = [r for r in out if r["status"] == "ok"]
    qc = {
        "manifest_rows": len(rows),
        "input_rows": len(out),
        "ok": len(ok),
        "coverage": len(ok) / len(rows) if rows else 0.0,
        "pdbs": len(by_pdb),
        "failures": [{"id": f"{r['pdb']}_{r['pdb_resnum']}_{r['wt']}{r['mt']}",
                      "status": r["status"]} for r in out if r["status"] != "ok"][:50],
    }
    (RES / os.environ.get("GEO_INPUT_QC", "geoddg_inputs_qc.json")).write_text(json.dumps(qc, indent=2),
                                               encoding="utf-8")
    print(json.dumps({k: v for k, v in qc.items() if k != "failures"}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
