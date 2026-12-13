#!/usr/bin/env python3
"""S8754 leakage analysis for GeoDDG-3D.

Reports exact protein/mutation overlap and 30%-identity protein-level overlap
(MMseqs2, coverage 0.8) between the evaluation structures and S8754, which
contains S2648.  P00644 (SNase) is reported separately.
"""

import csv
import json
import os
import subprocess
import tempfile
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
PROC = TOPIC / "data" / "processed"
MMSEQS = os.environ.get("MMSEQS_BIN", "mmseqs")


def main():
    inp = [r for r in csv.DictReader(open(RES / os.environ.get("GEO_INPUTS", "geoddg_inputs.tsv"), encoding="utf-8"),
                                     delimiter="\t") if r["status"] == "ok"]
    our = {}
    for r in inp:
        our.setdefault((r["pdb"], r["chain"]), r["pdb_seq"])
    ref = {}
    ref_mut = {}
    n_rows = 0
    for r in csv.DictReader(open(TOPIC / "work" / "GeoStab" / "data" / "ddG" / "S8754.csv",
                                 encoding="utf-8")):
        n_rows += 1
        parts = r["name"].split("_")
        if len(parts) < 5 or parts[0] != "rcsb":
            continue
        pdb, chain, mut = parts[1], parts[2], parts[3]
        ref.setdefault((pdb, chain), r["wt_seq"])
        ref_mut[(pdb, chain, mut)] = r["ddG"]
    exact_prot = set(our) & set(ref)
    exact_seq = {k for k, s in our.items()
                 if s in set(ref.values())}
    ref_tuples = {(pdb, chain, int("".join(c for c in mut if c.isdigit())),
                   mut[0], mut[-1]) for (pdb, chain, mut) in ref_mut}
    exact_mut = {(r["pdb"], r["chain"], int(r["pdb_resnum"]), r["wt"], r["mt"])
                 for r in inp} & ref_tuples
    with tempfile.TemporaryDirectory() as td:
        q = Path(td) / "query.faa"
        t = Path(td) / "target.faa"
        with open(q, "w") as fh:
            for i, ((pdb, ch), s) in enumerate(sorted(our.items())):
                fh.write(f">q{i}|{pdb}_{ch}\n{s}\n")
        with open(t, "w") as fh:
            for i, ((pdb, ch), s) in enumerate(sorted(ref.items())):
                fh.write(f">t{i}|{pdb}_{ch}\n{s}\n")
        out = Path(td) / "hits.m8"
        cmd = [MMSEQS, "easy-search", str(q), str(t), str(out), str(Path(td) / "tmp"),
               "--min-seq-id", "0.3", "-c", "0.8", "--cov-mode", "0",
               "--format-output", "query,target,fident,qcov,tcov", "-s", "7.5"]
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        hits = []
        if out.exists():
            for ln in open(out):
                c = ln.split("\t")
                if len(c) >= 5:
                    hits.append({"query": c[0], "target": c[1],
                                 "fident": float(c[2]), "qcov": float(c[3]),
                                 "tcov": float(c[4])})
    homologous = {h["query"].split("|")[1] for h in hits}
    snase = [r for r in inp if r["uniprot"] == "P00644"]
    res = {
        "n_eval_structures": len(our),
        "n_s8754_rows": n_rows,
        "n_s8754_structures": len(ref),
        "n_s8754_mutations": len(ref_mut),
        "exact_protein_overlap": len(exact_prot),
        "exact_sequence_overlap": len(exact_seq),
        "exact_mutation_overlap": len(exact_mut),
        "homology_30pct_overlap": len(homologous),
        "homology_30pct_fraction": len(homologous) / len(our) if our else 0.0,
        "homology_30pct_all": sorted(homologous),
        "non_homologous_all": sorted(set(f"{p}_{c}" for p, c in our) - homologous),
        "snase_eval_mutations": len(snase),
        "snase_eval_pdbs": sorted({r["pdb"] for r in snase}),
        "snase_exact_in_s8754": sorted({r["pdb"] for r in snase if r["pdb"] in {k[0] for k in ref}}),
        "snase_30pct_homology": sorted({x for x in homologous if x.startswith("1A2T")}),
        "homology_examples": sorted(homologous)[:30],
    }
    (RES / os.environ.get("GEO_LEAK_OUT", "geoddg_leakage.json")).write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
