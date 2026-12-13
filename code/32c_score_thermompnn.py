#!/usr/bin/env python3
"""ThermoMPNN zero-shot ddG for every mapped mutation.

Runs the official Kuhlman-Lab ThermoMPNN checkpoint on the WT structures chosen
in step 30, one forward pass per (protein, chain). Positions are PDB author
numbers taken from results/structure_map.tsv (residue identity already verified).

Local patches required to run under torch 2.12 (recorded in
logs/INSTALLED_TOOLS.md):
  - third_party/ThermoMPNN/transfer_model.py: torch.load(..., weights_only=False)
    (the official checkpoints are legacy torch archives)
  - ProteinMPNN backbone v_48_020.pt copied from the local ProteinMPNN checkout
    (official weights, md5 91d54c97a68bf551114f8c74c785e90f)

Output: results/base_scores_thermompnn.tsv
"""

import csv
import json
import os
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path

warnings.filterwarnings("ignore")

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
RAW = TOPIC / "data" / "structures" / "raw"
CLEAN = TOPIC / "data" / "structures" / "clean"
THERMO = TOPIC / "third_party" / "ThermoMPNN"
sys.path.insert(0, str(THERMO))

import torch  # noqa: E402
from omegaconf import OmegaConf  # noqa: E402

from train_thermompnn import TransferModelPL  # noqa: E402
from protein_mpnn_utils import alt_parse_PDB  # noqa: E402
from datasets import Mutation  # noqa: E402


def chain_index_map(pdb_path, chain_name):
    """{author resnum: 0-based index in the chain-order residue list}.

    Matches what alt_parse_PDB/tied_featurize feed the model: residues with
    backbone N/CA/C in file order.
    """
    import gemmi
    st = gemmi.read_structure(str(pdb_path))
    model = st[0]
    if chain_name not in [c.name for c in model]:
        return {}
    idx, i = {}, 0
    for res in model[chain_name]:
        # Keep modified residues (HETATM) that carry a backbone: alt_parse_PDB
        # retains them as sequence positions, so skipping them here shifts every
        # later index by one and silently fails the wild-type check
        # (HET index fix).
        names = {a.name for a in res}
        if {"N", "CA", "C"} <= names:
            idx[res.seqid.num] = i
            i += 1
    return idx


def load_model():
    cfg = OmegaConf.create({
        "platform": {"accel": "gpu", "cache_dir": "/tmp",
                     "thermompnn_dir": str(THERMO)},
        "training": {"num_workers": 0, "learn_rate": 0.001, "epochs": 100,
                     "lr_schedule": True},
        "model": {"hidden_dims": [64, 32], "subtract_mut": True,
                  "num_final_layers": 2, "freeze_weights": True,
                  "load_pretrained": True, "lightattn": True, "lr_schedule": True},
    })
    model = TransferModelPL.load_from_checkpoint(
        str(THERMO / "models" / "thermoMPNN_default.pt"), cfg=cfg,
        weights_only=False).model
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    return model.eval().to(device), device


def main():
    # mutations with a verified residue identity in the chosen structure
    groups = defaultdict(list)
    muts = defaultdict(set)
    for r in csv.DictReader(open(RES / "structure_map.tsv", encoding="utf-8"), delimiter="\t"):
        if r["residue_match"] != "1":
            continue
        key = (r["uniprot"], r["pdb"], r["chain"])
        groups[key].append((int(r["pdb_resnum"]), r["wt"], int(r["uniprot_pos"])))
        muts[r["uniprot"]].add(int(r["uniprot_pos"]))

    # attach the mutation partner(s) per position from the dataset
    pmap = {}
    for r in csv.DictReader(open(RES / "position_map.tsv", encoding="utf-8"), delimiter="\t"):
        pmap[(r["uniprot"], r["source"], r["source_position"])] = (r["uniprot_position"], r["status"])
    subs = defaultdict(set)
    for r in csv.DictReader(open(TOPIC / "data" / "processed" / "dataset_v1.tsv",
                                 encoding="utf-8"), delimiter="\t"):
        pos, status = pmap.get((r["uniprot"], r["source"], r["position"]), ("", ""))
        if status != "ok" or not pos:
            continue
        subs[(r["uniprot"], int(pos))].add((r["wt"], r["mt"]))

    filt = os.environ.get("PDB_FILTER")
    if filt:
        keep = {x.strip() for x in filt.split(",") if x.strip()}
        groups = {k: v for k, v in groups.items() if k[1] in keep}

    model, device = load_model()
    print(f"device={device} groups={len(groups)}", flush=True)

    out_rows = []
    t0 = time.time()
    for (acc, pdb, chain), items in sorted(groups.items()):
        path = (CLEAN / f"{pdb}.pdb") if (CLEAN / f"{pdb}.pdb").exists() else (RAW / f"{pdb}.pdb")
        if not path.exists():
            for num, wt, upos in items:
                out_rows.append([acc, upos, num, wt, "", "", "pdb_missing"])
            continue
        try:
            parsed = alt_parse_PDB(str(path), [chain])
        except Exception as exc:  # noqa: BLE001
            for num, wt, upos in items:
                out_rows.append([acc, upos, num, wt, "", "", f"parse_fail:{exc}"[:60]])
            continue
        if not parsed:
            for num, wt, upos in items:
                out_rows.append([acc, upos, num, wt, "", "", "no_chain"])
            continue
        pdbfile = parsed[0]
        # ThermoMPNN's Mutation.position is a 0-based index into the parsed
        # chain sequence (see analysis/SSM.py: seq_pos in range(len(seq))), NOT
        # the author residue number. Build that index from the same chain order.
        idx_map = chain_index_map(path, chain)
        mutation_objs, meta = [], []
        for num, wt, upos in items:
            i = idx_map.get(num)
            if i is None or i >= len(pdbfile["seq"]) or pdbfile["seq"][i] != wt:
                for (w, m) in sorted(subs.get((acc, upos), [])):
                    if w == wt:
                        out_rows.append([acc, upos, num, w, m, "", "index_or_wt_mismatch"])
                continue
            for (w, m) in sorted(subs.get((acc, upos), [])):
                if w != wt:
                    continue
                mutation_objs.append(Mutation(position=i, wildtype=w, mutation=m,
                                              ddG=None, pdb=pdbfile["name"]))
                meta.append((upos, num, w, m))
        if not mutation_objs:
            continue
        try:
            preds, _ = model(parsed, mutation_objs)
        except Exception as exc:  # noqa: BLE001
            for upos, num, w, m in meta:
                out_rows.append([acc, upos, num, w, m, "", f"infer_fail:{exc}"[:60]])
            continue
        for (upos, num, w, m), out in zip(meta, preds):
            val = out.get("ddG", None) if isinstance(out, dict) else None
            if val is None:
                out_rows.append([acc, upos, num, w, m, "", "no_ddg"])
            else:
                out_rows.append([acc, upos, num, w, m, round(float(val), 4), "ok"])

    with open(RES / os.environ.get("OUT", "base_scores_thermompnn.tsv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "uniprot_pos", "pdb_resnum", "wt", "mt",
                    "thermompnn_ddg", "status"])
        w.writerows(out_rows)
    ok = sum(1 for r in out_rows if r[6] == "ok")
    print(json.dumps({"groups": len(groups), "mutations": len(out_rows), "ok": ok,
                      "seconds": round(time.time() - t0, 1)}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
