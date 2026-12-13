#!/usr/bin/env python3
"""GeoDDG-3D predictions at measured pH and pH 7.

Reads the chain-isolated, 0-based inputs from code/93a and the existing
ESM-2 650M checkpoint under third_party/weights (the same file used by
code/32a).  GeoDDG-3D's ddG branch needs only the ESM-2 representation, the
7-D physicochemical embedding, backbone geometry and pH/temperature; the
ESM-1v logits in the upstream repository feed the fitness branch and are not
used for ddG.  No new weights are downloaded.

For each mutation the model is evaluated at every measured pH of that
mutation and at pH 7.0, always at 25 C (the GeoDDG temperature unit is C).

Output: results/geoddg_predictions.tsv
"""

import argparse
import csv
import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import torch
from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.Polypeptide import protein_letters_3to1, three_to_index, is_aa

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
WORK = TOPIC / "work" / os.environ.get("GEO_WORK", "geoddg")
CACHE = WORK / "esm2_cache"
PRED = WORK / "pred"
WEIGHTS = TOPIC / "third_party" / "weights" / "esm2_t33_650M_UR50D.pt"
GEOSTAB = TOPIC / "work" / "GeoStab"
MODEL_DIR = GEOSTAB / "model_ddG_3D"
INPUTS = RES / os.environ.get("GEO_INPUTS", "geoddg_inputs.tsv")
OUT = RES / os.environ.get("GEO_PRED_OUT", "geoddg_predictions.tsv")

AA7 = {"A": [-0.350, -0.680, -0.677, -0.171, -0.170, 0.900, -0.476],
       "C": [-0.140, -0.329, -0.359, 0.508, -0.114, -0.652, 0.476],
       "D": [-0.213, -0.417, -0.281, -0.767, -0.900, -0.155, -0.635],
       "E": [-0.230, -0.241, -0.058, -0.696, -0.868, 0.900, -0.582],
       "F": [0.363, 0.373, 0.412, 0.646, -0.272, 0.155, 0.318],
       "G": [-0.900, -0.900, -0.900, -0.342, -0.179, -0.900, -0.900],
       "H": [0.384, 0.110, 0.138, -0.271, 0.195, -0.031, -0.106],
       "I": [0.900, -0.066, -0.009, 0.652, -0.186, 0.155, 0.688],
       "K": [-0.088, 0.066, 0.163, -0.889, 0.727, 0.279, -0.265],
       "L": [0.213, -0.066, -0.009, 0.596, -0.186, 0.714, -0.053],
       "M": [0.110, 0.066, 0.087, 0.337, -0.262, 0.652, -0.001],
       "N": [-0.213, -0.329, -0.243, -0.674, -0.075, -0.403, -0.529],
       "P": [0.247, -0.900, -0.294, 0.055, -0.010, -0.900, 0.106],
       "Q": [-0.230, -0.110, -0.020, -0.464, -0.276, 0.528, -0.371],
       "R": [0.105, 0.373, 0.466, -0.900, 0.900, 0.528, -0.371],
       "S": [-0.337, -0.637, -0.544, -0.364, -0.265, -0.466, -0.212],
       "T": [0.402, -0.417, -0.321, -0.199, -0.288, -0.403, 0.212],
       "V": [0.677, -0.285, -0.232, 0.331, -0.191, -0.031, 0.900],
       "W": [0.479, 0.900, 0.900, 0.900, -0.209, 0.279, 0.529],
       "Y": [0.363, 0.417, 0.541, 0.188, -0.274, -0.155, 0.476]}
NON_STANDARD = {"GLH": "GLU", "ASH": "ASP", "CYX": "CYS", "HID": "HIS",
                "HIE": "HIS", "HIP": "HIS", "MSE": "MET"}
POSTFIX = {"A": ["B"], "R": ["B", "G", "D", "E", "Z", "H1", "H2"],
           "N": ["B", "G", "D1", "D2"], "D": ["B", "G", "D1", "D2"],
           "C": ["B", "G"], "E": ["B", "G", "D", "E1", "E2"],
           "Q": ["B", "G", "D", "E1", "E2"], "G": [],
           "H": ["B", "G", "D1", "D2", "E1", "E2"],
           "I": ["B", "G1", "G2", "D1"], "L": ["B", "G", "D1", "D2"],
           "K": ["B", "G", "D", "E", "Z"], "M": ["B", "G", "D", "E"],
           "F": ["B", "G", "D1", "D2", "E1", "E2", "Z"], "P": ["B", "G", "D"],
           "S": ["B", "G"], "T": ["B", "G1", "G2"],
           "W": ["B", "G", "D1", "D2", "E1", "E2", "E3", "Z2", "Z3", "H2"],
           "Y": ["B", "G", "D1", "D2", "E1", "E2", "Z", "H"],
           "V": ["B", "G1", "G2"]}


def aug_three(three):
    return NON_STANDARD.get(three, three)


def aug_one(three):
    return protein_letters_3to1[aug_three(three)]


def atom_postfix(atom):
    name = atom.get_name()
    if name in ("N", "CA", "C", "O"):
        return name
    return name[-2:] if name[-1].isnumeric() else name[-1:]


def pos14(res):
    out = torch.full([14, 3], float("inf"))
    by = {atom_postfix(a): a for a in res.get_atoms()}
    order = ["N", "CA", "C", "O"] + POSTFIX[aug_one(res.get_resname())]
    for i, suffix in enumerate(order):
        a = by.get(suffix)
        if a is not None:
            out[i] = torch.tensor(a.get_coord().tolist())
    return out


def load_coord(pdb_file):
    chain = list(PDBParser().get_structure(None, str(pdb_file))[0])[0]
    pos, mask, seq = [], [], []
    for res in chain:
        if not is_aa(aug_three(res.get_resname()), standard=True):
            continue
        if not all(res.has_id(a) for a in ("N", "CA", "C")):
            continue
        p = pos14(res)
        pos.append(p.nan_to_num(posinf=99999))
        mask.append(p.isfinite())
        seq.append(aug_one(res.get_resname()))
    return {"pos14": torch.stack(pos), "mask": torch.stack(mask),
            "seq": "".join(seq)}


def norm_vec(V):
    eps = 1e-10
    ax = V[:, 2] - V[:, 1]
    ax = ax / (torch.norm(ax, dim=-1).unsqueeze(1) + eps)
    ay = V[:, 0] - V[:, 1]
    az = torch.cross(ax, ay, dim=1)
    az = az / (torch.norm(az, dim=-1).unsqueeze(1) + eps)
    ay = torch.cross(az, ax, dim=1)
    ay = ay / (torch.norm(ay, dim=-1).unsqueeze(1) + eps)
    return torch.stack([ax, ay, az], dim=1)


def quat_mm(q1, q2):
    a = q1[..., 0] * q2[..., 0] - (q1[..., 1:] * q2[..., 1:]).sum(-1)
    bcd = (torch.cross(q2[..., 1:], q1[..., 1:], dim=-1)
           + q1[..., 0].unsqueeze(-1) * q2[..., 1:]
           + q2[..., 0].unsqueeze(-1) * q1[..., 1:])
    return torch.cat([a.unsqueeze(-1), bcd], dim=-1)


def norm_quat_mm(q1, q2):
    q = quat_mm(q1, q2)
    return q / torch.sqrt((q * q).sum(-1, keepdim=True))


def rot2quat(r):
    a = torch.sqrt(r[..., 0, 0] + r[..., 1, 1] + r[..., 2, 2] + 1) / 2.0
    b = (r[..., 2, 1] - r[..., 1, 2]) / (4 * a)
    c = (r[..., 0, 2] - r[..., 2, 0]) / (4 * a)
    d = (r[..., 1, 0] - r[..., 0, 1]) / (4 * a)
    q = torch.stack([a, b, c, d], dim=-1)
    return q / torch.sqrt((q * q).sum(-1, keepdim=True))


def norm_quat(q):
    q = q / torch.sqrt((q * q).sum(-1, keepdim=True))
    return torch.sign(torch.sign(q[..., 0]) + 0.5).unsqueeze(-1) * q


def pair_tensor(pos14):
    L = pos14.shape[0]
    rotation = norm_vec(pos14[:, :3, :])
    U, _, V = torch.svd(torch.eye(3).unsqueeze(0).permute(0, 2, 1) @ rotation)
    d = torch.sign(torch.det(U @ V.permute(0, 2, 1)))
    eye = torch.eye(3).repeat(L, 1, 1)
    eye[:, 2, 2] = d
    r = V @ (eye @ U.permute(0, 2, 1))
    q = rot2quat(r)
    q1 = torch.cat([q[..., 0].unsqueeze(-1), -q[..., 1:]], dim=-1)
    Q = norm_quat_mm(q.unsqueeze(1).repeat(1, L, 1),
                     q1.unsqueeze(0).repeat(L, 1, 1))
    Q[..., 0][torch.isnan(Q[..., 0])] = 1.0
    Q[torch.isnan(Q)] = 0.0
    Q = norm_quat(Q)
    xyz = torch.einsum("a b i, a i j -> a b j",
                       pos14[:, 1].unsqueeze(0) - pos14[:, 1].unsqueeze(1), r)
    return torch.cat([xyz, Q], dim=-1)


def fixed_tensor(seq):
    return torch.tensor([AA7[a] for a in seq], dtype=torch.float32)


def load_esm():
    import argparse as _argparse
    import esm
    torch.serialization.add_safe_globals([_argparse.Namespace])
    model, alphabet = esm.pretrained.load_model_and_alphabet_local(str(WEIGHTS))
    device = "cuda" if torch.cuda.is_available() else "cpu"
    model = model.eval().to(device)
    if device == "cuda":
        model = model.half()
    return model, alphabet, device


def esm_embed(model, alphabet, device, seq):
    key = hashlib.sha1(seq.encode()).hexdigest()
    p = CACHE / f"{key}.pt"
    if p.exists():
        return torch.load(p, map_location="cpu", weights_only=True)
    bc = alphabet.get_batch_converter()
    _, _, tokens = bc([("protein", seq)])
    with torch.no_grad():
        out = model(tokens.to(device), repr_layers=[33], return_contacts=False)
    emb = out["representations"][33][0, 1:-1, :].float().cpu()
    torch.save(emb, p)
    return emb


def side(coord, pair, emb, fixed, ph, mut_mask, temp_c=25.0):
    if not (0.0 <= ph <= 11.0):
        raise ValueError(f"GeoDDG-3D pH out of official [0, 11] range: {ph}")
    if not (0.0 <= temp_c <= 120.0):
        raise ValueError(f"GeoDDG-3D temperature out of official [0, 120] C range: {temp_c}")
    L = coord["pos14"].shape[0]
    extra = torch.tensor([float(ph), float(temp_c) / 10.0, 1.0], dtype=torch.float32)
    fixed_full = torch.cat([fixed, extra.repeat(L, 1)], dim=1)
    return {"dynamic_embedding": emb, "fixed_embedding": fixed_full,
            "pair": pair, "atom_mask": coord["mask"].all(dim=-1),
            "mut_pos": mut_mask}


def mask_side(d, mask):
    out = {}
    for k, v in d.items():
        if k == "pair":
            out[k] = v[mask][:, mask].unsqueeze(0)
        else:
            out[k] = v[mask].unsqueeze(0)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    PRED.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(MODEL_DIR))
    from model import PretrainModel
    model_ddg = torch.load(MODEL_DIR / "model.pt", map_location="cpu",
                           weights_only=False).eval()
    esm_model, alphabet, device = load_esm()
    print(f"ESM device {device}", flush=True)

    inputs = [r for r in csv.DictReader(open(INPUTS, encoding="utf-8"),
                                        delimiter="\t")
              if r["status"] == "ok"]
    if args.limit:
        inputs = inputs[:args.limit]
    # measured pH per mutation
    phs = {}
    for r in csv.DictReader(open(RES / "cv_predictions.tsv", encoding="utf-8"),
                            delimiter="\t"):
        phs.setdefault((r["uniprot"], r["substitution"]), set()).add(float(r["ph"]))
    out = []
    by_struct = {}
    for r in inputs:
        by_struct.setdefault((r["pdb"], r["chain"]), []).append(r)
    for (pdb, chain), rows in sorted(by_struct.items()):
        ckpt = PRED / f"{pdb}_{chain}.tsv"
        if ckpt.exists():
            for r in csv.DictReader(open(ckpt, encoding="utf-8"), delimiter="\t"):
                out.append(r)
            print(f"{pdb}_{chain}: cached", flush=True)
            continue
        start = len(out)
        wt_path = Path(rows[0]["wt_pdb"])
        wt_coord = load_coord(wt_path)
        wt_seq = rows[0]["pdb_seq"]
        if wt_coord["seq"] != wt_seq:
            print(f"{pdb}: sequence mismatch, skip", flush=True)
            continue
        wt_pair = pair_tensor(wt_coord["pos14"])
        wt_fixed = fixed_tensor(wt_seq)
        wt_emb = esm_embed(esm_model, alphabet, device, wt_seq)
        for r in rows:
            try:
                mut_coord = load_coord(r["mut_pdb"])
                mut_pair = pair_tensor(mut_coord["pos14"])
                pos = int(r["mut_pos"])
                mut_seq = wt_seq[:pos] + r["mt"] + wt_seq[pos + 1:]
                if mut_coord["seq"] != mut_seq:
                    raise RuntimeError("mut_seq_mismatch")
                mut_fixed = fixed_tensor(mut_seq)
                mut_emb = esm_embed(esm_model, alphabet, device, mut_seq)
                L = len(wt_seq)
                mut_mask = torch.zeros(L, dtype=torch.bool)
                mut_mask[pos] = True
                ca = wt_coord["pos14"][:, 1]
                diff = ca[mut_mask].view(1, -1, 3) - ca.view(-1, 1, 3)
                dist = torch.linalg.norm(diff, dim=-1)
                keep = torch.zeros(L, dtype=torch.bool)
                keep[dist.min(dim=1)[0].argsort()[:32]] = True
                for ph in sorted(phs.get((r["uniprot"], r["substitution"]), set()) | {7.0}):
                    wt = side(wt_coord, wt_pair, wt_emb, wt_fixed, ph, mut_mask)
                    mut = side(mut_coord, mut_pair, mut_emb, mut_fixed, ph, mut_mask)
                    wt = mask_side(wt, keep)
                    mut = mask_side(mut, keep)
                    with torch.no_grad():
                        val = model_ddg(wt, mut).item()
                    out.append({"uniprot": r["uniprot"], "pdb": pdb,
                                "substitution": r["substitution"],
                                "mut_pos": pos, "ph": ph, "ddg": val,
                                "status": "ok"})
            except Exception as exc:  # noqa: BLE001
                out.append({"uniprot": r["uniprot"], "pdb": pdb,
                            "substitution": r["substitution"],
                            "mut_pos": "", "ph": "", "ddg": "",
                            "status": f"fail:{type(exc).__name__}:{exc}"})
        print(f"{pdb}_{chain}: {len(rows)} mutations", flush=True)
        keys0 = ["uniprot", "pdb", "substitution", "mut_pos", "ph", "ddg", "status"]
        with open(ckpt, "w", newline="", encoding="utf-8") as fh:
            w0 = csv.DictWriter(fh, fieldnames=keys0, delimiter="\t")
            w0.writeheader()
            for r in out[start:]:
                w0.writerow(r)
    keys = ["uniprot", "pdb", "substitution", "mut_pos", "ph", "ddg", "status"]
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
        w.writeheader()
        for r in out:
            w.writerow(r)
    print("wrote", OUT, len(out))


if __name__ == "__main__":
    main()
