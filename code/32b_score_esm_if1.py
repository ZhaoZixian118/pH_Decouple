#!/usr/bin/env python3
"""ESM-IF1 log-odds for every mapped mutation.

score = log P(mt | structure, WT prefix) - log P(wt | structure, WT prefix)
at the mutated position, from the official esm_if1_gvp4_t16_142M_UR50 weights.

Positions come from results/structure_map.tsv (residue identity verified);
the mapping from PDB author numbers to chain-order indices is rebuilt from the
structure with gemmi so it matches what load_coords feeds the model.

Output: results/base_scores_esm_if1.tsv
"""

import csv
import os
import json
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
WEIGHTS = TOPIC / "third_party" / "weights" / "esm_if1_gvp4_t16_142M_UR50.pt"


def chain_index_map(pdb_path, chain_name):
    """{pdb_resnum: index in the chain-order residue list} using backbone atoms."""
    import gemmi
    st = gemmi.read_structure(str(pdb_path))
    model = st[0]
    if chain_name not in [c.name for c in model]:
        return {}
    chain = model[chain_name]
    idx, i = {}, 0
    for res in chain:
        if res.het_flag == "H":
            continue
        names = {a.name for a in res}
        if {"N", "CA", "C"} <= names:
            idx[res.seqid.num] = i
            i += 1
    return idx


def main():
    import argparse
    import torch
    import esm
    torch.serialization.add_safe_globals([argparse.Namespace])
    from esm.inverse_folding.util import CoordBatchConverter, load_coords

    device = "cuda" if torch.cuda.is_available() else "cpu"
    model, alphabet = esm.pretrained.load_model_and_alphabet_local(str(WEIGHTS))
    model = model.eval().to(device)
    conv = CoordBatchConverter(alphabet)
    aa_idx = {a: alphabet.tok_to_idx[a] for a in "ACDEFGHIKLMNPQRSTVWY"}

    groups = defaultdict(list)
    for r in csv.DictReader(open(RES / "structure_map.tsv", encoding="utf-8"), delimiter="\t"):
        if r["residue_match"] != "1":
            continue
        groups[(r["uniprot"], r["pdb"], r["chain"])].append(
            (int(r["pdb_resnum"]), r["wt"], int(r["uniprot_pos"])))

    # mutation partners per (uniprot, uniprot_pos)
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
    print(f"device={device} groups={len(groups)}", flush=True)
    out_rows = []
    t0 = time.time()
    for (acc, pdb, chain), items in sorted(groups.items()):
        path = (CLEAN / f"{pdb}.pdb") if (CLEAN / f"{pdb}.pdb").exists() else (RAW / f"{pdb}.pdb")
        try:
            coords, seq = load_coords(str(path), chain)
        except Exception as exc:  # noqa: BLE001
            for num, wt, upos in items:
                out_rows.append([acc, upos, num, wt, "", "", f"coords_fail:{exc}"[:50]])
            continue
        idx_map = chain_index_map(path, chain)
        batch = [(coords, None, seq)]
        coords_b, confidence, strs, tokens, padding_mask = conv(batch, device=device)
        prev = tokens[:, :-1]
        with torch.no_grad():
            logits, _ = model(coords_b, padding_mask, confidence, prev)
        # ESM-IF1 returns logits shaped [batch, vocab, length]; the residue
        # distribution for position i is along the vocab axis.
        # axis guard: ESM-IF1 returns [B, V, L]; transpose so vocab is last
        assert logits.shape[1] == len(alphabet), f"unexpected ESM-IF1 logits shape {tuple(logits.shape)}"
        assert logits.shape[2] == len(seq), f"length axis mismatch {tuple(logits.shape)} vs seq {len(seq)}"
        lp = torch.log_softmax(logits[0].transpose(0, 1).float(), dim=-1).cpu().numpy()

        for num, wt, upos in items:
            i = idx_map.get(num)
            if i is None or i >= lp.shape[0] or seq[i] != wt:
                out_rows.append([acc, upos, num, wt, "", "", "index_or_wt_mismatch"])
                continue
            for (w, m) in sorted(subs.get((acc, upos), [])):
                if w != wt:
                    continue
                wi, mi = aa_idx.get(w), aa_idx.get(m)
                if wi is None or mi is None:
                    out_rows.append([acc, upos, num, w, m, "", "bad_aa"])
                    continue
                out_rows.append([acc, upos, num, w, m, round(float(lp[i, mi] - lp[i, wi]), 4), "ok"])

    with open(RES / os.environ.get("OUT", "base_scores_esm_if1.tsv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "uniprot_pos", "pdb_resnum", "wt", "mt",
                    "esm_if1_score", "status"])
        w.writerows(out_rows)
    ok = sum(1 for r in out_rows if r[6] == "ok")
    print(json.dumps({"rows": len(out_rows), "ok": ok,
                      "seconds": round(time.time() - t0, 1)}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
