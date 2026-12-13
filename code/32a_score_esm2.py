#!/usr/bin/env python3
"""ESM-2 masked-marginal scores (sequence base).

For every unique mutation (uniprot, canonical position, wt, mt) with a usable
position (status ok; ambiguous rows are excluded from the primary analysis) compute

    score = log P(mt | position masked) - log P(wt | position masked)

with ESM-2 650M. Long proteins are scored in a window centred on the mutation
(+/- 511 residues), which is recorded in the output.

Output: results/base_scores_esm2.tsv
"""

import csv
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch

TOPIC = Path(__file__).resolve().parent.parent
PROC = TOPIC / "data" / "processed"
RES = TOPIC / "results"
WEIGHTS = TOPIC / "third_party" / "weights" / "esm2_t33_650M_UR50D.pt"

HALF = 511
BATCH = 8


def load_mutations():
    pmap = {}
    for r in csv.DictReader(open(RES / "position_map.tsv", encoding="utf-8"), delimiter="\t"):
        pmap[(r["uniprot"], r["source"], r["source_position"])] = (r["uniprot_position"], r["status"])
    muts = {}
    for r in csv.DictReader(open(PROC / "dataset_v1.tsv", encoding="utf-8"), delimiter="\t"):
        pos, status = pmap.get((r["uniprot"], r["source"], r["position"]), ("", "unmapped"))
        if not pos or status != "ok":
            continue
        key = (r["uniprot"], int(pos), r["wt"], r["mt"])
        muts[key] = status
    return muts


def main():
    import argparse
    import esm

    t0 = time.time()
    # the official checkpoint stores an argparse.Namespace; allowlist only that
    torch.serialization.add_safe_globals([argparse.Namespace])
    model, alphabet = esm.pretrained.load_model_and_alphabet_local(str(WEIGHTS))
    device = "cuda" if torch.cuda.is_available() else "cpu"
    model = model.eval().to(device)
    if device == "cuda":
        model = model.half()
    bc = alphabet.get_batch_converter()
    vocab = alphabet.tok_to_idx
    mask_idx = vocab["<mask>"]
    aa_idx = {a: vocab[a] for a in "ACDEFGHIKLMNPQRSTVWY"}

    seqs = {}
    for r in csv.DictReader(open(RES / "uniprot_sequences.tsv", encoding="utf-8"), delimiter="\t"):
        seqs[r["uniprot"]] = r["sequence"]

    muts = load_mutations()
    by_prot = defaultdict(list)
    for (acc, pos, wt, mt) in muts:
        by_prot[acc].append((pos, wt, mt))
    print(f"mutations={len(muts)} proteins={len(by_prot)} device={device}", flush=True)

    out_rows = []
    done = 0
    for acc, items in sorted(by_prot.items()):
        seq = seqs.get(acc) or seqs.get(acc.split(";")[0], "")
        if not seq:
            for pos, wt, mt in items:
                out_rows.append([acc, pos, wt, mt, "", "no_sequence"])
            continue
        # group by window so batches share a length
        batches, cur = [], []
        for pos, wt, mt in sorted(items):
            start = max(0, pos - 1 - HALF)
            end = min(len(seq), pos - 1 + HALF + 1)
            window = seq[start:end]
            rel = pos - 1 - start
            cur.append((pos, wt, mt, window, rel))
            if len(cur) >= BATCH:
                batches.append(cur)
                cur = []
        if cur:
            batches.append(cur)

        for batch in batches:
            # batch entries are (pos, wt, mt, window_sequence, rel_index)
            data = [(f"{acc}_{p}", win) for p, w, m, win, rel in batch]
            _, _, toks = bc(data)
            toks = toks.to(device)
            for i, (p, w, m, win, rel) in enumerate(batch):
                toks[i, rel + 1] = mask_idx
            with torch.no_grad():
                logits = model(toks)["logits"]
            # axis guard: vocab must be the last axis (ESM-2: [B, L, V])
            assert logits.shape[-1] == len(alphabet), f"unexpected ESM-2 logits shape {tuple(logits.shape)}"
            assert logits.shape[1] == toks.shape[1], f"length axis mismatch {tuple(logits.shape)} vs {tuple(toks.shape)}"
            for i, (p, w, m, win, rel) in enumerate(batch):
                lp = torch.log_softmax(logits[i, rel + 1].float(), dim=-1)
                wi, mi = aa_idx.get(w), aa_idx.get(m)
                if wi is None or mi is None:
                    out_rows.append([acc, p, w, m, "", "bad_aa"])
                    continue
                score = float(lp[mi] - lp[wi])
                out_rows.append([acc, p, w, m, round(score, 4), "ok"])
            done += len(batch)
        if done % 500 < BATCH:
            print(f"  {done}/{len(muts)} ({time.time()-t0:.0f}s)", flush=True)

    with open(RES / "base_scores_esm2.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "uniprot_pos", "wt", "mt", "esm2_score", "status"])
        w.writerows(out_rows)
    ok = sum(1 for r in out_rows if r[5] == "ok")
    print(json.dumps({"rows": len(out_rows), "ok": ok,
                      "seconds": round(time.time() - t0, 1)}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
