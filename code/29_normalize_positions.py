#!/usr/bin/env python3
"""Normalize mutation positions to UniProt canonical coordinates.

FireProtDB rows use UniProt numbering; ThermoMutDB legacy rows may use
mature-protein or PDB author numbering. The script infers a per-protein offset
from wild-type residue identities and writes row-level maps and a summary.
"""

import csv
import json
import time
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
PROC = TOPIC / "data" / "processed"
RES = TOPIC / "results"

MAX_OFFSET = 400
MIN_SUPPORT_ABS = 3
MIN_SUPPORT_FRAC = 0.05


def fetch_seq(acc):
    acc = acc.split(";")[0]
    url = f"https://rest.uniprot.org/uniprotkb/{acc}.json?fields=sequence"
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as fh:
                return json.load(fh)["sequence"]["value"]
        except Exception:  # noqa: BLE001
            time.sleep(1.5 * (attempt + 1))
    return None


def main():
    rows = list(csv.DictReader(open(PROC / "dataset_v1.tsv", encoding="utf-8"), delimiter="\t"))
    accs = sorted({r["uniprot"] for r in rows})

    cache = RES / "uniprot_sequences.tsv"
    seqs = {}
    if cache.exists():
        for r in csv.DictReader(open(cache, encoding="utf-8"), delimiter="\t"):
            if r.get("sequence"):
                seqs[r["uniprot"]] = r["sequence"]

    todo = [a for a in accs if not seqs.get(a)]
    if todo:
        print(f"fetching {len(todo)} UniProt sequences")
        with ThreadPoolExecutor(max_workers=4) as ex:
            fetched = list(ex.map(fetch_seq, todo))
        for acc, seq in zip(todo, fetched):
            if seq:
                seqs[acc] = seq
        with open(cache, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["uniprot", "length", "sequence"])
            for a in accs:
                # composite accessions share the first accession's sequence
                s = seqs.get(a) or seqs.get(a.split(";")[0], "")
                w.writerow([a, len(s), s])
    print(f"sequences: {sum(1 for a in accs if seqs.get(a) or seqs.get(a.split(';')[0]))}/{len(accs)}")

    groups = defaultdict(list)
    for r in rows:
        groups[(r["uniprot"], r["source"])].append(r)

    offset_rows = []
    map_rows = []
    for (acc, src), recs in groups.items():
        seq = seqs.get(acc) or seqs.get(acc.split(";")[0], "")
        if not seq:
            for r in recs:
                map_rows.append([acc, src, r["position"], r["wt"], "", "", "no_sequence"])
            continue

        # FireProtDB is UniProt-canonical by construction: fix offset 0 and only
        # verify. ThermoMutDB needs the peak fit.
        if src.startswith("fireprotdb"):
            peaks, support = [0], Counter({0: len(recs)})
        else:
            support = Counter()
            for r in recs:
                p, wt = int(r["position"]), r["wt"]
                for k in range(MAX_OFFSET + 1):
                    if 0 <= p - 1 + k < len(seq) and seq[p - 1 + k] == wt:
                        support[k] += 1
            thresh = max(MIN_SUPPORT_ABS, int(round(MIN_SUPPORT_FRAC * len(recs))))
            raw_peaks = sorted([k for k, c in support.items() if c >= thresh],
                               key=lambda k: -support[k])
            peaks = []
            for k in raw_peaks:
                if all(abs(k - k2) > 3 for k2 in peaks):
                    peaks.append(k)
        for k in peaks:
            offset_rows.append([acc, src, k, support[k], len(recs)])

        for r in recs:
            p, wt = int(r["position"]), r["wt"]
            matches = [k for k in peaks
                       if 0 <= p - 1 + k < len(seq) and seq[p - 1 + k] == wt]
            if not matches:
                map_rows.append([acc, src, p, wt, "", "", "unresolved"])
                continue
            ranked = sorted(matches, key=lambda k: (-support[k], -k))
            best = ranked[0]
            best_sup = support[best]
            rival = support[ranked[1]] if len(ranked) > 1 else 0
            status = "ambiguous" if (best_sup > 0 and rival >= 0.8 * best_sup) else "ok"
            map_rows.append([acc, src, p, wt, best, p + best, status])

    with open(RES / "position_offsets.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "source", "offset", "support", "rows"])
        w.writerows(offset_rows)
    with open(RES / "position_map.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "source", "source_position", "wt", "offset",
                    "uniprot_position", "status"])
        w.writerows(map_rows)

    status = Counter(r[6] for r in map_rows)
    by_src = Counter((r[1], r[6]) for r in map_rows)
    summary = {
        "rows": len(map_rows),
        "status": dict(status),
        "by_source_status": {f"{s}|{st}": n for (s, st), n in sorted(by_src.items())},
        "protein_source_groups": len(groups),
        "groups_with_no_sequence": sum(1 for (a, s), recs in groups.items()
                                       if not (seqs.get(a) or seqs.get(a.split(';')[0]))),
        "groups_with_no_peak": sum(1 for (a, s), recs in groups.items()
                                   if not any(o[0] == a and o[1] == s for o in offset_rows)),
    }
    (RES / "position_normalization_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
