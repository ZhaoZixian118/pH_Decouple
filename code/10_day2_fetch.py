#!/usr/bin/env python3
"""Fetch the complete FireProtDB pH record set and write a flat table.

The complete pH set is required for cross-database deduplication. The script
writes both the raw payload and a flat table for downstream harmonization.
"""

import gzip
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
CODE = TOPIC / "code"
RAW = TOPIC / "data" / "raw" / "fireprotdb"
PROC = TOPIC / "data" / "processed"


def load_probe():
    spec = importlib.util.spec_from_file_location("fireprotdb_api", CODE / "fireprotdb_api.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(probe, tree, label, out_json, max_pages):
    print(f"[{label}] fetching (limit=500, max_pages={max_pages})", flush=True)
    res = probe.fp_search(tree, limit=500, max_pages=max_pages, label=label)
    print(
        f"[{label}] retrieved {res['retrieved']} / total {res['total_count']} "
        f"pages={res['pages']} truncated={res['truncated']} {res['elapsed_s']}s",
        flush=True,
    )
    with gzip.open(out_json, "wt", encoding="utf-8") as fh:
        json.dump(res["records"], fh)
    return res


def flatten(records):
    import importlib
    probe = load_probe()
    info = probe.dedupe_infos([probe.fp_record_info(e) for e in records])
    rows = []
    for i in info:
        subs = i.get("subs") or [{}]
        for s in subs:
            rows.append(
                {
                    "experiment_id": i.get("experiment_id"),
                    "kind": i.get("kind"),
                    "seq_key": i.get("seq_key"),
                    "uniprot": ";".join(i.get("uniprot") or []),
                    "position": s.get("position"),
                    "wt": s.get("wt"),
                    "mt": s.get("mt"),
                    "substitution": s.get("string"),
                    "mutation_string": i.get("mutation_string"),
                    "ph": i.get("ph"),
                    "ddg": i.get("ddg"),
                    "method": i.get("method"),
                    "pdb": ";".join(i.get("pdb") or []),
                }
            )
    return rows


def write_tsv(rows, path):
    cols = [
        "experiment_id", "kind", "seq_key", "uniprot", "position", "wt", "mt",
        "substitution", "mutation_string", "ph", "ddg", "method", "pdb",
    ]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    PROC.mkdir(parents=True, exist_ok=True)
    probe = load_probe()

    ph_tree = {"variable": "PH", "operator": "IS_EMPTY", "value": False}
    both_tree = {
        "operator": "AND",
        "children": [
            {"variable": "PH", "operator": "IS_EMPTY", "value": False},
            {"variable": "DDG", "operator": "IS_EMPTY", "value": False},
        ],
    }

    ph_res = fetch(probe, ph_tree, "PH", RAW / "fireprotdb_ph_all.json.gz", 80)
    both_res = fetch(probe, both_tree, "PH+DDG", RAW / "fireprotdb_ph_ddg_all.json.gz", 40)

    ph_rows = flatten(ph_res["records"])
    both_rows = flatten(both_res["records"])
    write_tsv(ph_rows, PROC / "fireprotdb_ph_all.tsv")
    write_tsv(both_rows, PROC / "fireprotdb_ph_ddg_all.tsv")

    summary = {
        "ph": {
            "total_count_reported": ph_res["total_count"],
            "retrieved": ph_res["retrieved"],
            "truncated": ph_res["truncated"],
            "pages": ph_res["pages"],
            "rows_after_flatten_dedupe": len(ph_rows),
            "n_experiments": len({r["experiment_id"] for r in ph_rows}),
            "n_seq_keys": len({r["seq_key"] for r in ph_rows if r["seq_key"]}),
            "n_uniprot": len({u for r in ph_rows for u in (r["uniprot"] or "").split(";") if u}),
            "with_ddg": sum(1 for r in ph_rows if r["ddg"] is not None),
            "with_method": sum(1 for r in ph_rows if r["method"]),
            "single_substitution": sum(1 for r in ph_rows if r["mutation_string"] and "," not in r["mutation_string"]),
            "ph_min": min((r["ph"] for r in ph_rows if r["ph"] is not None), default=None),
            "ph_max": max((r["ph"] for r in ph_rows if r["ph"] is not None), default=None),
        },
        "ph_ddg": {
            "total_count_reported": both_res["total_count"],
            "retrieved": both_res["retrieved"],
            "truncated": both_res["truncated"],
            "pages": both_res["pages"],
            "rows_after_flatten_dedupe": len(both_rows),
        },
        "files": {
            "fireprotdb_ph_all.json.gz": sha256_of(RAW / "fireprotdb_ph_all.json.gz"),
            "fireprotdb_ph_ddg_all.json.gz": sha256_of(RAW / "fireprotdb_ph_ddg_all.json.gz"),
            "fireprotdb_ph_all.tsv": sha256_of(PROC / "fireprotdb_ph_all.tsv"),
            "fireprotdb_ph_ddg_all.tsv": sha256_of(PROC / "fireprotdb_ph_ddg_all.tsv"),
        },
    }
    out = TOPIC / "logs" / "day2_fetch_summary.json"
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
