#!/usr/bin/env python3
"""Build one unified mutation table from FireProtDB and ThermoMutDB (2023 legacy).

The two sources use opposite ddG sign conventions; this script harmonizes to
destabilizing-positive and converts temperatures to Kelvin. The output feeds
dataset construction and quality checks.
"""

import collections
import csv
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RAW = TOPIC / "data" / "raw"
PROC = TOPIC / "data" / "processed"

AA = "ACDEFGHIKLMNPQRSTVWY"
SUB_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")

# --- method harmonisation -------------------------------------------------
METHOD_MAP = {
    "thermal": "Thermal",
    "heat treatment": "Thermal",
    "thermal shift assay": "Thermal",
    "dsc": "Thermal",
    "thermoflur assay": "Thermal",
    "urea": "Urea",
    "gdn hcl": "GdnHCl",
    "gdmcl": "GdnHCl",
    "gnhcl": "GdnHCl",
    "gdn hcl": "GdnHCl",
    "guhci": "GdnHCl",
    "guhcl": "GdnHCl",
    "gdhcl": "GdnHCl",
    "gdncl": "GdnHCl",
    "gdn hci": "GdnHCl",
    "gdnhcl": "GdnHCl",
    "sds": "SDS",
    "gdnscn": "GdnSCN",
    "activity": "Activity",
    "gssg, gsh": "GSSG, GSH",
    "pressure": "Pressure",
    "acid": "Acid",
    "unavailable": None,
    "": None,
}


def norm_method(m):
    if m is None:
        return None
    key = str(m).strip().lower()
    if key in METHOD_MAP:
        return METHOD_MAP[key]
    if "gdn" in key or "guanidin" in key or key.startswith("gu"):
        return "GdnHCl"
    return str(m).strip()


def norm_uniprot(u):
    if not u:
        return None
    return str(u).strip().upper().split("-")[0]


def to_kelvin(v, assumed_celsius_below=200.0):
    """Return (kelvin, converted_flag). Values below 100 are Celsius."""
    if v is None or v == "":
        return None, False
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None, False
    if f <= 0:
        return None, False
    if f < assumed_celsius_below:
        return f + 273.15, True
    return f, False


def ann_map(exp):
    return {a.get("type"): a for a in (exp.get("annotations") or []) if a.get("type")}


def meas_map(exp):
    return {m.get("type"): m for m in (exp.get("measurements") or []) if m.get("type")}


def num(d, key):
    v = (d.get(key) or {}).get("numValue")
    return v if isinstance(v, (int, float)) else None


def strv(d, key):
    v = (d.get(key) or {}).get("strValue")
    return str(v) if v else None


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


FIELDS = [
    "source", "experiment_id", "uniprot", "seq_key", "position", "wt", "mt",
    "substitution", "n_subs", "mutation_string", "ph", "temperature_raw",
    "temperature_K", "temp_converted", "method", "method_raw", "buffer",
    "ddg_raw", "ddg_unified", "dtm", "tm", "pdb", "effect_label", "publication",
]


def fp_rows():
    rows = []
    with gzip.open(RAW / "fireprotdb" / "fireprotdb_ph_all.json.gz", "rt") as fh:
        entries = json.load(fh)
    for e in entries:
        is_mutant = bool(e.get("mutant"))
        obj = e.get("mutant") or e.get("sequence") or {}
        exp = obj.get("experiment") or {}
        seq = (e["mutant"].get("sourceSequence") if is_mutant else e.get("sequence")) or {}
        uniprot = set()
        for plink in seq.get("proteinLinks") or []:
            for ref in ((plink.get("protein") or {}).get("references") or []):
                if str(ref.get("type") or "").upper() == "UNIPROTKB" and ref.get("accession"):
                    uniprot.add(norm_uniprot(ref["accession"]))
        subs = [
            {
                "position": s.get("position"),
                "wt": s.get("sourceAa"),
                "mt": s.get("targetAa"),
            }
            for s in (obj.get("substitutions") or [])
        ]
        ann, ms = ann_map(exp), meas_map(exp)
        ph = num(ann, "PH")
        temp_raw = num(ann, "EXP_TEMPERATURE")
        temp_k, conv = to_kelvin(temp_raw)
        ddg = num(ms, "DDG")
        method_raw = strv(ann, "METHOD") or strv(ann, "MEASURE")
        pub = (exp.get("publication") or {})
        pdbs = sorted({str(s["wwpdb"]).upper() for s in (obj.get("structures") or []) if s.get("wwpdb")})
        mutation_string = ",".join(f"{s['wt']}{s['position']}{s['mt']}" for s in subs) if subs else None
        for s in subs or [{}]:
            rows.append({
                "source": "fireprotdb_2.0",
                "experiment_id": exp.get("id") or obj.get("id"),
                "uniprot": ";".join(sorted(u for u in uniprot if u)),
                "seq_key": str(seq.get("id")) if seq.get("id") is not None else None,
                "position": s.get("position"),
                "wt": s.get("wt"),
                "mt": s.get("mt"),
                "substitution": (f"{s.get('wt')}{s.get('position')}{s.get('mt')}"
                                 if s.get("position") is not None else None),
                "n_subs": len(subs) if subs else 0,
                "mutation_string": mutation_string,
                "ph": ph,
                "temperature_raw": temp_raw,
                "temperature_K": temp_k,
                "temp_converted": conv,
                "method": norm_method(method_raw),
                "method_raw": method_raw,
                "buffer": strv(ann, "BUFFER"),
                "ddg_raw": ddg,
                # FireProtDB is already destabilizing-positive: used as-is.
                "ddg_unified": ddg,
                "dtm": num(ms, "DTM"),
                "tm": num(ms, "TM"),
                "pdb": ";".join(pdbs),
                "effect_label": None,
                "publication": pub.get("pmid") or pub.get("doi"),
            })
    return rows


def tm_rows():
    rows = []
    with open(RAW / "thermomutdb" / "thermomutdb.json") as fh:
        entries = json.load(fh)
    for r in entries:
        mc = (r.get("mutation_code") or "").strip()
        n_subs = len([p for p in mc.split(",") if p.strip()]) if mc else 0
        pos = r.get("pos")
        try:
            pos = int(pos) if pos is not None else None
        except (TypeError, ValueError):
            pos = None
        wt = mt = None
        m = SUB_RE.match(mc)
        if m:
            wt, pos, mt = m.group(1), int(m.group(2)), m.group(3)
        temp_raw = r.get("temperature")
        temp_k, conv = to_kelvin(temp_raw)
        ddg_raw = r.get("ddg")
        try:
            ddg_raw = float(ddg_raw) if ddg_raw is not None else None
        except (TypeError, ValueError):
            ddg_raw = None
        rows.append({
            "source": "thermomutdb_2023_legacy",
            "experiment_id": r.get("id"),
            "uniprot": norm_uniprot(r.get("uniprot")) or "",
            "seq_key": None,
            "position": pos,
            "wt": wt,
            "mt": mt,
            "substitution": mc if m else (mc or None),
            "n_subs": n_subs,
            "mutation_string": mc or None,
            "ph": (float(r["ph"]) if isinstance(r.get("ph"), (int, float)) else None),
            "temperature_raw": temp_raw,
            "temperature_K": temp_k,
            "temp_converted": conv,
            "method": norm_method(r.get("method")),
            "method_raw": r.get("method"),
            "buffer": None,
            "ddg_raw": ddg_raw,
            # ThermoMutDB is stabilizing-positive: flip to destabilizing-positive.
            "ddg_unified": (-ddg_raw if ddg_raw is not None else None),
            "dtm": (float(r["dtm"]) if isinstance(r.get("dtm"), (int, float)) else None),
            "tm": None,
            "pdb": str(r.get("PDB_wild") or "").upper() or None,
            "effect_label": r.get("effect"),
            "publication": r.get("PMID") or r.get("DOI"),
        })
    return rows


def write_tsv(rows, path, fields=FIELDS):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in fields})


def key_strict(r):
    return (r["uniprot"], r["position"], r["wt"], r["mt"], r["ph"],
            round(r["temperature_K"], 2) if r["temperature_K"] else None, r["method"])


def key_loose(r):
    return (r["uniprot"], r["position"], r["wt"], r["mt"])


def main():
    PROC.mkdir(parents=True, exist_ok=True)
    fp = fp_rows()
    tm = tm_rows()
    write_tsv(fp, PROC / "fireprotdb_ph_table.tsv")
    write_tsv(tm, PROC / "thermomutdb_legacy_table.tsv")
    write_tsv(fp + tm, PROC / "unified_mutations.tsv")

    def usable_single(rows):
        return [r for r in rows
                if r["ddg_unified"] is not None and r["ph"] is not None
                and r["n_subs"] == 1 and r["position"] is not None]

    fp_u, tm_u = usable_single(fp), usable_single(tm)
    strict_f = {key_strict(r) for r in fp_u}
    strict_t = {key_strict(r) for r in tm_u}
    loose_f = {key_loose(r) for r in fp_u}
    loose_t = {key_loose(r) for r in tm_u}

    # internal consistency of the effect label vs the published number
    eff_check = collections.Counter()
    for r in tm:
        if r["ddg_raw"] is None or not r["effect_label"]:
            continue
        eff = str(r["effect_label"]).lower()
        sign = "pos" if r["ddg_raw"] > 0 else ("neg" if r["ddg_raw"] < 0 else "zero")
        eff_check[(eff, sign)] += 1

    summary = {
        "rows": {
            "fireprotdb": len(fp),
            "thermomutdb": len(tm),
            "unified": len(fp) + len(tm),
            "fireprotdb_usable_single": len(fp_u),
            "thermomutdb_usable_single": len(tm_u),
        },
        "temperature_units": {
            "fireprotdb_converted_from_celsius": sum(1 for r in fp if r["temp_converted"]),
            "fireprotdb_with_temperature": sum(1 for r in fp if r["temperature_K"]),
            "thermomutdb_converted_from_celsius": sum(1 for r in tm if r["temp_converted"]),
            "thermomutdb_with_temperature": sum(1 for r in tm if r["temperature_K"]),
        },
        "overlap": {
            "strict_key_shared": len(strict_f & strict_t),
            "loose_key_shared": len(loose_f & loose_t),
            "loose_only_fireprotdb": len(loose_f - loose_t),
            "loose_only_thermomutdb": len(loose_t - loose_f),
        },
        "thermomutdb_effect_vs_sign": {f"{k[0]}|{k[1]}": v for k, v in eff_check.most_common()},
        "method_vocabulary": {
            "fireprotdb": collections.Counter(r["method"] for r in fp).most_common(12),
            "thermomutdb": collections.Counter(r["method"] for r in tm).most_common(12),
        },
        "files": {
            p.name: sha256_of(p) for p in [
                PROC / "fireprotdb_ph_table.tsv",
                PROC / "thermomutdb_legacy_table.tsv",
                PROC / "unified_mutations.tsv",
            ]
        },
    }
    out = TOPIC / "logs" / "day2_build_summary.json"
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
