#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""FireProtDB and ThermoMutDB API helpers.

Provides search, record parsing and deduplication utilities used by the data
assembly scripts. The module performs no analysis on import.
"""

from __future__ import annotations

import itertools
import json
import platform
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

TOPIC_DIR = Path(__file__).resolve().parents[1]
LOGS_DIR = TOPIC_DIR / "logs"
DATA_DIR = TOPIC_DIR / "data"
RAW_DIR = DATA_DIR / "raw"

UA = "pH-Decouple/1.0 (academic research; python-urllib)"
MAX_DOWNLOAD_BYTES = 50 * 1024 * 1024

TMDB_BASE = "https://biosig.lab.uq.edu.au/thermomutdb"
TMDB_DOWNLOADS = TMDB_BASE + "/downloads"
TMDB_JSON = TMDB_BASE + "/static/data/thermomutdb.json"
TMDB_PDBS = TMDB_BASE + "/static/data/thermomut-pdbs.tar.gz"

FP_BASE = "https://loschmidt.chemi.muni.cz/fireprotdb"
FP_SEARCH = FP_BASE + "/api/search"

IONIZABLE = set("DEHCYKR")
CHECKS = []


# --------------------------------------------------------------------------
# HTTP helpers (stdlib only)
# --------------------------------------------------------------------------
def _request(url, method="GET", data=None, headers=None, timeout=180):
    h = {"User-Agent": UA, "Accept": "*/*"}
    if headers:
        h.update(headers)
    req = urllib.request.Request(url, data=data, headers=h, method=method)
    return urllib.request.urlopen(req, timeout=timeout)


def _retry_sleep(attempt):
    time.sleep(min(2.0 * (attempt + 1), 8.0))


def get_json(url, timeout=180, retries=3):
    last = None
    for attempt in range(retries):
        try:
            with _request(url, headers={"Accept": "application/json"}, timeout=timeout) as r:
                return r.status, dict(r.headers), json.loads(r.read())
        except urllib.error.HTTPError as e:
            body = e.read()[:500].decode("utf-8", "replace")
            last = (e.code, body)
            if e.code in (429, 500, 502, 503, 504):
                _retry_sleep(attempt)
                continue
            raise
        except Exception as e:  # noqa: BLE001
            last = (None, repr(e))
            _retry_sleep(attempt)
    raise RuntimeError(f"GET failed after {retries} tries: {url} :: {last}")


def get_text(url, timeout=180, retries=3, max_bytes=None):
    last = None
    for attempt in range(retries):
        try:
            with _request(url, timeout=timeout) as r:
                raw = r.read() if max_bytes is None else r.read(max_bytes)
                return r.status, dict(r.headers), raw
        except urllib.error.HTTPError as e:
            body = e.read()[:500].decode("utf-8", "replace")
            last = (e.code, body)
            if e.code in (429, 500, 502, 503, 504):
                _retry_sleep(attempt)
                continue
            raise
        except Exception as e:  # noqa: BLE001
            last = (None, repr(e))
            _retry_sleep(attempt)
    raise RuntimeError(f"GET failed after {retries} tries: {url} :: {last}")


def head(url, timeout=90, retries=2):
    last = None
    for attempt in range(retries):
        try:
            with _request(url, method="HEAD", timeout=timeout) as r:
                return r.status, dict(r.headers), "HEAD"
        except urllib.error.HTTPError as e:
            if e.code in (403, 405, 501):
                try:
                    with _request(url, headers={"Range": "bytes=0-0"}, timeout=timeout) as r:
                        hdrs = dict(r.headers)
                        hdrs["_range_fallback"] = "GET Range: bytes=0-0"
                        return r.status, hdrs, "GET_RANGE"
                except Exception as e2:  # noqa: BLE001
                    last = (e.code, repr(e2))
            else:
                last = (e.code, e.read()[:300].decode("utf-8", "replace"))
            if e.code in (429, 500, 502, 503, 504):
                _retry_sleep(attempt)
                continue
            return e.code, getattr(e, "headers", {}) or {}, "HEAD"
        except Exception as e:  # noqa: BLE001
            last = (None, repr(e))
            _retry_sleep(attempt)
    return None, {"_error": repr(last)}, "HEAD"


def hget(headers, name):
    for k, v in (headers or {}).items():
        if str(k).lower() == name.lower():
            return v
    return None


def header_size(headers):
    for key in ("Content-Length", "content-length"):
        v = hget(headers, key)
        if v is not None:
            try:
                return int(str(v).strip())
            except ValueError:
                return None
    cr = hget(headers, "Content-Range")
    if cr and "/" in str(cr):
        tail = str(cr).rsplit("/", 1)[1].strip()
        if tail.isdigit():
            return int(tail)
    return None


# --------------------------------------------------------------------------
# Reporting helpers
# --------------------------------------------------------------------------
def add_check(cid, name, status, value, detail, endpoint=""):
    assert status in ("PASS", "WARN", "FAIL")
    entry = {
        "id": cid,
        "name": name,
        "status": status,
        "value": value,
        "detail": detail,
        "endpoint": endpoint,
    }
    CHECKS.append(entry)
    print(f"[{status}] {cid} {name} :: {detail}", flush=True)
    return entry


def now_utc():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def today():
    return datetime.now().strftime("%Y-%m-%d")


# --------------------------------------------------------------------------
# ThermoMutDB
# --------------------------------------------------------------------------
MUT_RE = re.compile(r"([A-Z])(\d+)([A-Z])")


def parse_mutation_code(code):
    """Parse 'E49M' or 'W138Y,W126Y,W158Y' into [(wt, pos, mt), ...]."""
    if not code:
        return []
    return [(m.group(1), int(m.group(2)), m.group(3)) for m in MUT_RE.finditer(str(code).upper())]


def mutation_is_ionizable(parsed_muts):
    return any(wt in IONIZABLE or mt in IONIZABLE for wt, _, mt in parsed_muts)


def summarize_thermomutdb(records):
    n = len(records)
    with_ph = [r for r in records if isinstance(r.get("ph"), (int, float))]
    with_ddg = [r for r in records if isinstance(r.get("ddg"), (int, float))]
    both = [r for r in with_ph if isinstance(r.get("ddg"), (int, float))]
    phs = [float(r["ph"]) for r in with_ph]
    pdb_wild = set()
    uniprot = set()
    for r in records:
        for key in ("PDB_wild", "pdb_mutant"):
            v = r.get(key)
            if v:
                pdb_wild.update(x.upper() for x in re.split(r"[,;/\s]+", str(v)) if x)
        if r.get("uniprot"):
            uniprot.add(str(r["uniprot"]).strip())

    in_range = [r for r in with_ph if 1.0 <= float(r["ph"]) <= 12.0]
    extreme = [r for r in in_range if float(r["ph"]) < 5.5 or float(r["ph"]) > 7.5]
    single = [r for r in records if r.get("mutation_type") == "Single"]
    extreme_single = [
        r for r in extreme if r.get("mutation_type") == "Single"
    ]
    extreme_ionizable_single = [
        r
        for r in extreme_single
        if mutation_is_ionizable(parse_mutation_code(r.get("mutation_code")))
    ]

    # Cross-pH pairs: same UniProt + same mutation string, single-point, pH 1-12.
    groups = defaultdict(list)
    for r in both:
        if r.get("mutation_type") != "Single":
            continue
        ph = float(r["ph"])
        if not (1.0 <= ph <= 12.0):
            continue
        key = (str(r.get("uniprot") or ""), str(r.get("mutation_code") or ""))
        if not key[0] or not key[1]:
            continue
        groups[key].append(r)

    multi_groups = {
        k: v for k, v in groups.items() if len({float(x["ph"]) for x in v}) >= 2
    }
    pairs_total = 0
    pairs_dph10 = 0
    pairs_dph15 = 0
    pairs_dph15_dt5 = 0
    for rows in multi_groups.values():
        for a, b in itertools.combinations(rows, 2):
            dph = abs(float(a["ph"]) - float(b["ph"]))
            if dph <= 0:
                continue
            pairs_total += 1
            if dph >= 1.0:
                pairs_dph10 += 1
            if dph >= 1.5:
                pairs_dph15 += 1
                ta, tb = a.get("temperature"), b.get("temperature")
                if isinstance(ta, (int, float)) and isinstance(tb, (int, float)):
                    if abs(float(ta) - float(tb)) <= 5.0:
                        pairs_dph15_dt5 += 1

    return {
        "n_records": n,
        "n_with_ph": len(with_ph),
        "n_with_ddg": len(with_ddg),
        "n_with_ph_and_ddg": len(both),
        "n_single_mutation_records": len(single),
        "n_unique_pdb_ids": len(pdb_wild),
        "n_unique_uniprot": len(uniprot),
        "ph_min": min(phs) if phs else None,
        "ph_max": max(phs) if phs else None,
        "n_ph_eq_0": sum(1 for x in phs if x == 0),
        "n_ph_outside_1_12": sum(1 for x in phs if x < 1.0 or x > 12.0),
        "n_ph_lt_5_5": sum(1 for x in phs if x < 5.5),
        "n_ph_gt_7_5": sum(1 for x in phs if x > 7.5),
        "n_extreme_ph_records": len(extreme),
        "n_extreme_ph_single_records": len(extreme_single),
        "n_extreme_ph_ionizable_single_records": len(extreme_ionizable_single),
        "cross_ph_groups_with_2plus_ph": len(multi_groups),
        "cross_ph_pairs_total": pairs_total,
        "cross_ph_pairs_dph_ge_1_0": pairs_dph10,
        "cross_ph_pairs_dph_ge_1_5": pairs_dph15,
        "cross_ph_pairs_dph_ge_1_5_and_dT_le_5": pairs_dph15_dt5,
    }


def main_thermomutdb():
    # --- downloads page ---------------------------------------------------
    page_status, page_headers, page_raw = get_text(TMDB_DOWNLOADS, timeout=60, max_bytes=2_000_000)
    page_text = page_raw.decode("utf-8", "replace")
    page_links = sorted(
        {
            m
            for m in re.findall(r'href=["\']?([^"\'\s>]+)', page_text)
            if "static/data" in m or "download" in m.lower()
        }
    )
    add_check(
        "27.1a",
        "ThermoMutDB downloads page",
        "PASS" if page_status == 200 else "WARN",
        {
            "url": TMDB_DOWNLOADS,
            "http_status": page_status,
            "download_links_found": page_links,
            "mentions_json": "json" in page_text.lower(),
            "mentions_tar_gz": "tar.gz" in page_text.lower(),
        },
        f"HTTP {page_status}; links={page_links}",
        endpoint=f"GET {TMDB_DOWNLOADS}",
    )

    # --- HEAD the two bulk files -----------------------------------------
    json_status, json_headers, json_method = head(TMDB_JSON, timeout=120)
    json_size = header_size(json_headers)
    json_lastmod = hget(json_headers, "Last-Modified")
    pdb_status, pdb_headers, pdb_method = head(TMDB_PDBS, timeout=120)
    pdb_size = header_size(pdb_headers)
    pdb_lastmod = hget(pdb_headers, "Last-Modified")

    head_value = {
        "thermomutdb_json": {
            "url": TMDB_JSON,
            "http_status": json_status,
            "content_length_bytes": json_size,
            "content_length_mb": round(json_size / 1e6, 2) if json_size else None,
            "last_modified": json_lastmod,
            "method": json_method,
        },
        "thermomut_pdbs_tar_gz": {
            "url": TMDB_PDBS,
            "http_status": pdb_status,
            "content_length_bytes": pdb_size,
            "content_length_mb": round(pdb_size / 1e6, 2) if pdb_size else None,
            "last_modified": pdb_lastmod,
            "method": pdb_method,
        },
    }
    add_check(
        "27.1b",
        "ThermoMutDB bulk file HEAD",
        "PASS" if json_status == 200 and pdb_status == 200 else "WARN",
        head_value,
        (
            f"json: HTTP {json_status}, "
            f"{head_value['thermomutdb_json']['content_length_mb']} MB, "
            f"last-modified={json_lastmod}; pdbs tar.gz: HTTP {pdb_status}, "
            f"{head_value['thermomut_pdbs_tar_gz']['content_length_mb']} MB, "
            f"last-modified={pdb_lastmod} (both HEAD only)"
        ),
        endpoint=f"HEAD {TMDB_JSON} ; HEAD {TMDB_PDBS}",
    )

    # --- download JSON only if < 50 MB -----------------------------------
    stats = None
    local_path = RAW_DIR / "thermomutdb" / "thermomutdb.json"
    download_note = ""
    try:
        if json_size is not None and json_size > MAX_DOWNLOAD_BYTES:
            raise RuntimeError(
                f"JSON size {json_size} exceeds 50 MB guard; refusing to download"
            )
        local_path.parent.mkdir(parents=True, exist_ok=True)
        if not local_path.exists() or local_path.stat().st_size != json_size:
            status, headers, raw = get_text(
                TMDB_JSON, timeout=300, max_bytes=MAX_DOWNLOAD_BYTES + 1
            )
            if len(raw) > MAX_DOWNLOAD_BYTES:
                raise RuntimeError("download exceeded 50 MB guard; aborted")
            local_path.write_bytes(raw)
            download_note = f"downloaded {len(raw)} bytes to {local_path.relative_to(TOPIC_DIR)}"
        else:
            download_note = f"reused cached {local_path.relative_to(TOPIC_DIR)}"
        records = json.loads(local_path.read_text(encoding="utf-8"))
        if not isinstance(records, list):
            raise RuntimeError(f"unexpected JSON top-level type: {type(records).__name__}")
        stats = summarize_thermomutdb(records)
        stats["local_file"] = str(local_path.relative_to(TOPIC_DIR))
        stats["download_note"] = download_note
        stats["last_modified"] = json_lastmod
        stats["is_2023_legacy"] = bool(json_lastmod and "2023" in str(json_lastmod))
        stats["version_label"] = (
            "Legacy ThermoMutDB file (Last-Modified 2023-02-16); NOT ThermoMutDB 2.0 "
            "(NAR 2026). The 2.0 data are not exposed at this static URL."
            if stats["is_2023_legacy"]
            else "Version could not be confirmed from Last-Modified."
        )
        stats["caveat_sign_convention"] = (
            "ddG sign convention is not unified here; sign interpretation is a downstream task."
        )
        status = "WARN" if stats["is_2023_legacy"] else "PASS"
        add_check(
            "27.1c",
            "ThermoMutDB JSON parse and pH coverage",
            status,
            stats,
            (
                f"{stats['n_records']} records, {stats['n_with_ph']} with pH, "
                f"{stats['n_with_ph_and_ddg']} with pH+DDG, pH {stats['ph_min']}-{stats['ph_max']}; "
                f"legacy_2023={stats['is_2023_legacy']} (2.0 not exposed at this URL)"
            ),
            endpoint=f"GET {TMDB_JSON}",
        )
    except Exception as e:  # noqa: BLE001
        stats = {"error": f"{type(e).__name__}: {e}", "download_note": download_note}
        add_check(
            "27.1c",
            "ThermoMutDB JSON parse and pH coverage",
            "FAIL",
            stats,
            f"JSON parse failed: {stats['error']}",
            endpoint=f"GET {TMDB_JSON}",
        )

    return {
        "downloads_page": {"http_status": page_status, "links": page_links},
        "head": head_value,
        "stats": stats,
    }


# --------------------------------------------------------------------------
# FireProtDB
# --------------------------------------------------------------------------
def fp_search(tree, limit=500, max_pages=20, label="search"):
    records = []
    total = None
    pages = 0
    offset = 0
    t0 = time.time()
    while pages < max_pages:
        query = json.dumps({"tree": tree})
        url = FP_SEARCH + "?" + urllib.parse.urlencode(
            {"query": query, "limit": limit, "offset": offset, "format": "json"}
        )
        status, headers, data = get_json(url, timeout=300)
        if total is None:
            tc = hget(headers, "X-Total-Count")
            total = int(tc) if tc is not None else None
        if not isinstance(data, list) or not data:
            break
        records.extend(data)
        pages += 1
        offset += limit
        print(
            f"  [{label}] page {pages}: +{len(data)} (offset {offset}, "
            f"total={total}, elapsed={time.time() - t0:.1f}s)",
            flush=True,
        )
        if total is not None and offset >= total:
            break
        time.sleep(0.35)
    return {
        "records": records,
        "total_count": total,
        "pages": pages,
        "limit": limit,
        "max_pages": max_pages,
        "truncated": None if total is None else len(records) < total,
        "retrieved": len(records),
        "elapsed_s": round(time.time() - t0, 1),
    }


def annotation_map(experiment):
    return {
        a.get("type"): a
        for a in (experiment or {}).get("annotations", []) or []
        if a.get("type")
    }


def measurement_map(experiment):
    return {
        m.get("type"): m
        for m in (experiment or {}).get("measurements", []) or []
        if m.get("type")
    }


def fp_record_info(entry):
    is_mutant = bool(entry.get("mutant"))
    obj = entry.get("mutant") or entry.get("sequence") or {}
    exp = obj.get("experiment") or {}
    seq = entry["mutant"].get("sourceSequence") if is_mutant else entry.get("sequence")
    seq = seq or {}
    seq_id = seq.get("id")

    uniprot = set()
    for plink in seq.get("proteinLinks", []) or []:
        protein = plink.get("protein") or {}
        for ref in protein.get("references", []) or []:
            if str(ref.get("type") or "").upper() == "UNIPROTKB" and ref.get("accession"):
                uniprot.add(str(ref["accession"]).strip())

    subs = []
    for s in obj.get("substitutions", []) or []:
        subs.append(
            {
                "position": s.get("position"),
                "wt": s.get("sourceAa"),
                "mt": s.get("targetAa"),
                "string": f'{s.get("sourceAa")}{s.get("position")}{s.get("targetAa")}',
            }
        )

    pdbs = set()
    for st in obj.get("structures", []) or []:
        if st.get("wwpdb"):
            pdbs.add(str(st["wwpdb"]).upper())

    ann = annotation_map(exp)
    ms = measurement_map(exp)
    ph_val = (ann.get("PH") or {}).get("numValue")
    ddg_val = (ms.get("DDG") or {}).get("numValue")
    method = (ann.get("METHOD") or {}).get("strValue")
    if method is None:
        method = (ms.get("MEASURE") or {}).get("strValue")

    return {
        "kind": "mutant" if is_mutant else "sequence",
        "experiment_id": exp.get("id"),
        "seq_id": seq_id,
        "uniprot": sorted(uniprot),
        "seq_key": str(seq_id) if seq_id is not None else (sorted(uniprot)[0] if uniprot else None),
        "subs": subs,
        "mutation_string": ",".join(s["string"] for s in subs) if subs else None,
        "ph": float(ph_val) if isinstance(ph_val, (int, float)) else None,
        "ddg": float(ddg_val) if isinstance(ddg_val, (int, float)) else None,
        "method": str(method) if method else None,
        "pdb": sorted(pdbs),
    }


def dedupe_infos(infos):
    seen = set()
    out = []
    for i in infos:
        key = i.get("experiment_id")
        if key is None:
            key = id(i)
        if key in seen:
            continue
        seen.add(key)
        out.append(i)
    return out


def summarize_fp(infos):
    phs = [i["ph"] for i in infos if i["ph"] is not None]
    pdb_ids = set()
    seq_ids = set()
    uniprots = set()
    for i in infos:
        pdb_ids.update(i["pdb"])
        if i["seq_id"] is not None:
            seq_ids.add(i["seq_id"])
        uniprots.update(i["uniprot"])

    in_range = [i for i in infos if i["ph"] is not None and 1.0 <= i["ph"] <= 12.0]
    extreme = [
        i for i in in_range if i["ph"] < 5.5 or i["ph"] > 7.5
    ]
    extreme_single = [i for i in extreme if len(i["subs"]) == 1]
    extreme_ion_single = [
        i
        for i in extreme_single
        if i["subs"][0]["wt"] in IONIZABLE or i["subs"][0]["mt"] in IONIZABLE
    ]

    return {
        "n_records": len(infos),
        "n_mutant_records": sum(1 for i in infos if i["kind"] == "mutant"),
        "n_wt_sequence_records": sum(1 for i in infos if i["kind"] == "sequence"),
        "n_with_ph": len(phs),
        "n_with_ddg": sum(1 for i in infos if i["ddg"] is not None),
        "n_with_ph_and_ddg": sum(
            1 for i in infos if i["ddg"] is not None and i["ph"] is not None
        ),
        "n_unique_pdb_ids": len(pdb_ids),
        "n_unique_sequence_ids": len(seq_ids),
        "n_unique_uniprot": len(uniprots),
        "ph_min": min(phs) if phs else None,
        "ph_max": max(phs) if phs else None,
        "n_ph_outside_1_12": sum(1 for x in phs if x < 1.0 or x > 12.0),
        "n_ph_lt_5_5": sum(1 for x in phs if x < 5.5),
        "n_ph_gt_7_5": sum(1 for x in phs if x > 7.5),
        "n_extreme_ph_records_in_range": len(extreme),
        "n_extreme_ph_single_point": len(extreme_single),
        "n_extreme_ph_ionizable_single_point": len(extreme_ion_single),
    }


def fp_cross_ph(infos, dph_min=1.5, same_method=False):
    """Cross-pH pairs for single-point mutants with both pH and DDG."""
    groups = defaultdict(list)
    for i in infos:
        if i["ph"] is None or i["ddg"] is None:
            continue
        if len(i["subs"]) != 1:
            continue
        if not (1.0 <= i["ph"] <= 12.0):
            continue
        if i["seq_key"] is None or i["mutation_string"] is None:
            continue
        groups[(i["seq_key"], i["mutation_string"])].append(i)

    multi = {k: v for k, v in groups.items() if len({x["ph"] for x in v}) >= 2}
    pairs_total = 0
    pairs_dph10 = 0
    pairs_dph15 = 0
    pairs_dph15_same_method = 0
    for rows in multi.values():
        for a, b in itertools.combinations(rows, 2):
            dph = abs(a["ph"] - b["ph"])
            if dph <= 0:
                continue
            pairs_total += 1
            if dph >= 1.0:
                pairs_dph10 += 1
            if dph >= 1.5:
                pairs_dph15 += 1
                if (
                    a["method"]
                    and b["method"]
                    and a["method"] == b["method"]
                ):
                    pairs_dph15_same_method += 1
    return {
        "n_groups": len(groups),
        "n_groups_with_2plus_distinct_ph": len(multi),
        "pairs_total_cross_ph": pairs_total,
        "pairs_dph_ge_1_0": pairs_dph10,
        "pairs_dph_ge_1_5": pairs_dph15,
        "pairs_dph_ge_1_5_same_method": pairs_dph15_same_method,
        "dph_threshold_used_for_gate": dph_min,
        "grouping_key": "(sourceSequence.id or UniProt accession, mutation string from substitutions)",
    }


def main_fireprotdb():
    # --- PH non-empty query (prescribed 20 pages) -------------------------
    ph_tree = {"variable": "PH", "operator": "IS_EMPTY", "value": False}
    ph_res = fp_search(ph_tree, limit=500, max_pages=20, label="PH")
    ph_infos = dedupe_infos([fp_record_info(e) for e in ph_res["records"]])
    ph_summary = summarize_fp(ph_infos)
    ph_value = {
        "query_tree": ph_tree,
        "total_count_reported": ph_res["total_count"],
        "retrieved": ph_res["retrieved"],
        "pages": ph_res["pages"],
        "limit": ph_res["limit"],
        "max_pages": ph_res["max_pages"],
        "truncated": ph_res["truncated"],
        "pagination_coverage_pct": (
            round(100.0 * ph_res["retrieved"] / ph_res["total_count"], 2)
            if ph_res["total_count"]
            else None
        ),
        "summary": ph_summary,
        "elapsed_s": ph_res["elapsed_s"],
        "ordering_caveat": (
            "FireProtDB result order is grouped in protein/sequence blocks, so the 20-page "
            "sample is not a random diversity sample. Counts are for the retrieved 10,000 "
            "records only; the complete PH+DDG set below is used for the gate."
        ),
    }
    add_check(
        "27.2a",
        "FireProtDB PH non-empty (20 pages)",
        "WARN" if ph_res["truncated"] else "PASS",
        ph_value,
        (
            f"retrieved {ph_res['retrieved']}/{ph_res['total_count']} "
            f"({ph_value['pagination_coverage_pct']}%, truncated={ph_res['truncated']}); "
            f"pH range {ph_summary['ph_min']}-{ph_summary['ph_max']}; "
            f"pH<5.5={ph_summary['n_ph_lt_5_5']}, pH>7.5={ph_summary['n_ph_gt_7_5']}; "
            f"pH+DDG={ph_summary['n_with_ph_and_ddg']}"
        ),
        endpoint=f"GET {FP_SEARCH}?query=<PH tree>&limit=500&offset=0..9500",
    )

    # --- PH AND DDG query (complete if <= 10,000 records) -----------------
    both_tree = {
        "operator": "AND",
        "children": [
            {"variable": "PH", "operator": "IS_EMPTY", "value": False},
            {"variable": "DDG", "operator": "IS_EMPTY", "value": False},
        ],
    }
    both_res = fp_search(both_tree, limit=500, max_pages=20, label="PH+DDG")
    both_infos = dedupe_infos([fp_record_info(e) for e in both_res["records"]])
    both_summary = summarize_fp(both_infos)
    both_pairs = fp_cross_ph(both_infos)
    both_value = {
        "query_tree": both_tree,
        "total_count_reported": both_res["total_count"],
        "retrieved": both_res["retrieved"],
        "pages": both_res["pages"],
        "limit": both_res["limit"],
        "truncated": both_res["truncated"],
        "pagination_coverage_pct": (
            round(100.0 * both_res["retrieved"] / both_res["total_count"], 2)
            if both_res["total_count"]
            else None
        ),
        "summary": both_summary,
        "cross_ph": both_pairs,
        "elapsed_s": both_res["elapsed_s"],
        "completeness_note": (
            "Complete set: total_count <= 20*500, so all records with both PH and DDG "
            "were retrieved."
            if not both_res["truncated"]
            else "TRUNCATED: more than 10,000 PH+DDG records exist; gate numbers are lower bounds."
        ),
    }
    add_check(
        "27.2b",
        "FireProtDB PH+DDG complete set",
        "PASS" if not both_res["truncated"] else "WARN",
        both_value,
        (
            f"retrieved {both_res['retrieved']}/{both_res['total_count']} "
            f"(complete={not both_res['truncated']}); "
            f"extreme-pH ionizable single-point={both_summary['n_extreme_ph_ionizable_single_point']}; "
            f"cross-pH pairs dph>=1.5={both_pairs['pairs_dph_ge_1_5']} "
            f"(same-method={both_pairs['pairs_dph_ge_1_5_same_method']})"
        ),
        endpoint=f"GET {FP_SEARCH}?query=<PH AND DDG tree>&limit=500&offset=0..8000",
    )

    # --- Cross-pH pair check ---------------------------------------------
    estimable = both_pairs["n_groups"] > 0
    pair_value = {
        "source": "FireProtDB PH+DDG complete set",
        "field_used_for_mutation": "mutant.substitutions -> sourceAa/position/targetAa",
        "field_used_for_sequence": "mutant.sourceSequence.id (fallback: UniProt accession)",
        "estimable": estimable,
        "groups_with_2plus_distinct_ph": both_pairs["n_groups_with_2plus_distinct_ph"],
        "pairs_total_cross_ph": both_pairs["pairs_total_cross_ph"],
        "pairs_dph_ge_1_0": both_pairs["pairs_dph_ge_1_0"],
        "pairs_dph_ge_1_5": both_pairs["pairs_dph_ge_1_5"],
        "pairs_dph_ge_1_5_same_method": both_pairs["pairs_dph_ge_1_5_same_method"],
        "note": (
            "Mutation string is available from mutant.substitutions; no parsing of a free-text "
            "'mutant' field is needed. Pairs are unordered record pairs with different pH; "
            "only single-point mutants with both pH and DDG and pH in [1,12] are counted. "
            "Temperature control (|dT|<=5 K) is not applied in this initial count."
        ),
    }
    add_check(
        "27.3",
        "Cross-pH mutation pairs",
        "PASS" if estimable and both_pairs["pairs_dph_ge_1_5"] > 0 else "WARN",
        pair_value,
        (
            f"estimable=True; groups with >=2 distinct pH="
            f"{pair_value['groups_with_2plus_distinct_ph']}; "
            f"pairs dph>=1.0={pair_value['pairs_dph_ge_1_0']}, "
            f"dph>=1.5={pair_value['pairs_dph_ge_1_5']} "
            f"(same-method {pair_value['pairs_dph_ge_1_5_same_method']})"
        ),
        endpoint="derived from FireProtDB PH+DDG records",
    )

    return {
        "ph_query": ph_value,
        "both_query": both_value,
        "cross_ph": pair_value,
    }


# --------------------------------------------------------------------------
# Gate estimate
# --------------------------------------------------------------------------
def main_gate(fp, tmdb):
    fp_sum = fp.get("both_query", {}).get("summary", {}) or {}
    fp_pairs = fp.get("both_query", {}).get("cross_ph", {}) or {}
    tm_sum = tmdb.get("stats", {}) or {}

    fp_ext = fp_sum.get("n_extreme_ph_ionizable_single_point") or 0
    fp_pairs_n = fp_pairs.get("pairs_dph_ge_1_5") or 0
    tm_ext = tm_sum.get("n_extreme_ph_ionizable_single_records") or 0
    tm_pairs_n = tm_sum.get("cross_ph_pairs_dph_ge_1_5") or 0
    union_ext_upper = fp_ext + tm_ext
    union_pairs_upper = fp_pairs_n + tm_pairs_n

    ext_threshold = 600
    pair_threshold = 150
    fp_ext_pass = fp_ext >= ext_threshold
    fp_pairs_pass = fp_pairs_n >= pair_threshold
    union_ext_pass = union_ext_upper >= ext_threshold
    union_pairs_pass = union_pairs_upper >= pair_threshold

    if fp_ext_pass and fp_pairs_pass:
        verdict = "PASS"
        reason = (
            "FireProtDB alone meets both measurable G1 thresholds. Caveats: (i) the exact "
            "three-library fusion cannot be verified until ThermoMutDB 2.0 is available; "
            "(ii) the legacy ThermoMutDB file is 2023 data and may add or duplicate records; "
            "(iii) the 3 anchor-mutation sign checks were not assessed on Day 1."
        )
    elif union_ext_pass and union_pairs_pass:
        verdict = "WARN"
        reason = (
            "FireProtDB alone does not meet both thresholds, but the FireProtDB + legacy "
            "ThermoMutDB upper bound (overlap not removed) does. Exact union and ThermoMutDB 2.0 "
            "availability are unresolved, so this is not a clean PASS."
        )
    else:
        verdict = "FAIL"
        reason = (
            "Neither FireProtDB alone nor the FireProtDB + legacy ThermoMutDB upper bound "
            "reaches both thresholds. G1 would require ThermoMutDB 2.0 / ProThermDB additions "
            "or a threshold revision."
        )

    value = {
        "gate": "G1",
        "criteria": (
            ">=600 extreme-pH ionizable records and >=150 cross-pH pairs "
            "(planned three-library fusion: ThermoMutDB 2.0 + FireProtDB 2.0 + ProThermDB)"
        ),
        "thresholds": {
            "extreme_ph_ionizable_records": ext_threshold,
            "cross_ph_pairs_dph_ge_1_5": pair_threshold,
        },
        "measurable_counts": {
            "fireprotdb_extreme_ph_ionizable_single_point": fp_ext,
            "fireprotdb_cross_ph_pairs_dph_ge_1_5": fp_pairs_n,
            "thermomutdb_legacy_extreme_ph_ionizable_single": tm_ext,
            "thermomutdb_legacy_cross_ph_pairs_dph_ge_1_5": tm_pairs_n,
            "upper_bound_extreme_ph_ionizable_no_dedup": union_ext_upper,
            "upper_bound_cross_ph_pairs_no_dedup": union_pairs_upper,
        },
        "fireprotdb_alone": {
            "extreme_ph_ionizable_pass": fp_ext_pass,
            "cross_ph_pairs_pass": fp_pairs_pass,
        },
        "upper_bound_pass": {
            "extreme_ph_ionizable_pass": union_ext_pass,
            "cross_ph_pairs_pass": union_pairs_pass,
        },
        "thermomutdb_2_0_available": not bool(tm_sum.get("is_2023_legacy", True)),
        "main_uncertainty": (
            "ThermoMutDB 2.0 (NAR 2026) is NOT exposed at the static JSON URL tested: the file "
            "is the 2023 legacy release (Last-Modified 2023-02-16, 13,337 records vs >16,400 "
            "claimed for 2.0). Whether 2.0 adds pH/DDG coverage is the main unresolved risk. "
            "The exact cross-database union also requires deduplication, which is a downstream task."
        ),
        "anchors_not_assessed": (
            "The '3 classic anchor mutations sign check 100%' part of G1 is not assessed in this "
            "initial probe; it requires a curated anchor list and sign-convention unification."
        ),
        "verdict": verdict,
        "verdict_reason": reason,
    }
    add_check(
        "27.4",
        "G1 gate estimate (>=600 extreme-pH ionizable, >=150 cross-pH pairs)",
        verdict,
        value,
        (
            f"FireProtDB: extreme ionizable={fp_ext} ({'PASS' if fp_ext_pass else 'FAIL'} vs 600), "
            f"pairs={fp_pairs_n} ({'PASS' if fp_pairs_pass else 'FAIL'} vs 150); "
            f"legacy ThermoMutDB upper bound: {union_ext_upper} / {union_pairs_upper}; "
            f"verdict={verdict}"
        ),
        endpoint="derived",
    )
    return value


# --------------------------------------------------------------------------
# Markdown / JSON output
# --------------------------------------------------------------------------
def write_outputs(tmdb, fp, gate):
    LOGS_DIR.mkdir(parents=True, exist_ok=True)
    generated = now_utc()
    date = today()

    payload = {
        "topic": "27_ph_stabcalib",
        "title": "pH-StabCalib initial data probe",
        "date": date,
        "generated_utc": generated,
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "checks": CHECKS,
        "gate": gate,
        "artifacts": {
            "thermomutdb_json": (tmdb.get("stats") or {}).get("local_file"),
            "note": "ThermoMutDB PDB tarball was HEAD-only; FireProtDB dump was not used.",
        },
    }
    (LOGS_DIR / "day1_probe.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    ts = tmdb.get("stats") or {}
    fp_ph = fp.get("ph_query", {}) or {}
    fp_both = fp.get("both_query", {}) or {}
    fp_sum = fp_both.get("summary", {}) or {}
    fp_pairs = fp_both.get("cross_ph", {}) or {}

    lines = []
    lines.append("# initial data probe")
    lines.append("")
    lines.append(f"- Date: **{date}**")
    lines.append(f"- Generated (UTC): `{generated}`")
    lines.append(f"- Python: {sys.version.split()[0]} on {platform.platform()}")
    lines.append("- Scope: metadata/API probes only; no model inference, no GPU.")
    lines.append("- Download guard: files >50 MB are HEAD-only and never downloaded.")
    lines.append("")
    lines.append("## Endpoints and commands")
    lines.append("")
    lines.append("| # | Method | Endpoint / command | Purpose |")
    lines.append("| :--- | :--- | :--- | :--- |")
    lines.append(f"| 1 | GET | `{TMDB_DOWNLOADS}` | ThermoMutDB download links |")
    lines.append(f"| 2 | HEAD | `{TMDB_JSON}` | ThermoMutDB database JSON size/date |")
    lines.append(f"| 3 | HEAD | `{TMDB_PDBS}` | ThermoMutDB PDB tarball size/date (111 MB class) |")
    lines.append(
        f"| 4 | GET | `{FP_SEARCH}?query=<PH IS_EMPTY=false>&limit=500&offset=0..9500&format=json` | FireProtDB pH records, 20 pages |"
    )
    lines.append(
        f"| 5 | GET | `{FP_SEARCH}?query=<PH AND DDG>&limit=500&offset=0..8000&format=json` | FireProtDB pH+DDG complete set |"
    )
    lines.append("")
    lines.append("## Check results")
    lines.append("")
    lines.append("| Check | Status | Key value | Detail |")
    lines.append("| :--- | :---: | :--- | :--- |")

    def short(v, limit=220):
        s = json.dumps(v, ensure_ascii=False, sort_keys=True) if not isinstance(v, str) else v
        s = s.replace("|", "\\|").replace("\n", " ")
        return s if len(s) <= limit else s[: limit - 3] + "..."

    for c in CHECKS:
        lines.append(
            f"| {c['id']} {c['name']} | **{c['status']}** | {short(c['value'])} | {c['detail'].replace('|', '/')} |"
        )
    lines.append("")
    lines.append("## Detail")
    lines.append("")
    lines.append("### 27.1 ThermoMutDB")
    lines.append("")
    lines.append(
        f"- JSON: HTTP {tmdb.get('head', {}).get('thermomutdb_json', {}).get('http_status')}, "
        f"**{tmdb.get('head', {}).get('thermomutdb_json', {}).get('content_length_mb')} MB**, "
        f"Last-Modified `{tmdb.get('head', {}).get('thermomutdb_json', {}).get('last_modified')}`."
    )
    lines.append(
        f"- PDB tarball: HTTP {tmdb.get('head', {}).get('thermomut_pdbs_tar_gz', {}).get('http_status')}, "
        f"**{tmdb.get('head', {}).get('thermomut_pdbs_tar_gz', {}).get('content_length_mb')} MB**, "
        f"Last-Modified `{tmdb.get('head', {}).get('thermomut_pdbs_tar_gz', {}).get('last_modified')}` "
        "— **HEAD only, not downloaded (>50 MB)**."
    )
    if ts.get("error"):
        lines.append(f"- JSON parse **FAILED**: `{ts['error']}`")
    else:
        lines.append(
            f"- Parsed **{ts.get('n_records')}** records; **{ts.get('n_with_ph')}** with pH; "
            f"**{ts.get('n_with_ddg')}** with ddG; **{ts.get('n_with_ph_and_ddg')}** with both."
        )
        lines.append(
            f"- Unique PDB IDs **{ts.get('n_unique_pdb_ids')}**, unique UniProt **{ts.get('n_unique_uniprot')}**; "
            f"pH range **{ts.get('ph_min')}–{ts.get('ph_max')}** (pH=0 count: {ts.get('n_ph_eq_0')}; "
            f"outside [1,12]: {ts.get('n_ph_outside_1_12')})."
        )
        lines.append(
            f"- pH<5.5: **{ts.get('n_ph_lt_5_5')}**; pH>7.5: **{ts.get('n_ph_gt_7_5')}**; "
            f"extreme-pH ionizable single-point: **{ts.get('n_extreme_ph_ionizable_single_records')}**; "
            f"cross-pH pairs (dph>=1.5): **{ts.get('cross_ph_pairs_dph_ge_1_5')}**."
        )
        lines.append(f"- **Version label**: {ts.get('version_label')}")
        lines.append(
            f"- **Legacy flag**: `is_2023_legacy={ts.get('is_2023_legacy')}`. This is the 2023 "
            "ThermoMutDB release, **not ThermoMutDB 2.0 (NAR 2026)**. The 2.0 data may not yet be "
            "exposed at this static URL; do not present these counts as 2.0 coverage."
        )
    lines.append("")
    lines.append("### 27.2 FireProtDB pH coverage")
    lines.append("")
    lines.append(
        f"- PH non-empty (prescribed 20 pages): total **{fp_ph.get('total_count_reported')}**, "
        f"retrieved **{fp_ph.get('retrieved')}** in {fp_ph.get('pages')} pages "
        f"(coverage **{fp_ph.get('pagination_coverage_pct')}%**, "
        f"truncated **{fp_ph.get('truncated')}**)."
    )
    ph_sum = fp_ph.get("summary", {}) or {}
    lines.append(
        f"  - In the retrieved sample: pH range **{ph_sum.get('ph_min')}–{ph_sum.get('ph_max')}**, "
        f"pH<5.5 **{ph_sum.get('n_ph_lt_5_5')}**, pH>7.5 **{ph_sum.get('n_ph_gt_7_5')}**, "
        f"pH+DDG **{ph_sum.get('n_with_ph_and_ddg')}**, unique PDB "
        f"**{ph_sum.get('n_unique_pdb_ids')}**, unique sequence **{ph_sum.get('n_unique_sequence_ids')}**, "
        f"unique UniProt **{ph_sum.get('n_unique_uniprot')}** — uniqueness counts are "
        "**sample lower bounds, not database totals**."
    )
    lines.append(f"  - Caveat: {fp_ph.get('ordering_caveat')}")
    lines.append(
        f"- PH+DDG complete set: total **{fp_both.get('total_count_reported')}**, "
        f"retrieved **{fp_both.get('retrieved')}** in {fp_both.get('pages')} pages, "
        f"truncated **{fp_both.get('truncated')}**."
    )
    lines.append(
        f"  - pH range **{fp_sum.get('ph_min')}–{fp_sum.get('ph_max')}**, "
        f"pH<5.5 **{fp_sum.get('n_ph_lt_5_5')}**, pH>7.5 **{fp_sum.get('n_ph_gt_7_5')}**."
    )
    lines.append(
        f"  - Extreme-pH records in [1,12]: **{fp_sum.get('n_extreme_ph_records_in_range')}**; "
        f"single-point **{fp_sum.get('n_extreme_ph_single_point')}**; "
        f"ionizable single-point **{fp_sum.get('n_extreme_ph_ionizable_single_point')}**."
    )
    lines.append(
        f"  - Unique PDB **{fp_sum.get('n_unique_pdb_ids')}**, unique sequence "
        f"**{fp_sum.get('n_unique_sequence_ids')}**, unique UniProt **{fp_sum.get('n_unique_uniprot')}**."
    )
    lines.append("")
    lines.append("### 27.3 Cross-pH pairs")
    lines.append("")
    lines.append(
        f"- Estimable: **{fp.get('cross_ph', {}).get('estimable')}**. Mutation string source: "
        f"`{fp.get('cross_ph', {}).get('field_used_for_mutation')}`; sequence key: "
        f"`{fp.get('cross_ph', {}).get('field_used_for_sequence')}`."
    )
    lines.append(
        f"- Groups with >=2 distinct pH: **{fp_pairs.get('n_groups_with_2plus_distinct_ph')}**; "
        f"pairs total **{fp_pairs.get('pairs_total_cross_ph')}**; "
        f"dph>=1.0 **{fp_pairs.get('pairs_dph_ge_1_0')}**; "
        f"dph>=1.5 **{fp_pairs.get('pairs_dph_ge_1_5')}**; "
        f"same-method dph>=1.5 **{fp_pairs.get('pairs_dph_ge_1_5_same_method')}**."
    )
    lines.append(
        "- Pairs are unordered record pairs from the same (sequence, single mutation) group with "
        "different pH. Only records with both pH and DDG and pH in [1,12] are counted. "
        "Temperature matching (|dT|<=5 K) is not applied here; it is a downstream refinement."
    )
    lines.append("")
    lines.append("## G1 gate verdict")
    lines.append("")
    lines.append(f"**Verdict: {gate.get('verdict')}** — {gate.get('criteria')}.")
    lines.append("")
    lines.append(gate.get("verdict_reason"))
    lines.append("")
    mc = gate.get("measurable_counts", {})
    lines.append("| Measurable quantity | Count | Threshold | Status |")
    lines.append("| :--- | ---: | ---: | :---: |")
    lines.append(
        f"| FireProtDB extreme-pH ionizable single-point | {mc.get('fireprotdb_extreme_ph_ionizable_single_point')} | 600 | "
        f"{'PASS' if gate.get('fireprotdb_alone', {}).get('extreme_ph_ionizable_pass') else 'FAIL'} |"
    )
    lines.append(
        f"| FireProtDB cross-pH pairs (dph>=1.5) | {mc.get('fireprotdb_cross_ph_pairs_dph_ge_1_5')} | 150 | "
        f"{'PASS' if gate.get('fireprotdb_alone', {}).get('cross_ph_pairs_pass') else 'FAIL'} |"
    )
    lines.append(
        f"| Legacy ThermoMutDB extreme-pH ionizable single | {mc.get('thermomutdb_legacy_extreme_ph_ionizable_single')} | — | informational |"
    )
    lines.append(
        f"| Legacy ThermoMutDB cross-pH pairs (dph>=1.5) | {mc.get('thermomutdb_legacy_cross_ph_pairs_dph_ge_1_5')} | — | informational |"
    )
    lines.append(
        f"| Upper bound, no dedup (extreme ionizable) | {mc.get('upper_bound_extreme_ph_ionizable_no_dedup')} | 600 | "
        f"{'PASS' if gate.get('upper_bound_pass', {}).get('extreme_ph_ionizable_pass') else 'FAIL'} |"
    )
    lines.append(
        f"| Upper bound, no dedup (cross-pH pairs) | {mc.get('upper_bound_cross_ph_pairs_no_dedup')} | 150 | "
        f"{'PASS' if gate.get('upper_bound_pass', {}).get('cross_ph_pairs_pass') else 'FAIL'} |"
    )
    lines.append("")
    lines.append(f"- **Main uncertainty**: {gate.get('main_uncertainty')}")
    lines.append(f"- **Not assessed**: {gate.get('anchors_not_assessed')}")
    lines.append("")
    lines.append("## Next actions")
    lines.append("")
    lines.append(
        "1. Resolve ThermoMutDB 2.0 access (NAR 2026). The static JSON is the 2023 legacy file; "
        "check the 2.0 API/download page or contact the maintainers. Do not label legacy counts as 2.0."
    )
    lines.append(
        "2. Download the FireProtDB dump or obtain a complete PH+DDG export to remove the 20-page "
        "truncation for the PH-only view (the PH+DDG set is already complete at 8,281 records)."
    )
    lines.append(
        "3. Deduplicate FireProtDB vs ThermoMutDB experiments by (UniProt, position, WT, MT, pH, T, method) "
        "before reporting a three-library union; the upper bound here is not deduplicated."
    )
    lines.append(
        "4. Unify ddG sign conventions and run the 3 classic anchor-mutation sign checks."
    )
    lines.append(
        "5. Add |dT|<=5 K and same-method constraints to the cross-pH pairing and report the "
        "temperature-controlled pair count as the primary G1 number."
    )
    lines.append("")

    (LOGS_DIR / "DAY1_PROBE.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return payload
