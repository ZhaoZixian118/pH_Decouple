#!/usr/bin/env python3
"""choose one WT structure per UniProt, map mutation
positions to PDB numbering, verify residue identity.

Inputs (read-only): dataset_v1.tsv, shared SIFTS file, RCSB / UniProt REST.
Outputs: data/structures/raw/*.pdb, results/structure_choice.tsv,
         results/structure_map.tsv, results/uniprot_sequences.tsv,
         results/structure_build_summary.json

Rules:
  - candidate = SIFTS rows (PDB, CHAIN) whose UniProt range covers mutation positions
  - choose max covered mutation positions, then best (lowest) resolution
  - verify the residue at the mapped PDB number equals the WT amino acid
  - every failure is counted, nothing is dropped silently
"""

import csv
import gzip
import json
import os
import re
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
PROC = TOPIC / "data" / "processed"
RES = TOPIC / "results"
RAW = TOPIC / "data" / "structures" / "raw"
SIFTS = Path(os.environ.get("SIFTS", "data/sifts/pdb_chain_uniprot.tsv.gz"))

RCSB_PDB = "https://files.rcsb.org/download/{}.pdb"
GRAPHQL = "https://data.rcsb.org/graphql"
UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"

THREELETTER = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN",
    "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
    "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP",
    "Y": "TYR", "V": "VAL",
}


def http_get(url, timeout=60, retries=3):
    last = None
    for k in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "pH-Decouple/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as fh:
                return fh.read()
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(1.5 * (k + 1))
    raise last


def post_json(url, payload, timeout=90):
    req = urllib.request.Request(
        url, data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json", "User-Agent": "pH-Decouple/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        return json.loads(fh.read().decode())


def load_dataset():
    with open(PROC / "dataset_v1.tsv", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_sifts():
    """SIFTS pdb_chain_uniprot columns (verified against the file, 2026-11-25):
      RES_BEG/RES_END  residue numbers as they appear in the PDB chain
      SP_BEG/SP_END    the matching positions in the UniProt canonical sequence
      PDB_BEG/PDB_END  author numbering when it differs from RES (often blank)
    Mapping inside one aligned block:  pdb_num = start + (uni_pos - sp_beg),
    with start = PDB_BEG when present, otherwise RES_BEG.
    """
    rows = defaultdict(list)
    with gzip.open(SIFTS, "rt", encoding="utf-8") as fh:
        lines = (ln for ln in fh if not ln.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t")
        for r in reader:
            try:
                spb, spe = int(r["SP_BEG"]), int(r["SP_END"])
                rgb, ren = int(r["RES_BEG"]), int(r["RES_END"])
            except (TypeError, ValueError):
                continue
            pgb = r.get("PDB_BEG")
            pgb_i = None
            if pgb not in (None, "", "\\N"):
                m = re.match(r"(-?\d+)", pgb)
                pgb_i = int(m.group(1)) if m else None
            rows[r["SP_PRIMARY"]].append({
                "pdb": r["PDB"].upper(), "chain": r["CHAIN"],
                "sp_beg": spb, "sp_end": spe,
                "res_beg": rgb, "res_end": ren, "start": rgb, "pdb_beg": pgb_i,
            })
    return rows


def fetch_sequences(accessions):
    """UniProt stream, batched. Returns {acc: seq}."""
    out = {}
    accs = [a for a in accessions if a and ";" not in a]
    batch = 40
    for i in range(0, len(accs), batch):
        chunk = accs[i:i + batch]
        query = " OR ".join(f"accession:{a}" for a in chunk)
        params = urllib.parse.urlencode({
            "query": query, "format": "tsv", "fields": "accession,sequence"})
        try:
            text = http_get(f"{UNIPROT_STREAM}?{params}", timeout=120).decode()
        except Exception as exc:  # noqa: BLE001
            print(f"[warn] uniprot batch {i} failed: {exc}")
            continue
        for line in text.splitlines()[1:]:
            parts = line.split("\t")
            if len(parts) >= 2:
                out[parts[0]] = parts[1]
    return out


def fetch_resolution(pdb_ids):
    out = {}
    ids = sorted(pdb_ids)
    for i in range(0, len(ids), 100):
        chunk = ids[i:i + 100]
        query = """
        query($ids:[String!]!){
          entries(entry_ids:$ids){
            rcsb_id
            rcsb_entry_info{ resolution_combined }
            exptl{ method }
          }
        }"""
        try:
            data = post_json(GRAPHQL, {"query": query, "variables": {"ids": chunk}})
        except Exception as exc:  # noqa: BLE001
            print(f"[warn] graphql batch {i} failed: {exc}")
            continue
        for ent in data.get("data", {}).get("entries", []) or []:
            pdb = ent.get("rcsb_id", "").upper()
            res = ent.get("rcsb_entry_info", {}).get("resolution_combined") or []
            method = (ent.get("exptl") or [{}])[0].get("method", "")
            out[pdb] = {"resolution": min(res) if res else None, "method": method}
        time.sleep(0.2)
    return out


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)

    rows = load_dataset()
    # UniProt canonical positions come from step 29; source numbering is NOT
    # UniProt numbering for ThermoMutDB.
    uni_pos = {}
    with open(RES / "position_map.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["status"] in ("ok", "ambiguous") and r["uniprot_position"]:
                uni_pos[(r["uniprot"], r["source"], r["source_position"])] = int(r["uniprot_position"])
    mut_positions = defaultdict(set)
    wt_by_pos = {}
    unmapped = 0
    for r in rows:
        p = uni_pos.get((r["uniprot"], r["source"], r["position"]))
        if p is None:
            unmapped += 1
            continue
        mut_positions[r["uniprot"]].add(p)
        wt_by_pos[(r["uniprot"], p)] = r["wt"]
    print(f"rows without usable position: {unmapped}")
    accessions = sorted(mut_positions)

    sifts = load_sifts()
    candidates = {}
    all_pdbs = set()
    for acc in accessions:
        pos = mut_positions[acc]
        cand = []
        # composite accessions ("P0A3D9;P0A3E0") share the first accession's chain
        for row in sifts.get(acc.split(";")[0], []):
            cover = sum(1 for p in pos if row["sp_beg"] <= p <= row["sp_end"])
            if cover == 0:
                continue
            cand.append({**row, "cover": cover})
        # only the best-covered candidates per protein are worth a resolution query
        cand.sort(key=lambda c: -c["cover"])
        cand = cand[:8]
        for row in cand:
            all_pdbs.add(row["pdb"])
        candidates[acc] = cand

    print(f"proteins={len(accessions)} proteins_with_sifts={sum(1 for a in accessions if candidates[a])} "
          f"candidate_pdbs={len(all_pdbs)}")

    meta = {} if os.environ.get("SKIP_RES") else fetch_resolution(all_pdbs)

    # choose one structure per protein
    choice = {}
    for acc in accessions:
        cand = candidates.get(acc) or []
        if not cand:
            choice[acc] = None
            continue
        cand.sort(key=lambda c: (
            -c["cover"],
            meta.get(c["pdb"], {}).get("resolution") or 999.0,
            c["pdb"], c["chain"],
        ))
        best = cand[0]
        choice[acc] = best

    chosen_pdbs = sorted({c["pdb"] for c in choice.values() if c})
    print(f"chosen_pdbs={len(chosen_pdbs)}")

    # download (parallel: the per-connection throttle makes sequential too slow)
    from concurrent.futures import ThreadPoolExecutor

    def _download(pdb):
        out = RAW / f"{pdb}.pdb"
        if out.exists() and out.stat().st_size > 1000:
            return (pdb, True)
        try:
            out.write_bytes(http_get(RCSB_PDB.format(pdb), timeout=90))
            return (pdb, True)
        except Exception:  # noqa: BLE001
            return (pdb, False)

    failed_download = []
    with ThreadPoolExecutor(max_workers=16) as ex:
        for pdb, ok in ex.map(_download, chosen_pdbs):
            if not ok:
                failed_download.append(pdb)
    print(f"download_failed={len(failed_download)}")

    # verify with gemmi
    import gemmi

    choice_rows = []
    map_rows = []
    for acc in accessions:
        best = choice[acc]
        if best is None:
            choice_rows.append([acc, "", "", 0, len(mut_positions[acc]), "", "no_sifts"])
            continue
        pdb = best["pdb"]
        path = RAW / f"{pdb}.pdb"
        ok_struct = path.exists()
        st = None
        if ok_struct:
            try:
                st = gemmi.read_structure(str(path))
                st.setup_entities()
            except Exception:  # noqa: BLE001
                ok_struct = False
        if not ok_struct:
            choice_rows.append([acc, pdb, best["chain"], best["cover"],
                                len(mut_positions[acc]), "", "download_or_parse_failed"])
            continue

        # build residue index for the chosen chain (auth numbering, first model)
        chain_name = best["chain"]
        chain = None
        try:
            model = st[0]
            chain = model[chain_name] if chain_name in [c.name for c in model] else None
        except Exception:  # noqa: BLE001
            chain = None
        if chain is None:
            choice_rows.append([acc, pdb, chain_name, best["cover"],
                                len(mut_positions[acc]), "", "chain_missing_in_file"])
            continue
        res_idx = {}
        for res in chain:
            res_idx[res.seqid.num] = res.name.strip().upper()

        # SIFTS gives several aligned blocks per chain. RES_BEG is sometimes the
        # author number and sometimes the label number (101M: auth is 0-based and
        # RES_BEG=1), so no single formula is right for every entry. Instead,
        # score every offset implied by the blocks against the WT residues and
        # keep the offset that matches the most positions.
        blocks = [r for r in sifts.get(acc.split(";")[0], [])
                  if r["pdb"] == pdb and r["chain"] == chain_name]
        cand_offsets = set()
        for b in blocks:
            cand_offsets.add(b["start"] - b["sp_beg"])
            cand_offsets.add(b["res_beg"] - b["sp_beg"])
            if b.get("pdb_beg") is not None:
                cand_offsets.add(b["pdb_beg"] - b["sp_beg"])
        # generic neighbours: some entries number author residues 0-based
        cand_offsets |= {o + d for o in list(cand_offsets) for d in (-1, 1)}
        positions = sorted(mut_positions[acc])
        best_off, best_hits = None, -1
        for off in cand_offsets:
            hits = 0
            for p in positions:
                wt = wt_by_pos.get((acc, p))
                expected = THREELETTER.get(wt or "", "")
                if expected and res_idx.get(p + off) == expected:
                    hits += 1
            if hits > best_hits:
                best_off, best_hits = off, hits

        n_ok = n_fail = n_nomap = 0
        for p in positions:
            wt = wt_by_pos.get((acc, p))
            expected = THREELETTER.get(wt or "", "")
            pdb_num = p + best_off if best_off is not None else None
            if pdb_num is not None and res_idx.get(pdb_num) == expected:
                n_ok += 1
                map_rows.append([acc, pdb, chain_name, p, pdb_num, wt or "",
                                 res_idx.get(pdb_num, ""), 1])
            else:
                resname = res_idx.get(pdb_num) if pdb_num is not None else None
                map_rows.append([acc, pdb, chain_name, p, pdb_num if pdb_num is not None else "",
                                 wt or "", resname or "", 0])
                if resname is None:
                    n_nomap += 1
                else:
                    n_fail += 1

        choice_rows.append([acc, pdb, chain_name, best["cover"],
                            len(mut_positions[acc]),
                            meta.get(pdb, {}).get("resolution") or "",
                            f"offset={best_off};mapped_ok={n_ok};mapped_fail={n_fail};nomap={n_nomap}"])

    with open(RES / "structure_choice.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "pdb", "chain", "covered_positions",
                    "total_positions", "resolution", "status"])
        w.writerows(choice_rows)
    with open(RES / "structure_map.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "pdb", "chain", "uniprot_pos", "pdb_resnum",
                    "wt", "pdb_resname", "residue_match"])
        w.writerows(map_rows)

    seqs = fetch_sequences(accessions)
    with open(RES / "uniprot_sequences.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["uniprot", "length", "sequence"])
        for acc in accessions:
            s = seqs.get(acc, "")
            w.writerow([acc, len(s), s])

    n_prot = len(accessions)
    n_choice = sum(1 for r in choice_rows if r[1])
    n_match = sum(r[7] for r in map_rows)
    n_map = len(map_rows)
    summary = {
        "proteins_total": n_prot,
        "proteins_with_structure": n_choice,
        "proteins_without_structure": n_prot - n_choice,
        "pdb_downloaded": len(chosen_pdbs) - len(failed_download),
        "download_failed": failed_download,
        "mutation_positions_in_range": n_map,
        "residue_match": n_match,
        "residue_mismatch": n_map - n_match,
        "sequences_fetched": len(seqs),
    }
    (RES / "structure_build_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
