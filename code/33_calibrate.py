#!/usr/bin/env python3
"""protein-grouped cross-validated calibration.

Pipeline:
  * rows: dataset_v1 records whose position normalised (status ok) and whose
    mutation maps to a structure with a verified residue identity
  * aggregation per (uniprot, substitution, method, round(pH,2)): median ddG
  * base prediction per mutation: ThermoMPNN ddG (sign per G3), ESM-IF1 /
    ESM-2 scores mapped to ddG by a 1-D linear fit on the training folds
  * calibrator: Ridge(fit_intercept=False) on physics features that vanish for
    non-ionizable mutations at any pH; LightGBM as the nonlinear check
  * 5 folds by protein (fold = sha1(protein)[:8] % 5)

Output: results/cv_predictions.tsv (out-of-fold predictions for every base and
calibrator), results/calibration_summary.json
"""

import csv
import hashlib
import os
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

TOPIC = Path(__file__).resolve().parent.parent
PROC = TOPIC / "data" / "processed"
RES = TOPIC / "results"

IONIZABLE = set("DEKRHCY")
MODEL_PKA = {"D": 3.9, "E": 4.3, "C": 8.3, "Y": 10.1, "H": 6.5, "K": 10.5, "R": 12.5}
ACID = set("DECY")


def charge(aa, ph, pka):
    if aa in ACID:
        return -1.0 / (1.0 + 10.0 ** (pka - ph))
    if aa in "HKR":
        return 1.0 / (1.0 + 10.0 ** (ph - pka))
    return 0.0


def fold_of(uniprot):
    h = hashlib.sha1(uniprot.encode()).hexdigest()
    return int(h[:8], 16) % 5


def load_clusters():
    """Optional sensitivity analysis: fold by MMseqs2 30% cluster representative."""
    path = os.environ.get("CLUSTER_FILE")
    if not path:
        return {}
    out = {}
    for r in csv.DictReader(open(RES / path, encoding="utf-8"), delimiter="\t"):
        out[r["uniprot"].split(";")[0]] = r["cluster_rep"]
    return out


def load_physics():
    feat = {}
    for r in csv.DictReader(open(RES / os.environ.get("PKA_FILE", "physics_features.tsv"), encoding="utf-8"), delimiter="\t"):
        key = (r["uniprot"].split(";")[0], int(r["pdb_resnum"]))
        # Non-ionizable wild-type residues have an empty pka_3d but a valid RSA.
        # Parse the two fields separately so their burial is not silently lost.
        pka_raw = (r.get("pka_3d") or "").strip()
        rsa_raw = (r.get("rsa") or "").strip()
        try:
            pka_3d = float(pka_raw) if pka_raw else float("nan")
            rsa = float(rsa_raw) if rsa_raw else float("nan")
        except ValueError:
            continue
        if math.isnan(pka_3d) and math.isnan(rsa):
            continue
        feat[key] = (pka_3d, rsa)
    return feat


def load_structure_map():
    m = {}
    for r in csv.DictReader(open(RES / "structure_map.tsv", encoding="utf-8"), delimiter="\t"):
        if r["residue_match"] == "1":
            m[(r["uniprot"], int(r["uniprot_pos"]))] = (r["pdb"], r["chain"], int(r["pdb_resnum"]))
    return m


def load_positions():
    m = {}
    for r in csv.DictReader(open(RES / "position_map.tsv", encoding="utf-8"), delimiter="\t"):
        wanted = ("ok", "ambiguous") if os.environ.get("INCLUDE_AMBIG") else ("ok",)
        if r["status"] in wanted and r["uniprot_position"]:
            m[(r["uniprot"], r["source"], r["source_position"])] = int(r["uniprot_position"])
    return m


def load_base(name, col):
    d = {}
    p = RES / f"base_scores_{name}.tsv"
    if not p.exists():
        return d
    for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
        if r["status"] != "ok" or not r.get(col):
            continue
        d[(r["uniprot"].split(";")[0], int(r["uniprot_pos"]), r["wt"], r["mt"])] = float(r[col])
    return d


def build_rows():
    pos = load_positions()
    smap = load_structure_map()
    feats = load_physics()
    bases = {
        "thermompnn": load_base("thermompnn", "thermompnn_ddg"),
        "esm_if1": load_base("esm_if1", "esm_if1_score"),
        "esm2": load_base("esm2", "esm2_score"),
    }

    clusters = load_clusters()
    groups = defaultdict(list)
    for r in csv.DictReader(open(PROC / "dataset_v1.tsv", encoding="utf-8"), delimiter="\t"):
        raw_u = r["uniprot"]
        uni_label = raw_u.split(";")[0]
        up = pos.get((raw_u, r["source"], r["position"]))
        if up is None:
            up = pos.get((uni_label, r["source"], r["position"]))
        if up is None:
            continue
        sm_key = (raw_u, up) if (raw_u, up) in smap else (uni_label, up)
        if sm_key not in smap:
            continue
        pdb, chain, resnum = smap[sm_key]
        try:
            ddg = float(r["ddg_unified"])
            ph = float(r["ph"])
        except (TypeError, ValueError):
            continue
        # Physical key: collapse cross-database numbering aliases.
        key = (uni_label, pdb, chain, int(resnum), r["wt"], r["mt"],
               r["method"], round(ph, 2))
        groups[key].append((ddg, ph, r))

    rows = []
    for (uni, pdb, chain, resnum, wt, mt, method, ph), vals in groups.items():
        ddgs = [v[0] for v in vals]
        r0 = vals[0][2]
        up = pos.get((r0["uniprot"], r0["source"], r0["position"]))
        if up is None:
            up = pos.get((uni, r0["source"], r0["position"]))
        if up is None:
            continue
        pka_wt, rsa = feats.get((uni, resnum), (float("nan"), float("nan")))
        sub = f"{wt}{int(resnum)}{mt}"
        key = (uni, up, wt, mt)
        row = {
            "uniprot": uni, "substitution": sub, "method": method, "ph": ph,
            "y": float(np.median(ddgs)), "n": len(ddgs),
            "wt": wt, "mt": mt, "uniprot_pos": up, "pdb": pdb, "chain": chain,
            "pdb_resnum": resnum,
            "pka_wt": pka_wt, "rsa": rsa if not math.isnan(rsa) else 0.5,
            "ionizable": int(wt in IONIZABLE or mt in IONIZABLE),
            "fold": fold_of(clusters.get(uni, uni)) if clusters else fold_of(uni),
        }
        for name, d in bases.items():
            row[name] = d.get(key, float("nan"))
        rows.append(row)
    if os.environ.get("SHUFFLE_PHYS"):
        # null control: permute the site-specific physics (PROPKA pKa, RSA)
        # across mutations within each ionizable class, keeping pH, method and
        # the ionizable gate untouched. A gain that survives means the
        # calibrator is absorbing generic residual rather than pH physics.
        import numpy as _np
        rng = _np.random.default_rng(27)
        for flag in (0, 1):
            idx = [i for i, r in enumerate(rows) if r["ionizable"] == flag]
            if len(idx) < 2:
                continue
            vals = [(rows[i]["pka_wt"], rows[i]["rsa"]) for i in idx]
            perm = rng.permutation(len(vals))
            for j, i in enumerate(idx):
                rows[i]["pka_wt"], rows[i]["rsa"] = vals[perm[j]]
    return rows, bases


def physics_features(row, ph):
    wt, mt = row["wt"], row["mt"]
    ion = row["ionizable"]
    pka_w = row["pka_wt"]
    pka_m = MODEL_PKA.get(mt, pka_w) if mt in IONIZABLE else 0.0
    if math.isnan(pka_w):
        pka_w = MODEL_PKA.get(wt, 7.0)
    q_w = charge(wt, ph, pka_w)
    q_m = charge(mt, ph, pka_m) if mt in IONIZABLE else 0.0
    dq = q_m - q_w
    q_w7 = charge(wt, 7.0, pka_w)
    q_m7 = charge(mt, 7.0, pka_m) if mt in IONIZABLE else 0.0
    ddq = dq - (q_m7 - q_w7)
    rsa = row["rsa"]
    return np.array([
        ddq,
        abs(ddq),
        (1.0 - rsa) * ddq,
        ion * abs(ph - 7.0),
        ion * (ph - 7.0),
        ion * ddq * (ph - 7.0),
        ion * abs(pka_w - ph) / 10.0,
        ion * (abs(pka_m - ph) / 10.0 if mt in IONIZABLE else 0.0),
        ion * rsa,
        ion * (1.0 - rsa),
        ion * (row["method"] == "Thermal"),
        ion * (row["method"] == "GdnHCl"),
        ion * (row["method"] == "Urea"),
        ion * 1.0,
    ], dtype=float)


def fit_ridge(X, y, alpha):
    # Ridge WITHOUT intercept and with SCALE-ONLY normalisation: centring would
    # shift the zero point and break the structural promise that a mutation
    # with all-zero physics features (non-ionizable, any pH) gets exactly zero
    # correction.
    sd = X.std(axis=0)
    sd[sd == 0] = 1.0
    Z = X / sd
    A = Z.T @ Z + alpha * np.eye(Z.shape[1])
    w = np.linalg.solve(A, Z.T @ y)
    return (sd, w)


def apply_ridge(model, X):
    sd, w = model
    return (X / sd) @ w


def main():
    rows, bases = build_rows()
    print(f"rows after aggregation: {len(rows)}")
    present = [b for b in ("thermompnn", "esm_if1", "esm2")
               if any(not math.isnan(r[b]) for r in rows)]
    print("bases present:", present)

    out = []
    for base in present:
        usable = [r for r in rows if not math.isnan(r[base])]
        # 1-D mapping score -> ddG for ESM bases, fitted per fold
        for fold in range(5):
            tr = [r for r in usable if r["fold"] != fold]
            te = [r for r in usable if r["fold"] == fold]
            if not tr or not te:
                continue
            if base == "thermompnn":
                # ThermoMPNN outputs kcal/mol directly; only scale/offset if the
                # G3 sign check says so (done in code/34); here fit a linear map
                # on training folds as well to make bases comparable.
                pass
            s_tr = np.array([r[base] for r in tr])
            y_tr = np.array([r["y"] for r in tr])
            A = np.vstack([np.ones_like(s_tr), s_tr]).T
            coef, *_ = np.linalg.lstsq(A, y_tr, rcond=None)
            base_tr = coef[0] + coef[1] * s_tr
            base_te = coef[0] + coef[1] * np.array([r[base] for r in te])

            X_tr = np.vstack([physics_features(r, r["ph"]) for r in tr])
            X_te = np.vstack([physics_features(r, r["ph"]) for r in te])
            resid = y_tr - base_tr

            # inner CV for alpha
            best = (None, 1e9)
            for alpha in (0.01, 0.1, 1.0, 10.0, 100.0):
                preds = np.zeros_like(resid)
                for f2 in range(5):
                    idx_tr = np.array([r["fold"] != f2 for r in tr])
                    idx_va = ~idx_tr
                    if idx_va.sum() == 0:
                        continue
                    m = fit_ridge(X_tr[idx_tr], resid[idx_tr], alpha)
                    preds[idx_va] = apply_ridge(m, X_tr[idx_va])
                rmse = float(np.sqrt(np.mean((resid - preds) ** 2)))
                if rmse < best[1]:
                    best = (alpha, rmse)
            alpha = best[0]
            ridge = fit_ridge(X_tr, resid, alpha)

            # LightGBM on the same target
            try:
                import lightgbm as lgb
                gbm = lgb.LGBMRegressor(max_depth=4, min_child_samples=30,
                                        learning_rate=0.05, n_estimators=300,
                                        random_state=27, verbose=-1)
                gbm.fit(X_tr, resid)
                lgb_te = gbm.predict(X_te)
            except Exception:  # noqa: BLE001
                lgb_te = np.full(len(te), np.nan)

            for i, r in enumerate(te):
                out.append({
                    "base": base, "uniprot": r["uniprot"], "substitution": r["substitution"],
                    "pdb": r.get("pdb", ""), "chain": r.get("chain", ""),
                    "pdb_resnum": r.get("pdb_resnum", ""), "wt": r.get("wt", ""), "mt": r.get("mt", ""),
                    "method": r["method"], "ph": r["ph"], "fold": fold,
                    "y": r["y"], "ionizable": r["ionizable"],
                    "base_pred": float(base_te[i]),
                    "ridge": float(base_te[i] + apply_ridge(ridge, X_te[i:i + 1])[0]),
                    "lightgbm": float(base_te[i] + lgb_te[i]) if not np.isnan(lgb_te[i]) else float("nan"),
                })

    keys = ["base", "uniprot", "substitution", "pdb", "chain", "pdb_resnum", "wt", "mt",
            "method", "ph", "fold", "y", "ionizable", "base_pred", "ridge", "lightgbm"]
    out_name = os.environ.get("CV_OUT", "cv_predictions_s4.tsv" if os.environ.get("INCLUDE_AMBIG") else "cv_predictions.tsv")
    with open(RES / out_name, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
        w.writeheader()
        for r in out:
            w.writerow(r)

    summary = {"rows": len(rows), "bases": present, "predictions": len(out)}
    (RES / "calibration_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
