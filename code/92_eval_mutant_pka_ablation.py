#!/usr/bin/env python3
"""mutant-state pKa ablation (three model variants).

Variant 0  WT-only PROPKA3 + model-compound pKa(mt) + WT RSA   (current model)
Variant 1  replace pKa(mt) with PROPKA3 on the FoldX pH-7 mutant model
Variant 2  Variant 1 + replace the site RSA with the mutant-residue RSA

All variants keep the 14-feature Ridge without intercept, scale-only
normalisation, the same protein-grouped 5 folds and the same 1-D base mapping.
The paired-difference model is retrained for each variant with the same folds.

Outputs
  results/cv_predictions_arm1.tsv, cv_predictions_arm2.tsv
  results/mutant_pka_ablation.json      H1/H3/neutral/within/paired-difference by variant
  results/mutant_pka_ablation_check.json  Variant-0 reproduction check
"""

import csv
import importlib.util
import json
import math
import os
import shutil
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
CAL = TOPIC / "code" / "33_calibrate.py"
FEAT = RES / "mutant_propka_features.tsv"
BASES = ("thermompnn", "esm_if1", "esm2")


def load_mod(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_mutant_features():
    out = {}
    if not FEAT.exists():
        return out
    for r in csv.DictReader(open(FEAT, encoding="utf-8"), delimiter="\t"):
        if r["status"] != "ok":
            continue
        try:
            out[(r["uniprot"], int(r["pdb_resnum"]), r["wt"], r["mt"])] = (
                float(r["pka_mt"]), float(r["rsa_mt"]), r["pdb"])
        except (TypeError, ValueError):
            continue
    return out


def attach(cal, rows, feats, arm):
    for r in rows:
        r["pka_mt_mut"] = None
        r["rsa_mt"] = None
        r["mut_feature"] = 0
        if r["mt"] not in cal.IONIZABLE:
            continue
        f = feats.get((r["uniprot"], int(r["pdb_resnum"]), r["wt"], r["mt"]))
        if not f:
            continue
        r["pka_mt_mut"] = f[0]
        r["rsa_mt"] = f[1]
        r["mut_feature"] = 1


def make_physics(cal, arm):
    """Copy of cal.physics_features with the two mutant overrides."""
    IONIZABLE = cal.IONIZABLE
    MODEL_PKA = cal.MODEL_PKA
    ACID = cal.ACID

    def charge(aa, ph, pka):
        if aa in ACID:
            return -1.0 / (1.0 + 10.0 ** (pka - ph))
        if aa in "HKR":
            return 1.0 / (1.0 + 10.0 ** (ph - pka))
        return 0.0

    def features(row, ph):
        wt, mt = row["wt"], row["mt"]
        ion = row["ionizable"]
        pka_w = row["pka_wt"]
        if mt in IONIZABLE and row.get("pka_mt_mut") is not None:
            pka_m = row["pka_mt_mut"]
        else:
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
        if arm == 2 and mt in IONIZABLE and row.get("rsa_mt") is not None:
            rsa = row["rsa_mt"]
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
    return features


def run_arm(arm, feats):
    cal = load_mod(f"cal_arm{arm}", CAL)
    orig_build = cal.build_rows

    def build():
        rows, bases = orig_build()
        attach(cal, rows, feats, arm)
        n = sum(1 for r in rows if r.get("mut_feature"))
        print(f"arm {arm}: rows with mutant feature {n}/{len(rows)}", flush=True)
        return rows, bases

    cal.build_rows = build
    if arm:
        cal.physics_features = make_physics(cal, arm)
    cv = RES / f"cv_predictions_arm{arm}.tsv"
    os.environ["CV_OUT"] = cv.name
    old = RES / "calibration_summary.json"
    backup = RES / "calibration_summary.arm0.json"
    if old.exists() and not backup.exists():
        shutil.copy2(old, backup)
    cal.main()
    if old.exists():
        shutil.copy2(old, RES / f"calibration_summary_arm{arm}.json")
    return cv


def load_preds(path):
    rows = []
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        try:
            rows.append({
                "base": r["base"], "uniprot": r["uniprot"],
                "substitution": r["substitution"], "method": r["method"],
                "ph": float(r["ph"]), "fold": int(r["fold"]), "y": float(r["y"]),
                "ion": int(r["ionizable"]), "base_pred": float(r["base_pred"]),
                "ridge": float(r["ridge"]),
                "lightgbm": float(r["lightgbm"]) if r["lightgbm"] not in ("", "nan") else float("nan"),
            })
        except (TypeError, ValueError):
            continue
    return rows


def corr(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 3 or a[m].std() == 0 or b[m].std() == 0:
        return float("nan")
    return float(np.corrcoef(a[m], b[m])[0, 1])


def h3_simple(preds, pairs, base):
    """Cross-pH slope ρ without the 5,000-fold permutation null.

    The permutation null is already reported for the frozen model in
    results/endpoints.json; for the arm comparison only the point estimate,
    the protein-cluster CI and the without-SNase estimate are needed.
    """
    curve = {}
    for r in preds:
        if r["base"] == base:
            curve[(r["uniprot"], r["substitution"], r["method"],
                   round(r["ph"], 2))] = r
    recs = []
    for p in pairs:
        dph = p["ph_high"] - p["ph_low"]
        if not (1.5 <= dph <= 4.0):
            continue
        lo = curve.get((p["uniprot"], p["substitution"], p["method"],
                        round(p["ph_low"], 2)))
        hi = curve.get((p["uniprot"], p["substitution"], p["method"],
                        round(p["ph_high"], 2)))
        if lo is None or hi is None:
            continue
        recs.append({
            "uniprot": p["uniprot"], "substitution": p["substitution"],
            "ion": lo.get("ion", 0),
            "be": (p["ddg_high"] - p["ddg_low"]) / dph,
            "bp": (hi["ridge"] - lo["ridge"]) / dph,
        })
    def rho(rs):
        if len(rs) < 10:
            return float("nan")
        return float(spearmanr([r["be"] for r in rs], [r["bp"] for r in rs])[0])
    def clean(v):
        return None if v is None or not np.isfinite(v) else float(v)
    out = {"n_pairs": len(recs), "rho_ridge": clean(rho(recs))}
    # protein-cluster bootstrap
    rng = np.random.default_rng(27)
    groups = defaultdict(list)
    for r in recs:
        groups[r["uniprot"]].append(r)
    keys = list(groups)
    vals = []
    for _ in range(1000):
        sample = []
        for i in rng.choice(len(keys), size=len(keys), replace=True):
            sample.extend(groups[keys[i]])
        v = rho(sample)
        if np.isfinite(v):
            vals.append(v)
    out["rho_ridge_ci"] = ([float(np.percentile(vals, 2.5)),
                            float(np.percentile(vals, 97.5))] if vals else None)
    no = [r for r in recs if r["uniprot"] != "P00644"]
    out["n_without_P00644"] = len(no)
    out["rho_without_P00644"] = clean(rho(no))
    ion = [r for r in recs if r["ion"] == 1]
    out["n_ionizable_pairs"] = len(ion)
    out["rho_ionizable"] = clean(rho(ion))
    out["n_ionizable_without_P00644"] = sum(1 for r in ion
                                            if r["uniprot"] != "P00644")
    out["rho_ionizable_without_P00644"] = clean(
        rho([r for r in ion if r["uniprot"] != "P00644"]))
    per = defaultdict(lambda: {"e": [], "p": []})
    for r in recs:
        per[(r["uniprot"], r["substitution"])]["e"].append(r["be"])
        per[(r["uniprot"], r["substitution"])]["p"].append(r["bp"])
    out["rho_mutation_weighted"] = (
        float(spearmanr([np.mean(v["e"]) for v in per.values()],
                        [np.mean(v["p"]) for v in per.values()])[0])
        if len(per) > 10 else float("nan"))
    return out


def within(preds, base, without_snase=False):
    groups = defaultdict(list)
    for r in preds:
        if r["base"] != base:
            continue
        if without_snase and r["uniprot"] == "P00644":
            continue
        groups[(r["uniprot"], r["substitution"], r["method"])].append(r)
    Y, P = [], []
    for v in groups.values():
        if len(v) < 2:
            continue
        ys = np.array([r["y"] for r in v])
        ps = np.array([r["ridge"] for r in v])
        sel = [i for i, r in enumerate(v)
               if r["ion"] == 1 and (r["ph"] < 5.5 or r["ph"] > 7.5)]
        for i in sel:
            Y.append(ys[i] - ys.mean())
            P.append(ps[i] - ps.mean())
    return {"n_obs": len(Y), "r": corr(Y, P)}


def probe(cal, arm, feats, without_snase=False, lopo=False):
    orig_build = cal.build_rows
    rows, _ = orig_build()
    attach(cal, rows, feats, arm)
    if arm:
        cal.physics_features = make_physics(cal, arm)
    groups = defaultdict(list)
    for r in rows:
        if r["ionizable"] == 1:
            groups[(r["uniprot"], r["substitution"], r["method"])].append(r)
    pairs = []
    for key, v in groups.items():
        v = sorted(v, key=lambda r: r["ph"])
        for i in range(len(v)):
            for j in range(i + 1, len(v)):
                dph = v[j]["ph"] - v[i]["ph"]
                if not (1.5 <= dph <= 4.0):
                    continue
                xi = cal.physics_features(v[i], v[i]["ph"])
                xj = cal.physics_features(v[j], v[j]["ph"])
                pairs.append({"uniprot": v[i]["uniprot"], "fold": v[i]["fold"],
                              "dx": xj - xi, "dy": v[j]["y"] - v[i]["y"], "dph": dph})
    def fit(X, y, alpha=1.0):
        sd = X.std(axis=0)
        sd[sd == 0] = 1.0
        Z = X / sd
        A = Z.T @ Z + alpha * np.eye(Z.shape[1])
        w = np.linalg.solve(A, Z.T @ y)
        return sd, w

    def predict(train, test):
        Xtr = np.vstack([p["dx"] for p in train])
        ytr = np.array([p["dy"] for p in train])
        sd, w = fit(Xtr, ytr)
        return np.array([((p["dx"] / sd) @ w) / p["dph"] for p in test])

    if lopo:
        obs, pred = [], []
        for u in sorted({p["uniprot"] for p in pairs}):
            train = [p for p in pairs if p["uniprot"] != u]
            test = [p for p in pairs if p["uniprot"] == u
                    and (not without_snase or p["uniprot"] != "P00644")]
            if not train or not test:
                continue
            pred.extend(predict(train, test))
            obs.extend([p["dy"] / p["dph"] for p in test])
    else:
        obs, pred = [], []
        for f in range(5):
            train = [p for p in pairs if p["fold"] != f]
            test = [p for p in pairs if p["fold"] == f
                    and (not without_snase or p["uniprot"] != "P00644")]
            if not train or not test:
                continue
            pred.extend(predict(train, test))
            obs.extend([p["dy"] / p["dph"] for p in test])
    obs, pred = np.array(obs), np.array(pred)
    rho = float(spearmanr(obs, pred)[0]) if len(obs) > 10 else float("nan")
    return {"n": len(obs), "rho": rho}


def load_matched_sets():
    """FoldX- and GeoDDG-covered record keys (same set as 82_foldx_matched.py)."""
    fx = {}
    for r in csv.DictReader(open(RES / "foldx_raw_physical.tsv", encoding="utf-8"), delimiter="\t"):
        if r["status"] == "ok" and r["ddg"]:
            fx[(r["uniprot"], r["substitution"], round(float(r["ph"]), 2))] = float(r["ddg"])
    ge = set()
    p = RES / "geoddg_predictions.tsv"
    if p.exists():
        for r in csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"):
            if r["status"] == "ok" and r["ph"]:
                ge.add((r["uniprot"], r["substitution"], round(float(r["ph"]), 2)))
    return fx, ge


def within_matched(preds, base, fx, ge):
    """Extreme-only demeaned r on the FoldX/GeoDDG-matched subset (n = 298)."""
    groups = defaultdict(list)
    for r in preds:
        if r["base"] != base or r["ion"] != 1:
            continue
        if not (r["ph"] < 5.5 or r["ph"] > 7.5):
            continue
        k = (r["uniprot"], r["substitution"])
        ph = round(r["ph"], 2)
        if (k[0], k[1], ph) not in fx or (k[0], k[1], 7.0) not in fx:
            continue
        if ge and not ((k[0], k[1], ph) in ge and (k[0], k[1], 7.0) in ge):
            continue
        groups[(r["uniprot"], r["substitution"], r["method"])].append(r)
    Y, P = [], []
    for v in groups.values():
        if len(v) < 2:
            continue
        ys = np.array([r["y"] for r in v])
        ps = np.array([r["ridge"] for r in v])
        Y.extend(ys - ys.mean())
        P.extend(ps - ps.mean())
    return {"n_obs": len(Y), "n_groups": len(groups), "r": corr(Y, P)}


def eval_cv(path):
    ep = load_mod("ep34", TOPIC / "code" / "34_endpoints.py")
    preds = load_preds(path)
    h1 = ep.h1_h2(preds)
    pairs = ep.load_pairs()
    fx, ge = load_matched_sets()
    out = {"h1": {}, "h3": {}, "neutral_ionizable": {}, "within": {}, "within_matched": {}}
    for base in BASES:
        for key in (f"{base}|extreme_ionizable", f"{base}|neutral_nonionizable"):
            if key in h1:
                out["h1"][key] = h1[key]
        rs = [r for r in preds if r["base"] == base and r["ion"] == 1
              and 6.5 <= r["ph"] <= 7.5]
        if len(rs) >= 20:
            y = [r["y"] for r in rs]
            out["neutral_ionizable"][base] = {
                "n": len(rs),
                "delta_r": corr(y, [r["ridge"] for r in rs]) - corr(y, [r["base_pred"] for r in rs]),
            }
        out["within"][base] = {
            "full": within(preds, base),
            "without_snase": within(preds, base, True),
        }
        out["within_matched"][base] = within_matched(preds, base, fx, ge)
        h3 = h3_simple(preds, pairs, base)
        out["h3"][base] = {
            "n_pairs": h3.get("n_pairs"),
            "rho_ridge": h3.get("rho_ridge"),
            "rho_ridge_ci": h3.get("rho_ridge_ci"),
            "rho_without_P00644": h3.get("rho_without_P00644"),
            "n_without_P00644": h3.get("n_without_P00644"),
            "n_ionizable_pairs": h3.get("n_ionizable_pairs"),
            "rho_ionizable": h3.get("rho_ionizable"),
            "n_ionizable_without_P00644": h3.get("n_ionizable_without_P00644"),
            "rho_ionizable_without_P00644": h3.get("rho_ionizable_without_P00644"),
            "rho_mutation_weighted": h3.get("rho_mutation_weighted"),
        }
    return out


def main():
    feats = load_mutant_features()
    print(f"mutant features: {len(feats)}", flush=True)
    arms = {}
    for arm in (0, 1, 2):
        cv = run_arm(arm, feats)
        arms[arm] = {"cv": str(cv), "eval": eval_cv(cv)}
        print(f"arm {arm} evaluated", flush=True)

    # paired-difference model per variant (main calibration rows are rebuilt per variant).
    for arm in (0, 1, 2):
        cal = load_mod(f"cal_probe{arm}", CAL)
        arms[arm]["probe"] = {
            "cv": probe(cal, arm, feats),
            "without_snase": probe(cal, arm, feats, without_snase=True),
            "lopo": probe(cal, arm, feats, lopo=True),
        }
        print(f"arm {arm} probe done", flush=True)

    # Variant-0 reproduction: Δr must equal the frozen manuscript value.
    a0 = arms[0]["eval"]["h1"].get("thermompnn|extreme_ionizable", {})
    frozen = None
    try:
        ej = json.loads((RES / "endpoints.json").read_text(encoding="utf-8"))
        frozen = ej["h1_h2"]["thermompnn|extreme_ionizable"]["dr_ridge"]
    except Exception:  # noqa: BLE001
        pass
    check = {
        "arm0_delta_r": a0.get("dr_ridge"),
        "frozen_delta_r": frozen,
        "abs_diff": (abs((a0.get("dr_ridge") or 0.0) - frozen)
                     if frozen is not None else None),
        "reproduced_to_1e_6": (abs((a0.get("dr_ridge") or 0.0) - frozen) < 1e-6
                               if frozen is not None else None),
        "arm0_n": a0.get("n"),
    }
    # Leave the canonical summary describing the Variant-0 (unmodified) model.
    arm0_summary = RES / "calibration_summary_arm0.json"
    if arm0_summary.exists():
        shutil.copy2(arm0_summary, RES / "calibration_summary.json")

    out = {
        "mutant_features": len(feats),
        "arms": {str(k): v for k, v in arms.items()},
        "arm0_reproduction": check,
    }
    (RES / "mutant_pka_ablation.json").write_text(json.dumps(out, indent=2),
                                                 encoding="utf-8")
    (RES / "mutant_pka_ablation_check.json").write_text(json.dumps(check, indent=2),
                                                       encoding="utf-8")
    print(json.dumps(check, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
