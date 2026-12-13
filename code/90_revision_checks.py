#!/usr/bin/env python3
"""Additional robustness checks using the deposited benchmark tables.

Computes, using existing deposited data only:
  * within-condition SD after collapsing exact cross-database mirrors
  * neutral-ionizable calibration effect
  * empirical oracle upper bound for extreme-pH ranking
  * ionizable-only cross-pH slope correlations (pair and mutation weighted)
  * a Ridge ablation using only the six features that are exactly zero at pH 7
  * paired FoldX-vs-calibrator slope difference with protein-cluster CI
  * fine pH-bin calibration effects
"""
import csv, importlib.util, json, math, os, re
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
PROC = TOPIC / "data" / "processed"
RNG = np.random.default_rng(27)


def load_cal():
    spec = importlib.util.spec_from_file_location("cal33", TOPIC / "code" / "33_calibrate.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_tsv(p):
    return list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))


def corr(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    if m.sum() < 3 or a[m].std() == 0 or b[m].std() == 0:
        return float("nan")
    return float(np.corrcoef(a[m], b[m])[0, 1])


def rmse(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    return float(np.sqrt(np.mean((a[m] - b[m]) ** 2)))


def boot_stat(rows, stat, key=lambda r: r["uniprot"], n=2000, seed=27):
    rng = np.random.default_rng(seed)
    groups = defaultdict(list)
    for r in rows:
        groups[key(r)].append(r)
    keys = sorted(groups)
    vals = []
    for _ in range(n):
        pick = rng.choice(len(keys), size=len(keys), replace=True)
        sample = []
        for i in pick:
            sample.extend(groups[keys[i]])
        v = stat(sample)
        if v is not None and np.isfinite(v):
            vals.append(float(v))
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))] if vals else [float("nan")] * 2


def _norm_pub(pub):
    s = (pub or "").strip().lower()
    if not s or s in {"na", "nan", "none", "null", "-"}:
        return ""
    m = re.search(r"(?:pmid[:\s]*)?(\d{6,9})\b", s)
    if m and "10." not in s:
        return f"pmid:{m.group(1)}"
    return re.sub(r"\s+", "", s)


def load_preds():
    out = defaultdict(list)
    for r in read_tsv(RES / "cv_predictions.tsv"):
        try:
            out[r["base"]].append({
                "uniprot": r["uniprot"], "sub": r["substitution"], "method": r["method"],
                "ph": float(r["ph"]), "fold": int(r["fold"]), "y": float(r["y"]),
                "ion": int(r["ionizable"]), "base": float(r["base_pred"]), "ridge": float(r["ridge"]),
            })
        except (TypeError, ValueError):
            pass
    return out


def noise_dedup():
    pos = {}
    for r in read_tsv(RES / "position_map.tsv"):
        if r["status"] == "ok" and r["uniprot_position"]:
            pos[(r["uniprot"], r["source"], r["source_position"])] = int(r["uniprot_position"])
    reps = defaultdict(list)
    for r in read_tsv(PROC / "dataset_v1.tsv"):
        up = pos.get((r["uniprot"], r["source"], r["position"]))
        if up is None:
            continue
        try:
            d = float(r["ddg_unified"]); ph = round(float(r["ph"]), 2)
        except (TypeError, ValueError):
            continue
        uni = r["uniprot"].split(";")[0]
        reps[(uni, up, r["wt"], r["mt"], r["method"], ph)].append((_norm_pub(r.get("publication", "")), d))

    def dedup_bucket(vals):
        named = {(p, round(d, 2)): d for p, d in vals if p}
        named_vals = {round(d, 2) for _, d in named.items()}
        out_vals = list(named.values())
        seen_anon = set()
        for p, d in vals:
            if not p:
                rd = round(d, 2)
                if rd not in named_vals and rd not in seen_anon:
                    seen_anon.add(rd)
                    out_vals.append(d)
        return out_vals

    sds, cond_med = [], {}
    for k, v in reps.items():
        uv = dedup_bucket(v)
        if len(uv) >= 2:
            sds.append(float(np.std(uv, ddof=1)))
        if uv:
            cond_med[k] = float(np.median(uv))

    by_mut = defaultdict(list)
    for (u, up, wt, mt, m, ph) in cond_med:
        by_mut[(u, up, wt, mt, m)].append(ph)
    spreads = []
    for (u, up, wt, mt, m), phs in by_mut.items():
        if len(phs) >= 2:
            phs = sorted(phs)
            spreads.append(abs(cond_med[(u, up, wt, mt, m, phs[-1])] - cond_med[(u, up, wt, mt, m, phs[0])]))

    med_sd = float(np.median(sds)); med_sp = float(np.median(spreads))
    return {
        "conditions_with_independent_replicates": len(sds),
        "median_within_condition_sd": med_sd,
        "iqr_within_condition_sd": [float(np.percentile(sds, 25)), float(np.percentile(sds, 75))],
        "fraction_zero_sd": float(np.mean(np.array(sds) == 0)),
        "mutations_with_span": len(spreads),
        "median_abs_between_ph_change": med_sp,
        "iqr_abs_between_ph_change": [float(np.percentile(spreads, 25)),
                                      float(np.percentile(spreads, 75))],
        "ratio_change_to_noise": float(med_sp / med_sd),
        "two_point_noise": float(np.sqrt(2) * med_sd),
    }


def neutral_ionizable(preds):
    out = {}
    for base, rows in preds.items():
        rs = [r for r in rows if r["ion"] == 1 and 6.5 <= r["ph"] <= 7.5]
        if len(rs) < 10:
            continue
        y = [r["y"] for r in rs]; b = [r["base"] for r in rs]; g = [r["ridge"] for r in rs]
        out[base] = {
            "n": len(rs), "r_base": corr(y, b), "r_ridge": corr(y, g),
            "delta_r": corr(y, g) - corr(y, b), "rmse_base": rmse(y, b), "rmse_ridge": rmse(y, g),
        }
    return out


def oracle(preds):
    out = {}
    for base, rows in preds.items():
        groups = defaultdict(list)
        for r in rows:
            groups[(r["uniprot"], r["sub"], r["method"])].append(r)
        recs = []
        for key, g in groups.items():
            neu = [r for r in g if 6.5 <= r["ph"] <= 7.5]
            ext = [r for r in g if r["ion"] == 1 and (r["ph"] < 5.5 or r["ph"] > 7.5)]
            if not neu:
                continue
            y0 = float(np.median([r["y"] for r in neu]))
            for r in ext:
                recs.append({"uniprot": r["uniprot"], "y": r["y"], "base": r["base"],
                             "oracle": r["base"] + (r["y"] - y0)})
        if len(recs) < 10:
            continue
        y = [r["y"] for r in recs]; b = [r["base"] for r in recs]; o = [r["oracle"] for r in recs]
        d = corr(y, o) - corr(y, b)
        out[base] = {"n": len(recs), "r_base": corr(y, b), "r_oracle": corr(y, o),
                     "delta_r": d, "delta_r_ci": boot_stat(recs, lambda s: corr([r["y"] for r in s], [r["oracle"] for r in s]) - corr([r["y"] for r in s], [r["base"] for r in s]))}
        wo = [r for r in recs if r["uniprot"] != "P00644"]
        if len(wo) > 10:
            y = [r["y"] for r in wo]; b = [r["base"] for r in wo]; o = [r["oracle"] for r in wo]
            out[base]["n_without_SNase"] = len(wo)
            out[base]["delta_r_without_SNase"] = corr(y, o) - corr(y, b)
    return out


def pair_rho(preds):
    pairs = read_tsv(PROC / "cross_ph_pairs_v1.tsv")
    out = {}
    for base, rows in preds.items():
        curve = {}
        for r in rows:
            curve[(r["uniprot"], r["sub"], r["method"], round(r["ph"], 2))] = r
        recs = []
        for p in pairs:
            try:
                dph = float(p["ph_high"]) - float(p["ph_low"])
            except ValueError:
                continue
            if not (1.5 <= dph <= 4.0):
                continue
            lo = curve.get((p["uniprot"], p["substitution"], p["method"], round(float(p["ph_low"]), 2)))
            hi = curve.get((p["uniprot"], p["substitution"], p["method"], round(float(p["ph_high"]), 2)))
            if lo is None or hi is None:
                continue
            recs.append({"uniprot": p["uniprot"], "sub": p["substitution"], "ion": lo["ion"],
                         "be": (float(p["ddg_at_ph_high"]) - float(p["ddg_at_ph_low"])) / dph,
                         "bp": (hi["ridge"] - lo["ridge"]) / dph})
        def rho(rs):
            if len(rs) < 10:
                return float("nan")
            return float(spearmanr([r["be"] for r in rs], [r["bp"] for r in rs])[0])
        ion = [r for r in recs if r["ion"] == 1]
        per_mut = defaultdict(lambda: {"e": [], "p": []})
        for r in ion:
            per_mut[(r["uniprot"], r["sub"])]["e"].append(r["be"])
            per_mut[(r["uniprot"], r["sub"])]["p"].append(r["bp"])
        def mw_stat(rs):
            pm = defaultdict(lambda: {"e": [], "p": []})
            for r in rs:
                pm[(r["uniprot"], r["sub"])]["e"].append(r["be"])
                pm[(r["uniprot"], r["sub"])]["p"].append(r["bp"])
            if len(pm) <= 10:
                return float("nan")
            return float(spearmanr([np.mean(v["e"]) for v in pm.values()], [np.mean(v["p"]) for v in pm.values()])[0])
        mw = mw_stat(ion)
        out[base] = {"n_all_pairs": len(recs), "n_ionizable_pairs": len(ion),
                     "rho_all": rho(recs), "rho_ionizable": rho(ion),
                     "rho_ionizable_ci": boot_stat(ion, rho),
                     "n_ionizable_mutations": len(per_mut), "rho_ionizable_mutation_weighted": mw,
                     "rho_ionizable_mutation_weighted_ci": boot_stat(ion, mw_stat)}
    return out


def ph7zero_ablation():
    mod = load_cal()
    rows, bases_present = mod.build_rows()
    orig = mod.physics_features
    out = {}
    for base in [b for b in ("thermompnn", "esm_if1", "esm2") if b in bases_present]:
        usable = [r for r in rows if not math.isnan(r[base])]
        preds = []
        for fold in range(5):
            tr = [r for r in usable if r["fold"] != fold]
            te = [r for r in usable if r["fold"] == fold]
            if not tr or not te:
                continue
            s_tr = np.array([r[base] for r in tr]); y_tr = np.array([r["y"] for r in tr])
            A = np.vstack([np.ones_like(s_tr), s_tr]).T
            coef, *_ = np.linalg.lstsq(A, y_tr, rcond=None)
            base_tr = coef[0] + coef[1] * s_tr
            base_te = coef[0] + coef[1] * np.array([r[base] for r in te])
            X_tr = np.vstack([orig(r, r["ph"])[:6] for r in tr])
            X_te = np.vstack([orig(r, r["ph"])[:6] for r in te])
            resid = y_tr - base_tr
            best = (None, 1e9)
            for alpha in (0.01, 0.1, 1.0, 10.0, 100.0):
                pp = np.zeros_like(resid)
                for f2 in range(5):
                    idx_tr = np.array([r["fold"] != f2 for r in tr]); idx_va = ~idx_tr
                    if idx_va.sum() == 0:
                        continue
                    m = mod.fit_ridge(X_tr[idx_tr], resid[idx_tr], alpha)
                    pp[idx_va] = mod.apply_ridge(m, X_tr[idx_va])
                e = float(np.sqrt(np.mean((resid - pp) ** 2)))
                if e < best[1]:
                    best = (alpha, e)
            m = mod.fit_ridge(X_tr, resid, best[0])
            corr_te = mod.apply_ridge(m, X_te)
            for r, bte, cte in zip(te, base_te, corr_te):
                preds.append({"uniprot": r["uniprot"], "y": r["y"], "ph": r["ph"],
                              "ion": r["ionizable"], "base": bte, "ridge": float(bte + cte)})
        ext = [r for r in preds if r["ion"] == 1 and (r["ph"] < 5.5 or r["ph"] > 7.5)]
        y = [r["y"] for r in ext]; b = [r["base"] for r in ext]; g = [r["ridge"] for r in ext]
        out[base] = {"n": len(ext), "r_base": corr(y, b), "r_ridge": corr(y, g),
                     "delta_r": corr(y, g) - corr(y, b)}
    return out


def foldx_delta():
    fx = {}
    for r in read_tsv(RES / "foldx_raw_physical.tsv"):
        if r["status"] == "ok" and r["ddg"]:
            fx[(r["uniprot"], r["substitution"], round(float(r["ph"]), 2))] = float(r["ddg"])
    preds = load_preds()["thermompnn"]
    curve = {(r["uniprot"], r["sub"], r["method"], round(r["ph"], 2)): r for r in preds}
    recs = []
    for p in read_tsv(PROC / "cross_ph_pairs_v1.tsv"):
        dph = float(p["ph_high"]) - float(p["ph_low"])
        if not (1.5 <= dph <= 4.0):
            continue
        lo = curve.get((p["uniprot"], p["substitution"], p["method"], round(float(p["ph_low"]), 2)))
        hi = curve.get((p["uniprot"], p["substitution"], p["method"], round(float(p["ph_high"]), 2)))
        fl = fx.get((p["uniprot"], p["substitution"], round(float(p["ph_low"]), 2)))
        fh = fx.get((p["uniprot"], p["substitution"], round(float(p["ph_high"]), 2)))
        if lo is None or hi is None or fl is None or fh is None:
            continue
        recs.append({"uniprot": p["uniprot"],
                     "be": (float(p["ddg_at_ph_high"]) - float(p["ddg_at_ph_low"])) / dph,
                     "bf": (fh - fl) / dph,
                     "bc": (hi["ridge"] - lo["ridge"]) / dph})
    def stat(rs):
        if len(rs) < 10:
            return float("nan")
        rf = spearmanr([r["be"] for r in rs], [r["bf"] for r in rs])[0]
        rc = spearmanr([r["be"] for r in rs], [r["bc"] for r in rs])[0]
        return float(rf - rc)
    return {"n": len(recs), "rho_foldx": float(spearmanr([r["be"] for r in recs], [r["bf"] for r in recs])[0]),
            "rho_calib": float(spearmanr([r["be"] for r in recs], [r["bc"] for r in recs])[0]),
            "delta_rho": stat(recs), "delta_rho_ci": boot_stat(recs, stat)}


def ph_bins(preds):
    out = {}
    bins = [("pH < 4.0", lambda p: p < 4.0), ("4.0 <= pH < 5.5", lambda p: 4.0 <= p < 5.5),
            ("7.5 < pH <= 8.5", lambda p: 7.5 < p <= 8.5), ("pH > 8.5", lambda p: p > 8.5)]
    for base, rows in preds.items():
        out[base] = {}
        for name, f in bins:
            rs = [r for r in rows if r["ion"] == 1 and f(r["ph"])]
            y = [r["y"] for r in rs]; b = [r["base"] for r in rs]; g = [r["ridge"] for r in rs]
            out[base][name] = {"n": len(rs), "delta_r": corr(y, g) - corr(y, b)}
    return out


def main():
    preds = load_preds()
    out = {
        "noise_dedup": noise_dedup(),
        "neutral_ionizable": neutral_ionizable(preds),
        "oracle": oracle(preds),
        "pair_rho_ionizable": pair_rho(preds),
        "ph7zero_ablation": ph7zero_ablation(),
        "foldx_delta_rho": foldx_delta(),
        "ph_bins": ph_bins(preds),
    }
    (RES / "revision_checks.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
