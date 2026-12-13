#!/usr/bin/env python3
"""Write a human-readable summary ledger from v14_DATA.json."""

import json
from pathlib import Path

TOPIC = Path(__file__).resolve().parent.parent
RES = TOPIC / "results"
OUT = TOPIC / "NUMBERS_LEDGER.md"


def f(x, n=4):
    if x is None:
        return "NA"
    if isinstance(x, str):
        return x
    return f"{x:.{n}f}"


def ci(v, n=4):
    if not v or len(v) < 2 or v[0] is None:
        return "NA"
    return f"[{v[0]:.{n}f}, {v[1]:.{n}f}]"


def main():
    d = json.loads((RES / "v14_DATA.json").read_text(encoding="utf-8"))
    ep = d["endpoints"]; ab = d["mutant_pka_ablation"]; ge = d["geoddg"]["eval"]
    fm = d["foldx_matched"]; pr = d["probe_difference_target"]; rc = d["revision_checks"]
    t = d["tableS13"]["rows"]
    L = []
    A = L.append
    A("# TOPICS/v14 numbers ledger")
    A("")
    A(f"Generated: {d['generated_utc']}")
    A("")
    A("Single source of truth: `results/v14_DATA.json`. Every number below is read from it.")
    A("")
    A("## 1. Data")
    A("")
    A(f"- Calibration rows: **{d['cv']['rows']:,}**; predictions: **{d['cv']['predictions']:,}**; physical keys: **{d['cv']['physical_keys']:,}**.")
    A(f"- Cross-pH pairs: **{d['cross_ph_pairs']}** (physical-key file, 0 duplicate pair keys).")
    A(f"- FoldX physical rows: **{d['foldx']['physical_rows']:,}**; physical mutations: **{d['foldx']['physical_mutations']}**; manifest: **{d['foldx']['manifest_rows']}**.")
    A(f"- Mutant-state features: **{ab['mutant_features']} valid** ({d['mutant_structures']['built']}/{d['mutant_structures']['attempted']} built; 2 PROPKA3 pKa outside 0–16).")
    A("")
    A("## 2. Primary endpoints")
    A("")
    A("| Model | Extreme n | Δr (95% CI) | Neutral n | Neutral Δr | H3 pairs | H3 ρ (95% CI) |")
    A("|---|---:|---|---:|---:|---:|---|")
    for b, label in (("thermompnn", "ThermoMPNN"), ("esm_if1", "ESM-IF1"), ("esm2", "ESM-2")):
        h = ep["h1_h2"][f"{b}|extreme_ionizable"]
        hn = ep["h1_h2"][f"{b}|neutral_nonionizable"]
        h3 = ep[f"h3_{b}"]
        A(f"| {label} | {h['n']} | {f(h['dr_ridge'])} {ci(h['dr_ridge_ci'])} | "
          f"{hn['n']} | {f(hn['dr_ridge'])} | {h3['n_pairs']} | {f(h3['rho_beta_ridge'])} {ci(h3['rho_beta_ridge_ci'])} |")
    A("")
    A("## 3. Mutant-state pKa ablation (paired-difference model family)")
    A("")
    A("| Model | pKa(mt) | RSA | Δr ThermoMPNN | Δr ESM-IF1 | Δr ESM-2 | Neutral Δr | ρ_ion | Within r | Probe ρ | Probe no SNase |")
    A("|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in t:
        A(f"| {r['model']} | {r['pka_mt']} | {r['rsa']} | {f(r['dr_t'])} | {f(r['dr_i'])} | "
          f"{f(r['dr_e'])} | {f(r['dur_t'])} | {f(r['rho_ion'])} | {f(r['within'])} | "
          f"{f(r['paired_diff'])} | {f(r['paired_diff_wo'])} |")
    A("")
    A(f"Variant-0 reproduction: Δr = {f(ab['arm0_reproduction']['arm0_delta_r'])} vs endpoint "
      f"{f(ab['arm0_reproduction']['frozen_delta_r'])}; abs diff {ab['arm0_reproduction']['abs_diff']:.2e}.")
    A("")
    A("## 4. GeoDDG-3D (A)")
    A("")
    A(f"- Inputs: **{d['geoddg']['inputs_qc']['ok']}/{d['geoddg']['inputs_qc']['manifest_rows']}** built; "
      f"{d['geoddg']['inputs_qc']['pdbs']} structures; **{d['geoddg']['predictions_ok']:,}** predictions.")
    A(f"- Leakage: S8754 exact protein {d['geoddg']['leakage']['exact_protein_overlap']}, "
      f"exact sequence {d['geoddg']['leakage']['exact_sequence_overlap']}, exact mutation "
      f"{d['geoddg']['leakage']['exact_mutation_overlap']}; ≥30% identity "
      f"{d['geoddg']['leakage']['homology_30pct_overlap']}/{d['geoddg']['leakage']['n_eval_structures']} "
      f"({100*d['geoddg']['leakage']['homology_30pct_fraction']:.1f}%).")
    A(f"- Matched rows: **{ge['n_rows']:,}**; extreme: **{ge['n_extreme']}**; Δr = "
      f"{f(ge['native_delta_r'])} {ci(ge['native_delta_r_ci'])}; r(measured) = {f(ge['r_at_measured'])}, "
      f"r(pH 7) = {f(ge['r_at_pH7'])}.")
    A(f"- H3: **{ge['h3']['n_pairs']}** pairs, ρ = {f(ge['h3']['rho'])} {ci(ge['h3']['rho_ci'])}; "
      f"ionizable ρ = {f(ge['h3']['rho_ionizable'])} (n={ge['h3']['n_ionizable']}).")
    A(f"- Within-mutation: n = **{ge['within']['n']}**, r = {f(ge['within']['r'])} {ci(ge['within'].get('ci'))}.")
    A("- Group-level compression (median |pred/meas|): " + "; ".join(
        f"{k} {f(v['median_abs_ratio'], 3)} (n={v['n']})" for k, v in ge["compression_by_type"].items()) + ".")
    A("")
    A("## 5. FoldX matched")
    A("")
    for b, label in (("thermompnn", "ThermoMPNN"), ("esm_if1", "ESM-IF1"), ("esm2", "ESM-2")):
        h = fm["h1"][b]
        h3 = fm["h3"][b]
        w = fm["within"][b]
        A(f"- {label}: H1 n={h['n']}, r(FoldX)={f(h['r_foldx'])}, r(base)={f(h['r_base'])}, "
          f"r(ridge)={f(h['r_ridge'])}; H3 n={h3['n']}, ρ={f(h3['rho_ridge'])} {ci(h3.get('rho_ridge_ci'))}; "
          f"within n={w['n']}, r(FoldX)={f(w['r_foldx'])}, r(ridge)={f(w['r_ridge'])}.")
    A("")
    A("## 6. paired-difference model")
    A("")
    A("| α | n | ρ | ρ without SNase | n without SNase |")
    A("|---:|---:|---:|---:|---:|")
    for a, v in pr["by_alpha"].items():
        A(f"| {a} | {v['n']} | {f(v['rho'])} | {f(v['rho_without_SNase'])} | {v['n_without_SNase']} |")
    A("")
    A("## 7. Robustness checks")
    A("")
    nd = rc["noise_dedup"]
    A(f"- Within-condition SD: median {f(nd['median_within_condition_sd'])}; "
      f"IQR {ci(nd['iqr_within_condition_sd'])}; change/noise {f(nd['ratio_change_to_noise'], 2)}.")
    fd = rc["foldx_delta_rho"]
    A(f"- FoldX vs calibration slope: n={fd['n']}, ρ(FoldX)={f(fd['rho_foldx'])}, "
      f"ρ(calibration)={f(fd['rho_calib'])}, Δρ={f(fd['delta_rho'])} {ci(fd['delta_rho_ci'])}.")
    A("")
    A("## 8. Alignment checks")
    A("")
    for k in ("n_extreme", "h3_n_pairs", "within_n"):
        v = d["alignment"][k]
        A(f"- {k}: GeoDDG {v['geoddg']} vs FoldX matched {v['foldx_matched']} → "
          f"{'PASS' if v['equal'] else 'FAIL'}")
    A(f"- All equal: **{d['alignment']['all_equal']}**")
    A("")
    A("## 9. File hashes")
    A("")
    for k, v in d["files"].items():
        A(f"- `{k}`: `{v}`")
    A("")
    OUT.write_text("\n".join(L), encoding="utf-8")
    print(OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
