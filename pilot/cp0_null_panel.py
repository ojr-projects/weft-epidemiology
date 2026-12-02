#!/usr/bin/env python3
"""CP0 Gate 1: real-genome / real-MIC neutral-panel nulls, M_syn independent-trait stress test, and the
five mandatory same-code toggle-off oracle-fails (O.J.R.-exempted CP0 diagnostic driver, AUDIT_STATE @ 42c55d2).

Everything runs on DEV only (VAULT_FINAL / VAL_DEV are never loaded; the caches hold DEV rows only).

  1. Real nulls (CRyPTIC M. tb DEV): P disjoint real neutral synonymous L=64 panels x 5 censored UKMYC drugs,
     full Pillar-1 scan (Tobit-LMM + K_LRO + per-shape P_{V,S} + HC3 + decomposed kinship-wild max-T).
     Per-drug FWER, drug-averaged FWER, panel-cluster-bootstrap 95% CI.
     PRIMARY verdict metric = raw max-T FWER (any pair p_adj <= 0.05) -- the conservative choice; the
     post-quarantine FWER (pre-registered certificates applied to significant pairs) is reported alongside.
  2. M_syn = 500 independent-trait replicates on the REAL GISP DEV resistome genotype matrix + real K_tree:
     fresh additive-polygenic tree trait + additive main effects + heteroscedastic noise + 2-fold
     discretisation + floor/ceiling censoring each replicate (zero true interaction).
  3. Five toggle-off oracle-fails (pass iff toggled raw FWER > 0.50; the safeguard-ON run on identical data
     is reported next to each):
     (1) --no-kinship and (2) --iid-perm on the real M. tb neutral panels x real MICs;
     (3) --no-main-projection (strong planted additive mains), (4) --gaussian-mvn (planted ceiling-censored
     bimodal additive MICs), (5) --no-identifiability-gate (planted single-clade-locked neutral pair) on GISP.

Usage: python3 cp0_null_panel.py [--panels P] [--time-only]
Writes results/cp0_null_panel.{json,md}
"""

from __future__ import annotations

import argparse
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy import linalg

from weft_epi_core import compute_eff_clades, eval_order2_pair, fit_tobit_lmm_null, scan_panel_binary_wild_maxT

REPO_ROOT = Path(__file__).resolve().parent.parent
CACHE_DIR = REPO_ROOT / "data" / "cache"
RESULTS_DIR = REPO_ROOT / "results"
REAL_DRUGS = ["RIF", "INH", "EMB", "KAN", "BDQ"]
N_BOOT_REAL, N_BOOT_SYN, N_BOOT_ORACLE = 250, 200, 150
PLANT_I, PLANT_J = 0, 1  # GISP resistome columns porB_mut, mtrR_mut carry the planted additive mains


def panel_cluster_bootstrap_ci(hits: np.ndarray, n_resamp: int = 2000, seed: int = 123) -> dict[str, float]:
    """95% CI of the drug-averaged FWER, resampling panels (rows) with replacement."""
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, hits.shape[0], size=(n_resamp, hits.shape[0]))
    bm = hits[idx].mean(axis=(1, 2))
    return {"point": round(float(hits.mean()), 4), "ci_lo_95": round(float(np.quantile(bm, 0.025)), 4),
            "ci_hi_95": round(float(np.quantile(bm, 0.975)), 4), "n_panels": int(hits.shape[0])}


def wilson_ci(k: int, n: int) -> tuple[float, float]:
    z = 1.95996398454
    p, den = k / n, 1.0 + z * z / n
    cen, half = (p + z * z / (2 * n)) / den, z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / den
    return round(max(0.0, cen - half), 4), round(min(1.0, cen + half), 4)


def kinship_free_fit(a, b, X0):
    n = len(a)
    return fit_tobit_lmm_null(a, b, X0, np.eye(n), np.zeros(n)), np.eye(n), np.zeros(n)


def any_unquarantined(G, out, null_fit, K, clades, a, b) -> bool:
    """Apply the pre-registered per-shape certificates to significant pairs (smallest p first)."""
    L = G.shape[1]
    pairs = [(i, j) for i in range(L) for j in range(i + 1, L)]
    for m in np.argsort(out["p_adj"]):
        if out["p_adj"][m] > 0.05:
            return False
        i, j = pairs[m]
        r = eval_order2_pair(G[:, i].astype(int), G[:, j].astype(int), 2, 2, null_fit, K, clades, a, b)
        if not r["quarantined"]:
            return True
    return False


# ------------------------------------------------------------------------------------------------
def load_mtb_dev():
    core = np.load(CACHE_DIR / "mtb_dev_core.npz")
    neu = np.load(CACHE_DIR / "mtb_dev_neutral_panels.npz")
    res = np.load(CACHE_DIR / "mtb_dev_resistome.npz")
    return core, neu, res


def run_real_mtb(P: int, modes: tuple[str, ...], quarantine: bool, time_only: bool = False) -> dict[str, Any]:
    core, neu, res = load_mtb_dev()
    K_full = core["K_lro"].astype(np.float64)
    clades_full = core["sublineages"]
    G_all, L = neu["G_panels"], int(neu["L"])
    P = min(P, int(neu["n_panels"]))
    hits = {m: np.zeros((P, len(REAL_DRUGS))) for m in modes}
    hits_q = np.zeros((P, len(REAL_DRUGS)))
    per_drug: dict[str, Any] = {}
    for d, drug in enumerate(REAL_DRUGS):
        t0 = time.monotonic()
        y = res[f"y_{drug}"]
        ok = np.isfinite(y)
        a, b = res[f"a_{drug}"][ok], res[f"b_{drug}"][ok]
        K = K_full[np.ix_(ok, ok)]
        ev, U = linalg.eigh(K)
        ev = np.maximum(ev, 0.0)
        X0 = np.ones((int(ok.sum()), 1))
        fits = {}
        if "full" in modes or "iid_perm" in modes:
            fits["kin"] = fit_tobit_lmm_null(a, b, X0, U, ev)
        if "no_kinship" in modes:
            fits["nok"], U0, ev0 = kinship_free_fit(a, b, X0)
        t_fit = time.monotonic() - t0
        G_ok = G_all[ok]
        n_tested = 0
        for p in range(P):
            Gp = G_ok[:, p * L:(p + 1) * L]
            f = Gp.mean(axis=0)
            Gp = Gp[:, (f > 0) & (f < 1)]  # drop columns monomorphic among isolates with this drug's MIC
            if Gp.shape[1] < 2:
                continue
            n_tested += 1
            for mode in modes:
                if mode == "no_kinship":
                    out = scan_panel_binary_wild_maxT(Gp, fits["nok"], U0, ev0, a, b, n_boot=N_BOOT_REAL,
                                                      seed=1000 * d + p, mode="no_kinship")
                else:
                    out = scan_panel_binary_wild_maxT(Gp, fits["kin"], U, ev, a, b, n_boot=N_BOOT_REAL,
                                                      seed=1000 * d + p, mode=mode)
                hits[mode][p, d] = float(out["n_sig_05"] > 0)
                if mode == "full" and quarantine and out["n_sig_05"] > 0:
                    hits_q[p, d] = float(any_unquarantined(Gp, out, fits["kin"], K, clades_full[ok], a, b))
            if time_only and p == 0:
                return {"drug": drug, "n": int(ok.sum()), "fit_s": round(t_fit, 1),
                        "one_panel_all_modes_s": round(time.monotonic() - t0 - t_fit, 1)}
        per_drug[drug] = {
            "n_obs": int(ok.sum()), "n_panels_tested": n_tested,
            "floor_frac": round(float(np.isneginf(a).mean()), 4), "ceil_frac": round(float(np.isposinf(b).mean()), 4),
            "h2_lro": round(float(fits["kin"]["h2_lro"]), 4) if "kin" in fits else None,
            **{f"fwer_{m}": round(float(hits[m][:, d].mean()), 4) for m in modes},
            **({"fwer_full_post_quarantine": round(float(hits_q[:, d].mean()), 4)} if quarantine else {}),
            "elapsed_s": round(time.monotonic() - t0, 1),
        }
        print(f"[real-mtb] {drug}: {per_drug[drug]}", flush=True)
    out = {"p_panels": P, "drugs": REAL_DRUGS, "n_boot": N_BOOT_REAL, "per_drug": per_drug,
           **{f"ci_{m}": panel_cluster_bootstrap_ci(hits[m]) for m in modes}}
    if quarantine:
        out["ci_full_post_quarantine"] = panel_cluster_bootstrap_ci(hits_q)
    return out


# ------------------------------------------------------------------------------------------------
def load_gisp():
    ng = np.load(CACHE_DIR / "ngon_dev.npz")
    U, ev = ng["U"].astype(np.float64), np.maximum(ng["eigvals"].astype(np.float64), 0.0)
    return ng["K_tree"].astype(np.float64), U, ev, ng["baps"].astype(int), ng["G_resistome"].astype(np.int8), ng["feat_names"]


def censor_2fold(y_lat, floor, ceil):
    """2-fold discretisation onto (k-1, k] with floor (<= floor) and ceiling (> ceil) censoring."""
    k = np.ceil(y_lat)
    a = np.where(k <= floor, -np.inf, np.where(k > ceil, ceil, k - 1.0))
    b = np.where(k <= floor, floor, np.where(k > ceil, np.inf, k))
    return a, b, np.clip(k, floor, ceil + 1.0)


def synthetic_replicate(rep: int, G, L_k):
    """Independent-trait replicate (zero interaction): tree-polygenic + additive mains + heteroscedastic
    noise + censoring. Seeded per replicate so cp0_baselines.py regenerates the identical trait."""
    r = np.random.default_rng(900_000 + rep)
    n = G.shape[0]
    gi, gj = G[:, PLANT_I].astype(float), G[:, PLANT_J].astype(float)
    sigma = np.where(gi + gj > 0, 1.4, 0.4)
    y_lat = -2.0 + 2.5 * gi + 2.5 * gj + 1.2 * (L_k @ r.standard_normal(n)) + sigma * r.standard_normal(n)
    return censor_2fold(y_lat, -2.0, 2.0)


def oracle4_replicate(rep: int, G, L_k):
    """Planted ceiling-censored bimodal additive MIC (zero latent interaction)."""
    r = np.random.default_rng(940_000 + rep)
    n = G.shape[0]
    gi, gj = G[:, PLANT_I].astype(float), G[:, PLANT_J].astype(float)
    sigma = np.where(gi + gj > 0, 1.5, 0.25)
    y_lat = -2.0 + 3.5 * gi + 3.5 * gj + 0.6 * (L_k @ r.standard_normal(n)) + sigma * r.standard_normal(n)
    return censor_2fold(y_lat, -2.0, 2.0)


def gisp_scan(G, a, b, X_base, U, ev, K, baps, mode, seed, n_boot, quarantine):
    nf = fit_tobit_lmm_null(a, b, X_base, U, ev)
    if mode == "gaussian_mvn":
        # Toggle: discard Tobit/HC3/wild -- raw clipped log2 MIC, homoscedastic Gaussian GLS whitening + MVN null
        from weft_epi_core import fit_reml_null
        y_raw = np.where(np.isfinite(b), b, a + 1.0)
        nf = fit_reml_null(y_raw, X_base, U, ev)
        inv_I = U @ ((1.0 / np.sqrt(nf["sg2"] * ev + nf["se2"]))[:, None] * U.T)
        nf.update({"y_eff": y_raw, "inv_sqrt_W": inv_I, "inv_sqrt_I": inv_I})
    out = scan_panel_binary_wild_maxT(G, nf, U, ev, a, b, n_boot=n_boot, seed=seed, mode=mode)
    raw = out["n_sig_05"] > 0
    q = any_unquarantined(G, out, nf, K, baps, a, b) if (quarantine and raw) else False
    return raw, q


def run_synthetic(m_syn: int) -> dict[str, Any]:
    K, U, ev, baps, G, names = load_gisp()
    L_k = U * np.sqrt(ev)[None, :]
    n = K.shape[0]
    X_base = np.column_stack([np.ones(n), G[:, PLANT_I], G[:, PLANT_J]]).astype(float)
    t0, hits, hits_q = time.monotonic(), 0, 0
    for rep in range(m_syn):
        a, b, _ = synthetic_replicate(rep, G, L_k)
        raw, q = gisp_scan(G, a, b, X_base, U, ev, K, baps, "full", 5000 + rep, N_BOOT_SYN, True)
        hits += raw
        hits_q += q
    lo, hi = wilson_ci(hits, m_syn)
    return {"m_syn": m_syn, "n": n, "loci": [str(x) for x in names], "planted_additive_loci": [str(names[PLANT_I]), str(names[PLANT_J])],
            "hits_raw": int(hits), "fwer_raw": round(hits / m_syn, 4), "wilson_95ci_raw": [lo, hi],
            "fwer_post_quarantine": round(hits_q / m_syn, 4), "wilson_95ci_post_quarantine": list(wilson_ci(hits_q, m_syn)),
            "exact_binomial_se_at_005": round(math.sqrt(0.05 * 0.95 / m_syn), 4), "elapsed_s": round(time.monotonic() - t0, 1)}


def run_gisp_oracles(n_rep: int) -> dict[str, Any]:
    K, U, ev, baps, G, names = load_gisp()
    L_k = U * np.sqrt(ev)[None, :]
    n = K.shape[0]
    X0 = np.ones((n, 1))
    res: dict[str, Any] = {}

    # Oracle 3: strong planted additive mains (exact latent, uncensored); safeguard = per-shape main projection
    h = {"toggled": 0, "on": 0}
    for rep in range(n_rep):
        r = np.random.default_rng(930_000 + rep)
        y = 3.0 * G[:, PLANT_I] + 3.0 * G[:, PLANT_J] + 0.5 * (L_k @ r.standard_normal(n)) + r.standard_normal(n)
        h["toggled"] += gisp_scan(G, y, y, X0, U, ev, K, baps, "no_main_projection", 30_000 + rep, N_BOOT_ORACLE, False)[0]
        h["on"] += gisp_scan(G, y, y, X0, U, ev, K, baps, "full", 30_000 + rep, N_BOOT_ORACLE, False)[0]
    res["oracle3_no_main_projection"] = {"fwer_toggled": h["toggled"] / n_rep, "fwer_safeguard_on": h["on"] / n_rep, "n_reps": n_rep}

    # Oracle 4: ceiling-censored bimodal additive MICs; safeguard = Tobit + HC3 + wild
    h = {"toggled": 0, "on": 0}
    for rep in range(n_rep):
        a, b, _ = oracle4_replicate(rep, G, L_k)
        h["toggled"] += gisp_scan(G, a, b, X0, U, ev, K, baps, "gaussian_mvn", 40_000 + rep, N_BOOT_ORACLE, False)[0]
        h["on"] += gisp_scan(G, a, b, X0, U, ev, K, baps, "full", 40_000 + rep, N_BOOT_ORACLE, False)[0]
    res["oracle4_gaussian_mvn"] = {"fwer_toggled": h["toggled"] / n_rep, "fwer_safeguard_on": h["on"] / n_rep, "n_reps": n_rep}

    # Oracle 5: single-clade-locked neutral pair; the (1,1) cell lies inside one BAPS-6 sub-clone that carries an
    # unmeasured clade shift (zero x_a*x_b epistasis). Safeguard = identifiability quarantine.
    idx_c, non_c = np.where(baps == 6)[0], np.where(baps != 6)[0]
    x_a, x_b = np.zeros(n, np.int8), np.zeros(n, np.int8)
    x_a[idx_c[:120]] = 1; x_b[idx_c[40:160]] = 1
    x_a[non_c[:40]] = 1; x_b[non_c[40:80]] = 1
    G5 = np.column_stack([x_a, x_b])
    ec5, _ = compute_eff_clades(K, x_a, x_b, 2, 2)
    h = {"toggled": 0, "on": 0}
    for rep in range(n_rep):
        r = np.random.default_rng(950_000 + rep)
        y = 2.5 * (x_a & x_b) + 0.5 * (L_k @ r.standard_normal(n)) + 0.6 * r.standard_normal(n)
        raw, q = gisp_scan(G5, y, y, X0, U, ev, K, baps, "full", 50_000 + rep, N_BOOT_ORACLE, True)
        h["toggled"] += raw
        h["on"] += q
    res["oracle5_no_identifiability_gate"] = {"fwer_toggled": h["toggled"] / n_rep, "fwer_safeguard_on": h["on"] / n_rep,
                                              "n_reps": n_rep, "eff_clades_planted_pair": round(float(ec5), 3),
                                              "note": "planted clade shift coincides exactly with the (1,1) cell"}
    return res


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--panels", type=int, default=100)
    ap.add_argument("--m-syn", type=int, default=500)
    ap.add_argument("--n-oracle", type=int, default=100)
    ap.add_argument("--time-only", action="store_true")
    args = ap.parse_args()
    if args.time_only:
        t = time.monotonic()
        print("[time] real 1 panel x 3 modes:", run_real_mtb(1, ("full", "no_kinship", "iid_perm"), True, time_only=True))
        t = time.monotonic(); run_synthetic(5); print(f"[time] 5 synthetic reps: {time.monotonic() - t:.1f}s")
        t = time.monotonic(); run_gisp_oracles(2); print(f"[time] 2 reps x 3 GISP oracles: {time.monotonic() - t:.1f}s")
        return

    t_all = time.monotonic()
    real = run_real_mtb(args.panels, ("full", "no_kinship", "iid_perm"), True)
    syn = run_synthetic(args.m_syn)
    print(f"[syn] {syn}", flush=True)
    gor = run_gisp_oracles(args.n_oracle)
    print(f"[oracles-gisp] {gor}", flush=True)

    oracles = {
        "oracle1_no_kinship": {"fwer_toggled": real["ci_no_kinship"]["point"], "fwer_safeguard_on": real["ci_full"]["point"],
                               "n_units": f"{real['p_panels']} panels x {len(REAL_DRUGS)} drugs (real M. tb DEV)"},
        "oracle2_iid_perm": {"fwer_toggled": real["ci_iid_perm"]["point"], "fwer_safeguard_on": real["ci_full"]["point"],
                             "n_units": f"{real['p_panels']} panels x {len(REAL_DRUGS)} drugs (real M. tb DEV)"},
        **gor,
    }
    for v in oracles.values():
        v["pass_gt_050"] = bool(v["fwer_toggled"] > 0.50)
    all_oracles = all(v["pass_gt_050"] for v in oracles.values())

    def rule(pt, hi, s_pt, s_hi):
        if pt <= 0.065 and hi <= 0.090 and s_pt <= 0.065 and s_hi <= 0.080:
            return "PASS"
        if pt <= 0.065 and hi > 0.090 and s_pt <= 0.065 and s_hi <= 0.080:
            return "ADD_PANELS_TO_200"
        return "FAIL"

    w, wq = real["ci_full"], real["ci_full_post_quarantine"]
    null_rule_raw = rule(w["point"], w["ci_hi_95"], syn["fwer_raw"], syn["wilson_95ci_raw"][1])
    null_rule_q = rule(wq["point"], wq["ci_hi_95"], syn["fwer_post_quarantine"], syn["wilson_95ci_post_quarantine"][1])
    # Pre-registered clauses evaluated separately (primary metric = raw max-T FWER, stated before the run):
    #   FAIL if alpha_syn > 0.065 (evaluable without the real panels); the real-panel clauses need P >= 100;
    #   every oracle must inflate FWER > 0.50.
    reasons = []
    if syn["fwer_raw"] > 0.065 or syn["wilson_95ci_raw"][1] > 0.080:
        reasons.append(f"synthetic raw alpha_syn={syn['fwer_raw']} (Wilson upper {syn['wilson_95ci_raw'][1]}) > 0.065/0.080")
    for k, v in oracles.items():
        if not v["pass_gt_050"]:
            reasons.append(f"{k} did not inflate (toggled FWER={round(v['fwer_toggled'], 4)} <= 0.50)")
    real_evaluable = real["p_panels"] >= 100
    if not real_evaluable:
        reasons.append(f"real-panel clause NOT EVALUABLE: P_avail={real['p_panels']} < 100 pre-registered panels")
    if any(not r.startswith("real-panel") for r in reasons):
        gate1 = "FAIL"
    elif not real_evaluable:
        gate1 = "NOT_EVALUABLE_AS_PREREGISTERED"
    else:
        gate1 = null_rule_raw
    out = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "gate1_verdict": gate1, "gate1_reasons": reasons, "null_rule_primary_raw_DIAGNOSTIC_if_P_lt_100": null_rule_raw, "null_rule_secondary_post_quarantine": null_rule_q,
        "all_5_oracles_pass": all_oracles, "real_genome_mtb_nulls": real, "synthetic_independent": syn,
        "oracle_fails": oracles, "elapsed_s": round(time.monotonic() - t_all, 1),
    }
    (RESULTS_DIR / "cp0_null_panel.json").write_text(json.dumps(out, indent=2) + "\n")
    md = [
        "# CP0 Gate 1 — Real-Genome Null Panels, Independent-Trait Stress Test & 5 Oracle-Fails", "",
        f"*Generated programmatically by `pilot/cp0_null_panel.py` at `{out['generated_utc']}` (DEV only).*", "",
        f"**Gate 1 verdict: `{gate1}`** — reasons: {'; '.join(reasons) or 'none'}.", "",
        f"- Combined pass/expand/fail rule if the {real['p_panels']} available panels were treated as the unit set (DIAGNOSTIC ONLY): "
        f"raw max-T FWER (primary) `{null_rule_raw}`; post-quarantine FWER (secondary) `{null_rule_q}`. All 5 oracles inflate: `{all_oracles}`.", "",
        f"## 1. Real CRyPTIC *M. tb* DEV neutral panels (`P={real['p_panels']}` x `{len(REAL_DRUGS)}` drugs, `n_boot={N_BOOT_REAL}`)",
        f"- Pillar 1 raw FWER `{w['point']}` (panel-cluster 95% CI `[{w['ci_lo_95']}, {w['ci_hi_95']}]`); post-quarantine "
        f"`{wq['point']}` (`[{wq['ci_lo_95']}, {wq['ci_hi_95']}]`).", "",
        "| Drug | N | floor | ceil | h2_LRO | panels | FWER full | post-quar. | no-kinship | iid-perm |", "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for d, r in real["per_drug"].items():
        md.append(f"| `{d}` | {r['n_obs']} | {r['floor_frac']} | {r['ceil_frac']} | {r['h2_lro']} | {r['n_panels_tested']} | "
                  f"{r['fwer_full']} | {r['fwer_full_post_quarantine']} | {r['fwer_no_kinship']} | {r['fwer_iid_perm']} |")
    md += ["", f"## 2. Independent-trait stress test (`M_syn={syn['m_syn']}`, real GISP DEV resistome genotypes + K_tree, N={syn['n']})",
           f"- Raw FWER `{syn['fwer_raw']}` (Wilson 95% `{syn['wilson_95ci_raw']}`); post-quarantine `{syn['fwer_post_quarantine']}` "
           f"(`{syn['wilson_95ci_post_quarantine']}`); exact binomial SE at 0.05 = `{syn['exact_binomial_se_at_005']}`.", "",
           "## 3. Toggle-off oracle-fails (pass iff toggled FWER > 0.50)", "",
           "| Oracle | FWER toggled | FWER safeguard on (same data) | Pass | Units |", "|---|---:|---:|---|---|"]
    for k, v in oracles.items():
        md.append(f"| `{k}` | {round(v['fwer_toggled'], 4)} | {round(v['fwer_safeguard_on'], 4)} | `{v['pass_gt_050']}` | "
                  f"{v.get('n_units', v.get('n_reps'))} {v.get('note', '')} |")
    (RESULTS_DIR / "cp0_null_panel.md").write_text("\n".join(md) + "\n")
    print(f"Wrote results/cp0_null_panel.{{json,md}} | Gate 1 = {gate1}")


if __name__ == "__main__":
    main()
