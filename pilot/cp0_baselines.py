#!/usr/bin/env python3
"""Gate-4 Incumbent Comparators (O.J.R. Pass-0 Exempted — AUDIT_STATE.md @ 42c55d2).

  (a) homoscedastic Gaussian pairwise LMM + Bonferroni
  (b) HC3-sandwich pairwise LMM + Bonferroni
Both use the same kinship eigendecomposition as Pillar 1 and treat censored MICs as raw log2(MIC) values
(standard bacterial-GWAS practice). `main()` runs both, CP0 sanity only, on the IDENTICAL units used by
`cp0_null_panel.py`: the same real M. tb DEV neutral panels x drugs, the same seeded independent-trait synthetic
replicates and the same seeded ceiling-censored oracle-4 replicates on GISP DEV. No control/discovery pairs are
tested here (that is CP1). Writes results/cp0_baselines.{json,md}.
"""

from __future__ import annotations

import json
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy import linalg, stats

from weft_epi_core import fit_reml_null

RESULTS_DIR = Path(__file__).resolve().parent.parent / "results"


def lmm_whitener(y_raw, X_base, U, eigvals):
    fit = fit_reml_null(y_raw, X_base, U, eigvals)
    return U @ ((1.0 / np.sqrt(fit["sg2"] * eigvals + fit["se2"]))[:, None] * U.T)


def _pair_designs(y_raw, G_panel, U, eigvals, X_base, W):
    W = lmm_whitener(y_raw, X_base, U, eigvals) if W is None else W
    G = (G_panel > 0).astype(np.float64)
    n, L = G.shape
    pairs = [(i, j) for i in range(L) for j in range(i + 1, L)]
    Z = np.column_stack([G[:, i] * G[:, j] for i, j in pairs]) if pairs else np.zeros((n, 0))
    return W @ y_raw, W @ G, W @ np.ones(n), W @ Z, Z, pairs


def run_gaussian_pairwise_lmm(y_raw, G_panel, X_base, U, eigvals, W=None):
    """Incumbent (a): homoscedastic Gaussian pairwise LMM F-test + Bonferroni."""
    yt, Gt, ones_t, Zt, Z, pairs = _pair_designs(y_raw, G_panel, U, eigvals, X_base, W)
    n, p_raw = len(y_raw), np.ones(len(pairs))
    for m, (i, j) in enumerate(pairs):
        if Z[:, m].sum() in (0, n):
            continue
        X_add = np.column_stack([ones_t, Gt[:, i], Gt[:, j]])
        X_full = np.column_stack([X_add, Zt[:, m]])
        if np.linalg.matrix_rank(X_full) <= np.linalg.matrix_rank(X_add):
            continue
        rss_add = float(np.sum((yt - X_add @ linalg.lstsq(X_add, yt)[0]) ** 2))
        rss_full = max(float(np.sum((yt - X_full @ linalg.lstsq(X_full, yt)[0]) ** 2)), 1e-30)
        df_res = n - 4
        p_raw[m] = float(stats.f.sf(max(rss_add - rss_full, 0.0) / (rss_full / df_res), 1, df_res))
    return {"p_raw": p_raw, "p_adj": np.minimum(p_raw * max(len(pairs), 1), 1.0), "pairs": pairs}


def run_hc3_pairwise_lmm(y_raw, G_panel, X_base, U, eigvals, W=None):
    """Incumbent (b): HC3-sandwich pairwise LMM Wald test + Bonferroni."""
    yt, Gt, ones_t, Zt, Z, pairs = _pair_designs(y_raw, G_panel, U, eigvals, X_base, W)
    n, p_raw = len(y_raw), np.ones(len(pairs))
    for m, (i, j) in enumerate(pairs):
        if Z[:, m].sum() in (0, n):
            continue
        X = np.column_stack([ones_t, Gt[:, i], Gt[:, j], Zt[:, m]])
        Q, R = linalg.qr(X, mode="economic")
        if abs(R[-1, -1]) < 1e-8 * max(abs(R[0, 0]), 1.0):
            continue
        beta = linalg.solve_triangular(R, Q.T @ yt)
        resid = yt - X @ beta
        h = np.clip(np.sum(Q * Q, axis=1), 0.0, 0.99)
        Rinv = linalg.solve_triangular(R, np.eye(4))
        XtX_inv = Rinv @ Rinv.T
        cov = XtX_inv @ (X.T @ (((resid / (1.0 - h)) ** 2)[:, None] * X)) @ XtX_inv
        if cov[-1, -1] > 1e-18:
            p_raw[m] = float(stats.chi2.sf(beta[-1] ** 2 / cov[-1, -1], df=1))
    return {"p_raw": p_raw, "p_adj": np.minimum(p_raw * max(len(pairs), 1), 1.0), "pairs": pairs}


def main() -> None:
    from cp0_null_panel import (REAL_DRUGS, PLANT_I, PLANT_J, load_gisp, load_mtb_dev, oracle4_replicate,
                                panel_cluster_bootstrap_ci, synthetic_replicate, wilson_ci)
    t_all = time.monotonic()
    core, neu, res = load_mtb_dev()
    K_full, G_all, L, P = core["K_lro"].astype(np.float64), neu["G_panels"], int(neu["L"]), int(neu["n_panels"])
    hits = {"gauss": np.zeros((P, len(REAL_DRUGS))), "hc3": np.zeros((P, len(REAL_DRUGS)))}
    for d, drug in enumerate(REAL_DRUGS):
        y = res[f"y_{drug}"]
        ok = np.isfinite(y)
        ev, U = linalg.eigh(K_full[np.ix_(ok, ok)])
        ev = np.maximum(ev, 0.0)
        X0 = np.ones((int(ok.sum()), 1))
        W = lmm_whitener(y[ok], X0, U, ev)
        for p in range(P):
            Gp = G_all[ok][:, p * L:(p + 1) * L]
            f = Gp.mean(axis=0)
            Gp = Gp[:, (f > 0) & (f < 1)]
            if Gp.shape[1] < 2:
                continue
            hits["gauss"][p, d] = float(np.any(run_gaussian_pairwise_lmm(y[ok], Gp, X0, U, ev, W)["p_adj"] <= 0.05))
            hits["hc3"][p, d] = float(np.any(run_hc3_pairwise_lmm(y[ok], Gp, X0, U, ev, W)["p_adj"] <= 0.05))
        print(f"[baselines-real] {drug}: gauss={hits['gauss'][:, d].mean():.3f} hc3={hits['hc3'][:, d].mean():.3f}", flush=True)

    K, U, ev, baps, G, names = load_gisp()
    L_k = U * np.sqrt(ev)[None, :]
    n = K.shape[0]
    Xb = np.column_stack([np.ones(n), G[:, PLANT_I], G[:, PLANT_J]]).astype(float)
    X0 = np.ones((n, 1))
    out_syn, out_o4 = {"gauss": 0, "hc3": 0}, {"gauss": 0, "hc3": 0}
    m_syn, n_o4 = 500, 100
    for rep in range(m_syn):
        y_raw = synthetic_replicate(rep, G, L_k)[2]
        out_syn["gauss"] += bool(np.any(run_gaussian_pairwise_lmm(y_raw, G, Xb, U, ev)["p_adj"] <= 0.05))
        out_syn["hc3"] += bool(np.any(run_hc3_pairwise_lmm(y_raw, G, Xb, U, ev)["p_adj"] <= 0.05))
    for rep in range(n_o4):
        y_raw = oracle4_replicate(rep, G, L_k)[2]
        out_o4["gauss"] += bool(np.any(run_gaussian_pairwise_lmm(y_raw, G, X0, U, ev)["p_adj"] <= 0.05))
        out_o4["hc3"] += bool(np.any(run_hc3_pairwise_lmm(y_raw, G, X0, U, ev)["p_adj"] <= 0.05))

    out = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "real_mtb_neutral_panels": {"p_panels": P, "drugs": REAL_DRUGS,
                                    "gaussian_lmm": panel_cluster_bootstrap_ci(hits["gauss"]),
                                    "hc3_lmm": panel_cluster_bootstrap_ci(hits["hc3"]),
                                    "per_drug": {dr: {"gauss": round(float(hits["gauss"][:, i].mean()), 4),
                                                      "hc3": round(float(hits["hc3"][:, i].mean()), 4)} for i, dr in enumerate(REAL_DRUGS)}},
        "synthetic_independent_gisp": {"m_syn": m_syn, **{k: {"fwer": round(v / m_syn, 4), "wilson_95ci": list(wilson_ci(v, m_syn))} for k, v in out_syn.items()}},
        "oracle4_ceiling_censored_gisp": {"n_reps": n_o4, **{k: {"fwer": round(v / n_o4, 4), "wilson_95ci": list(wilson_ci(v, n_o4))} for k, v in out_o4.items()}},
        "elapsed_s": round(time.monotonic() - t_all, 1),
    }
    (RESULTS_DIR / "cp0_baselines.json").write_text(json.dumps(out, indent=2) + "\n")
    r = out["real_mtb_neutral_panels"]
    md = ["# CP0 Gate-4 Incumbent Comparators — Sanity Calibration on Identical Units", "",
          f"*Generated programmatically by `pilot/cp0_baselines.py` at `{out['generated_utc']}` (DEV only; no control pairs tested).*", "",
          "| Unit set | Gaussian LMM FWER | HC3 LMM FWER |", "|---|---:|---:|",
          f"| Real *M. tb* DEV neutral panels (`P={P}` x {len(REAL_DRUGS)} drugs; same panels as Gate 1) | {r['gaussian_lmm']['point']} "
          f"`[{r['gaussian_lmm']['ci_lo_95']}, {r['gaussian_lmm']['ci_hi_95']}]` | {r['hc3_lmm']['point']} `[{r['hc3_lmm']['ci_lo_95']}, {r['hc3_lmm']['ci_hi_95']}]` |",
          f"| Independent-trait synthetic, GISP (`M={m_syn}`, same seeds as Gate 1) | {out['synthetic_independent_gisp']['gauss']['fwer']} "
          f"`{out['synthetic_independent_gisp']['gauss']['wilson_95ci']}` | {out['synthetic_independent_gisp']['hc3']['fwer']} `{out['synthetic_independent_gisp']['hc3']['wilson_95ci']}` |",
          f"| Ceiling-censored bimodal additive (oracle-4 data, `{n_o4}` reps) | {out['oracle4_ceiling_censored_gisp']['gauss']['fwer']} "
          f"`{out['oracle4_ceiling_censored_gisp']['gauss']['wilson_95ci']}` | {out['oracle4_ceiling_censored_gisp']['hc3']['fwer']} `{out['oracle4_ceiling_censored_gisp']['hc3']['wilson_95ci']}` |"]
    (RESULTS_DIR / "cp0_baselines.md").write_text("\n".join(md) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
