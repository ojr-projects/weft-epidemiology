#!/usr/bin/env python3
"""Pillar 1 core engine: LMM-Residual WEFT (WEFT-Epidemiology Stage 1A).

Implements the pre-registered BLUEPRINT.md §2.A specification:
  - Leave-Resistome-Out kinship K_LRO + spectral REML null
  - Interval-censored Tobit-LMM & Logistic-LMM Fisher score residuals + weight floor w_min=1e-4
  - Per-shape Cholesky projection P_{V,S} across mixed alphabets q in {2,3,4} (orders 1, 2, 3)
  - Separate beta1 (unweighted cycle rank) vs df_int_eff (weighted rank at tau=0.10) + rho_info
  - HC3 heteroscedasticity-robust Wald/score statistic T_S
  - Exact eff_clades (ridge lambda_K=1e-3), top2_clade_var_frac, & censoring certificates
  - Decomposed kinship + wild (Rademacher/Mammen) bootstrap Westfall-Young max-T calibration
"""

from __future__ import annotations

import numpy as np
from scipy import linalg, optimize, special, stats

W_MIN_DEFAULT = 1e-4
TAU_DEFAULT = 0.10
LAMBDA_K_DEFAULT = 1e-3
KAPPA_WARN = 1e6


def build_kinship_lro(G_core: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute standardized PSD kinship K_LRO from core SNP matrix (N x M_core) and eigendecompose."""
    G = np.asarray(G_core, dtype=np.float64)
    col_means = np.nanmean(G, axis=0)
    nan_mask = np.isnan(G)
    if nan_mask.any():
        G = np.where(nan_mask, col_means[None, :], G)
    G = G - G.mean(axis=0, keepdims=True)
    sd = G.std(axis=0, keepdims=True)
    keep = (sd[0] > 1e-8)
    if not np.any(keep):
        n = G.shape[0]
        return np.eye(n), np.eye(n), np.ones(n)
    G = G[:, keep] / sd[:, keep]
    K = (G @ G.T) / float(G.shape[1])
    K = 0.5 * (K + K.T)
    eigvals, U = linalg.eigh(K)
    eigvals = np.maximum(eigvals, 0.0)
    return K, U, eigvals


def fit_reml_null(
    y: np.ndarray,
    X_base: np.ndarray,
    U: np.ndarray,
    eigvals: np.ndarray,
) -> dict[str, np.ndarray | float]:
    """Exact spectral REML for y = X_base beta + g + eps, g ~ N(0, sg2 K), eps ~ N(0, se2 I)."""
    n, p = X_base.shape
    uy = U.T @ y
    uX = U.T @ X_base

    def neg_reml(log_delta: float) -> float:
        delta = np.exp(log_delta)
        d = eigvals + delta
        inv_d = 1.0 / d
        XtX = uX.T @ (inv_d[:, None] * uX)
        Xty = uX.T @ (inv_d * uy)
        try:
            L = linalg.cholesky(XtX + 1e-12 * np.eye(p), lower=True)
        except linalg.LinAlgError:
            return 1e30
        beta = linalg.cho_solve((L, True), Xty)
        r = uy - uX @ beta
        rss = float(np.sum(inv_d * r * r))
        if rss <= 0.0:
            return 1e30
        logdet_H = float(np.sum(np.log(d)))
        logdet_XtX = 2.0 * float(np.sum(np.log(np.diag(L))))
        return 0.5 * (logdet_H + logdet_XtX + (n - p) * np.log(rss / max(n - p, 1)))

    res = optimize.minimize_scalar(neg_reml, bounds=(-12.0, 12.0), method="bounded")
    delta = float(np.exp(res.x))
    d = eigvals + delta
    inv_d = 1.0 / d
    XtX = uX.T @ (inv_d[:, None] * uX)
    beta = linalg.solve(XtX + 1e-12 * np.eye(p), uX.T @ (inv_d * uy), assume_a="pos")
    r_u = uy - uX @ beta
    sg2 = max(float(np.sum(inv_d * r_u * r_u)) / max(n - p, 1), 1e-12)
    se2 = max(sg2 * delta, 1e-12)
    eta = X_base @ beta
    g_blup = U @ ((eigvals / d) * r_u)
    eps_blup = y - eta - g_blup
    h2 = sg2 / (sg2 + se2)
    return {
        "sg2": sg2, "se2": se2, "delta": delta, "beta": beta,
        "eta": eta, "g_blup": g_blup, "eps_blup": eps_blup, "h2_lro": h2,
    }


def tobit_score_and_weight(
    a: np.ndarray, b: np.ndarray, mu: np.ndarray, sigma_e: float, w_min: float = W_MIN_DEFAULT
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact interval-censored Tobit conditional score s_i and Fisher weight w_i (BLUEPRINT §2.A.3)."""
    n = len(mu)
    s = np.zeros(n, dtype=np.float64)
    w_raw = np.zeros(n, dtype=np.float64)
    inv_s = 1.0 / max(sigma_e, 1e-8)
    inv_s2 = inv_s * inv_s

    exact = np.isfinite(a) & np.isfinite(b) & (np.abs(b - a) < 1e-9)
    if np.any(exact):
        s[exact] = (a[exact] - mu[exact]) * inv_s2
        w_raw[exact] = inv_s2

    right = np.isfinite(a) & np.isposinf(b)
    if np.any(right):
        za = (a[right] - mu[right]) * inv_s
        log_surv = special.log_ndtr(-za)
        log_phi = -0.5 * za * za - 0.5 * np.log(2.0 * np.pi)
        lam = np.where(za > 25.0, za + 1.0 / np.maximum(za, 1.0), np.exp(np.clip(log_phi - log_surv, -700, 50)))
        s[right] = lam * inv_s
        w_raw[right] = np.clip(lam * (lam - za), 0.0, 1.0) * inv_s2

    left = np.isneginf(a) & np.isfinite(b)
    if np.any(left):
        zb = (b[left] - mu[left]) * inv_s
        log_cdf = special.log_ndtr(zb)
        log_phi = -0.5 * zb * zb - 0.5 * np.log(2.0 * np.pi)
        lam_pos = np.where(zb < -25.0, -zb + 1.0 / np.maximum(-zb, 1.0), np.exp(np.clip(log_phi - log_cdf, -700, 50)))
        s[left] = -lam_pos * inv_s
        w_raw[left] = np.clip(lam_pos * (lam_pos + zb), 0.0, 1.0) * inv_s2

    mid = np.isfinite(a) & np.isfinite(b) & (~exact)
    if np.any(mid):
        za = (a[mid] - mu[mid]) * inv_s
        zb = (b[mid] - mu[mid]) * inv_s
        pa = stats.norm.pdf(za)
        pb = stats.norm.pdf(zb)
        denom = np.maximum(special.ndtr(zb) - special.ndtr(za), 1e-300)
        lam = (pa - pb) / denom
        term = (zb * pb - za * pa) / denom
        s[mid] = lam * inv_s
        w_raw[mid] = np.clip(lam * lam + term, 0.0, 1.0) * inv_s2

    w_floor = np.maximum(w_raw, w_min)
    return s, w_raw, w_floor


def fit_tobit_lmm_null(
    a: np.ndarray,
    b: np.ndarray,
    X_base: np.ndarray,
    U: np.ndarray,
    eigvals: np.ndarray,
    w_min: float = W_MIN_DEFAULT,
    max_iter: int = 8,
) -> dict[str, np.ndarray | float]:
    """Laplace/IRLS-REML null fit for interval-censored Tobit-LMM returning working V_W^{-1/2} & y_eff."""
    y_init = np.where(np.isfinite(a) & np.isfinite(b), 0.5 * (a + b), np.where(np.isfinite(a), a + 0.5, b - 0.5))
    fit = fit_reml_null(y_init, X_base, U, eigvals)
    y_work = y_init.copy()
    for _ in range(max_iter):
        mu = fit["eta"] + fit["g_blup"]
        sigma_e = float(np.sqrt(fit["se2"]))
        s, w_raw, w_floor = tobit_score_and_weight(a, b, mu, sigma_e, w_min=w_min)
        y_latent_exp = mu + s * fit["se2"]
        if np.max(np.abs(y_latent_exp - y_work)) < 1e-4:
            y_work = y_latent_exp
            break
        y_work = y_latent_exp
        fit = fit_reml_null(y_work, X_base, U, eigvals)

    mu = fit["eta"] + fit["g_blup"]
    sigma_e = float(np.sqrt(fit["se2"]))
    s, w_raw, w_floor = tobit_score_and_weight(a, b, mu, sigma_e, w_min=w_min)
    # Exact V_I^{-1/2} and V_W^{-1/2}
    inv_sqrt_I = U @ ((1.0 / np.sqrt(fit["sg2"] * eigvals + fit["se2"]))[:, None] * U.T)
    K_mat = U @ (eigvals[:, None] * U.T)
    V_W = fit["sg2"] * K_mat + np.diag(1.0 / w_floor)
    ev_w, U_w = linalg.eigh(0.5 * (V_W + V_W.T))
    ev_w = np.maximum(ev_w, 1e-12)
    inv_sqrt_W = U_w @ ((1.0 / np.sqrt(ev_w))[:, None] * U_w.T)
    y_eff = mu + s / w_floor
    return {
        **fit, "s": s, "w_raw": w_raw, "w_floor": w_floor, "y_eff": y_eff,
        "y_work": y_work, "inv_sqrt_I": inv_sqrt_I, "inv_sqrt_W": inv_sqrt_W,
    }


def _build_order2_design(xi: np.ndarray, xj: np.ndarray, qi: int, qj: int) -> tuple[np.ndarray, np.ndarray, int]:
    """Construct additive X_S, pure-interaction Z_S, and unweighted bipartite cycle rank beta1."""
    n = len(xi)
    X_cols = [np.ones(n, dtype=np.float64)]
    for a in range(1, qi):
        X_cols.append((xi == a).astype(np.float64))
    for b in range(1, qj):
        X_cols.append((xj == b).astype(np.float64))
    X_S = np.column_stack(X_cols)

    Z_cols = []
    for a in range(1, qi):
        for b in range(1, qj):
            Z_cols.append(((xi == a) & (xj == b)).astype(np.float64))
    Z_S = np.column_stack(Z_cols)

    # Exact unweighted bipartite cycle rank beta1 = n_nonempty - (n_rows + n_cols - n_components)
    adj = np.zeros((qi, qj), dtype=bool)
    for a in range(qi):
        for b in range(qj):
            if np.any((xi == a) & (xj == b)):
                adj[a, b] = True
    n_nonempty = int(adj.sum())
    rows_used = [a for a in range(qi) if np.any(adj[a, :])]
    cols_used = [b for b in range(qj) if np.any(adj[:, b])]
    # Connected components of the bipartite graph
    vis_r, vis_c = set(), set()
    n_comp = 0
    for r0 in rows_used:
        if r0 in vis_r:
            continue
        n_comp += 1
        stack = [("r", r0)]
        while stack:
            kind, idx = stack.pop()
            if kind == "r":
                if idx in vis_r:
                    continue
                vis_r.add(idx)
                for c in cols_used:
                    if adj[idx, c] and c not in vis_c:
                        stack.append(("c", c))
            else:
                if idx in vis_c:
                    continue
                vis_c.add(idx)
                for r in rows_used:
                    if adj[r, idx] and r not in vis_r:
                        stack.append(("r", r))
    beta1 = max(0, n_nonempty - (len(rows_used) + len(cols_used) - n_comp))
    return X_S, Z_S, beta1


def _project_and_hc3(
    y_tilde: np.ndarray,
    X_tilde: np.ndarray,
    Z_tilde: np.ndarray,
    X_tilde_I: np.ndarray,
    Z_tilde_I: np.ndarray,
    tau: float = TAU_DEFAULT,
    no_main_projection: bool = False,
) -> dict[str, float | int]:
    """Exact per-shape Cholesky projection, dual rank (df_int_eff, rho_info), and HC3 score T_S."""
    def proj_perp(X_m: np.ndarray, M_m: np.ndarray) -> np.ndarray:
        if no_main_projection:
            X_use = X_m[:, :1]
        else:
            X_use = X_m
        G = X_use.T @ X_use
        p = G.shape[0]
        ridge = max(float(np.max(np.diag(G))) * 1e-12, 1e-12)
        L = linalg.cholesky(G + ridge * np.eye(p), lower=True)
        coef = linalg.cho_solve((L, True), X_use.T @ M_m)
        return M_m - X_use @ coef

    Z_perp_W = proj_perp(X_tilde, Z_tilde)
    Z_perp_I = proj_perp(X_tilde_I, Z_tilde_I)
    r_tilde = proj_perp(X_tilde, y_tilde[:, None])[:, 0]

    s_I = linalg.svdvals(Z_perp_I)
    sigma0 = max(float(s_I[0]) if len(s_I) else 0.0, 1e-12)
    U_z, s_W, Vt_z = linalg.svd(Z_perp_W, full_matrices=False)
    keep = s_W >= (tau * sigma0)
    df_int_eff = int(np.sum(keep))
    if df_int_eff == 0:
        return {"df_int_eff": 0, "rho_info": 0.0, "T_hc3": 0.0, "F_hom": 0.0, "dR2_hom": 0.0}

    rho_info = float(s_W[keep][-1] / sigma0)
    Q = U_z[:, keep]  # N x df_int_eff orthonormal basis for projected interaction subspace
    # Homoscedastic ANOVA F & dR2 (exact parity with WEFT hoeffding.rs when K_LRO=0, W=I)
    q_r = Q.T @ r_tilde
    dss = float(np.sum(q_r * q_r))
    rss_add = float(np.sum(r_tilde * r_tilde))
    rss_full = max(rss_add - dss, 1e-30)
    y_c = y_tilde - X_tilde[:, :1] @ linalg.lstsq(X_tilde[:, :1], y_tilde)[0]
    tss = max(float(np.sum(y_c * y_c)), 1e-30)
    rank_full = int(np.linalg.matrix_rank(np.hstack([X_tilde, Z_tilde])))
    df_res = max(len(y_tilde) - rank_full, 1)
    F_hom = (dss / df_int_eff) / (rss_full / df_res)
    dR2_hom = dss / tss

    # HC3 sandwich Wald/score statistic on Q subspace
    Z_sub = Z_perp_W @ Vt_z[keep, :].T  # N x df_int_eff
    u_vec = Z_sub.T @ r_tilde
    # Hat diagonals for full model [X_tilde, Z_sub]
    X_full = X_tilde[:, :1] if no_main_projection else X_tilde
    Qf, _ = linalg.qr(np.hstack([X_full, Z_sub]), mode="economic")
    h_diag = np.clip(np.sum(Qf * Qf, axis=1), 0.0, 0.99)
    r_full = r_tilde - Q @ q_r
    wt_hc3 = (r_full / (1.0 - h_diag)) ** 2
    Sigma_hc3 = Z_sub.T @ (wt_hc3[:, None] * Z_sub)
    Sigma_hc3 = 0.5 * (Sigma_hc3 + Sigma_hc3.T)
    reg = max(float(np.max(np.diag(Sigma_hc3))) * 1e-10, 1e-12)
    T_hc3 = float(u_vec @ linalg.solve(Sigma_hc3 + reg * np.eye(df_int_eff), u_vec, assume_a="pos"))
    return {"df_int_eff": df_int_eff, "rho_info": rho_info, "T_hc3": max(T_hc3, 0.0), "F_hom": F_hom, "dR2_hom": dR2_hom}


def compute_eff_clades(
    K_lro: np.ndarray, xi: np.ndarray, xj: np.ndarray, qi: int, qj: int, lambda_k: float = LAMBDA_K_DEFAULT
) -> tuple[float, bool]:
    """Ridge-regularized effective phylogenetic sample size min_{c in C_int} 1^T (K_cc + lam I)^{-1} 1 (Steer 9)."""
    cell_neffs = []
    kappa_warn = False
    for a in range(qi):
        for b in range(qj):
            if a == 0 and b == 0:
                continue  # non-baseline identifying cells
            idx = np.where((xi == a) & (xj == b))[0]
            if len(idx) == 0:
                continue
            K_cc = K_lro[np.ix_(idx, idx)] + lambda_k * np.eye(len(idx))
            ev = linalg.eigvalsh(K_cc)
            if ev[-1] / max(ev[0], 1e-15) > KAPPA_WARN:
                kappa_warn = True
            ones = np.ones(len(idx), dtype=np.float64)
            v = linalg.solve(K_cc, ones, assume_a="pos")
            cell_neffs.append(float(ones @ v))
    if not cell_neffs:
        return 0.0, kappa_warn
    return float(min(cell_neffs)), kappa_warn


def compute_censoring_certs(
    a_bound: np.ndarray, b_bound: np.ndarray, xi: np.ndarray, xj: np.ndarray, qi: int, qj: int,
    primary_cell: tuple[int, int] = (1, 1),
) -> dict[str, float]:
    """Exact per-cell and shape-level censoring certificates (Steers 4 & 13)."""
    is_ceil = np.isposinf(b_bound)
    is_floor = np.isneginf(a_bound)
    ceil_max = 0.0
    floor_nonbase_max = 0.0
    ceil_primary = 0.0
    for a in range(qi):
        for b in range(qj):
            mask = (xi == a) & (xj == b)
            cnt = int(mask.sum())
            if cnt == 0:
                continue
            cf = float(is_ceil[mask].mean())
            ff = float(is_floor[mask].mean())
            ceil_max = max(ceil_max, cf)
            if not (a == 0 and b == 0):
                floor_nonbase_max = max(floor_nonbase_max, ff)
            if (a, b) == primary_cell:
                ceil_primary = cf
    return {
        "cell_ceil_frac_primary": ceil_primary,
        "cell_ceil_frac_max": ceil_max,
        "cell_floor_frac_nonbase_max": floor_nonbase_max,
    }


def compute_top2_clade_var_frac(
    T_full: float,
    clades: np.ndarray,
    y_tilde: np.ndarray,
    X_tilde: np.ndarray,
    Z_tilde: np.ndarray,
    X_tilde_I: np.ndarray,
    Z_tilde_I: np.ndarray,
    tau: float = TAU_DEFAULT,
) -> float:
    """Exact leave-top-2-clades-out statistic drop max(0, 1 - T^{(-g1,-g2)} / T) (Steer 9)."""
    if T_full <= 1e-12:
        return 1.0
    uniq = np.unique(clades)
    if len(uniq) <= 2:
        return 1.0
    drops = []
    for g in uniq:
        keep = clades != g
        res_g = _project_and_hc3(
            y_tilde[keep], X_tilde[keep], Z_tilde[keep], X_tilde_I[keep], Z_tilde_I[keep], tau=tau
        )
        t_g = 0.0 if res_g["df_int_eff"] == 0 else float(res_g["T_hc3"])
        drops.append((T_full - t_g, g))
    drops.sort(key=lambda x: x[0], reverse=True)
    g1, g2 = drops[0][1], drops[1][1]
    keep2 = (clades != g1) & (clades != g2)
    res_2 = _project_and_hc3(
        y_tilde[keep2], X_tilde[keep2], Z_tilde[keep2], X_tilde_I[keep2], Z_tilde_I[keep2], tau=tau
    )
    if res_2["df_int_eff"] == 0:
        return 1.0
    return float(np.clip(1.0 - float(res_2["T_hc3"]) / T_full, 0.0, 1.0))


def eval_order2_pair(
    xi: np.ndarray,
    xj: np.ndarray,
    qi: int,
    qj: int,
    null_fit: dict,
    K_lro: np.ndarray,
    clades: np.ndarray,
    a_bound: np.ndarray,
    b_bound: np.ndarray,
    tau: float = TAU_DEFAULT,
    no_main_projection: bool = False,
    compute_top2: bool = True,
) -> dict[str, float | int | bool]:
    """Evaluate one order-2 pair with full BLUEPRINT §2.A certificates."""
    X_S, Z_S, beta1 = _build_order2_design(xi, xj, qi, qj)
    inv_W = null_fit["inv_sqrt_W"]
    inv_I = null_fit["inv_sqrt_I"]
    y_tilde = inv_W @ null_fit["y_eff"]
    X_tilde = inv_W @ X_S
    Z_tilde = inv_W @ Z_S
    X_tilde_I = inv_I @ X_S
    Z_tilde_I = inv_I @ Z_S

    stats_res = _project_and_hc3(
        y_tilde, X_tilde, Z_tilde, X_tilde_I, Z_tilde_I, tau=tau, no_main_projection=no_main_projection
    )
    eff_c, kappa_warn = compute_eff_clades(K_lro, xi, xj, qi, qj)
    cens = compute_censoring_certs(a_bound, b_bound, xi, xj, qi, qj)
    top2 = (
        compute_top2_clade_var_frac(
            float(stats_res["T_hc3"]), clades, y_tilde, X_tilde, Z_tilde, X_tilde_I, Z_tilde_I, tau=tau
        )
        if compute_top2 and stats_res["df_int_eff"] > 0
        else 1.0
    )
    quarantined = (
        stats_res["df_int_eff"] == 0
        or eff_c < 3.0
        or top2 > 0.85
        or cens["cell_ceil_frac_max"] >= 0.50
        or cens["cell_floor_frac_nonbase_max"] >= 0.90
    )
    return {
        "beta1": beta1,
        **stats_res,
        "eff_clades": eff_c,
        "kappa_warn": kappa_warn,
        "top2_clade_var_frac": top2,
        **cens,
        "quarantined": quarantined,
    }


def scan_panel_binary_wild_maxT(
    G_bin: np.ndarray,
    null_fit: dict,
    U_k: np.ndarray,
    eigvals_k: np.ndarray,
    a_bound: np.ndarray,
    b_bound: np.ndarray,
    n_boot: int = 500,
    seed: int = 42,
    tau: float = TAU_DEFAULT,
    mode: str = "full",
) -> dict[str, np.ndarray | float | int]:
    """Vectorized binary order-2 panel scan + decomposed kinship-wild max-T calibration.

    Modes (same code with 1 safeguard toggled off for CP0 oracle-fails):
      - 'full': Tobit-LMM + K_LRO + per-shape P_{V,S} + HC3 + decomposed kinship-wild max-T
      - 'no_kinship': K_LRO = 0 (ordinary Tobit/HC3)
      - 'iid_perm': naive i.i.d. tip label permutation ignoring K_LRO
      - 'no_main_projection': global P_{V,1} only (omits per-shape main-effect projection)
      - 'gaussian_mvn': raw uncensored homoscedastic Gaussian score + MVN parametric bootstrap
    """
    n, L = G_bin.shape
    pairs = [(i, j) for i in range(L) for j in range(i + 1, L)]
    M = len(pairs)
    inv_W = null_fit["inv_sqrt_W"]
    inv_I = null_fit["inv_sqrt_I"]
    y_eff = null_fit["y_eff"]

    # Build whitened 1-col mains and pairwise products in two single BLAS DGEMMs
    ones = np.ones((n, 1), dtype=np.float64)
    G_f = (G_bin > 0).astype(np.float64)
    Z_raw = np.empty((n, M), dtype=np.float64)
    valid_beta1 = np.zeros(M, dtype=bool)
    for m, (i, j) in enumerate(pairs):
        gi, gj = G_f[:, i], G_f[:, j]
        z = gi * gj
        Z_raw[:, m] = z
        c11 = int(z.sum())
        c10 = int(gi.sum()) - c11
        c01 = int(gj.sum()) - c11
        c00 = n - c11 - c10 - c01
        if c00 > 0 and c10 > 0 and c01 > 0 and c11 > 0:
            valid_beta1[m] = True

    X_all_W = inv_W @ np.hstack([ones, G_f])
    Z_all_W = inv_W @ Z_raw
    X_all_I = inv_I @ np.hstack([ones, G_f])
    Z_all_I = inv_I @ Z_raw

    Z_perp = np.zeros((n, M), dtype=np.float64)
    H_fac = np.ones((n, M), dtype=np.float64)
    df_eff = np.zeros(M, dtype=int)
    for m, (i, j) in enumerate(pairs):
        if not valid_beta1[m]:
            continue
        cols = [0] if mode == "no_main_projection" else [0, i + 1, j + 1]
        Xw = X_all_W[:, cols]
        Xi = X_all_I[:, cols]
        qw, _ = linalg.qr(Xw, mode="economic")
        qi, _ = linalg.qr(Xi, mode="economic")
        zp_w = Z_all_W[:, m] - qw @ (qw.T @ Z_all_W[:, m])
        zp_i = Z_all_I[:, m] - qi @ (qi.T @ Z_all_I[:, m])
        s0 = max(float(linalg.norm(zp_i)), 1e-12)
        sw = float(linalg.norm(zp_w))
        if sw < tau * s0:
            continue
        df_eff[m] = 1
        Z_perp[:, m] = zp_w
        q_full = np.column_stack([qw, zp_w / sw])
        h_d = np.clip(np.sum(q_full * q_full, axis=1), 0.0, 0.99)
        H_fac[:, m] = 1.0 / (1.0 - h_d)

    # Observed whitened residual + bootstrap matrix (N x (1 + n_boot))
    rng = np.random.default_rng(seed)
    yt_obs = inv_W @ y_eff
    # Center against intercept in whitened space for null residual matrix
    q0 = X_all_W[:, :1] / max(float(linalg.norm(X_all_W[:, :1])), 1e-12)
    r_obs = yt_obs - q0 @ (q0.T @ yt_obs)

    Y_boot = np.empty((n, n_boot), dtype=np.float64)
    if mode == "iid_perm":
        for b in range(n_boot):
            Y_boot[:, b] = inv_W @ rng.permutation(y_eff)
    elif mode == "gaussian_mvn":
        # Homoscedastic MVN draw in whitened space: V_W^{-1/2} y^(b) ~ N(0, I_N)
        Y_boot = rng.standard_normal((n, n_boot))
    else:
        sg = float(np.sqrt(max(null_fit["sg2"], 0.0)))
        e_eff = null_fit["s"] / null_fit["w_floor"]
        sqrt_ev = np.sqrt(np.maximum(eigvals_k, 0.0))
        L_k = U_k * sqrt_ev[None, :]
        # Decomposed kinship + Rademacher wild bootstrap on working score residuals, then whiten once
        Zg = rng.standard_normal((n, n_boot))
        W_rad = rng.choice(np.array([-1.0, 1.0]), size=(n, n_boot))
        Y_orig = sg * (L_k @ Zg) + e_eff[:, None] * W_rad
        Y_boot = inv_W @ Y_orig

    R_boot = Y_boot - q0 @ (q0.T @ Y_boot)
    R_all = np.column_stack([r_obs, R_boot])  # N x (1 + n_boot)

    # Single BLAS pass for all M pairs x (1 + n_boot)
    U_all = Z_perp.T @ R_all  # M x (1 + n_boot)
    if mode == "gaussian_mvn":
        # Homoscedastic score denominator: ||z_perp||^2 * (||r||^2 / (n - 4))
        z2 = np.sum(Z_perp * Z_perp, axis=0)[:, None]
        s2 = (np.sum(R_all * R_all, axis=0) / max(n - 4, 1))[None, :]
        denom = np.maximum(z2 * s2, 1e-18)
    else:
        ZH2 = (Z_perp * H_fac) ** 2
        denom = np.maximum(ZH2.T @ (R_all * R_all), 1e-18)

    T_all = np.where(df_eff[:, None] > 0, (U_all * U_all) / denom, 0.0)
    T_obs = T_all[:, 0]
    boot_max = np.max(T_all[:, 1:], axis=0) if n_boot > 0 else np.zeros(1)
    p_adj = (1.0 + np.sum(boot_max[None, :] >= T_obs[:, None], axis=1)) / (n_boot + 1.0)
    return {
        "T_obs": T_obs,
        "p_adj": p_adj,
        "boot_max": boot_max,
        "df_int_eff": df_eff,
        "n_sig_05": int(np.sum(p_adj <= 0.05)),
        "max_T_obs": float(np.max(T_obs)) if M else 0.0,
        "q95_boot_max": float(np.quantile(boot_max, 0.95)),
    }

