#!/usr/bin/env python3
"""CP0 core statistical / evaluation helpers (counted as NON-EXEMPT core stat/eval LOC).

  - Whole-genome pairwise SNP distances + <=50-SNP single-linkage components + atomic
    majority-split component assignment (SPLIT_PROTOCOL.md §1 anti-leakage rule).
  - Patristic tree covariance (GISP K_tree).
  - Analytical MDE_80% (dilutions via exact GLS interaction SE under the fitted Tobit-LMM
    working covariance; dR2; ME) and the pre-registered CP0 abort rules (BLUEPRINT.md §5).
"""

from __future__ import annotations

import math
from collections import defaultdict

import numpy as np
from scipy import linalg, sparse, stats
from scipy.sparse.csgraph import connected_components

SPLIT_ORDER = ("DEV", "VAL_DEV", "VAULT_FINAL")
# Pre-stated tie-break (stated before the run): on an exact count tie, the component goes to the
# most-held-out split (VAULT_FINAL > VAL_DEV > DEV) so held-out sets are never weakened by a tie.
TIE_PRIORITY = {"VAULT_FINAL": 0, "VAL_DEV": 1, "DEV": 2}


def pairwise_snp_distance(alt_iso, alt_pos, miss_iso, miss_pos, n_iso, block_cols=6000):
    """Exact pairwise SNP distance over the supplied position set (position-level, any alt).

    d(i,j) = n_i + n_j - 2|A_i ∩ A_j| - |A_i ∩ M_j| - |A_j ∩ M_i|, where A = confident alt calls
    and M = null/het/filter-fail calls (positions where a call is missing are not counted).
    Different alt bases at the same position count as identical (conservative: merges more).
    """
    upos, pos_idx = np.unique(alt_pos, return_inverse=True)
    A = sparse.csr_matrix((np.ones(len(alt_iso), np.float32), (alt_iso, pos_idx)), shape=(n_iso, len(upos)))
    A.data[:] = 1.0  # collapse duplicate (iso,pos) entries from multi-alt rows
    A.sum_duplicates(); A.data[:] = 1.0
    n_alt = np.asarray(A.sum(axis=1)).ravel()
    # Missing calls restricted to positions that carry an alt somewhere
    mp = np.searchsorted(upos, miss_pos)
    ok = (mp < len(upos)) & (upos[np.minimum(mp, len(upos) - 1)] == miss_pos)
    M = sparse.csr_matrix((np.ones(int(ok.sum()), np.float32), (miss_iso[ok], mp[ok])), shape=(n_iso, len(upos)))
    M.sum_duplicates(); M.data[:] = 1.0
    C = (A @ M.T).toarray().astype(np.float32)
    C += C.T
    # Shared-alt counts: only positions carried by >= 2 isolates contribute
    cnt = np.asarray(A.sum(axis=0)).ravel()
    shared_cols = np.where(cnt >= 2)[0]
    A_csc = A.tocsc()
    S = np.zeros((n_iso, n_iso), dtype=np.float32)
    for s in range(0, len(shared_cols), block_cols):
        blk = A_csc[:, shared_cols[s:s + block_cols]].toarray()
        S += blk @ blk.T
    D = n_alt[:, None].astype(np.float32) + n_alt[None, :].astype(np.float32) - 2.0 * S - C
    np.fill_diagonal(D, 0.0)
    return D, {"n_positions": int(len(upos)), "n_shared_positions": int(len(shared_cols)),
               "median_alt_per_isolate": float(np.median(n_alt))}


def assign_components(D, site_split, threshold=50):
    """Single-linkage components over ALL pairs with d <= threshold; each component that straddles
    splits is assigned atomically to the split holding the majority of its isolates (pre-stated rule,
    MIC-blind; ties -> TIE_PRIORITY). Returns final split labels + diagnostics."""
    n = len(site_split)
    adj = sparse.csr_matrix(D <= threshold)
    n_comp, lab = connected_components(adj, directed=False)
    final = np.array(site_split, dtype=object)
    sizes = np.bincount(lab)
    members = defaultdict(list)
    for i, c in enumerate(lab):
        members[c].append(i)
    straddle, moved = [], np.zeros(n, dtype=bool)
    for c, idx in members.items():
        labs = [site_split[i] for i in idx]
        counts = {s: labs.count(s) for s in SPLIT_ORDER if s in labs}
        if len(counts) <= 1:
            continue
        target = sorted(counts, key=lambda s: (-counts[s], TIE_PRIORITY[s]))[0]
        for i in idx:
            if final[i] != target:
                moved[i] = True
            final[i] = target
        straddle.append({"size": len(idx), "counts": counts, "assigned": target})
    # Post-condition: zero cross-split pairs within threshold
    lab_arr = np.array([SPLIT_ORDER.index(s) for s in final])
    ii, jj = np.nonzero(np.triu(D <= threshold, 1))
    n_leak = int(np.sum(lab_arr[ii] != lab_arr[jj]))
    straddle.sort(key=lambda r: -r["size"])
    return final, {
        "threshold_snps": threshold, "n_components": int(n_comp), "largest_component": int(sizes.max()),
        "largest_component_frac": round(float(sizes.max()) / n, 4),
        "n_singletons": int(np.sum(sizes == 1)), "n_straddling_components": len(straddle),
        "n_isolates_moved": int(moved.sum()), "top_straddling": straddle[:15],
        "n_cross_split_pairs_le_threshold_after": n_leak,
    }, moved


def parse_newick_patristic_cov(nwk_text: str, tip_order: list[str]) -> np.ndarray:
    """Newick parse -> covariance K[i,j] = depth(MRCA(i,j)) (shared root-to-MRCA path), mean-diag 1."""
    s = nwk_text.strip().rstrip(";")
    parent, blen, name_to_id, children = {}, {}, {}, defaultdict(list)
    root, next_id, stack, cur, i = 0, 1, [0], 0, 0
    while i < len(s):
        ch = s[i]
        if ch in "(,":
            if ch == ",":
                stack.pop()
            node, next_id = next_id, next_id + 1
            parent[node] = stack[-1]; children[stack[-1]].append(node); stack.append(node); cur = node; i += 1
        elif ch == ")":
            stack.pop(); cur = stack[-1]; i += 1
        elif ch == ":":
            j = i + 1
            while j < len(s) and s[j] not in ",()":
                j += 1
            blen[cur] = max(float(s[i + 1:j]), 0.0); i = j
        elif ch.isspace():
            i += 1
        else:
            j = i
            while j < len(s) and s[j] not in ":,()":
                j += 1
            label = s[i:j].strip().strip("'\"")
            if label:
                name_to_id[label] = cur
            i = j
    order, bfs = [], [root]
    for u in bfs:
        bfs.extend(children[u])
    tip_idx = {name_to_id[t]: k for k, t in enumerate(tip_order)}
    K = np.zeros((len(tip_order),) * 2)
    sub: dict[int, list[int]] = {}
    for u in reversed(bfs):
        tips = ([tip_idx[u]] if u in tip_idx else []) + [t for v in children[u] for t in sub[v]]
        sub[u] = tips
        if blen.get(u, 0.0) > 0.0 and tips:
            arr = np.array(tips)
            K[np.ix_(arr, arr)] += blen[u]
    md = float(np.mean(np.diag(K)))
    return 0.5 * (K + K.T) / (md if md > 0 else 1.0)


def gls_interaction_se(xi, xj, K, sg2, w_floor):
    """Exact GLS SE of the 2x2 interaction coefficient under V_W = sg2*K + diag(1/w_floor)
    (the fitted Tobit-LMM working covariance; censored isolates carry their reduced Fisher weight)."""
    X = np.column_stack([np.ones(len(xi)), xi, xj, xi * xj]).astype(np.float64)
    V = sg2 * K + np.diag(1.0 / w_floor)
    L = linalg.cholesky(0.5 * (V + V.T), lower=True)
    Xw = linalg.solve_triangular(L, X, lower=True)
    info = Xw.T @ Xw
    return float(math.sqrt(linalg.inv(info)[3, 3]))


def analytical_mde(se_int, xi, xj, y_mid, n_tests, n_susceptible, n11_susceptible, alpha=0.05, power=0.80,
                   mcnemar_alpha=0.01):
    """MDE_80% in three CP0 currencies (Steer 7).

    - MDE_80%_dilutions = (z_{1-alpha/(2 n_tests)} + z_power) * SE_GLS(interaction)  [Bonferroni over panel pairs]
    - MDE_80%_dR2 = MDE_dil^2 * Var(z_perp) / Var(y)  with z_perp the OLS residual of the interaction
      indicator on [1, x_i, x_j] (share of DEV log2-MIC variance explained by an MDE-sized interaction).
    - MDE_80%_ME = smallest absolute ME-rate drop delta such that P(Binom(N_S, delta) >= k_min) >= 0.80, where
      k_min is the smallest count of (necessarily one-directional) S-isolate reclassifications giving exact
      two-sided McNemar p <= 0.01 (Gate 3 currency). max_possible_ME_drop = n11_S / N_S is reported as a
      non-binding diagnostic (the ceiling a (1,1)-cell reclassification could achieve).
    """
    z = float(stats.norm.isf(alpha / (2.0 * n_tests))) + float(stats.norm.ppf(power))
    mde_dil = z * se_int
    X = np.column_stack([np.ones(len(xi)), xi, xj]).astype(np.float64)
    zint = (xi * xj).astype(np.float64)
    zp = zint - X @ linalg.lstsq(X, zint)[0]
    mde_dr2 = min(mde_dil ** 2 * float(np.var(zp)) / max(float(np.var(y_mid)), 1e-12), 1.0)
    k_min = next(k for k in range(1, 100) if 2.0 * 0.5 ** k <= mcnemar_alpha)
    if n_susceptible <= 0:
        mde_me = 1.0
    else:
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if stats.binom.sf(k_min - 1, n_susceptible, mid) >= power:
                hi = mid
            else:
                lo = mid
        mde_me = hi
    return {
        "mde_dilutions": round(mde_dil, 4), "mde_dR2": round(mde_dr2, 5), "mde_ME": round(mde_me, 5),
        "mcnemar_k_min": k_min, "n_susceptible": int(n_susceptible),
        "max_possible_me_drop": round(n11_susceptible / n_susceptible, 5) if n_susceptible > 0 else 0.0,
        "z_alpha_bonf_plus_z_power": round(z, 4), "n_tests_bonferroni": n_tests,
    }


def evaluate_cp0_abort(n_dev, n_11, eff_clades, ceil_primary, floor_nonbase_max, mde, currency):
    """Pre-registered CP0 abort rules, verbatim (BLUEPRINT.md §5 / SPLIT_PROTOCOL.md §1 / ROADMAP CP0)."""
    r = []
    if n_dev < 500:
        r.append(f"N_dev={n_dev}<500")
    if n_11 < 10:
        r.append(f"n_11={n_11}<10")
    if eff_clades < 3.0:
        r.append(f"eff_clades={eff_clades:.3f}<3.0")
    if ceil_primary >= 0.80:
        r.append(f"cell_ceil_frac(c_primary)={ceil_primary:.3f}>=0.80")
    if floor_nonbase_max >= 0.90:
        r.append(f"cell_floor_frac_nonbase_max={floor_nonbase_max:.3f}>=0.90")
    if mde["mde_dilutions"] > 1.5:
        r.append(f"MDE_80%_dilutions={mde['mde_dilutions']:.3f}>1.5")
    if currency == "dR2" and mde["mde_dR2"] > 0.015:
        r.append(f"MDE_80%_dR2={mde['mde_dR2']:.4f}>0.015")
    if currency == "ME" and mde["mde_ME"] > 0.010:
        r.append(f"MDE_80%_ME={mde['mde_ME']:.4f}>0.010")
    return ("ABORT" if r else "CONTINUE"), r
