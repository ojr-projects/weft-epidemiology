#!/usr/bin/env python3
"""CP0 numerical parity check: Pillar 1 per-shape Cholesky projection vs frozen WEFT v1.0.0.

Verifies < 1e-8 parity on uncorrelated/diagonal weighted-ANOVA fixtures (K_LRO = 0, W = diag(w_i))
against the unmodified frozen WEFT v1.0.0 binary (../WEFT @ 587df09, compiled read-only).

Writes:
  - results/cp0_parity_check.json
"""

from __future__ import annotations

import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from weft_epi_core import _build_order2_design, _project_and_hc3

REPO_ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = REPO_ROOT / "results"
OUT_JSON = RESULTS_DIR / "cp0_parity_check.json"

BASES = np.array(["A", "C", "G", "T"])


def find_frozen_weft_bin() -> Path:
    env_bin = os.environ.get("WEFT_BIN")
    candidates = [
        Path(env_bin) if env_bin else None,
        REPO_ROOT / "data" / "weft_target" / "release" / "weft",
        REPO_ROOT.parent / "weft-microbe" / "data" / "weft_target" / "release" / "weft",
        REPO_ROOT.parent / "WEFT" / "rust" / "target" / "release" / "weft",
    ]
    for p in candidates:
        if p is not None and p.exists():
            return p
    raise FileNotFoundError("Frozen WEFT v1.0.0 binary not found; build ../WEFT/rust --locked into data/weft_target.")


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    weft_bin = find_frozen_weft_bin()

    rng = np.random.default_rng(20261202)
    N = 1200
    L = 6  # 6 flanking slots -> C(6,2) = 15 order-2 pairs (plus dummy center at pos L//2)
    G = rng.integers(0, 4, size=(N, L))
    # Plant both main effects and a pairwise interaction at (0, 3) + heteroscedastic weights
    y = (
        0.5 * (G[:, 0] == 1)
        - 0.4 * (G[:, 3] == 2)
        + 1.1 * ((G[:, 0] == 1) & (G[:, 3] == 2))
        + rng.normal(0.0, 1.0, size=N)
    )
    # Fixture 1: unweighted (w_i = 1.0, score_input=False)
    # Fixture 2: weighted Fisher score input (u_i = w_i * y_i, w_i in [0.2, 1.0])
    w_vec = rng.uniform(0.2, 1.0, size=N)
    # Center y globally (zero stratum shift) so single-stratum WEFT matches unstratified OLS
    y_unw = y - y.mean()
    y_w = y - np.sum(w_vec * y) / np.sum(w_vec)

    fixtures = []
    for name, use_weights in [("unweighted_diagonal", False), ("weighted_diagonal_score", True)]:
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            tsv_in = td_p / "fixture.tsv"
            out_pfx = td_p / "weft_out"
            with tsv_in.open("w") as fh:
                for i in range(N):
                    # Insert dummy anchor 'A' at center (L//2) because WEFT continuous drops center
                    seq_chars = list(BASES[G[i, : L // 2]]) + ["A"] + list(BASES[G[i, L // 2 :]])
                    seq = "".join(seq_chars)
                    if use_weights:
                        u_i = w_vec[i] * y_w[i]
                        fh.write(f"{seq}\t{u_i:.12f}\t0\t{w_vec[i]:.12f}\n")
                    else:
                        fh.write(f"{seq}\t{y_unw[i]:.12f}\t0\n")

            cmd = [
                str(weft_bin), "continuous",
                "-i", str(tsv_in), "-o", str(out_pfx),
                "--max-order", "2", "--n-perm", "20", "--drop-center", "--no-center-strata",
            ]
            if use_weights:
                cmd.append("--score-input")
            proc = subprocess.run(cmd, check=True, capture_output=True, text=True)

            o2_path = Path(f"{out_pfx}.order2.tsv")
            rows = o2_path.read_text().splitlines()
            hdr = rows[0].split("\t")
            col = {k: idx for idx, k in enumerate(hdr)}

            # Map WEFT signed offsets (-3,-2,-1,+1,+2,+3) -> column indices 0..5
            off_to_idx = {(-3): 0, (-2): 1, (-1): 2, 1: 3, 2: 4, 3: 5}
            max_abs_diff_F = 0.0
            max_abs_diff_dR2 = 0.0
            n_pairs_checked = 0
            pair_details = []

            w_diag = w_vec if use_weights else np.ones(N)
            sqrt_w = np.sqrt(w_diag)
            y_cur = y_w if use_weights else y_unw
            y_tilde = sqrt_w * y_cur

            for ln in rows[1:]:
                parts = ln.split("\t")
                o1, o2 = int(parts[col["off1"]]), int(parts[col["off2"]])
                weft_F = float(parts[col["f2"]])
                weft_dR2 = float(parts[col["dr2_2"]])
                weft_df = int(parts[col["df_int"]])
                i, j = off_to_idx[o1], off_to_idx[o2]
                X_S, Z_S, beta1 = _build_order2_design(G[:, i], G[:, j], 4, 4)
                X_t = sqrt_w[:, None] * X_S
                Z_t = sqrt_w[:, None] * Z_S
                py_res = _project_and_hc3(y_tilde, X_t, Z_t, X_t, Z_t, tau=1e-9)
                assert weft_df == beta1 == int(py_res["df_int_eff"]), f"df mismatch: {weft_df} vs {beta1} vs {py_res['df_int_eff']}"
                diff_F = abs(weft_F - float(py_res["F_hom"]))
                diff_dR2 = abs(weft_dR2 - float(py_res["dR2_hom"]))
                max_abs_diff_F = max(max_abs_diff_F, diff_F)
                max_abs_diff_dR2 = max(max_abs_diff_dR2, diff_dR2)
                n_pairs_checked += 1
                pair_details.append({
                    "o1": o1, "o2": o2, "beta1": beta1,
                    "weft_F": weft_F, "py_F": float(py_res["F_hom"]), "abs_diff_F": diff_F,
                    "weft_dR2": weft_dR2, "py_dR2": float(py_res["dR2_hom"]), "abs_diff_dR2": diff_dR2,
                })

            fixtures.append({
                "fixture": name,
                "n_obs": N,
                "n_pairs_checked": n_pairs_checked,
                "max_abs_diff_F": max_abs_diff_F,
                "max_abs_diff_dR2": max_abs_diff_dR2,
                "pass_1e_8": bool(max_abs_diff_F < 1e-8 and max_abs_diff_dR2 < 1e-8),
                "weft_stderr_tail": proc.stderr.strip().splitlines()[-2:] if proc.stderr.strip() else [],
                "sample_pairs": pair_details[:3],
            })

    out = {
        "weft_bin": str(weft_bin),
        "all_pass_1e_8": all(f["pass_1e_8"] for f in fixtures),
        "fixtures": fixtures,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))
    assert out["all_pass_1e_8"], "Parity check FAILED >= 1e-8!"


if __name__ == "__main__":
    main()
