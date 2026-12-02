#!/usr/bin/env python3
"""Programmatically populate splits/SPLIT_PROTOCOL.md registry table from cp0_splits_and_power.json."""

from __future__ import annotations

import json
import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
IN_JSON = REPO_ROOT / "results" / "cp0_splits_and_power.json"
SPLIT_MD = REPO_ROOT / "splits" / "SPLIT_PROTOCOL.md"


def main() -> None:
    d = json.loads(IN_JSON.read_text())
    mtb = d["mtb_cryptic"]
    ng = d["ngon_gisp"]

    rows = [
        f"*Written programmatically by `pilot/cp0_write_registry.py` from `results/cp0_splits_and_power.json` (`{d['generated_utc']}`); hashes recorded in `splits/SHA256SUMS.txt`.*",
        "",
        f"*M. tb* split: site-level then <=50-SNP atomic components (`{mtb['split']['components']['n_isolates_moved']}` isolates moved; realized DEV/VAL_DEV/VAULT = `{mtb['split']['realized_fractions']}`). GISP: BAPS-atomic, DEV/VAL = `{ng['dev_frac_of_gisp']}`/`{ng['val_dev_frac_of_gisp']}` vs 0.70/0.30 target; >=20-SNP buffer unverified.*",
        "",
        "| Pathogen / Arm | Split | Manifest | Post-Filter $N$ | Primary $n_{11}$ | `eff_clades` | Ceil($c_{primary}$) / Nonbase Floor | `MDE_80%` ($\\log_2$ / $\\Delta R^2$ / ME) | `CP0` Abort Rule | SHA256 | Seal Status |",
        "|---|---|---|---:|---:|---:|---|---|---|---|---|",
    ]
    # Primary M. tb rows
    for arm_key, label in [
        ("mtb_Rv0678_x_mmpL5_BDQ", "*M. tb* (`Rv0678×mmpL5` BDQ)"),
        ("mtb_Rv0678_x_mmpL5_CFZ", "*M. tb* (`Rv0678×mmpL5` CFZ)"),
        ("mtb_eis_prom_x_eis_lof_KAN", "*M. tb* (`eis` prom×LoF KAN)"),
        ("mtb_embB_x_embA_ubiA_EMB", "*M. tb* (`embB×embA/ubiA` EMB)"),
        ("mtb_inhA_x_katG_INH", "*M. tb* (`inhA×katG` INH)"),
        ("mtb_rpoB_x_rpoC_RIF_negctrl", "*M. tb* (`rpoB×rpoC` RIF negctrl)"),
        ("mtb_gyrA_x_gyrB_LEV", "*M. tb* (`gyrA QRDR×gyrB` LEV)"),
    ]:
        a = mtb["arms"][arm_key]
        rows.append(
            f"| {label} | `DEV` | `{mtb['manifests']['DEV']['path']}` | {a['n_dev']} | {a['cells']['n_11']} | {a.get('eff_clades', '—')} | {a.get('cell_ceil_frac_primary', '—')} / {a.get('cell_floor_frac_nonbase_max', '—')} | {a.get('mde_dilutions', '—')} / {a.get('mde_dR2', '—')} / {a.get('mde_ME', '—') if a.get('currency') == 'ME' else '—'} | **{a['verdict']}** | `{mtb['manifests']['DEV']['sha256'][:16]}…` | `OPEN (CP0)` |"
        )
    rows.append(
        f"| *M. tb* (CRyPTIC) | `VAL_DEV` | `{mtb['manifests']['VAL_DEV']['path']}` | {mtb['n_val_dev']} | — | — | — | — | — | `{mtb['manifests']['VAL_DEV']['sha256'][:16]}…` | `OPEN (CP1+)` |"
    )
    rows.append(
        f"| *M. tb* (CRyPTIC) | `VAULT_FINAL` | `{mtb['manifests']['VAULT_FINAL']['path']}` | {mtb['n_vault_final']} (IDs only) | — | — | — | — | — | `{mtb['manifests']['VAULT_FINAL']['sha256'][:16]}…` | **`SEALED (POST-CP3)`** |"
    )

    for arm_key, label in [
        ("ngon_porB_x_mtrR_CRO", "*N. gonorrhoeae* (`porB×mtrR` CRO)"),
        ("ngon_porB_x_mtrR_CFX", "*N. gonorrhoeae* (`porB×mtrR` CFX)"),
        ("ngon_penA_x_mtrR_CRO", "*N. gonorrhoeae* (`penA×mtrR` CRO)"),
        ("ngon_pbp2_542_551_x_porB_CRO", "*N. gonorrhoeae* (`pbp2×porB` CRO)"),
        ("ngon_gyrA_x_parC_CIP", "*N. gonorrhoeae* (`gyrA×parC` CIP)"),
        ("ngon_mtrp_x_mtrD_AZI_gate2_empty", "*N. gonorrhoeae* (`mtrp×mtrD` AZI Gate 2)"),
    ]:
        a = ng["arms"][arm_key]
        rows.append(
            f"| {label} | `DEV` | `{ng['manifests']['DEV']['path']}` | {a['n_dev']} | {a['cells']['n_11']} | {a.get('eff_clades', '—')} | {a.get('cell_ceil_frac_primary', '—')} / {a.get('cell_floor_frac_nonbase_max', '—')} | {a.get('mde_dilutions', '—')} / {a.get('mde_dR2', '—')} / — | **{a['verdict']}** | `{ng['manifests']['DEV']['sha256'][:16]}…` | `OPEN (CP0)` |"
        )
    rows.append(
        f"| *N. gonorrhoeae* (GISP) | `VAL_DEV` | `{ng['manifests']['VAL_DEV']['path']}` | {ng['n_val_dev']} | — | — | — | — | — | `{ng['manifests']['VAL_DEV']['sha256'][:16]}…` | `OPEN (CP1+)` |"
    )
    rows.append(
        f"| *N. gonorrhoeae* (External non-US) | `VAULT_FINAL` | `{ng['manifests']['VAULT_FINAL']['path']}` | {ng['n_vault_final']} (IDs only) | — | — | — | — | — | `{ng['manifests']['VAULT_FINAL']['sha256'][:16]}…` | **`SEALED (POST-CP3)`** |"
    )
    rows.append(
        "| *S. pneumoniae* (Conditional) | `DROPPED` | — | — | — | — | — | — | **DROPPED_AT_CP0 (no packaged <15 GB core-SNP + MIC bundle)** | — | `DROPPED` |"
    )

    block = "<!-- REGISTRY:BEGIN -->\n" + "\n".join(rows) + "\n<!-- REGISTRY:END -->"
    txt = SPLIT_MD.read_text()
    new_txt = re.sub(r"<!-- REGISTRY:BEGIN -->.*?<!-- REGISTRY:END -->", lambda _m: block, txt, flags=re.S)
    SPLIT_MD.write_text(new_txt)
    print(f"Updated registry table in {SPLIT_MD}")


if __name__ == "__main__":
    main()
