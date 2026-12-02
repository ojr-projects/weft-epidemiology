#!/usr/bin/env python3
"""CP0 3-way atomic clade-blocked splits, raw GISP verification, & MDE_80% power aborts (I/O driver).

Statistical / evaluation logic lives in `cp0_power_core.py` (distances, components, MDE, aborts)
and `weft_epi_core.py` (kinship, Tobit-LMM null, certificates). This file is I/O + bookkeeping.

M. tb split (CP0 fix, 2026-12-02): site-level DEV/VAL_DEV/VAULT_FINAL assignment, then whole-genome
<=50-SNP single-linkage components (all filter-pass non-het SNPs outside PE/PPE, from VARIANTS via
`cp0_mtb_genotypes.py`) are assigned atomically to the majority split (MIC-blind; vault genotypes
used for this step only). VAULT_FINAL phenotypes/MICs are NEVER read: every phenotype parser loop
starts by dropping every non-DEV row.

Writes:
  - splits/{mtb,ngon}_{dev,val_dev,vault_final}_manifest.tsv, splits/SHA256SUMS.txt
  - data/cache/{ngon_dev,mtb_dev_core,mtb_dev_neutral_panels,mtb_dev_resistome}.npz
  - results/cp0_splits_and_power.{json,md}
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pcsv
from scipy import linalg

from cp0_power_core import (
    analytical_mde, assign_components, evaluate_cp0_abort, gls_interaction_se,
    pairwise_snp_distance, parse_newick_patristic_cov,
)
from weft_epi_core import (
    _build_order2_design, build_kinship_lro, compute_censoring_certs, compute_eff_clades, fit_tobit_lmm_null,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
CACHE_DIR = DATA_DIR / "cache"
SPLITS_DIR = REPO_ROOT / "splits"
RESULTS_DIR = REPO_ROOT / "results"

# Pre-registered atomic site/country 3-way split for CRyPTIC M. tuberculosis (zero MIC peeking)
MTB_DEV_SITES = {"05", "04", "03", "02"}          # Peru, India, Germany, China
MTB_VAL_SITES = {"06", "11", "01"}                # Italy, Sweden, USA
MTB_VAULT_SITES = {"10", "20", "17", "08", "14"}  # South Africa (3 sites), Vietnam, Brazil
SPLIT_TARGET = {"DEV": 0.50, "VAL_DEV": 0.20, "VAULT_FINAL": 0.30}
CLUSTER_SNP_THRESHOLD = 50

# Frozen external WHO-catalogue AMR gene list (masks + resistome loci; zero DEV double-dipping)
WHO_AMR_GENES = {
    "rpoB", "rpoC", "rpoA", "katG", "inhA", "fabG1", "ahpC", "Rv0678", "mmpL5", "mmpS5",
    "eis", "embB", "embA", "embC", "ubiA", "gyrA", "gyrB", "pncA", "rrs", "rrl", "ethA",
    "ethR", "rpsL", "gid", "tlyA", "ddn", "fbiA", "fbiB", "fbiC", "fgd1", "atpE", "pepQ",
    "rplC", "alr", "ddlA", "thyA", "thyX", "ribD", "Rv1979c", "mmpL3", "panD", "rpsA",
}
KLRO_AMR_BUFFER = 5_000        # BLUEPRINT §2.A.2 (M. tb): +-5 kb around WHO AMR genes
PANEL_AMR_DISTANCE = 100_000   # BLUEPRINT §5 Gate 1: panels > 100 kb from all AMR genes
PANEL_L = 64
PANEL_MAX = 200                # P=100 primary + 100 reserved for the single pre-registered expansion
KLRO_MIN_AF = 0.01

# Pre-registered atomic BAPS cluster split for GISP N. gonorrhoeae (target ~70% DEV / ~30% VAL_DEV)
NGON_DEV_BAPS = {6, 5, 4, 3, 2, 1, 9, 10, 12, 13}
NGON_VAL_BAPS = {7, 8, 11}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_mic_interval(val: Any) -> tuple[float, float, float]:
    """Parse MIC string ('<=0.06', '>16', '0.5') into (a_log2, b_log2, raw_log2) on (a, b]."""
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return np.nan, np.nan, np.nan
    s = str(val).strip()
    m = re.match(r"^(<=|>=|<|>)?\s*([0-9]*\.?[0-9]+)$", s)
    if not m or float(m.group(2)) <= 0.0:
        return np.nan, np.nan, np.nan
    lv = math.log2(float(m.group(2)))
    if m.group(1) in {"<=", "<"}:
        return -np.inf, lv, lv
    if m.group(1) in {">", ">="}:
        return lv, np.inf, lv
    return lv - 1.0, lv, lv


def cell_counts_2x2(a: np.ndarray, b: np.ndarray) -> dict[str, int]:
    return {f"n_{i}{j}": int(np.sum((a == i) & (b == j))) for i in (0, 1) for j in (0, 1)}


def evaluate_arm(xi, xj, a_o, b_o, y_o, bin_o, K_o, n_tests, currency, U_o=None, ev_o=None) -> dict[str, Any]:
    """CP0 certificates + MDE + abort verdict for one biallelic control arm on DEV."""
    if U_o is None:
        ev_o, U_o = linalg.eigh(K_o)
        ev_o = np.maximum(ev_o, 0.0)
    X_base = np.column_stack([np.ones(len(xi)), xi, xj]).astype(np.float64)
    nf = fit_tobit_lmm_null(a_o, b_o, X_base, U_o, ev_o)
    se_int = gls_interaction_se(xi, xj, K_o, float(nf["sg2"]), nf["w_floor"])
    _, _, beta1 = _build_order2_design(xi, xj, 2, 2)
    eff_c, k_warn = compute_eff_clades(K_o, xi, xj, 2, 2)
    dg = np.sqrt(np.maximum(np.diag(K_o), 1e-12))
    eff_c_unitdiag, _ = compute_eff_clades(K_o / np.outer(dg, dg), xi, xj, 2, 2)  # diagnostic only
    cens = compute_censoring_certs(a_o, b_o, xi, xj, 2, 2, primary_cell=(1, 1))
    cc = cell_counts_2x2(xi, xj)
    n_s = int(np.sum(bin_o == 0)) if bin_o is not None else 0
    n11_s = int(np.sum((bin_o == 0) & (xi == 1) & (xj == 1))) if bin_o is not None else 0
    mde = analytical_mde(se_int, xi, xj, y_o, n_tests, n_s, n11_s)
    verdict, reasons = evaluate_cp0_abort(len(y_o), cc["n_11"], eff_c, cens["cell_ceil_frac_primary"],
                                          cens["cell_floor_frac_nonbase_max"], mde, currency)
    return {
        "n_dev": int(len(y_o)), "currency": currency, "cells": cc, "beta1": int(beta1),
        "eff_clades": round(float(eff_c), 3), "kappa_warn": bool(k_warn),
        "eff_clades_unit_diag_diagnostic": round(float(eff_c_unitdiag), 3),
        "sigma_e": round(math.sqrt(float(nf["se2"])), 4), "h2_lro_null": round(float(nf["h2_lro"]), 4),
        "se_int_gls": round(se_int, 4), "floor_frac": round(float(np.isneginf(a_o).mean()), 4),
        "ceil_frac": round(float(np.isposinf(b_o).mean()), 4),
        **{k: round(float(v), 4) for k, v in cens.items()}, **mde, "verdict": verdict, "reasons": reasons,
    }


# ----------------------------------------------------------------------------------------------
# N. gonorrhoeae (GISP DEV/VAL_DEV by BAPS; external non-US VAULT_FINAL by metadata only)
# ----------------------------------------------------------------------------------------------
def run_ngon_cp0() -> dict[str, Any]:
    iso = pd.read_csv(DATA_DIR / "ngon_gisp/rase/published/isolates.tsv", sep="\t")
    cov = pd.read_csv(DATA_DIR / "ngon_mtrd/metadata/combined-covariates.csv")  # genotype covariates only
    # Vault manifest strictly from metadata columns (non-US MIC columns are never loaded)
    st_meta = pd.read_csv(DATA_DIR / "ngon_mtrd/metadata/strain-table-filtered.csv",
                          usecols=["Accession", "GWAS_ID", "Reference", "Year", "Continent", "Country"])
    gisp_ids = set(iso["Identifier"])
    vault_df = st_meta[(~st_meta["GWAS_ID"].isin(gisp_ids)) & (st_meta["Country"] != "USA")].sort_values("GWAS_ID")
    vault_path = SPLITS_DIR / "ngon_vault_final_manifest.tsv"
    vault_df.to_csv(vault_path, sep="\t", index=False)

    cov_gisp = cov[cov["GWAS_ID"].isin(gisp_ids)].copy()  # vault guard before merge
    m = iso.merge(cov_gisp, left_on="Identifier", right_on="GWAS_ID", how="inner", suffixes=("", "_cov"))
    m = m.sort_values("Identifier").reset_index(drop=True)

    # Wadsworth 2018 mtrD divergence from mtrD-global-aligned.faa (GISP sequences only)
    mtrd_seqs: dict[str, str] = {}
    cur_id, buf = None, []
    with (DATA_DIR / "ngon_mtrd/mtrD/mtrD-global-aligned.faa").open() as fh:
        for line in fh:
            if not line.startswith(">") and cur_id not in gisp_ids:
                continue  # first statement: skip every non-GISP (vault-cohort) record
            if line.startswith(">"):
                if cur_id in gisp_ids:
                    mtrd_seqs[cur_id] = "".join(buf)
                cur_id, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
        if cur_id in gisp_ids:
            mtrd_seqs[cur_id] = "".join(buf)
    wt_ids = [g for g in m.loc[m["Mosaic_Mtr_BAPS"] == 11, "Identifier"] if g in mtrd_seqs]
    ref_seq = pd.Series([mtrd_seqs[x] for x in wt_ids]).mode().iloc[0]
    m["mtrD_aa_diffs"] = [
        sum(a != b for a, b in zip(mtrd_seqs[g], ref_seq) if a != "-" and b != "-")
        if g in mtrd_seqs and len(mtrd_seqs[g]) == len(ref_seq) else np.nan for g in m["Identifier"]
    ]
    m["mosaic_mtrp"] = m["mtr_promoter"].isna().astype(int)
    m["mosaic_mtrD_seq"] = (m["mtrD_aa_diffs"] >= 10).astype(int)
    m["mosaic_mtrD_baps"] = (m["Mosaic_Mtr_BAPS"] != 11).astype(int)
    wadsworth = {
        "n_gisp_matched": int(len(m)),
        "mtrp_vs_mtrD_seq_ge10aa": cell_counts_2x2(m["mosaic_mtrp"].values, m["mosaic_mtrD_seq"].values),
        "mtrp_vs_mtrD_baps_non11": cell_counts_2x2(m["mosaic_mtrp"].values, m["mosaic_mtrD_baps"].values),
        "n_mosaic_mtrp": int(m["mosaic_mtrp"].sum()),
        "n_mosaic_mtrD_seq_ge10aa": int(m["mosaic_mtrD_seq"].sum()),
        "n_mosaic_mtrD_baps_non11": int(m["mosaic_mtrD_baps"].sum()),
        "n_with_mtrD_sequence": int(m["mtrD_aa_diffs"].notna().sum()),
        "n_mosaic_mtrp_with_mtrD_sequence": int(m.loc[m["mosaic_mtrp"] == 1, "mtrD_aa_diffs"].notna().sum()),
        "note": "sequence-based mtrD call is unusable (most mosaic-mtrp isolates lack an mtrD sequence and were silently "
                "coded WT); the Gate-2 arm uses Mosaic_Mtr_BAPS != 11.",
        "wadsworth_2018_claimed": {"n_10": 0, "n_mosaic_mtrD": 109, "n_mtrp_and_mtrD": 29},
    }

    m["split"] = np.where(m["BAPS"].isin(NGON_DEV_BAPS), "DEV", "VAL_DEV")
    dev_m = m[m["split"] == "DEV"].reset_index(drop=True)
    val_m = m[m["split"] == "VAL_DEV"].reset_index(drop=True)
    dev_path, val_path = SPLITS_DIR / "ngon_dev_manifest.tsv", SPLITS_DIR / "ngon_val_dev_manifest.tsv"
    dev_m[["Identifier", "BAPS", "Clinic.site", "Year"]].to_csv(dev_path, sep="\t", index=False)
    val_m[["Identifier", "BAPS", "Clinic.site", "Year"]].to_csv(val_path, sep="\t", index=False)

    K_dev = parse_newick_patristic_cov((DATA_DIR / "ngon_gisp/gcgs.tree.nw").read_text(), list(dev_m["Identifier"]))
    eig_dev, U_dev = linalg.eigh(K_dev)
    eig_dev = np.maximum(eig_dev, 0.0)
    feat = {
        # penB: any non-wild-type residue at PorB G120 / A121 (bug fix 2026-12-02: previous encoding coded WT G120/A121 as
        # mutant and missed G120K; genotype-only fix, MIC-blind)
        "porB_mut": ((dev_m["PorB_120"].notna() & (dev_m["PorB_120"] != "G"))
                     | (dev_m["PorB_121"].notna() & (dev_m["PorB_121"] != "A"))).astype(int).values,
        "mtrR_mut": ((dev_m["mtr_promoter"] == "-") | (dev_m["mtrR"] == "truncated") | (dev_m["MtrR_45"] == "D")).astype(int).values,
        "gyrA_91": (dev_m["GyrA_91"] == "F").astype(int).values,
        "parC_87": (dev_m["ParC_87"].isin(["R", "N", "I"])).astype(int).values,
        "mosaic_penA": (dev_m["mosaic.penA"] == 1).astype(int).values,
        "pbp2_542_551": ((dev_m["PBP2_542"] == "S") | (dev_m["PBP2_551"].isin(["L", "S"]))).astype(int).values,
        "mosaic_mtrp": dev_m["mosaic_mtrp"].values,
        "mosaic_mtrD_baps": dev_m["mosaic_mtrD_baps"].values,
        "rRNA23S_2611": (dev_m["rRNA23S_2611"] >= 2).astype(int).values,
        "pbp1_421": (dev_m["PBP1_421"] == "L").astype(int).values,
    }
    mics_dev = {}
    for drug, col in [("CRO", "CRO.MIC"), ("CFX", "CFX.MIC"), ("CIP", "CIP.MIC"), ("AZI", "AZI.MIC")]:
        parsed = np.array([parse_mic_interval(v) for v in dev_m[col]], dtype=np.float64)
        mics_dev[drug] = (parsed[:, 0], parsed[:, 1], parsed[:, 2])

    arms = [
        ("ngon_porB_x_mtrR_CRO", "porB_mut", "mtrR_mut", "CRO", "dR2"),
        ("ngon_porB_x_mtrR_CFX", "porB_mut", "mtrR_mut", "CFX", "dR2"),
        ("ngon_penA_x_mtrR_CRO", "mosaic_penA", "mtrR_mut", "CRO", "dR2"),
        ("ngon_pbp2_542_551_x_porB_CRO", "pbp2_542_551", "porB_mut", "CRO", "dR2"),
        ("ngon_gyrA_x_parC_CIP", "gyrA_91", "parC_87", "CIP", "dR2"),
        ("ngon_mtrp_x_mtrD_AZI_gate2_empty", "mosaic_mtrp", "mosaic_mtrD_baps", "AZI", "dR2"),
    ]
    arm_reports = {}
    for arm_name, f1, f2, drug, currency in arms:
        a_b, b_b, y_raw = mics_dev[drug]
        ok = np.isfinite(y_raw)
        xi, xj = feat[f1][ok].astype(float), feat[f2][ok].astype(float)
        _, _, beta1 = _build_order2_design(xi, xj, 2, 2)
        if beta1 == 0:
            # Empty-cell / unidentifiable design: no interaction SE exists (Gate-2 empty-cell sub-arm)
            cens = compute_censoring_certs(a_b[ok], b_b[ok], xi, xj, 2, 2)
            eff_c, k_warn = compute_eff_clades(K_dev[np.ix_(ok, ok)], xi, xj, 2, 2)
            arm_reports[arm_name] = {
                "n_dev": int(ok.sum()), "currency": currency, "cells": cell_counts_2x2(xi, xj), "beta1": 0,
                "eff_clades": round(float(eff_c), 3), **{k: round(float(v), 4) for k, v in cens.items()},
                "verdict": "UNIDENTIFIABLE_EMPTY_CELL" if "gate2_empty" in arm_name else "ABORT",
                "reasons": ["beta1==0 (empty cell; MDE undefined)"],
            }
            continue
        arm_reports[arm_name] = evaluate_arm(xi, xj, a_b[ok], b_b[ok], y_raw[ok], None,
                                             K_dev[np.ix_(ok, ok)], n_tests=45, currency=currency)

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        CACHE_DIR / "ngon_dev.npz", ids=dev_m["Identifier"].values.astype(str), baps=dev_m["BAPS"].values.astype(int),
        K_tree=K_dev, eigvals=eig_dev, U=U_dev, feat_names=np.array(list(feat.keys())),
        G_resistome=np.column_stack(list(feat.values())).astype(np.int8),
        **{f"a_{d}": mics_dev[d][0] for d in mics_dev}, **{f"b_{d}": mics_dev[d][1] for d in mics_dev},
        **{f"y_{d}": mics_dev[d][2] for d in mics_dev},
    )
    n_gisp = len(dev_m) + len(val_m)
    return {
        "n_dev": int(len(dev_m)), "n_val_dev": int(len(val_m)), "n_vault_final": int(len(vault_df)),
        "dev_frac_of_gisp": round(len(dev_m) / n_gisp, 4), "val_dev_frac_of_gisp": round(len(val_m) / n_gisp, 4),
        "target_dev_val_frac": [0.70, 0.30],
        "split_ratio_note": "BAPS sets fixed by the previous implementer; realized ratio reported, NOT re-tuned.",
        "snp_buffer_20_verified": False,
        "snp_buffer_note": "Pairwise core-SNP distances for GISP are not available locally (only 19 query strains in "
                           "ngon_mtrd/distances); the >=20-SNP DEV/VAL_DEV buffer and the >=20-SNP vault dedup are UNVERIFIED.",
        "dev_baps": sorted(int(x) for x in dev_m["BAPS"].unique()),
        "val_dev_baps": sorted(int(x) for x in val_m["BAPS"].unique()),
        "wadsworth_raw_verification": wadsworth, "arms": arm_reports,
        "manifests": {
            "DEV": {"path": "splits/ngon_dev_manifest.tsv", "sha256": sha256_file(dev_path)},
            "VAL_DEV": {"path": "splits/ngon_val_dev_manifest.tsv", "sha256": sha256_file(val_path)},
            "VAULT_FINAL": {"path": "splits/ngon_vault_final_manifest.tsv", "sha256": sha256_file(vault_path)},
        },
    }


# ----------------------------------------------------------------------------------------------
# M. tuberculosis (CRyPTIC)
# ----------------------------------------------------------------------------------------------
def _in_spans(pos: np.ndarray, spans: list[tuple[int, int]], pad: int = 0) -> np.ndarray:
    mask = np.zeros(len(pos), dtype=bool)
    for lo, hi in spans:
        mask |= (pos >= lo - pad) & (pos <= hi + pad)
    return mask


def build_mtb_split(calls) -> tuple[pd.DataFrame, dict[str, Any], list[tuple[int, int]], dict[str, tuple[int, int]]]:
    ids, sites = calls["ids"].astype(str), calls["sites"].astype(str)
    site_split = np.array(["DEV" if s in MTB_DEV_SITES else "VAL_DEV" if s in MTB_VAL_SITES
                           else "VAULT_FINAL" if s in MTB_VAULT_SITES else "UNASSIGNED" for s in sites])
    spans = {str(g): (int(lo), int(hi)) for g, lo, hi in zip(calls["span_gene"], calls["span_lo"], calls["span_hi"])}
    pe_spans = [v for g, v in spans.items() if g.startswith(("PE", "PPE"))]
    keep_a = ~_in_spans(calls["alt_pos"], pe_spans)
    keep_m = ~_in_spans(calls["miss_pos"], pe_spans)
    t0 = time.monotonic()
    D, dinfo = pairwise_snp_distance(calls["alt_iso"][keep_a], calls["alt_pos"][keep_a],
                                     calls["miss_iso"][keep_m], calls["miss_pos"][keep_m], len(ids))
    dinfo["seconds"] = round(time.monotonic() - t0, 1)
    final, cinfo, moved = assign_components(D, list(site_split), CLUSTER_SNP_THRESHOLD)
    n = len(ids)
    realized = {s: round(float(np.mean(final == s)), 4) for s in SPLIT_TARGET}
    site_level = {s: round(float(np.mean(site_split == s)), 4) for s in SPLIT_TARGET}
    meta = pd.read_csv(DATA_DIR / "cryptic/GENOMES.csv.gz", dtype={"SITEID": str},
                       usecols=["UNIQUEID", "MYKROBE_LINEAGE_NAME_1", "MYKROBE_LINEAGE_NAME_2"])
    df = pd.DataFrame({"UNIQUEID": ids, "SITEID": sites, "SITE_SPLIT": site_split, "SPLIT": final,
                       "MOVED_BY_COMPONENT": moved.astype(int)}).merge(meta, on="UNIQUEID", how="left")
    lineage = df.groupby(["SPLIT", "MYKROBE_LINEAGE_NAME_1"]).size().unstack(fill_value=0)
    info = {
        "n_universe_phenotyped": n, "distance": dinfo,
        "distance_definition": "position-level whole-genome SNP distance over all filter-pass, non-het, non-null "
                               "VARIANTS SNP calls outside PE/PPE gene spans; missing calls (null/het/filter-fail) at a "
                               "position are not counted; different alt bases at one position count as equal.",
        "components": cinfo, "site_level_fractions": site_level, "realized_fractions": realized,
        "target_fractions": SPLIT_TARGET, "realized_counts": {s: int(np.sum(final == s)) for s in SPLIT_TARGET},
        "moved_by_from_to": {f"{a}->{b}": int(np.sum((site_split == a) & (final == b) & moved))
                             for a in SPLIT_TARGET for b in SPLIT_TARGET if a != b},
        "lineage_by_split": {k: {str(c): int(v) for c, v in row.items()} for k, row in lineage.iterrows()},
        "assignment_rule": "single linkage over ALL isolate pairs with d<=50; straddling components go wholly to the "
                           "split holding most of their isolates; ties -> VAULT_FINAL > VAL_DEV > DEV. MIC-blind.",
    }
    return df, info, pe_spans, spans


def stream_dev_phenotypes(dev_ids: set[str]) -> pd.DataFrame:
    reader = pcsv.open_csv(DATA_DIR / "cryptic/UKMYC_PHENOTYPES.csv.gz",
                           convert_options=pcsv.ConvertOptions(
                               include_columns=["UNIQUEID", "DRUG", "MIC", "BINARY_PHENOTYPE", "PHENOTYPE_QUALITY"],
                               column_types={"MIC": pa.string()}))
    dev_arr, parts = pa.array(sorted(dev_ids)), []
    for batch in reader:
        batch = batch.filter(pc.is_in(batch["UNIQUEID"], value_set=dev_arr))  # FIRST STATEMENT: DEV-only guard
        parts.append(batch.to_pandas())
    ph = pd.concat(parts, ignore_index=True)
    assert set(ph["UNIQUEID"]) <= dev_ids
    return ph[ph["PHENOTYPE_QUALITY"].isin(["HIGH", "MEDIUM"])]


def stream_dev_amr_features(dev_ids: list[str]) -> dict[str, np.ndarray]:
    idx = {u: i for i, u in enumerate(dev_ids)}
    n = len(dev_ids)
    names = ["Rv0678_ns", "mmpL5_S5_lof", "eis_prom", "eis_lof", "embB_M306", "embA_prom_ubiA", "inhA_prom",
             "katG_S315T", "katG_any", "rpoB_S450L", "rpoB_any_ns", "rpoC_ns", "gyrA_qrdr", "gyrB_ns"]
    f = {k: np.zeros(n, dtype=np.int8) for k in names}
    cols = ["UNIQUEID", "GENE", "MUTATION", "IN_PROMOTER", "IS_NONSYNONYMOUS", "IS_INDEL", "IS_FILTER_PASS", "IS_HET", "IS_NULL"]
    reader = pcsv.open_csv(DATA_DIR / "cryptic/MUTATIONS.csv.gz",
                           read_options=pcsv.ReadOptions(block_size=64 << 20),
                           convert_options=pcsv.ConvertOptions(include_columns=cols, column_types={"MUTATION": pa.string(), "GENE": pa.string()}))
    dev_arr, genes = pa.array(dev_ids), pa.array(sorted(WHO_AMR_GENES))
    for batch in reader:
        batch = batch.filter(pc.is_in(batch["UNIQUEID"], value_set=dev_arr))  # FIRST STATEMENT: DEV-only guard
        batch = batch.filter(pc.is_in(batch["GENE"], value_set=genes))
        t = batch.to_pandas()
        t = t[(t["IS_FILTER_PASS"] == True) & (t["IS_NULL"] != True) & (t["IS_HET"] != True)]
        for uid, gene, mut, prom, ns, ind in zip(t["UNIQUEID"], t["GENE"], t["MUTATION"].astype(str), t["IN_PROMOTER"],
                                                 t["IS_NONSYNONYMOUS"], t["IS_INDEL"]):
            i = idx[uid]
            lof = bool(ind) or ("*" in mut) or ("fs" in mut.lower()) or ("!" in mut)
            if gene == "rpoB" and bool(ns):
                f["rpoB_any_ns"][i] = 1
                f["rpoB_S450L"][i] |= int(mut == "S450L")
            elif gene == "rpoC" and bool(ns):
                f["rpoC_ns"][i] = 1
            elif gene == "Rv0678" and (bool(ns) or lof or bool(prom)):
                f["Rv0678_ns"][i] = 1
            elif gene in {"mmpL5", "mmpS5"} and lof:
                f["mmpL5_S5_lof"][i] = 1
            elif gene == "eis":
                if bool(prom):
                    f["eis_prom"][i] = 1
                elif lof:
                    f["eis_lof"][i] = 1
            elif gene == "katG" and (bool(ns) or lof):
                f["katG_any"][i] = 1
                f["katG_S315T"][i] |= int(mut == "S315T")
            elif gene in {"inhA", "fabG1"} and (bool(prom) or mut in {"L203L", "c-15t"}):
                f["inhA_prom"][i] = 1
            elif gene == "embB" and mut.startswith("M306"):
                f["embB_M306"][i] = 1
            elif gene == "embA" and bool(prom):
                f["embA_prom_ubiA"][i] = 1
            elif gene == "ubiA" and bool(ns):
                f["embA_prom_ubiA"][i] = 1
            elif gene == "gyrA" and bool(ns) and _aa_num(mut) in range(88, 95):
                # QRDR codons 88-94 (bug fix: any-NS coding captured lineage markers, AF=0.9986)
                f["gyrA_qrdr"][i] = 1
            elif gene == "gyrB" and bool(ns):
                f["gyrB_ns"][i] = 1
    return f


def _aa_num(mut: str) -> int:
    m = re.match(r"^[A-Z!*](\d+)[A-Z!*]$", mut)
    return int(m.group(1)) if m else -1


def neutral_pool_sensitivity(is_syn, pe_mask, upos, who_spans, maf, maf_hi) -> list[dict[str, int]]:
    """Descriptive only (NOT used to build panels): pool size as each non-binding constraint is relaxed."""
    rows = []
    for pad in (PANEL_AMR_DISTANCE, 50_000, 0):
        base = is_syn & ~pe_mask & ~_in_spans(upos, who_spans, pad=pad)
        for lo in (0.00143, 0.002, 0.004, 0.01):
            k = int((base & (maf >= lo) & (maf <= maf_hi)).sum())
            rows.append({"amr_distance_bp": pad, "maf_floor": lo, "pool": k, "disjoint_L64_panels": k // PANEL_L})
    return rows


def run_mtb_cp0() -> dict[str, Any]:
    calls = np.load(CACHE_DIR / "mtb_snp_calls.npz", allow_pickle=False)
    split_df, split_info, pe_spans, spans = build_mtb_split(calls)
    print(f"[mtb] split: {split_info['realized_counts']} fractions={split_info['realized_fractions']} "
          f"largest_comp={split_info['components']['largest_component']}", flush=True)

    out_cols = ["UNIQUEID", "SITEID", "SITE_SPLIT", "MOVED_BY_COMPONENT", "MYKROBE_LINEAGE_NAME_1", "MYKROBE_LINEAGE_NAME_2"]
    paths = {}
    for s, fn in [("DEV", "mtb_dev_manifest.tsv"), ("VAL_DEV", "mtb_val_dev_manifest.tsv"), ("VAULT_FINAL", "mtb_vault_final_manifest.tsv")]:
        paths[s] = SPLITS_DIR / fn
        split_df.loc[split_df["SPLIT"] == s, out_cols].sort_values("UNIQUEID").to_csv(paths[s], sep="\t", index=False)
    dev_df = split_df[split_df["SPLIT"] == "DEV"].sort_values("UNIQUEID").reset_index(drop=True)
    dev_ids = dev_df["UNIQUEID"].tolist()
    n_dev = len(dev_ids)
    # Universe index -> DEV row
    uni_ids = calls["ids"].astype(str)
    uni_to_dev = np.full(len(uni_ids), -1, dtype=np.int64)
    dev_pos = {u: i for i, u in enumerate(dev_ids)}
    for k, u in enumerate(uni_ids):
        uni_to_dev[k] = dev_pos.get(u, -1)

    # DEV-only SNP calls (all VAULT/VAL rows dropped here; nothing downstream sees them)
    a_dev = uni_to_dev[calls["alt_iso"]]
    sel = a_dev >= 0
    a_iso, a_pos = a_dev[sel], calls["alt_pos"][sel]
    m_dev = uni_to_dev[calls["miss_iso"]]
    m_iso, m_pos = m_dev[m_dev >= 0], calls["miss_pos"][m_dev >= 0]
    upos, inv = np.unique(a_pos, return_inverse=True)
    cnt = np.bincount(inv)  # DEV carrier count per position (multi-alt collapsed by unique below)
    pairs_unique = np.unique(np.column_stack([a_iso, inv]), axis=0)
    a_iso, inv = pairs_unique[:, 0], pairs_unique[:, 1]
    cnt = np.bincount(inv, minlength=len(upos))
    af = cnt / n_dev
    maf = np.minimum(af, 1 - af)
    pe_mask = _in_spans(upos, pe_spans)
    who_spans = [spans[g] for g in sorted(WHO_AMR_GENES) if g in spans]

    # Resistome features + MAF range (frozen WHO-gene encodings)
    feats = stream_dev_amr_features(dev_ids)
    res_maf = [min(v.mean(), 1 - v.mean()) for v in feats.values() if 0 < v.mean() < 1]
    maf_lo, maf_hi = max(0.004, float(min(res_maf))), float(max(res_maf))

    # Neutral synonymous panel pool: syn site, not PE/PPE, > 100 kb from every WHO gene, MAF-matched
    ann_pos = calls["ann_pos"]
    ann_ix = np.searchsorted(ann_pos, upos)
    ann_gene = calls["ann_gene"].astype(str)[ann_ix]
    ann_nt = calls["ann_nt"][ann_ix]
    syn_keys = set(zip(calls["syn_gene"].astype(str), calls["syn_nt"].astype(np.int64)))
    is_syn = np.array([(g, int(nt)) in syn_keys if np.isfinite(nt) else False for g, nt in zip(ann_gene, ann_nt)])
    far = ~_in_spans(upos, who_spans, pad=PANEL_AMR_DISTANCE)
    pool_mask = is_syn & ~pe_mask & far & (maf >= maf_lo) & (maf <= maf_hi)
    pool = np.where(pool_mask)[0]
    rng = np.random.default_rng(20261202)
    pool = pool[rng.permutation(len(pool))]
    n_panels = min(PANEL_MAX, len(pool) // PANEL_L)
    panel_cols = pool[: n_panels * PANEL_L]
    print(f"[mtb] neutral pool: syn={int(is_syn.sum())} far100kb={int((is_syn & far & ~pe_mask).sum())} "
          f"MAF[{maf_lo:.4f},{maf_hi:.4f}]={len(pool)} -> {n_panels} panels", flush=True)

    def dense_cols(cols: np.ndarray, dtype) -> np.ndarray:
        colmap = np.full(len(upos), -1, dtype=np.int64)
        colmap[cols] = np.arange(len(cols))
        G = np.zeros((n_dev, len(cols)), dtype=dtype)
        c = colmap[inv]
        G[a_iso[c >= 0], c[c >= 0]] = 1
        return G

    G_panels = dense_cols(panel_cols, np.int8)

    # K_LRO: DEV SNPs with AF in [1%, 99%], outside PE/PPE, outside +-5 kb of WHO AMR genes, excluding all panel SNPs
    k_mask = (~pe_mask) & (~_in_spans(upos, who_spans, pad=KLRO_AMR_BUFFER)) & (af >= KLRO_MIN_AF) & (af <= 1 - KLRO_MIN_AF)
    k_mask[panel_cols] = False
    k_cols = np.where(k_mask)[0]
    G_core = dense_cols(k_cols, np.float32)
    mp = np.searchsorted(upos, m_pos)
    okm = (mp < len(upos)) & (upos[np.minimum(mp, len(upos) - 1)] == m_pos)
    colmap = np.full(len(upos), -1, dtype=np.int64)
    colmap[k_cols] = np.arange(len(k_cols))
    cm = colmap[mp[okm]]
    G_core[m_iso[okm][cm >= 0], cm[cm >= 0]] = np.nan
    print(f"[mtb] K_LRO on N_dev={n_dev} x {len(k_cols)} SNPs ...", flush=True)
    t0 = time.monotonic()
    K_lro, U_lro, eig_lro = build_kinship_lro(G_core)
    del G_core
    print(f"[mtb] K_LRO done ({time.monotonic() - t0:.0f}s)", flush=True)

    ph = stream_dev_phenotypes(set(dev_ids))
    drugs = ["BDQ", "CFZ", "KAN", "EMB", "INH", "RIF", "RFB", "LEV", "MXF", "ETH", "AMI", "DLM", "LZD"]
    drug_arrays = {}
    for drug in drugs:
        arr = np.full((n_dev, 3), np.nan)
        bin_arr = np.full(n_dev, -1, dtype=np.int8)
        sub = ph[ph["DRUG"] == drug]
        for uid, mic_s, bp in zip(sub["UNIQUEID"], sub["MIC"], sub["BINARY_PHENOTYPE"]):
            r = dev_pos[uid]
            arr[r] = parse_mic_interval(mic_s)
            bin_arr[r] = 1 if bp == "R" else 0 if bp == "S" else -1
        drug_arrays[drug] = (arr[:, 0], arr[:, 1], arr[:, 2], bin_arr)

    mtb_arms_spec = [
        ("mtb_Rv0678_x_mmpL5_BDQ", "Rv0678_ns", "mmpL5_S5_lof", "BDQ", "ME"),
        ("mtb_Rv0678_x_mmpL5_CFZ", "Rv0678_ns", "mmpL5_S5_lof", "CFZ", "ME"),
        ("mtb_eis_prom_x_eis_lof_KAN", "eis_prom", "eis_lof", "KAN", "ME"),
        ("mtb_embB_x_embA_ubiA_EMB", "embB_M306", "embA_prom_ubiA", "EMB", "dR2"),
        ("mtb_inhA_x_katG_INH", "inhA_prom", "katG_any", "INH", "dR2"),
        ("mtb_rpoB_x_rpoC_RIF_negctrl", "rpoB_S450L", "rpoC_ns", "RIF", "dR2"),
        ("mtb_gyrA_x_gyrB_LEV", "gyrA_qrdr", "gyrB_ns", "LEV", "dR2"),
    ]
    arm_reports = {}
    for arm_name, f1, f2, drug, currency in mtb_arms_spec:
        t0 = time.monotonic()
        a_b, b_b, y_raw, bin_arr = drug_arrays[drug]
        ok = np.isfinite(y_raw)
        xi, xj = feats[f1][ok].astype(float), feats[f2][ok].astype(float)
        _, _, beta1 = _build_order2_design(xi, xj, 2, 2)
        if beta1 == 0:
            arm_reports[arm_name] = {"n_dev": int(ok.sum()), "currency": currency, "cells": cell_counts_2x2(xi, xj),
                                     "beta1": 0, "verdict": "ABORT", "reasons": ["beta1==0 (empty cell; MDE undefined)"]}
        else:
            arm_reports[arm_name] = evaluate_arm(xi, xj, a_b[ok], b_b[ok], y_raw[ok], bin_arr[ok],
                                                 K_lro[np.ix_(ok, ok)], n_tests=91, currency=currency)
        print(f"[mtb] {arm_name}: {arm_reports[arm_name]['verdict']} {arm_reports[arm_name]['reasons']} "
              f"({time.monotonic() - t0:.0f}s)", flush=True)

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        CACHE_DIR / "mtb_dev_core.npz", ids=np.array(dev_ids), sites=dev_df["SITEID"].values.astype(str),
        lineages=dev_df["MYKROBE_LINEAGE_NAME_1"].fillna("Unknown").values.astype(str),
        sublineages=dev_df["MYKROBE_LINEAGE_NAME_2"].fillna("Unknown").values.astype(str),
        K_lro=K_lro.astype(np.float32), eigvals=eig_lro, U=U_lro.astype(np.float32),
    )
    np.savez_compressed(CACHE_DIR / "mtb_dev_neutral_panels.npz", n_panels=n_panels, L=PANEL_L, G_panels=G_panels,
                        panel_genome_index=upos[panel_cols])
    np.savez_compressed(
        CACHE_DIR / "mtb_dev_resistome.npz", feat_names=np.array(list(feats.keys())),
        G_resistome=np.column_stack(list(feats.values())).astype(np.int8),
        **{f"a_{d}": drug_arrays[d][0] for d in drugs}, **{f"b_{d}": drug_arrays[d][1] for d in drugs},
        **{f"y_{d}": drug_arrays[d][2] for d in drugs}, **{f"bin_{d}": drug_arrays[d][3] for d in drugs},
    )
    return {
        "split": split_info,
        "n_dev": n_dev, "n_val_dev": int(np.sum(split_df["SPLIT"] == "VAL_DEV")),
        "n_vault_final": int(np.sum(split_df["SPLIT"] == "VAULT_FINAL")),
        "k_lro": {"n_snps": int(len(k_cols)), "min_af": KLRO_MIN_AF, "amr_buffer_bp": KLRO_AMR_BUFFER,
                  "excludes": "PE/PPE spans, +-5 kb WHO AMR genes, all neutral-panel SNPs"},
        "neutral_panels": {
            "n_syn_sites_dev": int(is_syn.sum()), "n_syn_far_100kb_nonPE": int((is_syn & far & ~pe_mask).sum()),
            "maf_range_matched_to_resistome": [round(maf_lo, 5), round(maf_hi, 5)], "pool_size": int(len(pool)),
            "n_disjoint_L64_panels": int(n_panels), "required_primary": 100, "required_with_expansion": 200,
            "genome_frac_excluded_by_100kb_rule": round(float(np.mean(_in_spans(np.arange(1, 4411533, 97), who_spans, PANEL_AMR_DISTANCE))), 4),
            "clade_matching": "NOT implemented (MAF range-matching only)",
            "maf_floor_note": "0.004 floor inherited from previous implementer (not pre-registered); resistome min MAF "
                              f"= {float(min(res_maf)):.5f}. See sensitivity table: P=100 is infeasible under every row.",
            "sensitivity_descriptive_only": neutral_pool_sensitivity(is_syn, pe_mask, upos, who_spans, maf, maf_hi),
        },
        "resistome_dev_freq": {k: round(float(v.mean()), 5) for k, v in feats.items()},
        "arms": arm_reports,
        "manifests": {s: {"path": f"splits/{paths[s].name}", "sha256": sha256_file(paths[s])} for s in paths},
    }


def main() -> None:
    SPLITS_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    ngon = run_ngon_cp0()
    mtb = run_mtb_cp0()
    sums = sorted(f"{i['sha256']}  {i['path']}" for blk in (mtb["manifests"], ngon["manifests"]) for i in blk.values())
    (SPLITS_DIR / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n")
    out = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "mtb_cryptic": mtb, "ngon_gisp": ngon,
        "spn_conditional": {"status": "DROPPED_AT_CP0",
                            "reason": "No packaged <15 GB direct-download core-SNP + quantitative beta-lactam MIC bundle "
                                      "(GPS_metadata probe failed; see results/cp0_dataset_verification.json)."},
    }
    (RESULTS_DIR / "cp0_splits_and_power.json").write_text(json.dumps(out, indent=2, default=str) + "\n")
    write_md(out)
    print("Wrote results/cp0_splits_and_power.{json,md} and splits/SHA256SUMS.txt")


def _arm_row(name: str, a: dict) -> str:
    c = a["cells"]
    mde = f"{a.get('mde_dilutions', '—')} / {a.get('mde_dR2', '—')} / {a.get('mde_ME', '—') if a['currency'] == 'ME' else '—'}"
    return (f"| `{name}` | {a['currency']} | {a['n_dev']} | {c['n_00']}/{c['n_01']}/{c['n_10']}/{c['n_11']} | {a['beta1']} | "
            f"{a.get('eff_clades', '—')} ({a.get('eff_clades_unit_diag_diagnostic', '—')}) | {a.get('cell_ceil_frac_primary', '—')} | {a.get('cell_floor_frac_nonbase_max', '—')} | "
            f"{mde} | {a.get('max_possible_me_drop', '—') if a['currency'] == 'ME' else '—'} | **{a['verdict']}** "
            f"({'; '.join(a['reasons']) or 'all rules pass'}) |")


def write_md(out: dict) -> None:
    mtb, ng, sp = out["mtb_cryptic"], out["ngon_gisp"], out["mtb_cryptic"]["split"]
    hdr = ["| Arm | Currency | $N_{dev}$ | $n_{00}/n_{01}/n_{10}/n_{11}$ | $\\beta_1$ | `eff_clades` (unit-diag K diag.) | Ceil($c_{primary}$) | "
           "Nonbase floor max | `MDE_80%` dil / $\\Delta R^2$ / ME | max ME drop (diag.) | Verdict |",
           "|---|---|---:|---|---:|---:|---:|---:|---|---:|---|"]
    md = [
        "# CP0 Splits, Raw GISP Verification & Power/Abort Summary — `WEFT-Epidemiology`", "",
        f"*Generated programmatically by `pilot/cp0_splits_and_power.py` at `{out['generated_utc']}`. `VAULT_FINAL` "
        "phenotypes/MICs were never read (vault genotypes used only for <=50-SNP component assignment).*", "",
        "## 1. CRyPTIC *M. tuberculosis*", "",
        f"- Universe (phenotyped isolates at the 12 split sites): `{sp['n_universe_phenotyped']}`.",
        f"- Distance: {sp['distance_definition']} Positions `{sp['distance']['n_positions']}`, median alt calls/isolate "
        f"`{sp['distance']['median_alt_per_isolate']}`.",
        f"- Components at `<= {sp['components']['threshold_snps']}` SNPs: `{sp['components']['n_components']}` components, "
        f"largest `{sp['components']['largest_component']}` (`{sp['components']['largest_component_frac']}` of isolates), "
        f"`{sp['components']['n_straddling_components']}` straddling, `{sp['components']['n_isolates_moved']}` isolates moved "
        f"({sp['moved_by_from_to']}); cross-split pairs `<= 50` SNPs after assignment: "
        f"`{sp['components']['n_cross_split_pairs_le_threshold_after']}`.",
        f"- Rule: {sp['assignment_rule']}",
        f"- Fractions DEV/VAL_DEV/VAULT_FINAL: site-level `{sp['site_level_fractions']}` -> realized "
        f"`{sp['realized_fractions']}` (target `{sp['target_fractions']}`); counts `{sp['realized_counts']}`.",
        f"- `K_LRO`: `{mtb['k_lro']['n_snps']}` DEV SNPs (AF >= 1%; excludes {mtb['k_lro']['excludes']}).",
        f"- Neutral panels: pool `{mtb['neutral_panels']['pool_size']}` synonymous SNPs (>100 kb from WHO genes, "
        f"{mtb['neutral_panels']['genome_frac_excluded_by_100kb_rule']} of genome excluded; MAF "
        f"{mtb['neutral_panels']['maf_range_matched_to_resistome']}) -> **`{mtb['neutral_panels']['n_disjoint_L64_panels']}` "
        "disjoint L=64 panels** (100 required, 200 with expansion).", "",
    ] + hdr + [_arm_row(k, a) for k, a in mtb["arms"].items()]
    w = ng["wadsworth_raw_verification"]
    md += [
        "", "## 2. *N. gonorrhoeae* GISP", "",
        f"- DEV `{ng['n_dev']}` / VAL_DEV `{ng['n_val_dev']}` = `{ng['dev_frac_of_gisp']}` / `{ng['val_dev_frac_of_gisp']}` "
        f"(target 0.70 / 0.30; {ng['split_ratio_note']}); VAULT_FINAL (non-US, IDs only) `{ng['n_vault_final']}`.",
        f"- {ng['snp_buffer_note']}",
        f"- Wadsworth 2018 raw check (`n={w['n_gisp_matched']}`): mosaic mtrp `{w['n_mosaic_mtrp']}`, mosaic mtrD (>=10 aa) "
        f"`{w['n_mosaic_mtrD_seq_ge10aa']}`, (mtrp, mtrD_seq) `{w['mtrp_vs_mtrD_seq_ge10aa']}`, (mtrp, mtrD_BAPS) "
        f"`{w['mtrp_vs_mtrD_baps_non11']}`; claimed `{w['wadsworth_2018_claimed']}`.", "",
    ] + hdr + [_arm_row(k, a) for k, a in ng["arms"].items()]
    md += ["", "## 3. Conditional *S. pneumoniae*", f"- **{out['spn_conditional']['status']}:** {out['spn_conditional']['reason']}"]
    (RESULTS_DIR / "cp0_splits_and_power.md").write_text("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
