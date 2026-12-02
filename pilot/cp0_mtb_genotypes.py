#!/usr/bin/env python3
"""CP0 CRyPTIC M. tb genome-wide SNP-call extraction (genotypes ONLY; zero phenotypes/MICs).

Streams VARIANTS.csv.gz once (pyarrow) for every phenotyped CRyPTIC isolate in the CP0 split
universe and stores sparse filter-pass SNP calls, missing calls (null / het / filter-fail) and
per-position gene annotation. Streams MUTATIONS.csv.gz once to build a *site-level*
synonymous-site annotation keyed by (GENE, NUCLEOTIDE_NUMBER); no isolate IDs are kept from it.

VAULT_FINAL handling (documented exception, O.J.R. CP0 instruction 2026-12-02): genotypes of
site-level VAULT_FINAL isolates ARE read here, solely so that pilot/cp0_splits_and_power.py can
form <=50-SNP connected components that may not straddle VAULT_FINAL and DEV/VAL_DEV. The
first statement of every parser loop is a guard asserting that no phenotype/MIC column is
present in the batch. UKMYC_PHENOTYPES is read for its UNIQUEID column only (set membership).

Writes (gitignored): data/cache/mtb_snp_calls.npz
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as pcsv

REPO_ROOT = Path(__file__).resolve().parent.parent
CRYPTIC = REPO_ROOT / "data" / "cryptic"
OUT = REPO_ROOT / "data" / "cache" / "mtb_snp_calls.npz"

# Any of these columns appearing in a genotype batch would mean phenotype leakage.
PHENO_COLS = {"MIC", "LOG2MIC", "BINARY_PHENOTYPE", "DILUTION", "PHENOTYPE", "PREDICTION", "DRUG"}
BASE_CODE = {"a": 0, "c": 1, "g": 2, "t": 3}


def genotype_guard(batch: pa.RecordBatch) -> None:
    """First-line guard: genotype batches may never carry phenotype / MIC columns."""
    leaked = PHENO_COLS & set(batch.schema.names)
    if leaked:
        raise RuntimeError(f"VAULT/phenotype guard tripped: columns {leaked} in genotype stream")


def load_universe() -> pd.DataFrame:
    g = pd.read_csv(CRYPTIC / "GENOMES.csv.gz", usecols=["UNIQUEID", "SITEID"], dtype={"SITEID": str})
    g["SITEID"] = g["SITEID"].astype(str).str.strip().str.zfill(2)
    ph_ids = set(pd.read_csv(CRYPTIC / "UKMYC_PHENOTYPES.csv.gz", usecols=["UNIQUEID"])["UNIQUEID"])
    return g[g["UNIQUEID"].isin(ph_ids)].sort_values("UNIQUEID").reset_index(drop=True)


def stream_variants(universe: pd.DataFrame) -> dict[str, np.ndarray]:
    ids = universe["UNIQUEID"].tolist()
    id_set = pa.array(ids)
    id_to_idx = {u: i for i, u in enumerate(ids)}
    cols = ["UNIQUEID", "GENOME_INDEX", "IS_SNP", "IS_NULL", "IS_HET", "IS_FILTER_PASS", "GENE",
            "NUCLEOTIDE_NUMBER", "ALT"]
    reader = pcsv.open_csv(
        CRYPTIC / "VARIANTS.csv.gz",
        read_options=pcsv.ReadOptions(block_size=64 << 20, use_threads=True),
        convert_options=pcsv.ConvertOptions(include_columns=cols, column_types={"GENE": pa.string(), "ALT": pa.string()}),
    )
    alt_iso, alt_pos, alt_base, miss_iso, miss_pos = [], [], [], [], []
    ann: dict[int, tuple[str, float]] = {}
    spans: dict[str, list[int]] = {}
    n_rows = 0
    t0 = time.monotonic()
    for batch in reader:
        genotype_guard(batch)  # FIRST STATEMENT: phenotype/vault-MIC guard
        n_rows += batch.num_rows
        keep = pc.and_(pc.is_in(batch["UNIQUEID"], value_set=id_set), pc.equal(batch["IS_SNP"], True))
        t = batch.filter(keep).to_pandas()
        if t.empty:
            continue
        gene = t["GENE"].fillna("").astype(str)
        # Gene spans (min/max genome index of any annotated variant) for masks & distance rules
        gs = t.assign(GENE=gene)[gene != ""].groupby("GENE")["GENOME_INDEX"].agg(["min", "max"])
        for gname, (lo, hi) in zip(gs.index, gs.values):
            cur = spans.get(gname)
            spans[gname] = [int(lo), int(hi)] if cur is None else [min(cur[0], int(lo)), max(cur[1], int(hi))]
        alt = t["ALT"].fillna("").astype(str).str.lower()
        called = t["IS_FILTER_PASS"].astype(bool) & ~t["IS_NULL"].astype(bool) & ~t["IS_HET"].astype(bool) & alt.isin(list(BASE_CODE))
        iso = t["UNIQUEID"].map(id_to_idx).to_numpy(np.int32)
        pos = t["GENOME_INDEX"].to_numpy(np.int64).astype(np.int32)
        c = called.to_numpy()
        alt_iso.append(iso[c]); alt_pos.append(pos[c])
        alt_base.append(alt[c].map(BASE_CODE).to_numpy(np.int8))
        miss_iso.append(iso[~c]); miss_pos.append(pos[~c])
        # Per-position annotation (first seen)
        tu = t.loc[c, ["GENOME_INDEX", "NUCLEOTIDE_NUMBER"]].assign(GENE=gene[c]).drop_duplicates("GENOME_INDEX")
        for p, nt, gn in zip(tu["GENOME_INDEX"], tu["NUCLEOTIDE_NUMBER"], tu["GENE"]):
            if int(p) not in ann:
                ann[int(p)] = (gn, float(nt) if pd.notna(nt) else np.nan)
        if len(alt_iso) % 20 == 0:
            print(f"[variants] rows={n_rows:,} ({time.monotonic() - t0:.0f}s)", flush=True)
    ann_pos = np.array(sorted(ann), dtype=np.int32)
    print(f"[variants] done rows={n_rows:,} ({time.monotonic() - t0:.0f}s)", flush=True)
    return {
        "alt_iso": np.concatenate(alt_iso), "alt_pos": np.concatenate(alt_pos), "alt_base": np.concatenate(alt_base),
        "miss_iso": np.concatenate(miss_iso), "miss_pos": np.concatenate(miss_pos),
        "ann_pos": ann_pos,
        "ann_gene": np.array([ann[p][0] for p in ann_pos]),
        "ann_nt": np.array([ann[p][1] for p in ann_pos], dtype=np.float64),
        "span_gene": np.array(sorted(spans)),
        "span_lo": np.array([spans[k][0] for k in sorted(spans)], dtype=np.int64),
        "span_hi": np.array([spans[k][1] for k in sorted(spans)], dtype=np.int64),
    }


def stream_synonymous_sites() -> tuple[np.ndarray, np.ndarray]:
    """Site-level synonymous annotation: (GENE, nt) single-nucleotide codon changes that are
    synonymous in every observed context (never part of a single-nt nonsynonymous change)."""
    cols = ["GENE", "AMINO_ACID_NUMBER", "REF", "ALT", "IS_SNP", "IS_SYNONYMOUS", "IS_NONSYNONYMOUS",
            "NUMBER_NUCLEOTIDE_CHANGES", "IN_CDS"]
    reader = pcsv.open_csv(
        CRYPTIC / "MUTATIONS.csv.gz",
        read_options=pcsv.ReadOptions(block_size=64 << 20, use_threads=True),
        convert_options=pcsv.ConvertOptions(include_columns=cols, column_types={"REF": pa.string(), "ALT": pa.string(), "GENE": pa.string()}),
    )
    syn, nonsyn = set(), set()
    t0 = time.monotonic()
    for batch in reader:
        genotype_guard(batch)  # FIRST STATEMENT: phenotype/vault-MIC guard
        m = pc.and_(pc.equal(batch["IS_SNP"], True), pc.equal(batch["IN_CDS"], True))
        m = pc.and_(m, pc.equal(batch["NUMBER_NUCLEOTIDE_CHANGES"], 1))
        t = batch.filter(m).select(["GENE", "AMINO_ACID_NUMBER", "REF", "ALT", "IS_SYNONYMOUS"]).to_pandas().drop_duplicates()
        for gene, aa, ref, alt, is_syn in zip(t["GENE"], t["AMINO_ACID_NUMBER"], t["REF"], t["ALT"], t["IS_SYNONYMOUS"]):
            if not isinstance(ref, str) or not isinstance(alt, str) or len(ref) != 3 or len(alt) != 3 or pd.isna(aa):
                continue
            k = [i for i in range(3) if ref[i] != alt[i]]
            if len(k) != 1:
                continue
            key = (gene, int((int(aa) - 1) * 3 + k[0] + 1))
            (syn if bool(is_syn) else nonsyn).add(key)
    print(f"[mutations] syn-site annotation done ({time.monotonic() - t0:.0f}s)", flush=True)
    keys = sorted(syn - nonsyn)
    return np.array([k[0] for k in keys]), np.array([k[1] for k in keys], dtype=np.int64)


def main() -> None:
    universe = load_universe()
    print(f"[universe] phenotyped isolates={len(universe)}", flush=True)
    v = stream_variants(universe)
    syn_gene, syn_nt = stream_synonymous_sites()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        OUT, ids=universe["UNIQUEID"].to_numpy().astype(str), sites=universe["SITEID"].to_numpy().astype(str),
        syn_gene=syn_gene, syn_nt=syn_nt, **v,
    )
    print(f"Wrote {OUT} (alt calls={len(v['alt_iso']):,}, missing={len(v['miss_iso']):,}, syn sites={len(syn_nt):,})")


if __name__ == "__main__":
    main()
