# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Epidemiology`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3):** All three splits MUST be defined, generated deterministically, and SHA256-hashed during **`CP0`** *before* inspecting any positive discovery statistics. **`VAULT_FINAL` MUST remain strictly untouched until `CP3` is explicitly signed off.**
> **First-Line Vault Guard (`AGENTS.md` §2.6):** Every Stage-1/Stage-2 data parser MUST place the `VAULT_FINAL` exclusion guard as the **very first statement** inside its parsing loop.
> **Zero Vault Overlap Rule:** No isolate, country/study holdout, or transmission cluster assigned to `VAULT_FINAL` in **any** pathogen may appear in `CP0` real-genome/real-MIC null panels or in any pre-`CP3` discovery, tuning, or validation run.

---

## 1. Per-Pathogen Atomic Clade-Blocked Split Architecture

Random isolate-level splitting leaks near-identical outbreak clones across splits, while naive single-major-lineage holdouts can drop rare epistatic alleles to $n_{11}=0$ in the vault. Every pathogen therefore uses an **Atomic Clade-Blocked Geographic / Study Split**: whole geographic sites/studies/BAPS-or-GPSC clusters are assigned atomically, AND any cross-border transmission cluster within a pre-registered core-SNP threshold is assigned atomically to one split.

### Pathogen 1 — *Mycobacterium tuberculosis* (CRyPTIC, `[agent-web]` Unverified Pre-`CP0`)
*Applies to Stage-1A Pillar 1 (Sub-arms 1A, 1B, 1C) and (if unlocked in Stage 2) Pillar 2 (`Phylo-Origin-WEFT`). Exact site/country lists locked deterministically in `CP0` before inspecting positive interaction statistics.*
- **`DEV` (~50% of isolates):** ~50% of collection sites/countries, stratified across major lineages L1–L4.
- **`VAL_DEV` (~20% of isolates):** ~20% held-out collection sites/countries, stratified across L1–L4 (zero shared sites/labs with `DEV`).
- **`VAULT_FINAL` (~30% of isolates; SEALED UNTIL `CP3` CLEARS):** ~30% completely held-out countries/labs, stratified across L1–L4.
- **Anti-Leakage Cluster Rule:** Any pair of isolates across different sites within $\le 50$ core SNPs forms a single connected component assigned atomically to one split.

### Pathogen 2 — *Neisseria gonorrhoeae* (GISP + External Non-US Cohort, `[agent-web]` Unverified Pre-`CP0`)
*Applies to Stage-1A Pillar 1 (Sub-arms 1A, 1C) and Gate 2.*
- **`DEV` (~70% of GISP $n = 1{,}102$):** Atomic subset of GISP US BAPS sequence clusters ($\ge 20$-core-SNP separation from `VAL_DEV`).
- **`VAL_DEV` (~30% of GISP $n = 1{,}102$):** Remaining atomic GISP US BAPS clusters (zero BAPS-cluster overlap and $\ge 20$-SNP buffer from `DEV`).
- **`VAULT_FINAL` (SEALED UNTIL `CP3` CLEARS):** Strictly external **non-US surveillance cohort** (Schubert et al. 2019 $n=495$ UK/Euro-GASP and/or Pathogenwatch Europe/global, deduplicated at $\ge 20$ core SNPs against all GISP isolates — zero shared surveillance network or assay lab).

### Pathogen 3 (Conditional) — *Streptococcus pneumoniae* (CDC ABCs/GPS + Massachusetts, `[agent-web]` Unverified Pre-`CP0`)
*Included ONLY if `pilot/cp0_verify_datasets.py` confirms direct-download core SNPs + quantitative $\beta$-lactam MICs fit under the 15 GB local ceiling; otherwise dropped cleanly at `CP0`.*
- **`DEV` (~65% of CDC ABCs / GPS quantitative-MIC subset):** Atomic GPSC sequence clusters.
- **`VAL_DEV` (~35% of CDC ABCs / GPS quantitative-MIC subset):** Disjoint atomic GPSC sequence clusters (zero GPSC overlap with `DEV`).
- **`VAULT_FINAL` (SEALED UNTIL `CP3` CLEARS):** Independent geographic cohort — Massachusetts ($n = 616$, `pyseer_tutorial.tar.bz2`, `Figshare 14091179`) plus held-out non-US GPS countries/GPSCs.

### `CP0` Real-Genome / Real-MIC Neutral-Panel Nulls (Strict Zero Vault Overlap — Steer 8 Fix)
- Constructed strictly on **`DEV` isolates only** (never touching `VAULT_FINAL` or `VAL_DEV`): **$P_{\text{panels}} = 100$ disjoint neutral synonymous core-SNP panels** ($L = 64$ loci per panel, non-overlapping windows $\ge 50\text{ kb}$ apart in recombining species / disjoint core SNPs in *M. tb*, MAF- and clade-clustering-matched to the resistome panel, located $> 100\text{ kb}$ from all known AMR genes) tested against real observed discrete/censored `DEV` MICs (with single pre-registered expansion to $P_{\text{panels}} = 200$ if and only if $\hat\alpha \le 0.065$ while panel-cluster-bootstrap upper 95% CI $> 0.090$), paired with $M_{\text{syn}} = 500$ independent-trait synthetic stress replicates on the real genotype matrix & phylogeny.

### `CP0` Pre-Registered Power, Censoring & Identifiability Abort Rules (Steers 4, 5 & 7 Fixes)
Before advancing from `CP0` to `CP1`, `pilot/cp0_splits_and_power.py` computes post-filter $N_{\text{dev}}$, double-mutant cell count $n_{11}$, `eff_clades` ($\lambda_K = 10^{-3}$), `cell_ceil_frac(1,1)`, `cell_floor_frac_nonbase_max`, empirical residual variance, and analytical/simulated `MDE_80%_dilutions`, `MDE_80%_dR2`, and `MDE_80%_ME` on `DEV`. Any Stage-1A arm is **dropped before `CP1`** if ANY of the following holds:
- `N_dev < 500`, OR
- `n_11 < 10` for the primary control pair, OR
- `eff_clades < 3.0`, OR
- `cell_ceil_frac(1,1) >= 0.80` OR `cell_floor_frac_nonbase_max >= 0.90`, OR
- `MDE_80%_dilutions > 1.5` $\log_2$ MIC dilutions, OR
- `MDE_80%_dR2 > 0.015` (for $\Delta R^2$-scored arms) OR `MDE_80%_ME > 0.010` (for rare clinical masking ME/VME arms `Rv0678 × mmpL5/mmpS5`, `eis`).

*(If Pillar 2 `Phylo-Origin-WEFT` is unlocked in Stage 2, every focal WHO mutation $g_0$ is subject to its pre-registered `CP0`-equivalent aborts: `M_{g_0} < 32`, `min_origins_per_stratum < 2` after Tier-2 fallback, `MDE_80%_origin > 1.5`, and `MDE_80%_dR2 > 0.015`.)*

---

## 2. Split Registry & SHA256 Checksums
*(To be populated programmatically during `CP0` by `pilot/cp0_write_registry.py`; do not hand-edit between the markers.)*

<!-- REGISTRY:BEGIN -->
*Written programmatically by `pilot/cp0_write_registry.py` from `results/cp0_splits_and_power.json` (`2026-12-02T18:38:44Z`); hashes recorded in `splits/SHA256SUMS.txt`.*

*M. tb* split: site-level then <=50-SNP atomic components (`421` isolates moved; realized DEV/VAL_DEV/VAULT = `{'DEV': 0.5051, 'VAL_DEV': 0.1941, 'VAULT_FINAL': 0.3008}`). GISP: BAPS-atomic, DEV/VAL = `0.8018`/`0.1982` vs 0.70/0.30 target; >=20-SNP buffer unverified.*

| Pathogen / Arm | Split | Manifest | Post-Filter $N$ | Primary $n_{11}$ | `eff_clades` | Ceil($c_{primary}$) / Nonbase Floor | `MDE_80%` ($\log_2$ / $\Delta R^2$ / ME) | `CP0` Abort Rule | SHA256 | Seal Status |
|---|---|---|---:|---:|---:|---|---|---|---|---|
| *M. tb* (`Rv0678×mmpL5` BDQ) | `DEV` | `splits/mtb_dev_manifest.tsv` | 5137 | 26 | 0.483 | 0.0 / 0.95 | 1.9693 / 0.01028 / 0.002 | **ABORT** | `f5664e0c5dbd2016…` | `OPEN (CP0)` |
| *M. tb* (`Rv0678×mmpL5` CFZ) | `DEV` | `splits/mtb_dev_manifest.tsv` | 5096 | 25 | 0.488 | 0.0 / 1.0 | 1.6174 / 0.01204 / 0.00202 | **ABORT** | `f5664e0c5dbd2016…` | `OPEN (CP0)` |
| *M. tb* (`eis` prom×LoF KAN) | `DEV` | `splits/mtb_dev_manifest.tsv` | 5686 | 2 | 3.245 | 0.0 / 1.0 | 10.3362 / 0.02684 / 0.00194 | **ABORT** | `f5664e0c5dbd2016…` | `OPEN (CP0)` |
| *M. tb* (`embB×embA/ubiA` EMB) | `DEV` | `splits/mtb_dev_manifest.tsv` | 4740 | 200 | 111.306 | 0.565 / 0.0069 | 0.4935 / 0.00308 / — | **CONTINUE** | `f5664e0c5dbd2016…` | `OPEN (CP0)` |
| *M. tb* (`inhA×katG` INH) | `DEV` | `splits/mtb_dev_manifest.tsv` | 5710 | 429 | 31.061 | 0.697 / 0.1755 | 1.1628 / 0.00364 / — | **CONTINUE** | `f5664e0c5dbd2016…` | `OPEN (CP0)` |
| *M. tb* (`rpoB×rpoC` RIF negctrl) | `DEV` | `splits/mtb_dev_manifest.tsv` | 5430 | 1197 | 51.746 | 0.9507 / 0.4287 | 1.4127 / 0.00792 / — | **ABORT** | `f5664e0c5dbd2016…` | `OPEN (CP0)` |
| *M. tb* (`gyrA QRDR×gyrB` LEV) | `DEV` | `splits/mtb_dev_manifest.tsv` | 4942 | 52 | 29.934 | 0.4231 / 0.0215 | 0.6917 / 0.00186 / — | **CONTINUE** | `f5664e0c5dbd2016…` | `OPEN (CP0)` |
| *M. tb* (CRyPTIC) | `VAL_DEV` | `splits/mtb_val_dev_manifest.tsv` | 2425 | — | — | — | — | — | `f02b899a07723e4c…` | `OPEN (CP1+)` |
| *M. tb* (CRyPTIC) | `VAULT_FINAL` | `splits/mtb_vault_final_manifest.tsv` | 3758 (IDs only) | — | — | — | — | — | `6bdd0f949633ce55…` | **`SEALED (POST-CP3)`** |
| *N. gonorrhoeae* (`porB×mtrR` CRO) | `DEV` | `splits/ngon_dev_manifest.tsv` | 882 | 678 | 26.214 | 0.0 / 0.0 | 1.4354 / 0.01986 / — | **ABORT** | `34709eb00360432f…` | `OPEN (CP0)` |
| *N. gonorrhoeae* (`porB×mtrR` CFX) | `DEV` | `splits/ngon_dev_manifest.tsv` | 825 | 628 | 25.876 | 0.0 / 0.0 | 1.6238 / 0.01537 / — | **ABORT** | `34709eb00360432f…` | `OPEN (CP0)` |
| *N. gonorrhoeae* (`penA×mtrR` CRO) | `DEV` | `splits/ngon_dev_manifest.tsv` | 882 | 293 | 2.049 | 0.0 / 0.0 | 1.5829 / 0.01177 / — | **ABORT** | `34709eb00360432f…` | `OPEN (CP0)` |
| *N. gonorrhoeae* (`pbp2×porB` CRO) | `DEV` | `splits/ngon_dev_manifest.tsv` | 882 | 314 | 2.244 | 0.0 / 0.0 | 0.9116 / 0.01559 / — | **ABORT** | `34709eb00360432f…` | `OPEN (CP0)` |
| *N. gonorrhoeae* (`gyrA×parC` CIP) | `DEV` | `splits/ngon_dev_manifest.tsv` | 882 | 550 | 1.719 | 0.0 / 0.0 | — / — / — | **ABORT** | `34709eb00360432f…` | `OPEN (CP0)` |
| *N. gonorrhoeae* (`mtrp×mtrD` AZI Gate 2) | `DEV` | `splits/ngon_dev_manifest.tsv` | 882 | 10 | 9.684 | 0.0 / 0.0 | — / — / — | **UNIDENTIFIABLE_EMPTY_CELL** | `34709eb00360432f…` | `OPEN (CP0)` |
| *N. gonorrhoeae* (GISP) | `VAL_DEV` | `splits/ngon_val_dev_manifest.tsv` | 218 | — | — | — | — | — | `8d544f946ada822e…` | `OPEN (CP1+)` |
| *N. gonorrhoeae* (External non-US) | `VAULT_FINAL` | `splits/ngon_vault_final_manifest.tsv` | 2837 (IDs only) | — | — | — | — | — | `da13262c077fddb9…` | **`SEALED (POST-CP3)`** |
| *S. pneumoniae* (Conditional) | `DROPPED` | — | — | — | — | — | — | **DROPPED_AT_CP0 (no packaged <15 GB core-SNP + MIC bundle)** | — | `DROPPED` |
<!-- REGISTRY:END -->

---

## 3. Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
