# 3-Way Locked Split Protocol (`DEV` / `VAL_DEV` / `VAULT_FINAL`) — `WEFT-Epidemiology`

> **Mandatory Rule (`docs/META_PLAN.md` §3.3):** All three splits MUST be defined, generated deterministically, and SHA256-hashed during **`CP0`** *before* inspecting any positive discovery statistics. **`VAULT_FINAL` MUST remain strictly untouched until `CP3` is explicitly signed off.**
> **First-Line Vault Guard (`AGENTS.md` §2.6):** Every Stage-1/Stage-2 data parser MUST place the `VAULT_FINAL` exclusion guard as the **very first statement** inside its parsing loop.
> **Zero Vault Overlap Rule:** No isolate, country/study holdout, or transmission cluster assigned to `VAULT_FINAL` in **any** pathogen may appear in `CP0` real-genome/real-MIC null panels or in any pre-`CP3` discovery, tuning, or validation run.

---

## 1. Per-Pathogen Atomic Clade-Blocked Split Architecture

Random isolate-level splitting leaks near-identical outbreak clones across splits, while naive single-major-lineage holdouts can drop rare epistatic alleles to $n_{11}=0$ in the vault. Every pathogen therefore uses an **Atomic Clade-Blocked Geographic / Study Split**: whole geographic sites/studies/BAPS-or-GPSC clusters are assigned atomically, AND any cross-border transmission cluster within a pre-registered core-SNP threshold is assigned atomically to one split.

### Pathogen 1 — *Mycobacterium tuberculosis* (CRyPTIC, `[agent-web]` Unverified Pre-`CP0`)
*Applies to Pillar 1 (Sub-arms 1A, 1B, 1C) AND Pillar 2 (`Phylo-Origin-WEFT`). Exact site/country lists locked deterministically in `CP0` before inspecting positive interaction statistics.*
- **`DEV` (~50% of isolates):** ~50% of collection sites/countries, stratified across major lineages L1–L4.
- **`VAL_DEV` (~20% of isolates):** ~20% held-out collection sites/countries, stratified across L1–L4 (zero shared sites/labs with `DEV`).
- **`VAULT_FINAL` (~30% of isolates; SEALED UNTIL `CP3` CLEARS):** ~30% completely held-out countries/labs, stratified across L1–L4.
- **Anti-Leakage Cluster Rule:** Any pair of isolates across different sites within $\le 50$ core SNPs forms a single connected component assigned atomically to one split (preventing cross-border clone leakage into `VAULT_FINAL`).

### Pathogen 2 — *Neisseria gonorrhoeae* (GISP + External Non-US Cohort, `[agent-web]` Unverified Pre-`CP0`)
*Applies to Pillar 1 (Sub-arms 1A, 1C) and Gate 2.*
- **`DEV` (~70% of GISP $n = 1{,}102$):** Atomic subset of GISP US BAPS sequence clusters (verified at `CP0` to contain mosaic `mtr` and primary control alleles while maintaining $\ge 20$-core-SNP separation from `VAL_DEV`).
- **`VAL_DEV` (~30% of GISP $n = 1{,}102$):** Remaining atomic GISP US BAPS clusters (zero BAPS-cluster overlap and $\ge 20$-SNP buffer from `DEV`).
- **`VAULT_FINAL` (SEALED UNTIL `CP3` CLEARS):** Strictly external **non-US surveillance cohort** (Schubert et al. 2019 $n=495$ UK/Euro-GASP and/or Pathogenwatch Europe/global, deduplicated at $\ge 20$ core SNPs against all GISP isolates — zero shared surveillance network or assay lab).

### Pathogen 3 (Conditional) — *Streptococcus pneumoniae* (CDC ABCs/GPS + Massachusetts, `[agent-web]` Unverified Pre-`CP0`)
*Included ONLY if `pilot/cp0_verify_datasets.py` confirms direct-download core SNPs + quantitative $\beta$-lactam MICs fit under the 15 GB local ceiling; otherwise dropped cleanly at `CP0`.*
- **`DEV` (~65% of CDC ABCs / GPS quantitative-MIC subset):** Atomic GPSC sequence clusters.
- **`VAL_DEV` (~35% of CDC ABCs / GPS quantitative-MIC subset):** Disjoint atomic GPSC sequence clusters (zero GPSC overlap with `DEV`).
- **`VAULT_FINAL` (SEALED UNTIL `CP3` CLEARS):** Independent geographic cohort — Massachusetts ($n = 616$, `pyseer_tutorial.tar.bz2`, `Figshare 14091179`) plus held-out non-US GPS countries/GPSCs (zero GPSC overlap if overlapping with ABCs).

### `CP0` Real-Genome / Real-MIC Neutral-Panel Nulls (Strict Zero Vault Overlap)
- Constructed strictly on **`DEV` isolates only** (never touching `VAULT_FINAL` or `VAL_DEV`): 50–100 disjoint panels of $L = 64$ real neutral synonymous core SNPs (MAF- and clade-clustering-matched to the resistome panel, located $> 100\text{ kb}$ from all known AMR genes) tested against real observed discrete/censored `DEV` MICs.

### `CP0` Pre-Registered Power & Identifiability Abort Rules
Before advancing from `CP0` to `CP1`, `pilot/cp0_splits_and_power.py` computes post-filter $N_{\text{dev}}$, double-mutant cell count $n_{11}$, `eff_clades`, `cell_floor_frac`/`cell_ceil_frac`, empirical residual variance, and analytical/simulated `MDE_80%` on `DEV`. Any arm is **dropped before `CP1`** if:
- `N_dev < 500`, OR
- `n_11 < 10` for the primary control pair, OR
- `eff_clades < 3.0`, OR
- `MDE_80% > 2.0` $\log_2$ MIC dilutions.

---

## 2. Split Registry & SHA256 Checksums
*(To be populated programmatically during `CP0` by `pilot/cp0_write_registry.py`; do not hand-edit between the markers.)*

<!-- REGISTRY:BEGIN -->
*Pending `Pass 0` audit clearance and `CP0` execution (`pilot/cp0_splits_and_power.py` → `pilot/cp0_write_registry.py`). Zero datasets downloaded or inspected yet.*

| Pathogen / Arm | Split | Manifest | Post-Filter $N$ | Primary $n_{11}$ | `eff_clades` | Floor / Ceil Frac | `MDE_80%` ($\log_2$ MIC) | `CP0` Abort Rule | SHA256 | Seal Status |
|---|---|---|---:|---:|---:|---|---:|---|---|---|
| *M. tb* (CRyPTIC) | `DEV` | `splits/mtb_dev_manifest.tsv` | pending | pending | pending | pending | pending | pending | pending | `PENDING (CP0)` |
| *M. tb* (CRyPTIC) | `VAL_DEV` | `splits/mtb_val_dev_manifest.tsv` | pending | — | — | — | — | — | pending | `PENDING (CP0)` |
| *M. tb* (CRyPTIC) | `VAULT_FINAL` | `splits/mtb_vault_final_manifest.tsv` | sealed | — | — | — | — | — | pending | **`SEALED (POST-CP3)`** |
| *N. gonorrhoeae* (GISP) | `DEV` | `splits/ngon_dev_manifest.tsv` | pending | pending | pending | pending | pending | pending | pending | `PENDING (CP0)` |
| *N. gonorrhoeae* (GISP) | `VAL_DEV` | `splits/ngon_val_dev_manifest.tsv` | pending | — | — | — | — | — | pending | `PENDING (CP0)` |
| *N. gonorrhoeae* (External non-US) | `VAULT_FINAL` | `splits/ngon_vault_final_manifest.tsv` | sealed | — | — | — | — | — | pending | **`SEALED (POST-CP3)`** |
| *S. pneumoniae* (Conditional) | `DEV` / `VAL_DEV` / `VAULT_FINAL` | `splits/spn_*_manifest.tsv` | pending (`CP0` `<15 GB` gate) | pending | pending | pending | pending | pending | pending | `CONDITIONAL / SEALED` |
<!-- REGISTRY:END -->

---

## 3. Unseal Log (`VAULT_FINAL`)
- **Authorized Unseal Date:** *(Not yet unsealed)*
- **CP3 Cleared Commit:** *(Pending)*
- **Single-Shot Command & Output Artifact:** *(Pending)*
