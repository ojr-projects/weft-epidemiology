# Kill Report — `WEFT-Epidemiology` (Closed at `CP0`)

- **Date:** 2026-12-02
- **Final `CP0` Execution Snapshot:** `bf54f82` (`docs/audit/HANDOFF_CP0.md`; Pass 1 pre-`CP0` audit @ `566f8de` in [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md))
- **Decision (O.J.R.):** **CLOSE / ARCHIVE TRACK AT `CP0`** — ZERO `CP1` discovery contrasts run; ZERO Stage-2 Rust engineering (`CP1`–`CP4` cancelled).
- **`VAULT_FINAL` Status:** **`SEALED — NEVER OPENED`** (*M. tb* vault genotypes were used solely for MIC-blind `≤50`-SNP atomic component assignment with zero phenotypes/MICs read; *N. gonorrhoeae* non-US vault IDs were never phenotyped or tested).

---

## 1. Executive Summary

`CP0` tested whether Pillar 1 (`LMM-Residual WEFT`) could (a) pass pre-registered real-genome / synthetic calibration and five toggle-off oracle-fail checks (**Gate 1**), and (b) retain sufficient post-split power, clade diversity, and non-saturated MIC ranges across CRyPTIC *M. tuberculosis*, GISP *N. gonorrhoeae*, and *S. pneumoniae* to enter `CP1`.

**The track is killed at `CP0` on two independent structural grounds:**
1. **Gate 1 = `FAIL`:** Synthetic raw FWER = **`0.538`** (vs `<= 0.065`), `oracle2_iid_perm` failed to inflate (`0.229 <= 0.50`), and the pre-registered `P = 100` disjoint neutral synonymous *M. tb* panels do not exist (`457` qualifying SNPs → **`7` panels**). Diagnostically on those 7 panels × 5 drugs, Pillar 1 raw FWER (`0.171`) was worse than the 20-line Gaussian LMM incumbent (`0.086`).
2. **`CP0` Power / Abort Cascade:** **0/5** *N. gonorrhoeae* GISP arms survived `CP0`; *S. pneumoniae* dropped for lack of a `<15 GB` direct bundle; and **4/7** *M. tuberculosis* arms aborted — including **all 3 primary Gate-3 masking controls** (`Rv0678 × mmpL5` BDQ/CFZ, `eis` KAN) and the discriminative negative control (`rpoB × rpoC` RIF). Gate 3 as pre-registered is therefore structurally unsatisfiable before `CP1` begins.

---

## 2. Exact `CP0` Outcomes (All Numbers Traced to `results/cp0_*.{json,md}`)

### A. Gate 1 — Calibration, Oracles & Incumbents (`results/cp0_null_panel.json`, `results/cp0_baselines.md`)

| Check | Pre-Registered Bar | Pillar 1 Observed | Gaussian LMM (20-line) | HC3 LMM (30-line) | Verdict |
|---|---|---:|---:|---:|---|
| Real *M. tb* neutral panels (`P = 7` × 5 drugs; `100` required) | `P >= 100`, FWER `<= 0.065` (upper CI `<= 0.090`) | **Raw `0.1714`** `[0.0571, 0.2857]`; post-quarantine `0.0286` `[0.0, 0.0857]` | `0.0857` `[0.0, 0.2]` | `0.5714` `[0.4, 0.7714]` | **`NOT EVALUABLE`** (diagnostic raw **`FAIL`**) |
| Independent-trait synthetic GISP (`M_syn = 500`, `N = 882`) | FWER `<= 0.065` (upper CI `<= 0.080`) | **Raw `0.5380`** `[0.4942, 0.5812]`; post-quarantine `0.0000` `[0.0, 0.0076]` | `0.8760` `[0.8442, 0.9021]` | `0.6860` `[0.6440, 0.7251]` | **`FAIL`** (raw primary) |
| Oracle 1: `--no-kinship` (real *M. tb*) | Toggled FWER `> 0.50` | `0.6857` (vs `0.1714` on) | — | — | `PASS` |
| Oracle 2: `--iid-perm` (real *M. tb*) | Toggled FWER `> 0.50` | **`0.2286`** (vs `0.1714` on) | — | — | **`FAIL`** |
| Oracle 3: `--no-main-projection` (100 reps) | Toggled FWER `> 0.50` | `1.0000` (vs `0.0000` on) | — | — | `PASS` |
| Oracle 4: `--gaussian-mvn` ceiling bimodal (100 reps) | Toggled FWER `> 0.50` | `0.9700` (vs `0.0000` on) | `0.9800` | `0.8700` | `PASS` |
| Oracle 5: `--no-identifiability-gate` (100 reps) | Toggled FWER `> 0.50` | `1.0000` (vs `0.0000` on) | — | — | `PASS` |

### B. `CP0` Split & Power / Abort Table (`results/cp0_splits_and_power.md`)

Atomic `≤50`-SNP single-linkage *M. tb* splits over 406,710 whole-genome non-PE/PPE SNPs (`VARIANTS.csv.gz`, 12,494 isolates) cleanly achieved **50.5% / 19.4% / 30.1%** (`6,311 / 2,425 / 3,758`) with **0 cross-split pairs `≤50` SNPs**. Even with an intact split, almost every pre-registered arm aborted:

| Cohort & Arm | `N_dev` | `n_11` | `eff_clades` | Ceil / Nonbase Floor | `MDE_80%` (dil / $\Delta R^2$ / ME) | `CP0` Verdict |
|---|---:|---:|---:|---|---|---|
| **CRyPTIC *M. tb*** `Rv0678 × mmpL5` BDQ *(primary ME)* | 5,137 | 26 | **0.483** | `0.0` / **`0.950`** | **`1.969`** / `0.0103` / `0.0020` *(max ME drop `0.0051`)* | **`ABORT`** |
| **CRyPTIC *M. tb*** `Rv0678 × mmpL5` CFZ *(primary ME)* | 5,096 | 25 | **0.488** | `0.0` / **`1.000`** | **`1.617`** / `0.0120` / `0.0020` *(max ME drop `0.0049`)* | **`ABORT`** |
| **CRyPTIC *M. tb*** `eis` prom × LoF KAN *(primary ME)* | 5,686 | **2** | 3.245 | `0.0` / **`1.000`** | **`10.336`** / `0.0268` / `0.0019` *(max ME drop `0.0004`)* | **`ABORT`** |
| **CRyPTIC *M. tb*** `rpoB × rpoC` RIF *(neg. control)* | 5,430 | 1,197 | 51.746 | **`0.951`** / `0.429` | `1.413` / `0.0079` / — | **`ABORT`** |
| **CRyPTIC *M. tb*** `embB × embA/ubiA` EMB *(secondary)* | 4,740 | 200 | 111.306 | `0.565` / `0.007` | `0.494` / `0.0031` / — | `CONTINUE` |
| **CRyPTIC *M. tb*** `inhA × katG` INH *(secondary)* | 5,710 | 429 | 31.061 | `0.697` / `0.176` | `1.163` / `0.0036` / — | `CONTINUE` |
| **CRyPTIC *M. tb*** `gyrA QRDR × gyrB` LEV *(secondary)* | 4,942 | 52 | 29.934 | `0.423` / `0.022` | `0.692` / `0.0019` / — | `CONTINUE` |
| **GISP *N. gonorrhoeae*** `porB × mtrR` CRO | 882 | 678 | 26.214 | `0.0` / `0.0` | `1.435` / **`0.0199`** / — | **`ABORT`** |
| **GISP *N. gonorrhoeae*** `porB × mtrR` CFX | 825 | 628 | 25.876 | `0.0` / `0.0` | **`1.624`** / **`0.0154`** / — | **`ABORT`** |
| **GISP *N. gonorrhoeae*** `penA × mtrR` CRO | 882 | 293 | **2.049** | `0.0` / `0.0` | **`1.583`** / `0.0118` / — | **`ABORT`** |
| **GISP *N. gonorrhoeae*** `pbp2 542–551 × porB` CRO | 882 | 314 | **2.244** | `0.0` / `0.0` | `0.912` / **`0.0156`** / — | **`ABORT`** |
| **GISP *N. gonorrhoeae*** `gyrA × parC` CIP | 882 | 550 | 1.719 | `0.0` / `0.0` | `beta1 == 0` (`n_01 = 0`, empty cell) | **`ABORT`** |
| **GISP *N. gonorrhoeae*** `mtrp × mtrD` AZI *(Gate 2)* | 882 | 10 *(DEV)* | 9.684 | `0.0` / `0.0` | `beta1 == 0` (`n_10 = 0`, BAPS proxy) | `UNIDENTIFIABLE_EMPTY_CELL` |
| ***S. pneumoniae*** (conditional) | — | — | — | — | No `<15 GB` direct core-SNP + MIC bundle | **`DROPPED AT CP0`** |

---

## 3. Core Methodological Lessons

1. **Clonal AMR cohorts rarely satisfy honest epistasis identifiability & power criteria.** Even inside CRyPTIC (`N_dev = 6,311`, one of the largest quantitative AMR datasets ever assembled) and GISP (`N_dev = 882`), once atomic clade blocking, censoring bounds, and exact GLS interaction SEs are enforced, every primary clinical masking control (`Rv0678 × mmpL5`, `eis`), the negative control (`rpoB × rpoC`), and every *N. gonorrhoeae* arm fails power, clade count, censoring saturation, or cell emptiness. For `Rv0678 × mmpL5` on BDQ/CFZ, the maximum attainable `(1,1)`-cell major-error drop (`0.51%` / `0.49%`) cannot even reach the `1.0%` Gate-3 clinical threshold.
2. **Quarantine certificates work, but raw Tobit LMM calibration does not hold under genotype-dependent variance.** Post-quarantine, Pillar 1 suppressed false positives on real *M. tb* panels (`0.029` vs HC3 LMM's `0.571`) and ceiling-censored bimodal nulls (`0.00` vs Gaussian `0.98` and HC3 `0.87`). However, raw unquarantined FWER blew up under additive-locus synthetic nulls (`0.538`) and real *M. tb* panels (`0.171` vs Gaussian LMM's `0.086`), and the pre-registered `P = 100` neutral *M. tb* panel benchmark cannot be constructed because WHO AMR loci span `>80%` of the genome within `±100 kb`.
3. **Fast-kill governance saved weeks of sunk Stage-2 effort.** Executing `CP0` strictly before any `CP1` discovery or Rust engineering surfaced every structural blocker in a single day while keeping `VAULT_FINAL` permanently sealed.
