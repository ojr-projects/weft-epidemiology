# CP0 Gate 1 — Real-Genome Null Panels, Independent-Trait Stress Test & 5 Oracle-Fails

*Generated programmatically by `pilot/cp0_null_panel.py` at `2026-12-02T19:00:38Z` (DEV only).*

**Gate 1 verdict: `FAIL`** — reasons: synthetic raw alpha_syn=0.538 (Wilson upper 0.5812) > 0.065/0.080; oracle2_iid_perm did not inflate (toggled FWER=0.2286 <= 0.50); real-panel clause NOT EVALUABLE: P_avail=7 < 100 pre-registered panels.

- Combined pass/expand/fail rule if the 7 available panels were treated as the unit set (DIAGNOSTIC ONLY): raw max-T FWER (primary) `FAIL`; post-quarantine FWER (secondary) `PASS`. All 5 oracles inflate: `False`.

## 1. Real CRyPTIC *M. tb* DEV neutral panels (`P=7` x `5` drugs, `n_boot=250`)
- Pillar 1 raw FWER `0.1714` (panel-cluster 95% CI `[0.0571, 0.2857]`); post-quarantine `0.0286` (`[0.0, 0.0857]`).

| Drug | N | floor | ceil | h2_LRO | panels | FWER full | post-quar. | no-kinship | iid-perm |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `RIF` | 5430 | 0.3127 | 0.3705 | 0.8694 | 7 | 0.2857 | 0.0 | 0.7143 | 0.2857 |
| `INH` | 5710 | 0.227 | 0.1622 | 0.8722 | 7 | 0.2857 | 0.1429 | 0.7143 | 0.2857 |
| `EMB` | 4740 | 0.003 | 0.0812 | 0.7855 | 7 | 0.0 | 0.0 | 0.5714 | 0.1429 |
| `KAN` | 5686 | 0.3579 | 0.0598 | 0.5817 | 7 | 0.1429 | 0.0 | 0.5714 | 0.1429 |
| `BDQ` | 5137 | 0.1705 | 0.0016 | 0.7459 | 7 | 0.1429 | 0.0 | 0.8571 | 0.2857 |

## 2. Independent-trait stress test (`M_syn=500`, real GISP DEV resistome genotypes + K_tree, N=882)
- Raw FWER `0.538` (Wilson 95% `[0.4942, 0.5812]`); post-quarantine `0.0` (`[0.0, 0.0076]`); exact binomial SE at 0.05 = `0.0097`.

## 3. Toggle-off oracle-fails (pass iff toggled FWER > 0.50)

| Oracle | FWER toggled | FWER safeguard on (same data) | Pass | Units |
|---|---:|---:|---|---|
| `oracle1_no_kinship` | 0.6857 | 0.1714 | `True` | 7 panels x 5 drugs (real M. tb DEV)  |
| `oracle2_iid_perm` | 0.2286 | 0.1714 | `False` | 7 panels x 5 drugs (real M. tb DEV)  |
| `oracle3_no_main_projection` | 1.0 | 0.0 | `True` | 100  |
| `oracle4_gaussian_mvn` | 0.97 | 0.0 | `True` | 100  |
| `oracle5_no_identifiability_gate` | 1.0 | 0.0 | `True` | 100 planted clade shift coincides exactly with the (1,1) cell |
