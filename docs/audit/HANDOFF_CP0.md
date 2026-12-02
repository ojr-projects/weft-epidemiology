# Audit Handoff Packet — `CP0` — `WEFT-Epidemiology`

## 1. Commit, Author & Halt Status
- **Commit to audit:** the `CP0` commit on `main` directly on top of `7cd837d` (the first commit containing `pilot/`, `results/`, `splits/*.tsv`). Not pushed; O.J.R. pushes after review.
- **Builder:** Claude, acting as stand-in implementer at O.J.R.'s request, after Gemini Neon left `CP0` incomplete and uncommitted. All of Neon's `pilot/` scripts were reviewed. The split, MDE/abort, null-panel, baseline, LOC and registry code was rewritten or fixed (§3).
- **`AUDIT_DEBT = RED — HALT`.** The triggers are: the `CP0` checkpoint has been reached; non-exempt core LOC is `752 > 500`; there are `4 >= 3` real-data tables; and Steers 13–14 await verification. No `CP1` statistic was computed. No control/discovery pair was tested by any incumbent or by Pillar 1.

## 2. Scripts → Artifacts (all numbers below are read from these files)
| Script | Artifact(s) |
|---|---|
| `pilot/cp0_verify_datasets.py`, `pilot/cp0_fetch_data.py` (Neon; unchanged) | `results/cp0_dataset_verification.{json,md}`, `results/cp0_fetch_manifest.json` |
| `pilot/cp0_verify_parity.py` (Neon; unchanged) | `results/cp0_parity_check.json` (`all_pass_1e_8: true`) |
| `pilot/cp0_mtb_genotypes.py` (new) | `data/cache/mtb_snp_calls.npz` (gitignored; genotypes only) |
| `pilot/cp0_splits_and_power.py` (rewritten M. tb part) + `pilot/cp0_power_core.py` (new) | `splits/*_manifest.tsv`, `splits/SHA256SUMS.txt`, `data/cache/{ngon_dev,mtb_dev_core,mtb_dev_neutral_panels,mtb_dev_resistome}.npz`, `results/cp0_splits_and_power.{json,md}` |
| `pilot/cp0_null_panel.py` (rewritten) | `results/cp0_null_panel.{json,md}` |
| `pilot/cp0_baselines.py` (added `main()`) | `results/cp0_baselines.{json,md}` |
| `pilot/cp0_write_registry.py` | registry block in `splits/SPLIT_PROTOCOL.md` |
| `pilot/cp0_loc_count.py` (rewritten counter; covers all files) | `results/cp0_loc_count.json` |

## 3. M. tb Split Fix (root cause of Neon's empty DEV)
- **Bug:** Neon's code took ≤2,500 synonymous SNPs, applied an invented "≤5 subset SNPs ≈ 50 genome SNPs" threshold, and **deleted** every DEV isolate close to VAL_DEV. This emptied DEV and contradicts `SPLIT_PROTOCOL.md`. It also ignored the vault. A second latent bug: `MUTATIONS.csv` has no `GENOME_INDEX` for CDS rows, so the old syn-SNP keys were mostly dropped.
- **Fix:** distances now come from `VARIANTS.csv.gz` (all 12,494 phenotyped isolates at the 12 split sites, vault genotypes included and no phenotypes read). The distance uses every filter-pass, non-het, non-null SNP outside PE/PPE: 406,710 positions, a median of 804 alt calls per isolate. Missing calls are not counted, and different alt bases at one position count as equal (conservative: this merges more). The exact dense pairwise distance took 18 s, with no approximation.
- **Components:** single linkage over all pairs ≤50 SNPs. Each straddling component goes wholly to the split holding the majority of its isolates; ties go VAULT > VAL_DEV > DEV. The rule is MIC-blind and was stated in code before it ran.
  - 5,681 components; the largest has 324 isolates (2.6%). 109 components straddle splits, and 421 isolates moved. After assignment, zero cross-split pairs are ≤50 SNPs.
  - Realized DEV/VAL_DEV/VAULT_FINAL = **0.5051 / 0.1941 / 0.3008** (6,311 / 2,425 / 3,758), against the 0.50/0.20/0.30 target. The split did not collapse.
- **Consequence:** moved isolates mean the splits no longer have strictly zero shared sites. The protocol's "zero shared sites" and "atomic ≤50-SNP cluster" rules conflict whenever a cluster crosses sites, and I followed the cluster rule. A `MOVED_BY_COMPONENT` column marks these isolates in the manifests.

## 4. CP0 Power / Abort Verdicts (DEV; `results/cp0_splits_and_power.md`)
| Arm | Verdict | Binding reasons |
|---|---|---|
| M. tb `Rv0678×mmpL5` BDQ / CFZ (ME) | **ABORT / ABORT** | eff_clades 0.48 / 0.49; nonbase floor 0.95 / 1.00; MDE_dil 1.97 / 1.62 |
| M. tb `eis` prom×LoF KAN (ME) | **ABORT** | n_11 = 2; floor 1.00; MDE_dil 10.3 |
| M. tb `embB×embA/ubiA` EMB | **CONTINUE** | — |
| M. tb `inhA×katG` INH | **CONTINUE** | — |
| M. tb `gyrA QRDR×gyrB` LEV | **CONTINUE** | — (after the encoding fix in §7c) |
| M. tb `rpoB×rpoC` RIF (neg. control) | **ABORT** | cell_ceil_frac(1,1) = 0.951 |
| GISP `porB×mtrR` CRO / CFX | **ABORT / ABORT** | MDE_dR2 0.0199 / 0.0154 (CFX also MDE_dil 1.62) |
| GISP `penA×mtrR` CRO, `pbp2×porB` CRO | **ABORT / ABORT** | eff_clades 2.05 / 2.24 (+MDE) |
| GISP `gyrA×parC` CIP | **ABORT** | beta1 = 0 (n_01 = 0) |
| GISP `mtrp×mtrD` AZI (Gate-2 empty cell) | **UNIDENTIFIABLE_EMPTY_CELL** | n_10 = 0, as Gate 2 expects |

- **Abort code now matches the pre-registration verbatim.** The ME rule is now `MDE_80%_ME > 0.010`. Neon's code had tested `max_possible_me_drop < 0.010`.
- **`MDE_80%_dilutions`** is now `(z_{Bonf} + z_{0.8}) ×` the exact GLS interaction SE under the fitted Tobit working covariance (`cp0_power_core.py`). It replaces Neon's `sqrt(2/eff_clades)` heuristic.
- **Every N. gonorrhoeae arm aborts, and both primary M. tb masking controls abort.** Gate 3 (CP1) requires ≥1 primary masking control that survives CP0. None does, so Gate 3 as written cannot be met by M. tb Pillar 1A. This is flagged, not resolved.

## 5. Gate 1 (`results/cp0_null_panel.md`) — **`FAIL`**
- **Real-panel clause NOT EVALUABLE:** the pre-registered constraints are synonymous, non-PE/PPE, >100 kb from all WHO AMR genes (this excludes 80.2% of the genome) and MAF-matched. Under them only **457 SNPs → 7 disjoint L=64 panels** exist, against 100 required. The sensitivity table in the JSON shows P=100 is infeasible even with no distance exclusion (4,296 SNPs). No substitute rule was invented.
  - Diagnostic on the 7 panels × 5 drugs: raw FWER 0.171 (CI 0.057–0.286); post-quarantine 0.029.
- **Synthetic `M_syn = 500`:** run on real GISP DEV resistome genotypes + K_tree. Raw `α_syn` = **0.538** (Wilson 0.494–0.581), which is greater than 0.065, so the pre-registered FAIL clause fires. Post-quarantine it is 0.000, but that is because the certificates quarantine those pairs, not because the test is calibrated.
- **Oracles** (toggled FWER vs safeguard-on on the same data): `--no-kinship` 0.686 vs 0.171 (pass); **`--iid-perm` 0.229 (DID NOT INFLATE → fail)**; `--no-main-projection` 1.00 vs 0.00; `--gaussian-mvn` 0.97 vs 0.00; `--no-identifiability-gate` 1.00 vs 0.00.
- **Oracle caveat:** in oracle 5 the planted clade shift coincides exactly with the (1,1) cell, so it tests the quarantine rather than calibration.
- **Incumbents (`results/cp0_baselines.md`):** CP0 sanity only. The same 7 real panels × 5 drugs give Gaussian 0.086 and HC3 **0.571**. The same 500 synthetic replicates give Gaussian 0.876 and HC3 0.686. The oracle-4 ceiling data gives Gaussian 0.98 and HC3 0.87. All incumbents also fail the synthetic scenario, which supports §7b's reading that the scenario carries genotype-dependent variance structure.

## 6. Steers 13–14 Closure Pointers
- **Steer 13:** the definitions of `cell_ceil_frac(c)` and `c_primary` are in `docs/BLUEPRINT.md` §2.A.5 item 4. They are implemented by `compute_censoring_certs(primary_cell=...)` (`pilot/weft_epi_core.py`) and reported per arm as `cell_ceil_frac_primary` in `results/cp0_splits_and_power.json`.
- **Steer 14:** `AUDIT_STATE.md` counters, rows and steer table are updated in this commit (audit status stays `OPEN` pending Fable).

## 7. Judgment Calls, Deviations & Open Issues (for Fable)
- **a. Gate-1 primary metric:** I pre-stated raw max-T FWER as the primary metric (code docstring, written before the run), with post-quarantine as secondary. The pre-registration does not say which. The choice decides the synthetic clause: raw FAIL vs post-quarantine PASS.
- **b. Calibration discrepancy (single-bug candidate?):** with the safeguard on, oracle-4 data (intercept-only null) gives 0.00, but the synthetic arm (null conditioned on the planted additive loci) gives 0.538. The genotype-dependent noise SD makes the scenario include variance-epistasis, so the Tobit-null baseline specification is a candidate cause `[inference]`. It was not debugged; that is engine work beyond CP0.
- **c. Encoding bug fixes (genotype-only, MIC-blind; made after seeing CP0 genotype frequencies, which is disclosed):**
  - GISP `porB_mut` coded wild-type G120/A121 as mutant and missed G120K. Fixed to "any non-WT residue".
  - M. tb `gyrA_qrdr` was any NS (AF 0.9986, lineage markers). Fixed to codons 88–94 `[inference: QRDR bounds]`.
  - The GISP Gate-2 arm used a sequence-based mosaic `mtrD` call, but 28 of 29 mosaic-mtrp isolates lack an `mtrD` sequence and were silently coded WT. It now uses `Mosaic_Mtr_BAPS != 11`. That reproduces Wadsworth's n_10 = 0 / n_11 = 29 (n = 1,100), but gives 244 mosaic `mtrD` vs the claimed 109.
  - The remaining resistome encodings are Neon's ad-hoc gene-level calls, not a frozen WHO-catalogue variant list (AGENTS §2.7c).
- **d. `eff_clades` scale:** the standardized GRM `K_LRO` has diagonal 0.12–5.98, so `n_eff` can fall below 1 (Rv0678: 0.48). BLUEPRINT's "∈ [1, |I_c|]" property assumes unit diagonal. A unit-diagonal diagnostic is reported alongside; it changes no verdict.
- **e. `MDE_80%_ME` is near-vacuous:** McNemar k_min = 8 among N_S ≈ 5,000 gives ≈0.002. Meanwhile the attainable (1,1)-cell ME drop is ≈0.005 < 0.01, so Gate 3's ≥1.0% ME criterion is unreachable for the Rv0678 arms. This is reported as a diagnostic only.
- **f. GISP split:** DEV/VAL_DEV = 882/218 = 0.80/0.20 against the 0.70/0.30 target. Neon's BAPS sets are kept and the ratio was not re-tuned. The ≥20-SNP DEV/VAL buffer and the vault dedup are **unverified**, because GISP pairwise SNP distances are not available locally.
- **g. Panel/K_LRO choices:** the panel MAF floor of 0.004 is inherited from Neon and is not pre-registered (it is moot, since infeasibility holds at every floor). Clade-matching of panels is not implemented. `K_LRO` = 4,631 DEV SNPs (AF ≥ 1%), excluding PE/PPE, ±5 kb of WHO genes and all panel SNPs. Gate-1 nulls use an intercept-only Tobit baseline.
- **h. Parity provenance — circumstantially established, not cryptographically:**
  - `weft.d` lists 9 sources, all under `../WEFT/rust/src/`, unchanged vs `587df09`.
  - The binary (sha256 `564f5de4…`, built 10:58) post-dates the clone at `587df09` (09:59), and `--help` carries the post-v1.0.0 about-string.
  - There is no recorded build command and no embedded hash.
  - **`587df09` is NOT the `v1.0.0` tag** (`git describe` = `v1.0.0-18-g587df09`). The rust diff since the tag is doc/about text only.
- **i. Compute:** every job stayed within 8T/1h (Gate 1 run ≈10 min; splits ≈5 min). BLAS sometimes showed >8 threads of CPU% from Python overhead. No AWS escalation was needed. The Gate-1 expansion to P=200 was not applicable.
- **j. LOC:** `cp0_verify_parity.py` is counted as non-exempt (it is not the exempted null driver). `cp0_splits_and_power.py` (541 LOC, I/O driver incl. `evaluate_arm` orchestration) is counted as I/O; the auditor may reclassify it. Either way the 500 cap is exceeded.

## 8. Copy-Paste Prompt for Claude Fable (CP0 Audit)
```text
Read CLAUDE.md, AUDIT_STATE.md, docs/audit/HANDOFF_CP0.md, ROADMAP.md, docs/BLUEPRINT.md, splits/SPLIT_PROTOCOL.md,
all pilot/*.py and results/cp0_*.{json,md} at the CP0 commit on main (parent 7cd837d). Verify Steers 13-14, audit
CP0 (split fix, abort code vs pre-registration, Gate 1 FAIL / not-evaluable panels, oracles, open issues §7),
and append the CP0 pass to docs/audit/AUDIT_LOG.md.
```
