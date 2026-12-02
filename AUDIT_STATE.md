# Audit State & Debt Ledger — `WEFT-Epidemiology`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-epidemiology` (`WEFT-Epidemiology`) — New post-Meta-Plan track following `docs/META_PLAN.md` §2 Layer-1 NumPy/SciPy prototype pattern (Tracks 2/3/5 precedent).
- **Current Checkpoint:** **`CLOSED / ARCHIVED AT CP0` (2026-12-02).** `CP0` executed @ `bf54f82` (`docs/audit/HANDOFF_CP0.md`); **Gate 1 = `FAIL`** (synthetic raw `α_syn = 0.538 > 0.065`; `oracle2_iid_perm = 0.229 <= 0.50`; only `7` of `100` pre-registered neutral *M. tb* panels exist; diagnostic raw FWER `0.171` vs Gaussian LMM `0.086`) AND `CP0` abort rules eliminated `0/5` *N. gonorrhoeae* arms, *S. pneumoniae*, and `0/3` primary *M. tb* masking controls (rendering Gate 3 structurally unsatisfiable). Per O.J.R. decision, track closed cleanly via [`KILL_REPORT.md`](KILL_REPORT.md) with zero `CP1` discovery and zero Stage-2 Rust code.
- **AUDIT_DEBT:** **`ARCHIVED — TRACK CLOSED AT CP0`** *(no `CP1`–`CP4` work; `VAULT_FINAL` permanently sealed)*
- **Last Audited Commit:** `566f8de` *(Pass 1 verification — Steers 1–12 closed; O.J.R. exemption recorded @ `42c55d2`; `CP0` closed directly into `KILL_REPORT.md` @ `bf54f82` — 2026-12-02)*
- **Frozen Engine Reference:** `../WEFT` @ `587df09` (`WEFT v1.0.0`, strictly read-only; never forked)
- **Compute Target:** Local macOS (10 cores / 16 GB RAM)
- **VAULT_FINAL Status:** `SEALED — NEVER OPENED` *(Permanently unopened for this closed track; *M. tb* vault genotypes used only for MIC-blind `<=50`-SNP atomic component assignment)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) | Notes |
|---|---:|---:|---|
| New statistical estimators / modes since last audit | `1` | `2` | Pillar 1 (`LMM-Residual WEFT`, `pilot/weft_epi_core.py`). Exempt per O.J.R. (`42c55d2`): the two Gate-4 comparators (`pilot/cp0_baselines.py`) and the `CP0` null/oracle diagnostic driver (`pilot/cp0_null_panel.py`). |
| Core statistical / evaluation LOC added since last audit | **`752`** (**OVER CAP**) | `500` | `results/cp0_loc_count.json` (AST/tokenize count, all `pilot/*.py`): `weft_epi_core.py` 477 + `cp0_power_core.py` 157 + `cp0_verify_parity.py` 118 (parity harness counted conservatively, not exempt). Exempt 397; I/O/bookkeeping 1203 (incl. `cp0_splits_and_power.py` 541 — I/O driver; its stat logic was moved to `cp0_power_core.py`). |
| Distinct real-data discovery / benchmark tables since last audit | **`4`** (**OVER CAP**) | `3` | `CP0` diagnostic tables only (no discovery): `cp0_dataset_verification`, `cp0_splits_and_power`, `cp0_null_panel`, `cp0_baselines`. |
| Unresolved `[BLOCKING]` steers | `0` | `1` | All 9 `[BLOCKING]` steers (`Steers 1–9`) `VERIFIED_CLOSED (Fable)` @ `566f8de` |
| Unresolved `[WORDING]` ride-along steers | `2` (ride-along authorized; builder-closed, awaiting Fable) | `1` *(ride-along exempted by Fable Pass 1)* | Steers 13–14: closure pointers in `docs/audit/HANDOFF_CP0.md` §6 |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` | Zero claim upgrades |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pass 0`** | Pre-`CP0` planning, mathematical spec, scope & split-design audit | `AUDITED (12 steers)` | `4301018` | `docs/audit/HANDOFF_PASS0.md` |
| **`Pass 1`** | Verification of Steers 1–12 pre-registration fixes (O.J.R. exemption @ `42c55d2`) | **`AUDITED — CP0 AUTHORIZED`** | `566f8de` | `docs/audit/HANDOFF_PASS1.md` |
| **`CP0`** | Live data verification (`< 15 GB`), `WEFT v1.0.0` diagonal parity, atomic clade-blocked 3-way splits, `MDE_80%` abort rules & Gate 1 real-genome null + 5 oracle-fails | **`CLOSED AT CP0 (KILL)`** (Gate 1 `FAIL`; abort cascade) | `bf54f82` | `KILL_REPORT.md` |
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Pillar 1 only: Gates 2, 3 & exhaustive Gate 4) | `CANCELLED (closed at CP0)` | — | — |
| **`CP2`** | Stage-2 `weft-epi` Rust build (Full-Go survivors only), Pillar 2 `CP0`-equivalent power/null check, `< 1e-8` parity & multi-screen nulls | `CANCELLED (closed at CP0)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, clinical AMR predictor audits, Pillar 2 confirmation, comparators & power certificates | `CANCELLED (closed at CP0)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation-to-code check | `CANCELLED (closed at CP0)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Steers stay `OPEN` until verified closed by Claude Fable.)*

| Steer # | Pass | Triage Tag | Summary | Builder Status (2026-12-02) | Audit Status | Verified Commit |
|---:|---:|---|---|---|---|---|
| 1 | 0 | `[BLOCKING]` | No commit to audit (`HEAD` had only `.gitignore` & `LICENSE`) | Committed & pushed Pass-0 snapshot @ `4301018`; anchored in `AUDIT_STATE.md` & `HANDOFF_PASS0.md` | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 2 | 0 | `[BLOCKING]` | Gate 2 unidentifiable arm passed by `same_hgt_block` coordinate lookup | Per-criterion attribution; `same_hgt_block` zero Gate-2 credit; exact sub-arm criteria (`beta1>=1` on BAPS); both Gate-4 incumbents run on unidentifiable pairs | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 3 | 0 | `[BLOCKING]` | `df_int` had two inequivalent definitions diverging under Tobit working weights | Split into `beta1` and `df_int_eff` ($w_{\min}=10^{-4}, \tau=0.10$ normalized vs uncensored norm $\sigma_1(\tilde Z_{S,\perp}^{(W=I)})$, plus $\rho_{\text{info}}$ & Gate-2 $\tau\in\{0.05,0.10,0.20\}$) | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 4 | 0 | `[BLOCKING]` | Missing numeric thresholds for `cell_floor_frac`/`cell_ceil_frac` & Gate 4(i) | Pre-registered quarantine (`>=0.50` / `>=0.90`), `CP0` aborts (`>=0.80` / `>=0.90`), and Gate 4(i) ceiling-stratum FWER margin (`<=0.065` vs HC3 `>=0.20`) | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 5 | 0 | `[BLOCKING]` | Pillar 2 lacked `CP0` power/abort rules, had degenerate 16-stratum perm & explosive `w_e` | Deferred Pillar 2 to Stage 1B/Stage 2 behind Gate-4 Full Go AND locked full Pillar-2 rules (`M_{g_0}>=32`, 3-tier fallback, EB variance floor $\nu_0=4, \hat\sigma^2_{\text{assay}}=0.25$) | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 6 | 0 | `[BLOCKING]` | Gate 4 outcomes not an exhaustive partition (`k = 1` undefined) | Complete 8-cell `(a) × k` exhaustive partition table with explicit `k=1` subcase rules | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 7 | 0 | `[BLOCKING]` | `CP0` abort currency (`MDE_80%` dilutions) incommensurate with `CP1` (`ΔR²`/ME-VME) | Added `MDE_80%_dR2 > 0.015`, `MDE_80%_ME > 0.010`, tightened `MDE_80%_dilutions > 1.5`, tabulated assumed control effect sizes + sources | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 8 | 0 | `[BLOCKING]` | Gate 1 unit of replication & CI straddling rule undefined | Defined unit = disjoint neutral panel ($P_{\text{panels}}=100$); panel-cluster-bootstrap 95% CI + $M_{\text{syn}}=500$ independent-trait stress test + pass/expand-to-200/fail rule | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 9 | 0 | `[BLOCKING]` | `eff_clades` singular on clones; cell aggregation & `top2_clade_var_frac` formula missing | Distinct formulas: ridge $\widetilde K_{cc}=K_{\text{LRO},cc}+10^{-3}I$ aggregated as $\min_{c \in \mathcal{C}_{\text{int}}(S)} n_{\text{eff}}(c)$ vs $\max(0, 1-T_S^{(-g_1,-g_2)}/T_S)$ | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 10 | 0 | `[WORDING]` | "Class-B Sovereign-Math Track" citation absent from `META_PLAN.md` §2; narrow exception | Dropped Class-B citation; cited `META_PLAN.md` §2 Layer-1 Track 2/3/5 precedent accurately; narrowed O.J.R. exemption (`42c55d2`) strictly to Gate-4 comparators + `CP0` diagnostic driver | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 11 | 0 | `[WORDING]` | Compute envelope (`12T`) inherited from 24T WSL2 box, oversubscribing 10-core macOS | Reconciled ceiling across all docs to local macOS 10-core: `<= 8T / 1h`, `< 12 GB` RAM, `< 15 GB` raw scratch | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 12 | 0 | `[WORDING]` | `rpoB × rpoC` negative control lacked discriminativeness requirement | Required $\ge 1$ toggle-off oracle or Gate-4 incumbent to call `rpoB × rpoC` at `p_adj <= 0.05` while Pillar 1 stays null; else `UNINFORMATIVE` (zero Gate-4(iii) credit) | `VERIFIED_CLOSED (Fable)` | `566f8de` |
| 13 | 1 | `[WORDING]` | `cell_ceil_frac(1,1)` used in `CP0` abort rule without explicit general `cell_ceil_frac(c)` / multi-allelic definition | Added explicit `cell_ceil_frac(c)` and multi-allelic primary double-mutant cell $c_{\text{primary}}$ definition in `docs/BLUEPRINT.md` §2.A.5 item 4 (ride-along fix for `CP0` verification) **CP0 update:** Definition present in `docs/BLUEPRINT.md` §2.A.5 item 4 (`cell_ceil_frac(c)`, `c_primary`); implemented as `compute_censoring_certs(..., primary_cell=(1,1))` in `pilot/weft_epi_core.py` and evaluated per arm in `results/cp0_splits_and_power.json` (`cell_ceil_frac_primary`). Builder-closed at CP0. | `OPEN` *(builder-closed @ CP0; awaiting Fable verification — `HANDOFF_CP0.md` §6)* | — |
| 14 | 1 | `[WORDING]` | `AUDIT_STATE.md` steer counter & table needed Pass-1 closure update | Updated Steers 1–12 to `VERIFIED_CLOSED (Fable)` @ `566f8de`, added Steers 13–14, updated `Last Audited Commit` & `Pass 1` row, flipped `AUDIT_DEBT` to `GREEN — CP0 AUTHORIZED` **CP0 update:** Pass-1 closure bookkeeping present since `7cd837d`; CP0 updates (this commit) refresh counters/rows. Builder-closed at CP0. | `OPEN` *(builder-closed @ CP0; awaiting Fable verification — `HANDOFF_CP0.md` §6)* | — |
