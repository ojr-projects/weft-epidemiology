# Audit State & Debt Ledger — `WEFT-Epidemiology`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-epidemiology` (`WEFT-Epidemiology`) — New post-Meta-Plan track following `docs/META_PLAN.md` §2 Layer-1 NumPy/SciPy prototype pattern (Tracks 2/3/5 precedent).
- **Current Checkpoint:** `Pass 0` fixes applied — **HALTED FOR PASS-1 VERIFICATION (2026-12-02).** Pass 0 audited @ `4301018` (`docs/audit/AUDIT_LOG.md`: 9 `[BLOCKING]`, 3 `[WORDING]`). All 12 steers + DOI note have been fixed in planning documents (`docs/audit/HANDOFF_PASS1.md`); zero `CP0` code or dataset downloads executed yet.
- **AUDIT_DEBT:** `RED — HALT & REQUEST PASS-1 VERIFICATION` (`CP0` LOCKED until Steers 1–12 are verified closed by Fable / waived by O.J.R.)
- **Last Audited Commit:** `4301018` *(Pass 0 seed snapshot, pushed to `origin/main` — 2026-12-02)*
- **Frozen Engine Reference:** `../WEFT` @ `587df09` (`WEFT v1.0.0`, strictly read-only; used in Stage 1 solely as diagonal/uncorrelated weighted-ANOVA parity oracle)
- **Compute Target:** Local macOS (10 cores / 16 GB RAM; hard local ceiling **`<= 8T / 1h`**, `< 12 GB` RAM, `< 15 GB` raw scratch — tightened from `META_PLAN.md` §4.1's 24T WSL2 ceiling to avoid oversubscribing 10 cores; escalate bigger jobs to AWS EC2 spot)
- **VAULT_FINAL Status:** `SEALED` *(Must remain strictly untouched until `CP3` is signed off!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) | Notes |
|---|---:|---:|---|
| New statistical estimators / modes since last audit | `0` | `2` | **Narrowed Pass-0 O.J.R. Exception Request (Per Fable Steer 10):** Pillar 2 (`Phylo-Origin-WEFT`) is deferred to Stage 1B/Stage 2 (strictly gated on Pillar 1 clearing Gate 4), leaving Stage 1A with **1 core estimator (`LMM-Residual WEFT`)** — strictly inside the 2-estimator cap! Requesting explicit O.J.R. sign-off exempting **only** (i) the two Gate-4 incumbent comparators (20-line Gaussian LMM, 30-line HC3 LMM) and (ii) the `CP0` real-genome null/oracle diagnostic driver from the estimator/LOC caps. Zero Pillar-2 exemption requested. |
| Core statistical / evaluation LOC added since last audit | `0` | `500` | Zero Python/Rust code written yet; `pilot/` contains `.gitkeep` only |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` | Zero real data inspected or downloaded yet |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `12` | `1` | **Over cap (`RED`).** All 12 Pass-0 steers (Steers 1–9 `[BLOCKING]`, 10–12 `[WORDING]`) addressed in Pass-1 commit; awaiting Claude Fable verification (`OPEN` until verified closed). |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` | Pass-0 fixes strictly tightened/narrowed scope and pre-registration only |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pass 0`** | Pre-`CP0` planning, mathematical spec, scope & split-design audit | `AUDITED (12 steers)` | `4301018` | `docs/audit/HANDOFF_PASS0.md` |
| **`Pass 1`** | Verification of Steers 1–12 pre-registration fixes + narrowed O.J.R. comparator/diagnostic exemption | `HALT — AUDIT REQUESTED` | — | `docs/audit/HANDOFF_PASS1.md` |
| **`CP0`** | Live data verification (`< 15 GB`), `WEFT v1.0.0` diagonal parity, atomic clade-blocked 3-way splits, `MDE_80%` abort rules & Gate 1 real-genome null + 5 oracle-fails | `LOCKED (needs Pass 1)` | — | — |
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Pillar 1 only: Gates 2, 3 & exhaustive Gate 4) | `LOCKED (needs CP0)` | — | — |
| **`CP2`** | Stage-2 `weft-epi` Rust build (Full-Go survivors only), Pillar 2 `CP0`-equivalent power/null check, `< 1e-8` parity & multi-screen nulls | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, clinical AMR predictor audits, Pillar 2 confirmation, comparators & power certificates | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation-to-code check | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Steers stay `OPEN` until verified closed by Claude Fable.)*

| Steer # | Pass | Triage Tag | Summary | Builder Status (2026-12-02) | Audit Status | Verified Commit |
|---:|---:|---|---|---|---|---|
| 1 | 0 | `[BLOCKING]` | No commit to audit (`HEAD` had only `.gitignore` & `LICENSE`) | Committed & pushed exact Pass-0 snapshot @ `4301018` by explicit paths; recorded `4301018` in `AUDIT_STATE.md` & `HANDOFF_PASS0.md`; Pass-1 fixes committed & pushed cleanly on top | `OPEN` | — |
| 2 | 0 | `[BLOCKING]` | Gate 2 unidentifiable arm passed by `same_hgt_block` coordinate lookup | Per-criterion attribution required; `same_hgt_block` excluded from Gate-2 credit; exact per-sub-arm criteria (`beta1==0 & df_int_eff==0` for `mtrp×mtrD`; `eff_clades<3.0 OR top2>0.85` with `beta1>=1` for BAPS-locked); both Gate-4 incumbents run on unidentifiable pairs (`BLUEPRINT.md`, `ROADMAP.md`) | `OPEN` | — |
| 3 | 0 | `[BLOCKING]` | `df_int` had two inequivalent definitions diverging under Tobit working weights | Split into `beta1` (unweighted cycle rank) and `df_int_eff` (weighted projected rank with $w_{\min}=10^{-4}$, $\tau=0.10$ relative to uncensored norm $\sigma_1(\tilde Z_{S,\perp}^{(W=I)})$, plus $\rho_{\text{info}}$ & Gate-2 $\tau\in\{0.05,0.10,0.20\}$ sensitivity) (`BLUEPRINT.md`, `ROADMAP.md`) | `OPEN` | — |
| 4 | 0 | `[BLOCKING]` | Missing numeric thresholds for `cell_floor_frac`/`cell_ceil_frac` & Gate 4(i) | Pre-registered quarantine cutoffs (`cell_ceil_frac_max >= 0.50`, `cell_floor_frac_nonbase_max >= 0.90`), `CP0` aborts (`cell_ceil_frac(1,1) >= 0.80`, `cell_floor_frac_nonbase_max >= 0.90`), and Gate 4(i) ceiling-stratum FWER margin (`<=0.065` vs HC3 `>=0.20`) (`BLUEPRINT.md`, `ROADMAP.md`, `SPLIT_PROTOCOL.md`) | `OPEN` | — |
| 5 | 0 | `[BLOCKING]` | Pillar 2 lacked `CP0` power/abort rules, had degenerate 16-stratum perm & explosive `w_e` | Deferred Pillar 2 to Stage 1B/Stage 2 (gated on Pillar 1 Gate 4) AND pre-registered full Pillar-2 rules: `M_{g_0} >= 32`, `min_origins_per_stratum >= 2`, deterministic 3-tier stratification fallback, EB variance floor $\nu_0=4, \hat\sigma^2_{\text{assay}}=0.25$ (`BLUEPRINT.md`, `ROADMAP.md`, `SPLIT_PROTOCOL.md`) | `OPEN` | — |
| 6 | 0 | `[BLOCKING]` | Gate 4 outcomes not an exhaustive partition (`k = 1` undefined) | Wrote exhaustive 8-cell `(a) ∈ {PASS, FAIL} × k ∈ {0, 1, 2, 3}` decision table with explicit rules for both `k=1` subcases (`ROADMAP.md`, `BLUEPRINT.md`) | `OPEN` | — |
| 7 | 0 | `[BLOCKING]` | `CP0` abort currency (`MDE_80%` dilutions) incommensurate with `CP1` (`ΔR²`/ME-VME) | Added `MDE_80%_dR2 > 0.015` ($\Delta R^2$ arms), `MDE_80%_ME > 0.010` (masking ME/VME arms), tightened `MDE_80%_dilutions > 1.5`, and stated assumed control effect sizes + sources (`BLUEPRINT.md`, `ROADMAP.md`, `SPLIT_PROTOCOL.md`) | `OPEN` | — |
| 8 | 0 | `[BLOCKING]` | Gate 1 unit of replication & CI straddling rule undefined | Defined unit = disjoint neutral panel ($P_{\text{panels}}=100$); added panel-cluster-bootstrap 95% CI + $M_{\text{syn}}=500$ independent-trait stress test + explicit pass / single-expand-to-200 / fail rule (`BLUEPRINT.md`, `ROADMAP.md`, `SPLIT_PROTOCOL.md`) | `OPEN` | — |
| 9 | 0 | `[BLOCKING]` | `eff_clades` singular on clones; cell aggregation & `top2_clade_var_frac` formula missing | Specified distinct formulas: ridge $\widetilde K_{cc}=K_{\text{LRO},cc}+10^{-3}I$ ($\kappa$ check) aggregated as $\min_{c \in \mathcal{C}_{\text{int}}(S)} n_{\text{eff}}(c)$ for `eff_clades`, and $\max(0, 1-T_S^{(-g_1,-g_2)}/T_S)$ for `top2_clade_var_frac` (`BLUEPRINT.md`) | `OPEN` | — |
| 10 | 0 | `[WORDING]` | "Class-B Sovereign-Math Track" citation absent from `META_PLAN.md` §2; narrow exception | Dropped invented Class-B citation; cited `META_PLAN.md` §2 Layer-1 NumPy/SciPy precedent accurately; deferred Pillar 2 and narrowed O.J.R. exception strictly to Gate-4 comparators + `CP0` diagnostic driver (`README.md`, `ROADMAP.md`, `AUDIT_STATE.md`, `AGENTS.md`, `BLUEPRINT.md`) | `OPEN` | — |
| 11 | 0 | `[WORDING]` | Compute envelope (`12T`) inherited from 24T WSL2 box, oversubscribing 10-core macOS | Reconciled ceiling across all docs to local macOS 10-core: `<= 8T / 1h`, `< 12 GB` RAM, `< 15 GB` raw scratch (`README.md`, `ROADMAP.md`, `AUDIT_STATE.md`, `AGENTS.md`) | `OPEN` | — |
| 12 | 0 | `[WORDING]` | `rpoB × rpoC` negative control lacked discriminativeness requirement | Required $\ge 1$ toggle-off oracle (`--no-main-projection`/`--no-kinship`) or Gate-4 incumbent to call `rpoB × rpoC` at `p_adj <= 0.05` while Pillar 1 stays null; else logged strictly as `UNINFORMATIVE` (`BLUEPRINT.md`, `ROADMAP.md`) | `OPEN` | — |
