# Audit State & Debt Ledger — `WEFT-Epidemiology`

> **IMPLEMENTER MUST READ FIRST.** If `AUDIT_DEBT` is `RED`, **HALT immediately** — do not advance phases, write new engine code, or launch discovery sweeps until O.J.R. clears the active steers.

## Current Status
- **Track:** `weft-epidemiology` (`WEFT-Epidemiology`) — Class-B Sovereign-Math Track (`docs/META_PLAN.md` §2)
- **Current Checkpoint:** `Pass 0` — **HALT reached (Seed Repo Initialized 2026-12-02).** Zero `CP0` code or dataset downloads executed. `docs/audit/HANDOFF_PASS0.md` written; awaiting named Pass-0 commit (O.J.R.) and Claude Fable Pass-0 audit before starting `CP0`.
- **AUDIT_DEBT:** `RED — HALT & REQUEST PASS-0 AUDIT` (`CP0` LOCKED until Pass 0 clears)
- **Last Audited Commit:** `—` *(Initial seed commit pending O.J.R.)*
- **Frozen Engine Reference:** `../WEFT` @ `587df09` (`WEFT v1.0.0`, strictly read-only; used in Stage 1 only as diagonal/uncorrelated weighted-ANOVA parity oracle)
- **Compute Target:** Local macOS (10 cores / 16 GB RAM; `<= 12T / 1h`, `< 12 GB` RAM, `< 15 GB` scratch ceiling; escalate bigger jobs to AWS EC2 spot)
- **VAULT_FINAL Status:** `SEALED` *(Must remain strictly untouched until `CP3` is signed off!)*

## Quantitative Debt Counters (Reset to 0 Only After Named Audit Clears)
| Trigger | Current | Hard Cap (`RED` Halt) | Notes |
|---|---:|---:|---|
| New statistical estimators / modes since last audit | `0` | `2` | **Pre-`CP0` O.J.R. Exception Request:** As a Class-B Sovereign-Math track (`docs/META_PLAN.md` §2), Stage 1 implements exactly **2 core estimators** (`LMM-Residual WEFT` [Tobit/Logistic-LMM + `K_LRO` + per-shape Cholesky + HC3/wild max-$T$] and `Phylo-Origin-WEFT` [sister-clade $\Delta\log_2\text{MIC}$ contrasts]) plus 2 Gate-4 incumbent baselines (Gaussian LMM, HC3 LMM) and `CP0` real-genome null/oracle driver. Requesting explicit O.J.R. Pass-0 clarification on whether Gate-4 incumbent comparators & `CP0` diagnostics are exempt from the `2`-estimator / `500`-LOC caps (mirroring `weft-microbe` Steer 3). |
| Core statistical / evaluation LOC added since last audit | `0` | `500` | Zero Python/Rust code written yet; `pilot/` contains `.gitkeep` only |
| Distinct real-data discovery / benchmark tables since last audit | `0` | `3` | Zero real data inspected or downloaded yet |
| Unresolved `[BLOCKING]` / `[WORDING]` steers | `0` | `1` | Awaiting Pass-0 audit |
| Unaudited claim upgrades in `ROADMAP.md` | `0` | `1` | All hypotheses explicitly marked `Untested Pre-CP1`; all datasets marked `[agent-web] Unverified Pre-CP0` |

## Checkpoint Progress
| Checkpoint | Gate | Status | Audited Commit | Handoff Doc |
|---|---|---|---|---|
| **`Pass 0`** | Pre-`CP0` planning, mathematical spec, scope & split-design audit | `HALT — AUDIT REQUESTED` (commit pending) | — | `docs/audit/HANDOFF_PASS0.md` |
| **`CP0`** | Live data verification (`< 15 GB`), `WEFT v1.0.0` diagonal parity, atomic clade-blocked 3-way splits, `MDE_80%` abort rules & Gate 1 real-genome null + 5 oracle-fails | `LOCKED (needs Pass 0)` | — | — |
| **`CP1`** | 48-hour Zero-Rust real-data kill-gate smoke verdict (Gates 2, 3 & existential Gate 4) | `LOCKED (needs CP0)` | — | — |
| **`CP2`** | Stage-2 `weft-epi` Rust build (survivors only), `< 1e-8` parity, sibling-mode consistency & multi-screen nulls | `LOCKED (needs CP1)` | — | — |
| **`CP3`** | Full `DEV`/`VAL_DEV` discovery, clinical AMR predictor audits, comparators & power certificates (`df_int`, `eff_clades`, `MDE_80%`, `cell_ceil_frac`) | `LOCKED (needs CP2)` | — | — |
| **`CP4`** | Single-shot `VAULT_FINAL` confirmation + Sense Audit + Methods equation-to-code check | `LOCKED (needs CP3)` | — | — |

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; the tag stands unless O.J.R. overrides it here or marks it `[WAIVED — O.J.R.]`. Steers stay `OPEN` until verified closed by Claude Fable.)*

| Steer # | Pass | Triage Tag | Summary | Builder Status | Audit Status | Verified Commit |
|---:|---:|---|---|---|---|---|
| — | 0 | — | *(No steers logged yet — awaiting Pass 0)* | — | — | — |
