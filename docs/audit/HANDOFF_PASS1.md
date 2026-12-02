# Audit Handoff Packet — `Pass 1` (Pre-`CP0` Steer Verification) — `WEFT-Epidemiology`

## 1. Commit & Scope
- **Repository:** `weft-epidemiology` (`../WEFT` @ `587df09` strictly read-only)
- **Pass-0 Anchor Commit:** `4301018` (exact tree audited in Pass 0, pushed to `origin/main`)
- **Pass-1 Target Commit:** `HEAD` on `main` (pushed to `origin/main` directly on top of `4301018`)
- **Files Modified Since `4301018` (Planning & Governance Only — Zero Code / Zero Data Downloaded):**
  - `README.md`, `ROADMAP.md`, `AUDIT_STATE.md`, `AGENTS.md`, `CLAUDE.md`
  - `docs/BLUEPRINT.md`, `splits/SPLIT_PROTOCOL.md`
  - `docs/audit/HANDOFF_PASS0.md`, `docs/audit/HANDOFF_PASS1.md` (new)
- **Explicitly Untouched Since `4301018`:** `docs/audit/AUDIT_LOG.md` (auditor-owned), `docs/PRE_PASS0_REVIEWS.md`, `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`, `.gitignore`, `LICENSE`, `pilot/` (`.gitkeep` only), `results/` (`.gitkeep` only), `../WEFT`.

## 2. Steer-by-Steer Resolution Map (All 12 Pass-0 Steers + Note)
- **Steer 1 `[BLOCKING]`:** Committed & pushed exact Pass-0 snapshot @ `4301018` by explicit paths; recorded `4301018` in `AUDIT_STATE.md` and `docs/audit/HANDOFF_PASS0.md`; committed & pushed Pass-1 fixes cleanly on top.
- **Steer 2 `[BLOCKING]`:** Gate 2 now emits full per-criterion attribution (`BLUEPRINT.md` §5, `ROADMAP.md` `CP1`.1), pre-registers exact sub-arm criteria (`beta1==0 & df_int_eff==0` for `mtrp×mtrD`; `eff_clades<3.0 OR top2_clade_var_frac>0.85` with `beta1>=1` for BAPS-locked pairs), excludes `same_hgt_block` from Gate-2 credit entirely, and runs both Gate-4 incumbent LMMs on the exact same unidentifiable pairs.
- **Steer 3 `[BLOCKING]`:** Split `df_int` into `beta1` (unweighted cycle rank) and `df_int_eff` (weighted projected rank of $\tilde Z_{S,\perp}^{(W)}$ under $w_{\min}=10^{-4}$ with $\tau=0.10$ relative to uncensored norm $\sigma_1(\tilde Z_{S,\perp}^{(W=I)})$, plus $\rho_{\text{info}}$ and Gate-2 sensitivity across $\tau \in \{0.05, 0.10, 0.20\}$; `BLUEPRINT.md` §2.A.4).
- **Steer 4 `[BLOCKING]`:** Pre-registered censoring quarantine (`cell_ceil_frac_max >= 0.50` or `cell_floor_frac_nonbase_max >= 0.90`), `CP0` aborts (`cell_ceil_frac(1,1) >= 0.80` or `cell_floor_frac_nonbase_max >= 0.90`), and measurable Gate 4(i) ceiling-stratum FWER margin (`Pillar 1 <= 0.065` vs `HC3 >= 0.20`; `BLUEPRINT.md` §2.A.5 & §5, `SPLIT_PROTOCOL.md`).
- **Steer 5 `[BLOCKING]` & Steer 10 `[WORDING]`:** Adopted Steer 10's cleaner path — **deferred Pillar 2 (`Phylo-Origin-WEFT`) to Stage 1B / Stage 2** strictly gated on Pillar 1 achieving Full Go at Gate 4, leaving Stage 1A with **1 core estimator (`LMM-Residual WEFT`)** — AND fully pre-registered Pillar 2's `CP0`-equivalent aborts (`M_{g_0} >= 32`, `min_origins_per_stratum >= 2`), deterministic 3-tier stratification fallback, and Empirical-Bayes variance floor ($\nu_0=4, \hat\sigma^2_{\text{assay}}=0.25$) in `BLUEPRINT.md` §2.B. Dropped invented "Class-B Sovereign-Math Track" citation; accurately cited `META_PLAN.md` §2 Layer-1 NumPy/SciPy precedent and narrowed the O.J.R. exemption request strictly to the two Gate-4 comparators and the `CP0` null/oracle diagnostic driver.
- **Steer 6 `[BLOCKING]`:** Wrote exhaustive 8-cell Gate-4 partition (`(a) ∈ {PASS, FAIL} × k ∈ {0, 1, 2, 3}`, explicitly distinguishing `k=1` via `(i)` only [Narrow Zero-Rust Audit Note Pivot] vs. `k=1` via `(ii)`/`(iii)` only [Kill Standalone Engine]; `ROADMAP.md`, `BLUEPRINT.md` §5).
- **Steer 7 `[BLOCKING]`:** Added commensurate `CP0` aborts (`MDE_80%_dR2 > 0.015` for $\Delta R^2$ arms; `MDE_80%_ME > 0.010` for rare clinical masking arms; tightened `MDE_80%_dilutions > 1.5`) and tabulated assumed biological effect sizes + sources for all 5 primary controls (`BLUEPRINT.md` §5, `SPLIT_PROTOCOL.md`).
- **Steer 8 `[BLOCKING]`:** Defined Gate 1 unit of replication ($P_{\text{panels}}=100$ disjoint neutral panels), panel-cluster-bootstrap 95% CI, $M_{\text{syn}}=500$ independent-trait stress replicates, and exact pass / single-doubling-to-200 / fail rule (`BLUEPRINT.md` §5, `ROADMAP.md`, `SPLIT_PROTOCOL.md`).
- **Steer 9 `[BLOCKING]`:** Gave exact distinct formulas for `eff_clades` (ridge-regularized $\widetilde K_{cc}=K_{\text{LRO},cc}+10^{-3}I$, $\kappa>10^6$ warning, aggregated as $\min_{c \in \mathcal{C}_{\text{int}}(S)} n_{\text{eff}}(c)$) and `top2_clade_var_frac` ($\max(0, 1-T_S^{(-g_1,-g_2)}/T_S)$; `BLUEPRINT.md` §2.A.5).
- **Steer 11 `[WORDING]`:** Reconciled compute envelope across all docs to local 10-core macOS: `<= 8T / 1h`, `< 12 GB` RAM, `< 15 GB` raw scratch.
- **Steer 12 `[WORDING]`:** Added discriminativeness requirement on `rpoB × rpoC` ($\ge 1$ toggle-off oracle or Gate-4 incumbent must call it at `p_adj <= 0.05` while Pillar 1 stays null, else logged strictly as `UNINFORMATIVE` with zero Gate-4(iii) credit).
- **DOI Note:** Replaced local `../papers/` links in `README.md` with permanent DOIs.

## 3. O.J.R. Pass-0 Triage Decision (Recorded 2026-12-02)
**APPROVED BY O.J.R.:** The narrowed Stage-1A debt-cap exemption in `AUDIT_STATE.md` is granted — exempting **only** (i) the two Gate-4 incumbent comparators (20-line Gaussian LMM, 30-line HC3 LMM) and (ii) the `CP0` real-genome null/oracle diagnostic driver from the 2-estimator / 500-LOC caps (nothing else exempted; Pillar 2 remains deferred until Pillar 1 clears Gate 4).

## 4. Copy-Paste Prompt for Claude Fable (Pass 1 Verification)
```text
Read CLAUDE.md, AUDIT_STATE.md, docs/audit/HANDOFF_PASS1.md, docs/BLUEPRINT.md,
ROADMAP.md, and splits/SPLIT_PROTOCOL.md in weft-epidemiology at HEAD on main
(comparing against Pass-0 anchor 4301018). Verify closure of Pass-0 Steers 1–12
and append Pass 1 to docs/audit/AUDIT_LOG.md, stating whether CP0 is cleared to start.
```
