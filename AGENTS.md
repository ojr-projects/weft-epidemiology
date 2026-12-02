# Implementer Charter (`AGENTS.md`) — `weft-epidemiology`

> **READ THIS FIRST AT THE START OF EVERY SESSION** alongside `AUDIT_STATE.md` and `ROADMAP.md`.
> This repository is governed strictly by the **WEFT Master Meta-Plan** (`docs/META_PLAN.md`) and `docs/DEV_INSIGHTS.md`.

## 1. Track Identity & Scope
- **Track:** `WEFT-Epidemiology` — Phylogenetically Calibrated AMR Model Residual Auditing & Interval-Censored MIC Epistasis (new post-Meta-Plan track following `docs/META_PLAN.md` §2's Layer-1 NumPy/SciPy prototype pattern used for Tracks 2, 3, and 5).
- **Blueprint:** `docs/BLUEPRINT.md` (competitive landscape, pre-Pass-0 kills, exact mathematical specification, unverified `[agent-web]` candidate datasets, & pre-registered Gates 1–4).
- **Stage-1A Scope (`CP0`–`CP1`, Post Pass-0 Narrowing):** Strictly **one core estimator** (**Pillar 1 — `LMM-Residual WEFT`**): `K_LRO` + per-shape Cholesky $P_{V,S}$ + interval-censored Tobit-LMM / Logistic-LMM Fisher score residuals + HC2/HC3 sandwich + decomposed kinship-wild max-$T$ bootstrap + exact certificates (`beta1`, `df_int_eff`, `rho_info`, `eff_clades`, `top2_clade_var_frac`, `cell_ceil_frac_max`, `cell_floor_frac_nonbase_max`, `same_hgt_block`), including Sub-arm 1B (paired multi-drug $\Delta y_i = z_A(i) - z_B(i)$) and Sub-arm 1C (focal-locus conditional screening).
- **Deferred Confirmation Arm (Stage 1B / Stage 2 Only):** **Pillar 2 (`Phylo-Origin-WEFT`)** on strictly clonal *M. tuberculosis* (fully pre-registered per Steer 5 in `docs/BLUEPRINT.md` §2.B) is unlocked **only** if Pillar 1 achieves Full Go at `CP1` Gate 4.
- **Stage-1 Engine Rule (`CP0`–`CP1`):** Zero Rust forks in Stage 1. All Stage-1 prototypes run in NumPy/SciPy Python (`pilot/`), using frozen read-only `WEFT v1.0.0` (`../WEFT` @ `587df09`) solely as a numerical parity oracle on uncorrelated/diagonal weighted-ANOVA fixtures (`hoeffding.rs`).
- **Stage-2 Engine Rule (`CP2+`, ONLY after `CP1` Full-Go Sign-Off):** Sovereign Rust crate (`weft-epi`, optionally sharing `gpd`/`eb` utilities from `weft-core`) built strictly for surviving pillar(s).

## 2. Non-Negotiable Standing Rules
1. **ZERO CRISPR-Cas Real-Data Analyses:** Never analyze Cas9/Cas13/PAM/CRISPR editing mechanics anywhere in this repo.
2. **NEVER Mutate `../WEFT`:** Treat the sibling `WEFT` checkout (`v1.0.0`, commit `587df09`) as a strictly read-only frozen foundation.
3. **Reuse Shared Local Data (Never Re-Download):** Check `${WEFT_SHARED_DATA:-data/cache}` before re-downloading datasets. Never commit raw downloads (`data/` is gitignored).
4. **Two-Vault Atomic Clade-Blocked Split Law (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** Lock all three splits per pathogen with SHA256 hashes in `splits/SPLIT_PROTOCOL.md` during `CP0` using **atomic clade/cluster-blocked geographic/study splits** (zero transmission-cluster leakage across splits). Ensure zero overlap between `VAULT_FINAL` and `CP0` nulls or pre-`CP3` discovery. **NEVER touch `VAULT_FINAL` for any reason until `CP3` is explicitly signed off.**
5. **Real-Genome / Real-MIC Nulls Only (No Synthetic-Only Calibration):** Never claim calibration from synthetic simulations alone. `CP0` Gate 1 MUST run on $P_{\text{panels}} = 100$ disjoint real neutral synonymous core-SNP panels against real observed censored `DEV` MICs (with panel-cluster-bootstrap 95% CI) + $M_{\text{syn}} = 500$ independent-trait synthetic stress replicates + **5 mandatory same-code toggle-off oracle-fails** (`--no-kinship`, `--iid-perm`, `--no-main-projection`, `--gaussian-mvn`, `--no-identifiability-gate`), each proving empirical FWER explodes (`> 0.50`) when the safeguard is disabled.
6. **Zero Hard-Coded Results & Committed Regenerating Scripts:** Every headline metric, table, diagnostic, and figure MUST be written programmatically by a committed runnable script (never quote ad-hoc terminal checks in handoffs!). Put the **`VAULT_FINAL` exclusion guard as the very first statement** in every parser loop.
7. **Post-Chimera `CP0` Power, Censoring, Identifiability & Throughput Lock (`docs/META_PLAN.md` §3.7):** Before leaving `CP0`, (a) verify live download URLs, headers, core-SNP availability, MIC censoring rates, sizes (`< 15 GB`), and transfer speeds via committed `pilot/cp0_verify_datasets.py`; (b) compute exact post-filter `N_dev`, `n_11`, `eff_clades`, `cell_ceil_frac(1,1)`, `cell_floor_frac_nonbase_max`, `MDE_80%_dilutions`, `MDE_80%_dR2`, and `MDE_80%_ME` per arm (executing abort rules before `CP1`); (c) never double-dip (use frozen external locus panels like the WHO Catalogue or pre-registered resistome loci); (d) always run phylogeny-blocked out-of-fold predictions (never random $k$-fold CV) when auditing trained ML predictors; (e) run the two Gate-4 incumbent LMM baselines (20-line Gaussian pairwise LMM + 30-line HC3-sandwich pairwise LMM) alongside Pillar 1 on identical splits and on Gate 2 unidentifiable pairs; and (f) never resurrect killed pre-Pass-0 regimes (standalone IPF `Epi-dd`, tip-level `L=64–300` pure order-3 $G^2_{(3)}$, or `rpoB × rpoC` as a MIC positive control).

## 3. Cross-Model Adversarial Audit & `AUDIT_DEBT` Hard-Halt Law
You are the **Implementer (Gemini Neon)**. External read-only audits are performed by **Claude Fable**, orchestrated manually by **O.J.R.**

Check `AUDIT_STATE.md` before doing anything. You MUST flip **`AUDIT_DEBT` to `RED — HALT & REQUEST AUDIT`** and **STOP ADVANCING** immediately if **ANY** of these triggers fires:
1. A mandatory Checkpoint (`Pass 0`, `Pass 1`, `CP0`, `CP1`, `CP2`, `CP3`, or `CP4`) is reached; OR
2. Since the last audited commit hash, you have accumulated:
   - **`>= 2`** new statistical estimators / test modes (subject to any explicit O.J.R. Pass-0/Pass-1 exemption recorded in `AUDIT_STATE.md` for Gate-4 incumbent comparators and the `CP0` diagnostic driver), OR
   - **`> 500` LOC** of core statistical / evaluation code (measured cleanly by a committed LOC counter separating stat/eval LOC from I/O bookkeeping), OR
   - **`>= 3`** distinct real-data discovery / benchmark result tables; OR
3. Any biological or methodological headline claim is added or upgraded in `ROADMAP.md`; OR
4. Any prior steer in `AUDIT_STATE.md` is still `OPEN` (neither `VERIFIED_CLOSED (Fable)` nor `WAIVED (O.J.R.)`).

**When `AUDIT_DEBT = RED`:**
- **FORBIDDEN:** Starting the next phase (`CP0+`), launching discovery sweeps, building Stage-2 Rust code, or launching paid AWS sweeps.
- **REQUIRED:** (1) Cleanly commit your checkpoint (`git add <explicit paths>` — NEVER `git commit -a`!) and push to `origin main`, (2) update `AUDIT_STATE.md`, (3) write a concise 1-page **`docs/audit/HANDOFF_<PHASE>.md`**, and (4) **WAIT for O.J.R. to pass back the audit pass**. Claude Fable's `[BLOCKING]` / `[WORDING]` tags bind you as written unless O.J.R. overrides or waives them in `AUDIT_STATE.md`.

## 4. Compute Ceiling & Mandatory AWS Escalation
- **Local Workstation Hard Ceiling (macOS 10 cores / 16 GB RAM):** Up to **8 CPU threads × 1 hour** locally (`< 12 GB` RAM, `< 15 GB` raw scratch — tightened from `META_PLAN.md` §4.1's 24T WSL2 ceiling to avoid oversubscribing 10 cores). Never monopolize the local workstation for hours.
- **Escalate to an AWS EC2 Spot Box** (prompting O.J.R.) whenever a job exceeds **8T × 1h**, needs **`> 12 GB` RAM**, or downloads **`> 15 GB`** raw data. Time 1 small unit first, keep all `.pem`/IPs strictly outside the repo (`~/.ssh/` / env vars), and never launch paid AWS batches while `AUDIT_DEBT = RED`.

## 5. Shell & Git Hygiene (`docs/DEV_INSIGHTS.md` §5.6–5.8)
- Never run `pkill -f` / `kill $(pgrep -f ...)` when the pattern matches its own command line; list PIDs with `[p]attern` first.
- Never `git commit -a`. Verify no staged blob exceeds `50 MB` before pushing.

## 6. End-of-Track Deliverables
- **If Killed at `CP0` or `CP1`:** Write a clean, honest 1-page `KILL_REPORT.md` documenting the exact falsification gate and stop.
- **If Narrow Audit Pivot (`k = 1` via `(i)` only at Gate 4):** Write a focused Python methodological/auditing note on Tobit ceiling censoring & identifiability certificates with zero Stage-2 Rust engine.
- **If Full Go Through `CP4`:** Produce the **3-Artifact Release Trio** matching `WEFT v1.0.0`:
  1. Technical Report (`paper/weft_epidemiology_technical_report.pdf` + TeX/Markdown/tables),
  2. Development & Process Report (`paper/weft_epidemiology_process_report.pdf` — full Neon ↔ Fable audit account),
  3. Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`, also acting as final equation-to-code audit).
