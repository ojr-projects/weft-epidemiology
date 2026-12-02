# Implementer Charter (`AGENTS.md`) — `weft-epidemiology`

> **READ THIS FIRST AT THE START OF EVERY SESSION** alongside `AUDIT_STATE.md` and `ROADMAP.md`.
> This repository is governed strictly by the **WEFT Master Meta-Plan** (`docs/META_PLAN.md`) and `docs/DEV_INSIGHTS.md`.

## 1. Track Identity & Scope
- **Track:** `WEFT-Epidemiology` — Phylogenetically Calibrated AMR Model Residual Auditing, Interval-Censored MIC Epistasis & Clonal Sister-Clade Contrasts (Class-B Sovereign-Math Track per `docs/META_PLAN.md` §2).
- **Blueprint:** `docs/BLUEPRINT.md` (competitive landscape, pre-Pass-0 kills, exact mathematical specification, unverified `[agent-web]` candidate datasets, & pre-registered Gates 1–4).
- **Stage-1 Scope (`CP0`–`CP1`):** Two tightly scoped pillars only:
  - **Pillar 1 (`LMM-Residual WEFT`):** `K_LRO` + per-shape Cholesky $P_{V,S}$ + interval-censored Tobit-LMM / Logistic-LMM Fisher score residuals + HC2/HC3 sandwich + decomposed kinship-wild max-$T$ bootstrap + identifiability/censoring certificates (`df_int`, `eff_clades`, `top2_clade_var_frac`, `cell_floor_frac`, `cell_ceil_frac`, `same_hgt_block`), including Sub-arm 1B (paired multi-drug $\Delta y_i = z_A(i) - z_B(i)$) and Sub-arm 1C (focal-locus conditional screening).
  - **Pillar 2 (`Phylo-Origin-WEFT`):** Non-overlapping independent-acquisition sister-clade continuous $\Delta\log_2(\text{MIC})$ epistasis contrasts, restricted strictly to clonal, zero-recombination *M. tuberculosis* (CRyPTIC) over the frozen external WHO Catalogue locus panel.
- **Stage-1 Engine Rule (`CP0`–`CP1`):** Zero Rust forks in Stage 1. All Stage-1 prototypes run in NumPy/SciPy Python (`pilot/`), using frozen read-only `WEFT v1.0.0` (`../WEFT` @ `587df09`) solely as a numerical parity oracle on uncorrelated/diagonal weighted-ANOVA fixtures (`hoeffding.rs`).
- **Stage-2 Engine Rule (`CP2+`, ONLY after `CP1` + Gate 4 clear):** Sovereign Rust crate (`weft-epi`, optionally sharing `gpd`/`eb` utilities from `weft-core`) built strictly for surviving pillar(s).

## 2. Non-Negotiable Standing Rules
1. **ZERO CRISPR-Cas Real-Data Analyses:** Never analyze Cas9/Cas13/PAM/CRISPR editing mechanics anywhere in this repo.
2. **NEVER Mutate `../WEFT`:** Treat the sibling `WEFT` checkout (`v1.0.0`, commit `587df09`) as a strictly read-only frozen foundation.
3. **Reuse Shared Local Data (Never Re-Download):** Check `${WEFT_SHARED_DATA:-data/cache}` before re-downloading datasets. Never commit raw downloads (`data/` is gitignored).
4. **Two-Vault Atomic Clade-Blocked Split Law (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** Lock all three splits per pathogen with SHA256 hashes in `splits/SPLIT_PROTOCOL.md` during `CP0` using **atomic clade/cluster-blocked geographic/study splits** (zero transmission-cluster leakage across splits). Ensure zero overlap between `VAULT_FINAL` and `CP0` nulls or pre-`CP3` discovery. **NEVER touch `VAULT_FINAL` for any reason until `CP3` is explicitly signed off.**
5. **Real-Genome / Real-MIC Nulls Only (No Synthetic-Only Calibration):** Never claim calibration from synthetic/Gaussian simulations alone. `CP0` Gate 1 MUST run on **real observed censored MICs vs. 50–100 disjoint real neutral synonymous core-SNP panels** plus **5 mandatory same-code toggle-off oracle-fails** (`--no-kinship`, `--iid-perm`, `--no-main-projection`, `--gaussian-mvn`, `--no-identifiability-gate`), each proving empirical FWER explodes (`> 0.50`) when the safeguard is disabled.
6. **Zero Hard-Coded Results & Committed Regenerating Scripts:** Every headline metric, table, diagnostic, and figure MUST be written programmatically by a committed runnable script (never quote ad-hoc terminal checks in handoffs!). Put the **`VAULT_FINAL` exclusion guard as the very first statement** in every parser loop.
7. **Post-Chimera `CP0` Power, Censoring, Identifiability & Throughput Lock (`docs/META_PLAN.md` §3.7):** Before leaving `CP0`, (a) verify live download URLs, headers, core-SNP availability, MIC censoring rates, sizes (`< 15 GB`), and transfer speeds via committed `pilot/cp0_verify_datasets.py`; (b) compute exact post-filter `N_dev`, double-mutant counts `n_11`, `eff_clades`, `cell_floor_frac`/`cell_ceil_frac`, and `MDE_80%` per arm (executing abort rules before `CP1`); (c) never double-dip (`DEV` cannot both nominate loci and test them without sample splitting — use frozen external panels like the WHO Catalogue or pre-registered resistome loci); (d) always run phylogeny-blocked out-of-fold predictions (never random $k$-fold CV) when auditing trained ML predictors; (e) run the two Gate-4 incumbent LMM baselines (20-line Gaussian pairwise LMM + 30-line HC3-sandwich pairwise LMM) alongside Pillar 1 on identical splits; and (f) never resurrect killed pre-Pass-0 regimes (standalone IPF `Epi-dd`, tip-level `L=64–300` pure order-3 $G^2_{(3)}$, or `rpoB × rpoC` as a MIC positive control).

## 3. Cross-Model Adversarial Audit & `AUDIT_DEBT` Hard-Halt Law
You are the **Implementer (Gemini Neon)**. External read-only audits are performed by **Claude Fable**, orchestrated manually by **O.J.R.**

Check `AUDIT_STATE.md` before doing anything. You MUST flip **`AUDIT_DEBT` to `RED — HALT & REQUEST AUDIT`** and **STOP ADVANCING** immediately if **ANY** of these triggers fires:
1. A mandatory Checkpoint (`Pass 0`, `CP0`, `CP1`, `CP2`, `CP3`, or `CP4`) is reached; OR
2. Since the last audited commit hash, you have accumulated:
   - **`>= 2`** new statistical estimators / test modes (subject to any explicit O.J.R. Pass-0 exception recorded in `AUDIT_STATE.md`), OR
   - **`> 500` LOC** of core statistical / evaluation code (measured cleanly by a committed LOC counter separating stat/eval LOC from I/O bookkeeping), OR
   - **`>= 3`** distinct real-data discovery / benchmark result tables; OR
3. Any biological or methodological headline claim is added or upgraded in `ROADMAP.md`; OR
4. Any prior steer in `AUDIT_STATE.md` is still `OPEN` (neither `VERIFIED_CLOSED (Fable)` nor `WAIVED (O.J.R.)`).

**When `AUDIT_DEBT = RED`:**
- **FORBIDDEN:** Starting the next phase (`CP0+`), launching discovery sweeps, building Stage-2 Rust code, or launching paid AWS sweeps.
- **REQUIRED:** (1) Cleanly commit your checkpoint (`git add <explicit paths>` — NEVER `git commit -a`!), (2) update `AUDIT_STATE.md`, (3) write a concise 1-page **`docs/audit/HANDOFF_CP<N>.md`** (or `HANDOFF_PASS0.md`), and (4) **WAIT for O.J.R. to pass back the audit pass**. Claude Fable's `[BLOCKING]` / `[WORDING]` tags bind you as written unless O.J.R. overrides or waives them in `AUDIT_STATE.md`.

## 4. Compute Ceiling & Mandatory AWS Escalation
- **Local Workstation Hard Ceiling:** Up to **12 CPU threads × 1 hour** locally (`< 12 GB` RAM, `< 15 GB` raw scratch). Never monopolize the local workstation for hours.
- **Escalate to an AWS EC2 Spot Box** (prompting O.J.R.) whenever a job exceeds **12T × 1h**, needs **`> 12 GB` RAM**, or downloads **`> 15 GB`** raw data. Time 1 small unit first, keep all `.pem`/IPs strictly outside the repo (`~/.ssh/` / env vars), and never launch paid AWS batches while `AUDIT_DEBT = RED`.

## 5. Shell & Git Hygiene (`docs/DEV_INSIGHTS.md` §5.6–5.8)
- Never run `pkill -f` / `kill $(pgrep -f ...)` when the pattern matches its own command line; list PIDs with `[p]attern` first.
- Never `git commit -a`. Verify no staged blob exceeds `50 MB` before pushing.

## 6. End-of-Track Deliverables
- **If Killed at `CP0` or `CP1`:** Write a clean, honest 1-page `KILL_REPORT.md` documenting the exact falsification gate and stop.
- **If Surviving Through `CP4`:** Produce the **3-Artifact Release Trio** matching `WEFT v1.0.0`:
  1. Technical Report (`paper/weft_epidemiology_technical_report.pdf` + TeX/Markdown/tables),
  2. Development & Process Report (`paper/weft_epidemiology_process_report.pdf` — full Neon ↔ Fable audit account),
  3. Interactive GitHub Pages Showcase Site (`explainer/index.html` + `.github/workflows/pages.yml`, also acting as final equation-to-code audit).
