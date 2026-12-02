# Master Roadmap & Kill-Gate Registry — `WEFT-Epidemiology`

> **State at 2026-12-02 (Read This First After Restart or Compaction):**
> - **Phase:** **Pre-`CP0` Seed Repository — HALTED FOR PASS-0 AUDIT.** Zero `CP0` code or data downloads executed yet. Awaiting O.J.R. commit + Claude Fable Pass-0 planning/scope audit (`docs/audit/HANDOFF_PASS0.md`) and O.J.R. sign-off on the Class-B Stage-1 estimator accounting in `AUDIT_STATE.md`.
> - **AUDIT_DEBT:** `RED — HALT & REQUEST PASS-0 AUDIT` (see `AUDIT_STATE.md`; `CP0` LOCKED until Pass 0 clears).
> - **Frozen Foundation Reference:** `../WEFT` @ `587df09` (`WEFT v1.0.0`, strictly read-only; never mutate tracked files in `../WEFT`). Used in Stage 1 strictly as a numerical parity oracle for uncorrelated diagonal weighted-ANOVA (`hoeffding.rs`).
> - **Stage-1 Engine Class:** **Class-B Sovereign-Math Track** (`docs/META_PLAN.md` §2 Layer-1 Track-2/3/5 precedent): Python/NumPy/SciPy Stage-1 prototypes only; **ZERO Rust forks** until `CP1` (including Gate 4) clears.
> - **Standing Rule:** Zero CRISPR-Cas real-data analyses. Local ceiling `<= 12T / 1h`, `< 12 GB` RAM, `< 15 GB` scratch (escalate larger jobs to AWS EC2 spot).

---

### Pre-Pass-0 Adversarial Pruning Summary (2026-12-02)
Before locking this seed repo, two source-paper deep dives (`jukka.pdf`, `wadsworth-et-al-2018`) and three independent adversarial reviews (`docs/PRE_PASS0_REVIEWS.md`) eliminated six flawed designs upfront so Stage 1 does not burn compute on doomed arms:
1. **Unsupervised pairwise GWES (`jukka.pdf` literal task) — KILLED:** 1-sample order-2 IPF reduces identically to scaled Mutual Information ($2N\hat I(X_i; X_j)$), duplicating `SpydrPick`/`LDWeaver` while losing `SuperDCA`'s global inverse-covariance disentanglement.
2. **Standalone tip-level IPF `Epi-dd` (former Pillar 2) — KILLED:** Within-stratum subclade expansion is an additive probability mixture that breaks log-odds collapsibility ($\Delta\theta = +2.418$, $11.2\times$ spurious OR shift with zero epistasis), informative lineages collapse to $S_{\text{eff}} \in [0, 5]$, and paired multi-drug MICs violate independent-cohort IPF assumptions. *Rescued kernels folded into Pillar 1:* paired continuous multi-drug $\Delta y_i = z_A(i) - z_B(i)$ (**Sub-arm 1B**) and focal-locus conditional screening (**Sub-arm 1C**).
3. **Tip-level `L = 64–300` pure order-3 $G^2_{(3)}$ (former Pillar 3A) — KILLED:** Fails both Fréchet–Hoeffding power bounds (even $\text{OR}_3 = \infty$ is undetectable at $f=0.20, N_{\text{eff}} \le 130$ or $f=0.10, N_{\text{eff}}=300$ for $L=64$) and the Neutral Clade-Marginalization Bias Theorem (neutral 2–4 clade trees induce spurious $\text{OR}_3 = 25.8\text{–}92.2$ that scalar $N_{\text{eff}}$ never removes).
4. **Pairwise discrete `Branch-WEFT` novelty & recombinogenic branch-anchoring — KILLED / DEFERRED:** Pairwise discrete directional transitions reinvent `epics`/`epocs` (`EvoScope`, Behdenna et al. 2016 *Syst Biol*) and `Kryazhimskiy et al. (2011)`, and `Gubbins`/`ClonalFrameML` recombination masking creates a Catch-22 on *S. pneumoniae* and *N. gonorrhoeae*. Pillar 2 (`Phylo-Origin-WEFT`) is therefore restricted strictly to **continuous $\Delta\log_2(\text{MIC})$ independent-origin sister-clade contrasts in clonal, zero-recombination *M. tuberculosis***.
5. **Four Pillar-1 mathematical bugs fixed upfront:** Replaced undefined circular-chromosome "LOCO" with **Leave-Resistome-Out kinship (`K_LRO`)**; replaced leaky global $P_V$ with **per-shape Cholesky projection $P_{V,S}$**; replaced homoscedastic Gaussian score + MVN bootstrap with **interval-censored Tobit-LMM / Logistic-LMM Fisher score residuals + HC2/HC3 sandwich + decomposed kinship-wild max-$T$ bootstrap**; added explicit **order-decomposed external-model auditing** (`Order-1` vs. `Order-2/3` vs. $\hat h^2_{\text{LRO}}$) and **censoring/identifiability certificates**.
6. **Biological control & dataset corrections:** Repurposed `rpoB × rpoC` from positive control to **biological negative control** (fitness-compensatory, not RIF MIC epistatic); added primary *M. tb* masking controls (`Rv0678 × mmpL5/mmpS5` on BDQ/CFZ; `eis` promoter × `eis` LoF on KAN); downgraded Maela *S. pneumoniae* (primarily binary oxacillin disc, not universal quantitative MIC) and flagged *S. pneumoniae* as conditional on `CP0` live verification (`< 15 GB`).

---

## Stage 1 — Zero-Rust Fast-Kill Funnel (`CP0` → `CP1`)

### Checkpoint `Pass 0` — Pre-`CP0` Planning, Scope & Governance Audit
- [x] Initialize seed repository (`README.md`, `ROADMAP.md`, `AUDIT_STATE.md`, `AGENTS.md`, `CLAUDE.md`, `docs/BLUEPRINT.md`, `docs/PRE_PASS0_REVIEWS.md`, `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`, `splits/SPLIT_PROTOCOL.md`, `docs/audit/AUDIT_LOG.md`, `docs/audit/HANDOFF_PASS0.md`).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Named Pass-0 commit (O.J.R.) + Claude Fable Pass-0 audit + O.J.R. triage (including confirmation of Stage-1 Class-B estimator accounting) before writing `CP0` code.

### Checkpoint `CP0` — Live Data Verification, Atomic Clade-Blocked 3-Way Splits, Power Pre-Check & Real-Genome Null-Oracle Lock
- [ ] Build and run committed live verification script (`pilot/cp0_verify_datasets.py` → `results/cp0_dataset_verification.{json,md}`) probing every candidate URL/DOI, file header, row count, core-SNP availability for `K_LRO`, MIC floor/ceiling censoring fractions, download size (`< 15 GB` budget), and transfer speed. Drop *S. pneumoniae* (or any arm) immediately if direct-download core SNPs + quantitative MICs exceed local limits or lack required fields.
- [ ] Verify numerical parity (`< 1e-8`) of Pillar 1's per-shape Cholesky engine against frozen `WEFT v1.0.0` (`../WEFT` @ `587df09`) on diagonal/uncorrelated test fixtures (`pilot/cp0_verify_parity.py` → `results/cp0_parity_check.json`).
- [ ] Build deterministic, atomic clade-blocked geographic/study 3-way splits (`DEV` / `VAL_DEV` / `VAULT_FINAL`) with first-line `VAULT_FINAL` exclusion guards in every parser (`pilot/cp0_splits_and_power.py` → `results/cp0_splits_and_power.{json,md}`, `splits/*_manifest.tsv`, `splits/SHA256SUMS.txt`, programmatic table in `splits/SPLIT_PROTOCOL.md`). **`VAULT_FINAL` files/phenotypes never inspected.**
- [ ] Compute post-filter $N_{\text{dev}}$, double-mutant cell counts $n_{11}$, effective independent clades `eff_clades`, `cell_floor_frac`/`cell_ceil_frac`, empirical residual variance, and analytical/simulated `MDE_80%` per arm; execute pre-registered **`CP0` abort rules** (`N_dev < 500`, `n_11 < 10`, `eff_clades < 3.0`, or `MDE_80% > 2.0` $\log_2$ MIC dilutions $\implies$ drop arm before `CP1`).
- [ ] Execute **Gate 1 (`CP0` Real-Genome / Real-MIC Neutral-Panel Nulls + 5 Toggle-Off Oracle-Fails, $M \ge 500$ runs)** (`pilot/cp0_null_panel.py` → `results/cp0_null_panel.{json,md}`):
  - **Passing arm:** Real observed discrete/censored MICs vs. 50–100 disjoint real neutral synonymous core-SNP panels ($L = 64$, MAF/clade-matched, $> 100\text{ kb}$ from AMR genes) + supplementary synthetic additive-polygenic + 20–30 kb HGT + censored-MIC stress-test MUST hold empirical **order-2 FWER $\le 0.065$** at nominal $\alpha = 0.05$ (and Pillar 2 sister-clade null MUST hold FWER $\le 0.065$ on real clonal *M. tb* neutral panels).
  - **Five mandatory same-code toggle-off oracle-fails** (each MUST inflate empirical **FWER $> 0.50$**): (1) `--no-kinship` ($K=0$), (2) `--iid-perm`, (3) `--no-main-projection` (global $P_{V,\mathbf{1}}$ under strong additive main effects), (4) `--gaussian-mvn` (homoscedastic MVN without Tobit/HC3/wild correction on censored bimodal MICs), (5) `--no-identifiability-gate` on planted single-clade-locked neutral pairs.
- [ ] Implement & sanity-check the two **Gate-4 incumbent comparators** on identical panels (`pilot/cp0_baselines.py` → `results/cp0_baselines.{json,md}`): (a) 20-line homoscedastic Gaussian pairwise LMM + Bonferroni, (b) 30-line HC3-sandwich pairwise LMM + Bonferroni, plus `epics`/`treeWAS`-style branch baseline for Pillar 2.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP0` snapshot, update `AUDIT_STATE.md`, write `docs/audit/HANDOFF_CP0.md`, and wait for Claude Fable `CP0` audit + O.J.R. triage before touching `CP1` positive discovery statistics.

### Checkpoint `CP1` — 48-Hour Real-Data Kill-Gate Smoke Panel (`DEV` + Pre-Registered `VAL_DEV` Checks)
- [ ] Execute surviving Stage-1 gates (`pilot/cp1_run_gates.py` → `results/cp1_gates.{json,md}`):
  1. **Gate 2 — Paired Identifiability Discrimination on *N. gonorrhoeae* GISP ($n = 1{,}102$, `DEV`):**
     - **Unidentifiable / Clade-Locked Arm:** Binary `(mosaic mtrp, mosaic mtrD)` ($n_{10}=0$), BAPS-cluster-locked neutral pairs, and cis-HGT tract pairs MUST be quarantined (`df_int == 0` OR `eff_clades < 3.0` OR `top2_clade_var_frac > 0.85` OR `same_hgt_block == True`).
     - **Identifiable Convergent Arm:** Multi-clade recurrent resistance pairs (`porB × mtrR`, `gyrA × parC`, `penA × mtrR`) MUST clear identifiability (`df_int >= 1`, `eff_clades >= 4.0`, `top2_clade_var_frac < 0.80`).
  2. **Gate 3 — Positive-Control Recovery, Negative-Control Quarantine, Held-Out $\Delta R^2$ & Clinical ME/VME Audit (`DEV` → `VAL_DEV`):**
     - **Pillar 1A (*M. tb* CRyPTIC):** Recover $\ge 1$ primary masking control (`Rv0678 × mmpL5/mmpS5` on BDQ/CFZ or `eis` promoter × `eis` LoF on KAN, whichever survives `CP0` $n_{11}$/`MDE_80%`) at `p_adj <= 0.05` on `DEV`, replicating in sign on `VAL_DEV` with held-out $\Delta R^2 \ge 0.015$ or significant clinical ME/VME reduction on WHO/TB-Profiler audit; **biological negative control** `rpoB × rpoC` on RIF MIC (conditioned on exact `rpoB` allele) MUST stay null (`p_adj > 0.05`). Secondary: `embB × embA/ubiA` (EMB) and Tobit-audited `inhA × katG` (INH).
     - **Pillar 1A (*N. gonorrhoeae* GISP `DEV` → `VAL_DEV`):** Recover `porB (penB) × mtrR` (PEN/CRO/CFM) and/or `gyrA × parC` (CIP) at `p_adj <= 0.05` replicating in sign on `VAL_DEV`; evaluate targeted small-panel ($L \le 12$) multi-allelic order-3 `penA × porB × mtrR` on CRO/CFM/PEN.
     - **Pillar 1B (Paired Multi-Drug $\Delta y$ in CRyPTIC *M. tb*) & 1C (Focal-Locus Conditional Scan):** Report `DEV` hits (`p_adj <= 0.05`) replicating in sign on `VAL_DEV` (RIF vs. RFB, LEV vs. MXF, INH vs. ETH).
     - **Pillar 1A (*S. pneumoniae*, conditional on surviving `CP0`):** Recover `pbp2x × pbp1a × pbp2b` on CDC ABCs/GPS quantitative $\beta$-lactam MICs.
     - **Pillar 2 (`Phylo-Origin-WEFT`, strictly clonal *M. tb* CRyPTIC):** Over the frozen WHO Catalogue panel, recover $\ge 1$ independent-origin sister-clade $\Delta\log_2(\text{MIC})$ interaction (`p_adj <= 0.05` on `DEV`, same-sign replication on `VAL_DEV`) while keeping `rpoB × rpoC` null on RIF MIC (`p_adj > 0.05`), and report head-to-head comparison vs. additive LMM and `treeWAS`/branch baseline.
  3. **Gate 4 — Hardened Existential Value-Over-Incumbent Gate:**
     - Pillar 1 MUST crush the 20-line homoscedastic Gaussian pairwise LMM + Bonferroni on real-MIC censored/bimodal null calibration (`FWER <= 0.05` vs. `> 0.25`) AND beat the 30-line HC3-sandwich pairwise LMM + Bonferroni on **$\ge 2$ of**:
       1. Eliminating phantom ceiling epistasis on censored real MICs;
       2. Recovering genuine multi-allelic / targeted order-3 held-out $\Delta R^2 \ge +0.015$ OR statistically significant ME/VME reduction on deployed clinical AMR predictor audits;
       3. Achieving strictly higher precision quarantining negative controls (`rpoB × rpoC`, single-clade confounds) at matched recall.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit named `CP1` snapshot, write `docs/audit/HANDOFF_CP1.md`, and obtain Go / Pivot / Kill sign-off per the decision matrix below.

### Track-Level Go / Pivot / Kill Decision Matrix (Pre-Registered)

| Outcome at `CP0` / `CP1` | Binding Track Decision |
|---|---|
| **Gate 1 (`CP0` real-genome null or oracle-fail) fails** | **HARD STOP / KILL** unless a single mathematical bug is fixed and re-audited before `CP1`. |
| **Gate 2 fails** (cannot separate empty-cell/clade-locked pairs from convergent pairs) | **HARD KILL** identifiability-certificate claim; fix before any `CP1` positive claim. |
| **Gate 4 fails** (30-line HC3 pairwise LMM matches Pillar 1 within $\pm 0.005$ held-out $\Delta R^2$ across cohorts with no censoring/calibration advantage) AND **Pillar 2 fails Gate 3** | **FULL TRACK KILL.** Write honest 1-page `KILL_REPORT.md` and archive cleanly with zero Rust sunk cost. |
| **Pillar 1 passes Gates 1–4** AND **Pillar 2 fails Gate 3** (or fails to beat Pillar 1 + `treeWAS`) | **PIVOT TO PILLAR 1 ONLY** (`WEFT-AMR-Audit`). Drop Pillar 2 cleanly before Stage 2. |
| **Pillar 1 fails Gate 4** BUT **Pillar 2 clears Gates 1 & 3** AND beats additive LMM + `treeWAS` | **PIVOT TO PILLAR 2 ONLY** (`Phylo-Origin-WEFT` on clonal *M. tb*). Drop Pillar 1 cleanly before Stage 2. |
| **Both Pillar 1 (Gates 1–4) and Pillar 2 (Gates 1 & 3) pass** | **FULL GO TO STAGE 2** (`CP2`–`CP4`). |

---

## Stage 2 — Specialized Engine & Full Discovery (`CP2` → `CP3`, Survivors Only)

### Checkpoint `CP2` — Core Engine Build & Sibling-Mode Parity
- [ ] Build specialized Rust engine (`weft-epi`, bit-transposed SIMD + exact Cholesky Tobit/Logistic-LMM + decomposed kinship-wild max-$T$, optionally sharing `gpd`/`eb` from `weft-core`) strictly for surviving pillar(s).
- [ ] Verify `< 1e-8` numerical parity with Stage-1 Python reference, sibling-mode consistency across Tobit/Logistic/paired-$\Delta y$/sister-clade modes, and multi-screen real-genome BH calibration.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP2.md`.

### Checkpoint `CP3` — Full `DEV` + `VAL_DEV` Discovery, External Clinical Predictor Audits & Power Certificates
- [ ] Run full `DEV` + `VAL_DEV` discovery, external AMR predictor audits (WHO Catalogue / TB-Profiler / ResFinder / phylogeny-blocked OOF XGBoost), confounder ablations, and `MDE_80%` / `eff_clades` / `cell_ceil_frac` power certificates (escalating `> 12T × 1h` / `> 12 GB` RAM / `> 15 GB` data jobs to AWS spot).
- [ ] Purge all superseded claims from `ROADMAP.md` and verify zero hard-coded outputs.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Write `docs/audit/HANDOFF_CP3.md`. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

---

## Stage 3 — `VAULT_FINAL` Confirmation & Release Trio (`CP4` → Master Hub)

### Checkpoint `CP4` — Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit
- [ ] Freeze binary/parameters, tag pre-release, and run **once** on untouched `VAULT_FINAL` (CRyPTIC held-out countries/labs; external non-US *N. gonorrhoeae* cohort; Massachusetts/held-out *S. pneumoniae* if retained).
- [ ] Draft the **3-Artifact Release Trio** (`paper/weft_epidemiology_technical_report.pdf`, `paper/weft_epidemiology_process_report.pdf`, `explainer/index.html`).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Final Sense Audit, figure-to-artifact numerical check, and equation-to-code audit via `docs/audit/HANDOFF_CP4.md`.
- [ ] Tag `v1.0.0`, deploy GitHub Pages, and register link in the master `WEFT` Hub.

---

## Changelog
- **2026-12-02 (Seed Init & Pre-Pass-0 Pruning):** Synthesized two source-paper deep dives (`jukka.pdf`, `wadsworth-et-al-2018`) and three adversarial pre-Pass-0 reviews (`docs/PRE_PASS0_REVIEWS.md`). Killed standalone IPF `Epi-dd`, tip-level `L=64–300` pure order-3 $G^2_{(3)}$, pairwise discrete `Branch-WEFT` novelty, and `rpoB × rpoC` positive-control mis-specification upfront. Locked two surviving Stage-1 pillars, four falsifiable gates, atomic clade-blocked split architecture, and halted at `Pass 0` for Claude Fable review before writing `CP0` code.
