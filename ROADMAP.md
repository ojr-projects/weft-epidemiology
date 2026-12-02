# Master Roadmap & Kill-Gate Registry — `WEFT-Epidemiology`

> **State at 2026-12-02 (Read This First After Restart or Compaction):**
> - **Phase:** **`ARCHIVED — CLOSED AT CP0`** (`CP0` executed @ `bf54f82`, `docs/audit/HANDOFF_CP0.md`; **Gate 1 = `FAIL`** and `CP0` power/abort rules eliminated `0/5` *N. gonorrhoeae* arms, *S. pneumoniae*, and `0/3` primary *M. tb* masking controls. O.J.R. elected clean fast-kill closure via [`KILL_REPORT.md`](KILL_REPORT.md); `CP1`–`CP4` cancelled; zero Stage-2 Rust code; `VAULT_FINAL` permanently sealed).
> - **AUDIT_DEBT:** `ARCHIVED — TRACK CLOSED AT CP0` (see `AUDIT_STATE.md`).
> - **Frozen Foundation Reference:** `../WEFT` @ `587df09` (`WEFT v1.0.0`, strictly read-only; never mutate tracked files in `../WEFT`). Used in Stage 1 strictly as a numerical parity oracle for uncorrelated diagonal weighted-ANOVA (`hoeffding.rs`).
> - **Stage-1 Engine Pattern:** NumPy/SciPy Python Stage-1 prototypes (following `docs/META_PLAN.md` §2 Layer-1 Track 2/3/5 precedent; `weft-epidemiology` is a new post-Meta-Plan track outside original Tracks 01–09). **ZERO Rust forks** until `CP1` (including Gate 4) clears.
> - **Standing Rule:** Zero CRISPR-Cas real-data analyses. Local macOS (10 cores / 16 GB RAM) hard ceiling `<= 8T / 1h`, `< 12 GB` RAM, `< 15 GB` raw scratch (escalate larger jobs to AWS EC2 spot).

---

### Post-Pass-0 Reconfiguration Summary (2026-12-02, Addressing Fable Steers 1–12)
1. **Commit Anchoring (Steer 1):** Anchored Pass 0 to immutable commit `4301018` (pushed to `origin/main`); all Steers 2–12 fixes committed cleanly on top and pushed for Pass-1 verification.
2. **Stage-1A Scope Narrowed to 1 Core Estimator (Steers 5 & 10):** Following Fable's Steer 10 recommendation, **Pillar 2 (`Phylo-Origin-WEFT`) is deferred to Stage 1B / Stage 2** (strictly gated on Pillar 1 clearing Gate 4), leaving Stage 1A with **1 core estimator (`LMM-Residual WEFT`)** — strictly inside the 2-estimator cap — and requesting O.J.R. exemption *only* for the two Gate-4 incumbent comparators and the `CP0` null/oracle diagnostic driver. All Steer-5 pre-registration rules for Pillar 2 (`M_{g_0} >= 32`, `min_origins_per_stratum >= 2`, deterministic 3-tier stratification fallback, Empirical-Bayes variance floor $\nu_0=4, \hat\sigma^2_{\text{assay}}=0.25$) are locked in `docs/BLUEPRINT.md` §2.B upfront.
3. **Exact Pre-Registration Repairs (Steers 2, 3, 4, 6, 7, 8, 9, 12):**
   - **Steer 2 (Gate 2):** Per-criterion attribution for every shape; `same_hgt_block` strictly excluded from Gate-2 credit (descriptive annotation only); explicit sub-arm criteria (`beta1 == 0 AND df_int_eff == 0` for `mtrp × mtrD`; `eff_clades < 3.0 OR top2_clade_var_frac > 0.85` with `beta1 >= 1` for BAPS-locked neutral pairs); both Gate-4 incumbent LMMs run on the same unidentifiable pairs.
   - **Steer 3 (`df_int_eff` vs. `beta1`):** Split into two separate reported fields (`beta1` unweighted cycle rank; `df_int_eff` effective numerical rank of $\tilde Z_{S,\perp}^{(W)}$ with pre-registered $w_{\min} = 10^{-4}$ and $\tau = 0.10$ relative to uncensored norm $\sigma_1(\tilde Z_{S,\perp}^{(W=I)})$, plus $\rho_{\text{info}}$ and Gate-2 sensitivity grid $\tau \in \{0.05, 0.10, 0.20\}$).
   - **Steer 4 (Censoring Thresholds & Gate 4(i)):** Pre-registered quarantine cutoffs (`cell_ceil_frac_max >= 0.50` or `cell_floor_frac_nonbase_max >= 0.90`), `CP0` abort cutoffs (`cell_ceil_frac(1,1) >= 0.80` or `cell_floor_frac_nonbase_max >= 0.90`), and measurable Gate 4(i) FWER margin (`Pillar 1 <= 0.065` vs. `HC3 >= 0.20` on the identical ceiling-saturated stratum).
   - **Steer 6 (Gate 4 Exhaustive Partition):** Complete 8-cell `(a) ∈ {PASS, FAIL} × k ∈ {0, 1, 2, 3}` decision table with zero undefined outcomes (explicit rules for `k = 1` subcases).
   - **Steer 7 (Commensurate `CP0` Abort Currencies):** Added `MDE_80%_dR2 > 0.015` ($\Delta R^2$-scored arms), `MDE_80%_ME > 0.010` (rare clinical masking arms), tightened `MDE_80%_dilutions > 1.5`, and stated assumed control effect sizes + sources.
   - **Steer 8 (Gate 1 Unit of Replication & CI Straddling Rule):** Unit = disjoint neutral core-SNP panel ($P_{\text{panels}} = 100$); panel-cluster-bootstrap 95% CI + $M_{\text{syn}} = 500$ independent-trait replicates; explicit pass / single-doubling-to-200 / fail rule.
   - **Steer 9 (`eff_clades` & `top2_clade_var_frac`):** Distinct exact formulas — ridge-regularized $\widetilde K_{cc} = K_{\text{LRO},cc} + 10^{-3}I$ aggregated as $\min_{c \in \mathcal{C}_{\text{int}}(S)} n_{\text{eff}}(c)$ vs. exact leave-top-2-clades-out statistic drop $\max(0, 1 - T_S^{(-g_1,-g_2)}/T_S)$.
   - **Steers 11 & 12 (+ Note):** Reconciled compute envelope to macOS 10-core (`<= 8T / 1h`, `< 12 GB` RAM, `< 15 GB` scratch); added discriminativeness requirement on `rpoB × rpoC` (`UNINFORMATIVE` if no oracle/incumbent flags it); replaced machine-local paper paths in `README.md` with permanent DOIs.

---

## Stage 1A — Zero-Rust Fast-Kill Funnel: Pillar 1 Only (`CP0` → `CP1`)

### Checkpoint `Pass 0` / `Pass 1` — Pre-`CP0` Planning, Scope & Governance Audit
- [x] Initialize seed repository and commit/push immutable Pass-0 baseline (`4301018`).
- [x] Claude Fable Pass-0 audit logged in `docs/audit/AUDIT_LOG.md` (Steers 1–12).
- [x] Apply all 12 Pass-0 steer fixes across planning documents and write `docs/audit/HANDOFF_PASS1.md`.
- [x] Claude Fable Pass-1 audit (`566f8de`) verified Steers 1–12 closed; O.J.R. recorded comparator/diagnostic exemption (`42c55d2`); ride-along `[WORDING]` Steers 13–14 fixed. **`CP0` cleared to start.**

### Checkpoint `CP0` — Live Data Verification, Atomic Clade-Blocked 3-Way Splits, Power Pre-Check & Gate 1 Null-Oracle Lock
- [x] Build and run committed live verification script (`pilot/cp0_verify_datasets.py` → `results/cp0_dataset_verification.{json,md}`) probing every candidate URL/DOI, file header, row count, core-SNP availability for `K_LRO`, MIC floor/ceiling censoring fractions, GISP cell counts (`n_10`, mosaic `mtrD`/`mtrp` counts against Wadsworth 2018), download size (`< 15 GB` budget), and transfer speed. Drop *S. pneumoniae* (or any arm) immediately if direct-download core SNPs + quantitative MICs exceed local limits or lack required fields.
- [x] *(Done: `all_pass_1e_8 = true`; binary provenance circumstantial — see `HANDOFF_CP0.md` §5.)* Verify `< 1e-8` numerical parity of Pillar 1's per-shape Cholesky projection engine against frozen `WEFT v1.0.0` (`../WEFT` @ `587df09`) on diagonal/uncorrelated test fixtures (`pilot/cp0_verify_parity.py` → `results/cp0_parity_check.json`).
- [x] *(Done; GISP ≥20-SNP buffer unverified and DEV/VAL ratio 80/20 — see handoff.)* Build deterministic, atomic clade-blocked geographic/study 3-way splits (`DEV` / `VAL_DEV` / `VAULT_FINAL`) with first-line `VAULT_FINAL` exclusion guards in every parser (`pilot/cp0_splits_and_power.py` → `results/cp0_splits_and_power.{json,md}`, `splits/*_manifest.tsv`, `splits/SHA256SUMS.txt`, programmatic table in `splits/SPLIT_PROTOCOL.md`). **`VAULT_FINAL` files/phenotypes never inspected.**
- [x] *(Done: `results/cp0_splits_and_power.{json,md}`.)* Compute post-filter $N_{\text{dev}}$, double-mutant cell counts $n_{11}$, `eff_clades`, `cell_ceil_frac(1,1)`, `cell_floor_frac_nonbase_max`, `MDE_80%_dilutions`, `MDE_80%_dR2`, and `MDE_80%_ME` per arm; execute pre-registered **`CP0` abort rules** (drop arm before `CP1` if `N_dev < 500`, `n_11 < 10`, `eff_clades < 3.0`, `cell_ceil_frac(1,1) >= 0.80`, `cell_floor_frac_nonbase_max >= 0.90`, `MDE_80%_dilutions > 1.5`, OR [`MDE_80%_dR2 > 0.015` for $\Delta R^2$-scored arms / `MDE_80%_ME > 0.010` for rare ME/VME masking arms]).
- [ ] *(EXECUTED, NOT CLEARED: verdict `FAIL`; the pre-registered P=100 real-panel clause could not be built — only 7 panels exist under the pre-registered constraints. See handoff.)* Execute **Gate 1 (`CP0` Real-Genome / Real-MIC Neutral-Panel Nulls + 5 Toggle-Off Oracle-Fails)** (`pilot/cp0_null_panel.py` → `results/cp0_null_panel.{json,md}`):
  - **Unit of replication:** $P_{\text{panels}} = 100$ disjoint neutral synonymous core-SNP panels ($L = 64$, MAF/clade-matched, $> 100\text{ kb}$ from AMR genes) tested against real observed discrete/censored `DEV` MICs (reporting per-drug panel-level FWER and drug-averaged FWER with panel-cluster-bootstrap 95% CI), PLUS $M_{\text{syn}} = 500$ independent-trait synthetic additive-polygenic + 20–30 kb HGT + censored-MIC replicates (exact binomial SE $= 0.0098$).
  - **Pre-registered pass / expand / fail rule:** **PASS** iff real-MIC $\hat\alpha \le 0.065$ AND upper 95% CI $\le 0.090$ AND independent-trait $\hat\alpha_{\text{syn}} \le 0.065$ (upper 95% CI $\le 0.080$). **ADD-PANELS (once):** if $\hat\alpha \le 0.065$ but upper 95% CI $> 0.090$ at $P_{\text{panels}} = 100$, expand once to $P_{\text{panels}} = 200$ unused neutral panels and re-evaluate. **FAIL (Hard Stop):** if $\hat\alpha > 0.065$ or upper 95% CI $> 0.090$ after expansion.
  - **Five mandatory same-code toggle-off oracle-fails** (each MUST inflate empirical **FWER $> 0.50$**): (1) `--no-kinship`, (2) `--iid-perm`, (3) `--no-main-projection` (global $P_{V,\mathbf{1}}$), (4) `--gaussian-mvn` (homoscedastic MVN without Tobit/HC3/wild correction on censored bimodal MICs), (5) `--no-identifiability-gate` on planted single-clade-locked neutral pairs.
- [x] *(Done: `results/cp0_baselines.{json,md}`.)* Implement & sanity-check the two **Gate-4 incumbent comparators** (`pilot/cp0_baselines.py` → `results/cp0_baselines.{json,md}`): (a) 20-line homoscedastic Gaussian pairwise LMM + Bonferroni, (b) 30-line HC3-sandwich pairwise LMM + Bonferroni.
- [x] **CLOSED AT `CP0`:** `CP0` snapshot committed (`bf54f82`, `docs/audit/HANDOFF_CP0.md`); Gate 1 `FAIL` + multi-cohort `CP0` abort cascade triggered the pre-registered `HARD STOP / KILL`. O.J.R. closed track cleanly via [`KILL_REPORT.md`](KILL_REPORT.md) (`CP1`–`CP4` cancelled; `VAULT_FINAL` never unsealed).

### Checkpoint `CP1` — 48-Hour Real-Data Kill-Gate Smoke Panel (`DEV` + Pre-Registered `VAL_DEV` Checks, Pillar 1 Only)
- [ ] Execute surviving Stage-1A gates (`pilot/cp1_run_gates.py` → `results/cp1_gates.{json,md}`):
  1. **Gate 2 — Paired Identifiability Discrimination on *N. gonorrhoeae* GISP ($n = 1{,}102$, `DEV`):**
     - Report full per-criterion attribution (`beta1`, `df_int_eff`, `rho_info`, `eff_clades`, `top2_clade_var_frac`, `cell_ceil_frac_max`, `cell_floor_frac_nonbase_max`, `same_hgt_block`) across sensitivity grid $\tau \in \{0.05, 0.10, 0.20\}$. **`same_hgt_block` is strictly excluded from Gate-2 discrimination credit.**
     - **Empty-cell sub-arm:** binary `(mosaic mtrp, mosaic mtrD)` ($n_{10} = 0$) MUST fire **`beta1 == 0` AND `df_int_eff == 0`**.
     - **BAPS-cluster-locked neutral sub-arm** (`beta1 >= 1`): MUST fire **`eff_clades < 3.0` OR `top2_clade_var_frac > 0.85`**.
     - **Identifiable convergent arm** (`porB × mtrR`, `gyrA × parC`, `penA × mtrR`): MUST clear **`df_int_eff >= 1` AND `eff_clades >= 4.0` AND `top2_clade_var_frac < 0.80`**.
     - **Incumbent contrast:** Run both Gate-4 incumbent LMMs on the exact same unidentifiable pairs and report every erroneous call (`p_adj <= 0.05`) that Pillar 1 quarantines.
  2. **Gate 3 — Positive-Control Recovery, Discriminative Negative Control, Held-Out $\Delta R^2$ & Clinical ME/VME Audit (`DEV` → `VAL_DEV`):**
     - **Pillar 1A (*M. tb* CRyPTIC):** Recover $\ge 1$ primary masking control (`Rv0678 × mmpL5/mmpS5` on BDQ/CFZ or `eis` promoter × `eis` LoF on KAN, surviving `CP0` aborts) at `p_adj <= 0.05` on `DEV`, replicating in sign on `VAL_DEV` with significant clinical ME/VME reduction (McNemar $p \le 0.01$ and $\ge 1.0\%$ absolute ME/VME drop on WHO/TB-Profiler audit) or held-out $\Delta R^2 \ge 0.015$. Secondary: `embB × embA/ubiA` (EMB) & Tobit-audited `inhA × katG` (INH).
     - **Discriminative Biological Negative Control (`rpoB × rpoC` on CRyPTIC RIF MIC, Steer 12):** Conditioned on exact `rpoB` allele, Pillar 1 MUST stay null (`p_adj > 0.05`) **AND** at least one toggle-off oracle (`--no-main-projection` / `--no-kinship`) or Gate-4 incumbent MUST call `rpoB × rpoC` at `p_adj <= 0.05`. If nothing calls it, record it strictly as **`UNINFORMATIVE`** (zero credit toward Gate 4(iii)).
     - **Pillar 1A (*N. gonorrhoeae* GISP `DEV` → `VAL_DEV`):** Recover `porB (penB) × mtrR` (PEN/CRO/CFM) and/or `gyrA × parC` (CIP) at `p_adj <= 0.05` replicating in sign on `VAL_DEV`; evaluate targeted small-panel ($L \le 12$) multi-allelic order-3 `penA × porB × mtrR`.
     - **Pillar 1B (Paired Multi-Drug $\Delta y$ in CRyPTIC *M. tb*) & 1C (Focal-Locus Conditional):** Report `DEV` hits (`p_adj <= 0.05`) replicating in sign on `VAL_DEV` (RIF vs. RFB, LEV vs. MXF, INH vs. ETH).
     - **Pillar 1A (*S. pneumoniae*, conditional on surviving `CP0`):** Recover `pbp2x × pbp1a × pbp2b` on CDC ABCs/GPS quantitative $\beta$-lactam MICs.
  3. **Gate 4 — Exhaustive Value-Over-Incumbent Partition (Steer 6):**
     - **Condition `(a)`:** Pillar 1 beats 20-line homoscedastic Gaussian LMM on real-MIC censored/bimodal null calibration (`Pillar 1 FWER <= 0.065` AND `Gaussian LMM FWER >= 0.25`).
     - **Criteria `(i)–(iii)` vs. 30-line HC3-sandwich pairwise LMM (count `k ∈ {0, 1, 2, 3}` passed):**
       - **`(i)` Ceiling-Saturated Censoring Control:** On the identical ceiling-saturated stratum ($\hat\eta_{11} > c_{\max} - 1.0$ / ceiling-heavy real drug MICs + additive-truth ceiling stress pairs), Pillar 1 holds `FWER <= 0.065` while HC3 exceeds `FWER >= 0.20` (margin $\ge 0.135$).
       - **`(ii)` Held-Out Predictive / Clinical Gain:** Multi-allelic / targeted order-3 held-out $\Delta R^2 \ge +0.015$ over HC3 pairwise LMM OR statistically significant clinical ME/VME reduction (McNemar $p \le 0.01$ and $\ge 1.0\%$ absolute ME/VME drop) on WHO/TB-Profiler/ResFinder audits.
       - **`(iii)` Negative-Control Quarantine Precision:** Strictly higher precision ($\ge +0.10$ precision at matched recall $\ge 0.80$) quarantining discriminative negative controls (BAPS-locked neutral pairs + ceiling-saturated nulls + discriminative `rpoB × rpoC`).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit & push named `CP1` snapshot, write `docs/audit/HANDOFF_CP1.md`, and execute the exhaustive binding decision table below.

### Exhaustive Track-Level Go / Pivot / Kill Decision Matrix (Pre-Registered — Zero Undefined Outcomes)

*Prerequisite:* If **Gate 1** (`CP0` real-genome null or any of 5 oracle-fails) fails, or **Gate 2** fails, or **Gate 3** recovers zero positive controls on `DEV` $\to$ `VAL_DEV` $\implies$ **HARD STOP / KILL** (write `KILL_REPORT.md` unless a single reproducible code bug is fixed and re-audited). Conditional on Gates 1–3 passing, **Gate 4** exhaustively partitions all 8 `(a) × k` outcomes:

| Condition `(a)` (Beats Gaussian LMM Calibration) | `k` of 3 Criteria Beating 30-Line HC3 LMM | Specific Passed Criterion(s) | Binding Track Decision |
|---|---|---|---|
| **FAIL** | `k ∈ {0, 1, 2, 3}` | Any | **FULL TRACK KILL** (`KILL_REPORT.md`; zero Stage-2 Rust). |
| **PASS** | `k = 0` | None | **FULL TRACK KILL** (`KILL_REPORT.md`; 30-line HC3 LMM dominates/matches; zero Stage-2 Rust). |
| **PASS** | `k = 1` | **`(i)` ONLY** (censoring control only; no $\Delta R^2$/ME-VME or precision gain) | **NARROW ZERO-RUST AUDIT NOTE PIVOT** (KILL Stage-2 Rust engine; publish/archive short Python methods note on Tobit ceiling censoring & identifiability certificates; do NOT unlock Pillar 2). |
| **PASS** | `k = 1` | **`(ii)` ONLY** or **`(iii)` ONLY** (no censoring advantage over HC3) | **KILL STANDALONE ENGINE** (`KILL_REPORT.md`; single-axis win without censoring dominance does not justify a new crate). |
| **PASS** | **`k = 2` or `k = 3`** | Any $\ge 2$ of `(i),(ii),(iii)` | **FULL GO TO STAGE 2** (build `weft-epi` Rust crate + unlock pre-registered **Pillar 2 `Phylo-Origin-WEFT`** confirmation arm on clonal *M. tb* under Steer-5 rules). |

---

## Stage 2 — Specialized Engine, Pillar 2 Confirmation & Full Discovery (`CP2` → `CP3`, Full-Go Survivors Only)

### Checkpoint `CP2` — `weft-epi` Engine Build, Optional Pillar 2 `CP0`-Equivalent Power Check & Sibling-Mode Parity
- [ ] Build specialized Rust engine (`weft-epi`, bit-transposed SIMD + exact Cholesky Tobit/Logistic-LMM + decomposed kinship-wild max-$T$, optionally sharing `gpd`/`eb` from `weft-core`).
- [ ] Verify `< 1e-8` numerical parity with Stage-1 Python reference, sibling-mode consistency across Tobit/Logistic/paired-$\Delta y$ modes, and multi-screen real-genome BH calibration.
- [ ] If unlocking **Pillar 2 (`Phylo-Origin-WEFT`)** on clonal *M. tb* CRyPTIC, execute its pre-registered `CP0`-equivalent power, stratification-tier selection (`M_{g_0} >= 32`, `min_origins_per_stratum >= 2`, `MDE_80%_origin <= 1.5`, `MDE_80%_dR2 <= 0.015`, EB variance floor $\nu_0=4, \hat\sigma^2_{\text{assay}}=0.25$), and real-tree null gate before `CP3`.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit & push `CP2`; write `docs/audit/HANDOFF_CP2.md`.

### Checkpoint `CP3` — Full `DEV` + `VAL_DEV` Discovery, External Clinical Predictor Audits & Power Certificates
- [ ] Run full `DEV` + `VAL_DEV` discovery, external AMR predictor audits (WHO Catalogue / TB-Profiler / ResFinder / phylogeny-blocked OOF XGBoost), Pillar 2 clonal sister-clade confirmation (if passing `CP2`), confounder ablations, and `df_int_eff`/`beta1`/`eff_clades`/`MDE_80%`/`cell_ceil_frac` power certificates (escalating `> 8T × 1h` / `> 12 GB` RAM / `> 15 GB` data jobs to AWS spot).
- [ ] Purge all superseded claims from `ROADMAP.md` and verify zero hard-coded outputs.
- [ ] **HALT (`AUDIT_DEBT = RED`):** Commit & push `CP3`; write `docs/audit/HANDOFF_CP3.md`. **DO NOT unseal `VAULT_FINAL` until `CP3` clears!**

---

## Stage 3 — `VAULT_FINAL` Confirmation & Release Trio (`CP4` → Master Hub)

### Checkpoint `CP4` — Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit
- [ ] Freeze binary/parameters, tag pre-release, and run **once** on untouched `VAULT_FINAL` (CRyPTIC held-out countries/labs; external non-US *N. gonorrhoeae* cohort; Massachusetts/held-out *S. pneumoniae* if retained).
- [ ] Draft the **3-Artifact Release Trio** (`paper/weft_epidemiology_technical_report.pdf`, `paper/weft_epidemiology_process_report.pdf`, `explainer/index.html`).
- [ ] **HALT (`AUDIT_DEBT = RED`):** Final Sense Audit, figure-to-artifact numerical check, and equation-to-code audit via `docs/audit/HANDOFF_CP4.md`.
- [ ] Tag `v1.0.0`, deploy GitHub Pages, and register link in the master `WEFT` Hub.

---

## Changelog
- **2026-12-02 (`CP0` Execution & Clean Closure):** `CP0` completed (`bf54f82`, `docs/audit/HANDOFF_CP0.md`): atomic `<=50`-SNP *M. tb* split verified (`0` cross-split pairs), Gate 1 `FAIL` (synthetic raw `0.538`, `oracle2_iid_perm` `0.229`, only `7/100` neutral *M. tb* panels exist, real raw FWER `0.171` vs Gaussian LMM `0.086`), and `CP0` abort rules dropped `0/5` *N. gonorrhoeae* arms, *S. pneumoniae*, and `0/3` primary *M. tb* masking controls. Closed cleanly at `CP0` via `KILL_REPORT.md` (`CP1`–`CP4` cancelled; `VAULT_FINAL` never unsealed).
- **2026-12-02 (Seed Init — `4301018`):** Synthesized two source-paper deep dives and three pre-Pass-0 adversarial reviews (`docs/PRE_PASS0_REVIEWS.md`); killed standalone IPF `Epi-dd`, tip-level `L=64–300` pure order-3 $G^2_{(3)}$, pairwise discrete `Branch-WEFT` novelty, and `rpoB × rpoC` positive-control mis-specification upfront; committed & pushed Pass-0 snapshot `4301018`.
- **2026-12-02 (Pass-0 Steer Fixes — Ready for Pass 1):** Addressed all 12 Claude Fable Pass-0 steers (`docs/audit/AUDIT_LOG.md`: Steers 1–9 `[BLOCKING]`, Steers 10–12 `[WORDING]`, plus DOI note): deferred Pillar 2 to Stage 1B/Stage 2 with full Steer-5 pre-registration; fixed Gate 2 per-criterion attribution & incumbent run; separated `beta1` vs. `df_int_eff` ($\tau=0.10, w_{\min}=10^{-4}$); added numeric censoring quarantine & Gate 4(i) thresholds; wrote exhaustive 8-cell Gate-4 partition; aligned `CP0` `MDE_80%_dR2` / `MDE_80%_ME` currencies; defined Gate 1 panel-cluster replication & CI rule; gave exact distinct formulas for `eff_clades` ($\lambda_K=10^{-3}$) & `top2_clade_var_frac`; dropped non-existent `Class-B` citation; reconciled 10-core macOS `<= 8T / 1h` ceiling; added `rpoB × rpoC` discriminativeness requirement.
