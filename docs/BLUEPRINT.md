# `WEFT-Epidemiology` — Scientific Blueprint, Mathematical Specification & Kill-Gate Registry

> **Origin:** Motivated by testing whether `WEFT` (`v1.0.0`, `../WEFT` @ `587df09`) can be radically reconfigured for long-range bacterial epistasis in molecular epidemiology, benchmarked conceptually against Skwark, Croucher, Aurell & Corander (2017, *PLOS Genetics*, `papers/jukka.pdf`) and Wadsworth, Arnold, Abdul Sater & Grad (2018, *mBio*, `papers/wadsworth-et-al-2018-...pdf`).
> **Scope (Post Pre-Pass-0 Adversarial Pruning, 2026-12-02):** Stage 1 focuses strictly on **two narrowly scoped, falsifiable pillars** — **Pillar 1 (`LMM-Residual WEFT`)** and **Pillar 2 (`Phylo-Origin-WEFT`, clonal *M. tuberculosis* only)** — tested against **four pre-registered kill gates** including an existential value-over-incumbent gate (Gate 4) against a 30-line HC3-sandwich pairwise LMM.
> **Standing Constraint:** **ZERO CRISPR-Cas real-data analyses.** All hypotheses below are **Untested Pre-`CP1`** and all external dataset URLs/sizes/schemas are **`[agent-web]` Unverified Pre-`CP0`** until probed live by `pilot/cp0_verify_datasets.py`.

---

## 1. Competitive Landscape, Explicitly Killed Regimes & Untested Hypotheses

### A. Regimes Explicitly Killed / Out-of-Scope Pre-Pass-0 (`docs/PRE_PASS0_REVIEWS.md`)
To avoid wasting Stage-1 compute on redundant or mathematically miscalibrated regimes, five directions were killed *before* Pass 0:
1. **Unsupervised, phenotype-free pairwise bacterial GWES (`jukka.pdf` literal task):** On a 1-sample cohort, order-2 IPF matching 1D marginals reduces identically to scaled Mutual Information ($G^2_{ij} = 2N\,\hat I(X_i; X_j)$), duplicating `SpydrPick` (Pensar et al. 2019) and `LDWeaver` (Mallawaarachchi et al. 2024) while losing `SuperDCA`'s (Puranen et al. 2018) global inverse-covariance disentanglement.
2. **Observational conjuring of cis-HGT block epistasis with empty cells (Wadsworth 2018 GISP $n=1{,}102$):** In GISP, all $29$ mosaic `mtrp` isolates also carry full-length mosaic `mtrD` ($n_{10} = 0$). In exact weighted ANOVA (`WEFT/rust/src/hoeffding.rs`), bipartite cycle rank $\beta_1 = 3 - 3 = 0 \implies F_2 \equiv 0$ identically; meanwhile transformation tracts ($9.5\text{–}31.4\text{ kb}$) exceed the $6.9\text{ kb}$ `mtrRCDE` operon. Observational statistics must **certify unidentifiability** (`df_int = 0`, `same_hgt_block = True`), not hallucinate epistasis.
3. **Standalone tip-level IPF `Epi-dd` (pre- vs. post-vaccine/guideline, invasive vs. carriage, independent-cohort multi-drug):** Killed by the **Subclade-Expansion Mixture Counterexample** (`docs/PRE_PASS0_REVIEWS.md` §2): inside a clonal lineage/GPSC stratum $s$, expansion of a single derived subclone shifts $P_s(\cdot \mid c)$ as an *additive mixture*, violating log-odds collapsibility ($\Delta\theta = +2.418$, $11.2\times$ spurious OR shift with zero epistasis) while informative lineages collapse to $S_{\text{eff}} \in [0, 5]$. Paired multi-drug outcomes on the *same* isolates also violate independent-cohort IPF assumptions. *(The two valid kernels — paired continuous $\Delta y$ and focal-locus conditional screening — are folded into Pillar 1 as Sub-arms 1B & 1C.)*
4. **Tip-level `L = 64–300` pure order-3 genotype $G^2_{(3)}$:** Killed simultaneously by **Fréchet–Hoeffding power bounds** (at $f=0.20, N_{\text{eff}} \le 130$ or $f=0.10, N_{\text{eff}}=300$, even $\text{OR}_3 = \infty$ is undetectable at $L=64$ after FWER correction) and the **Neutral Clade-Marginalization Bias Theorem** (neutral 2–4 clade trees with zero epistasis induce $\text{OR}_3 = 25.8\text{–}92.2$ that scalar $N_{\text{eff}}$ scaling never removes).
5. **Pairwise discrete `Branch-WEFT` as a novelty claim & recombinogenic branch-anchoring:** Pairwise discrete directional transitions ($x_i \to \Delta g_0$) duplicate `epics`/`epocs` (`EvoScope`, Behdenna et al. 2016 *Syst Biol*) and `Kryazhimskiy et al. (2011)`. On recombinogenic species (*S. pneumoniae*, *N. gonorrhoeae*), `Gubbins`/`ClonalFrameML` recombination masking either deletes causal mosaic HGT imports (`pbp`, `mtrRCDE`) or leaves 25-kb multi-SNP imports generating $\binom{100}{2}$ cis-linkage false positives.

### B. Untested Stage-1 Hypotheses (Surviving White Space)
- **Pillar 1 (`LMM-Residual WEFT` — Clinical AMR Residual Auditing, Paired Multi-Drug $\Delta y$ & Focal-Locus Epistasis):**
  - *Incumbent gap:* Bacterial GWAS tools (`pyseer`, `treeWAS`, `Bugwas`, `DBGWAS`) are predominantly additive order-1 tests; Schubert et al. (2019) and simple pairwise LMMs are biallelic ($q=2$), order-2 only, and unadjusted for MIC floor/ceiling censoring and bimodal heteroscedasticity; deployed clinical AMR catalogs (WHO Catalogue / TB-Profiler / ResFinder) and ML predictors (XGBoost / RF) lack calibrated order-decomposed residual audits separating missed main effects, pure epistasis, censoring artifacts, and clonal heritability.
  - *Hypothesis (Untested Pre-`CP1`):* Combining Leave-Resistome-Out kinship (`K_LRO`), per-shape Cholesky projection $P_{V,S}$ across mixed alphabets ($q \in \{2,3,4\}$) up to targeted order-3, interval-censored Tobit-LMM / Logistic-LMM Fisher score residuals, HC2/HC3 sandwich + decomposed kinship-wild max-$T$ bootstrap, and identifiability/censoring certificates (`df_int`, `eff_clades`, `top2_clade_var_frac`, `cell_floor_frac`, `cell_ceil_frac`, `same_hgt_block`) will (i) hold FWER on real censored MICs where homoscedastic Gaussian LMMs fail, (ii) recover true masking/synergistic AMR epistasis and reduce clinical Major/Very Major Errors (ME/VME) on deployed AMR predictors, and (iii) quarantine negative controls (`rpoB × rpoC`) and empty-cell HGT blocks (`mtrp × mtrD` in GISP).
- **Pillar 2 (`Phylo-Origin-WEFT` — Independent-Origin Sister-Clade Continuous $\Delta\log_2(\text{MIC})$ Contrasts, Clonal *M. tb* Only):**
  - *Incumbent gap:* `epics`/`EvoScope` and `SpydrPick` are genotype-only; `treeWAS`/`hogwash` target main-effect genotype-phenotype association; continuous Brownian ancestral-state edge deltas ($\hat y_{\text{child}} - \hat y_{\text{parent}}$) are correlated across adjacent edges and distorted by saltatory MIC jumps.
  - *Hypothesis (Untested Pre-`CP1`):* On the strictly clonal, zero-recombination *M. tuberculosis* CRyPTIC phylogeny over the frozen external WHO Catalogue locus panel (zero `DEV` double-dipping), non-overlapping independent-acquisition sister-clade contrasts directly test whether acquiring mutation $g_0$ shifts $\log_2(\text{MIC})$ non-additively conditional on pre-existing background $x_i$, providing phylogenetic confirmation complementary to Pillar 1.

---

## 2. Exact Mathematical Specification of Surviving Stage-1 Pillars

### A. Pillar 1 — `LMM-Residual WEFT` (Core Estimator #1)

#### 1. Feature Representation (Arbitrary kb–Mb Coordinates, Mixed Alphabet $q \in \{2, 3, 4\}$)
Let $N$ isolates carry a pre-registered panel of $L$ loci/domains (e.g., $L \le 64$ resistome/domain/ancestry slots, or $L \le 200$ focal-anchored pairs in Sub-arm 1C), spanning arbitrary chromosomal distances (kb–Mb) and accessory/plasmid presence. Each slot $j$ has cardinality $q_j \in \{2, 3, 4\}$:
- $q_j = 2$: binary variant, gene LoF, promoter mutation, or accessory gene/plasmid presence;
- $q_j = 3$: `{Ref, Alt, Missing/Other}` or `{WT, minor-allele-1, minor-allele-2}`;
- $q_j = 4$: semantic evolutionary-ancestry/functional state (e.g., for *N. gonorrhoeae* `mtr` tiles: `0 = WT`, `1 = N. meningitidis-like mosaic`, `2 = N. lactamica-like mosaic`, `3 = other commensal / classic non-mosaic derepressor or LoF`).

#### 2. Leave-Resistome-Out Kinship (`K_LRO`) & Null Variance Estimation
Bacteria possess a single circular chromosome (so human-style "LOCO" does not exist). Construct **one fixed kinship matrix $K_{\text{LRO}}$** from genome-wide core SNPs **excluding all $L$ panel loci plus a species-specific LD/HGT buffer $\pm W_{\text{rec}}$**:
- Recombinogenic pathogens (*N. gonorrhoeae*, *S. pneumoniae*): $W_{\text{rec}} = 50\text{ kb}$ around every panel locus.
- Strictly clonal *M. tuberculosis*: $W_{\text{rec}} = 5\text{ kb}$ around all WHO Catalogue AMR genes + standard PE/PPE/repeat mask.

Eigendecompose $K_{\text{LRO}} = U \Lambda U^\top$ **once**. To prevent large MDR clades (e.g., *M. tb* Beijing) from absorbing primary additive resistance main effects into $\hat\sigma_g^2$, estimate null variance components $(\hat\sigma_g^2, \hat\sigma_e^2)$ via REML conditional on an additive resistome baseline $X_{\text{base}}$ (or, when auditing a fixed external predictor $\hat f(x)$, on the external residual $e_i = y_i - \hat f(x_i)$, explicitly reporting residual clonal heritability $\hat h^2_{\text{LRO}}(e) = \hat\sigma_g^2 / (\hat\sigma_g^2 + \hat\sigma_e^2)$). For trained ML predictors (`pyseer` ElasticNet, XGBoost), $\hat f(x_i)$ MUST be strictly **phylogeny-blocked out-of-fold** (never random $k$-fold CV).

#### 3. Interval-Censored Tobit-LMM & Logistic-LMM Fisher Score Residuals
Clinical MICs are discrete 2-fold dilutions observed as intervals $y_i^* \in (a_i, b_i]$ on the $\log_2(\text{MIC})$ scale (with $a_i = -\infty$ for left-censored floor values `<= c_min` and $b_i = +\infty$ for right-censored ceiling values `> c_max`).
- **Quantitative Interval-Censored MICs:** Fit the null Tobit-LMM (latent $y_i^* = \eta_i + g_i + \varepsilon_i$, $g \sim \mathcal{N}(0, \sigma_g^2 K_{\text{LRO}})$, $\varepsilon \sim \mathcal{N}(0, \sigma_e^2 I)$) and compute the exact per-isolate conditional score residual:
  $$s_i = \frac{\phi\!\left(\frac{a_i - \hat\eta_i - \hat g_i}{\hat\sigma_e}\right) - \phi\!\left(\frac{b_i - \hat\eta_i - \hat g_i}{\hat\sigma_e}\right)}{\hat\sigma_e \left[\Phi\!\left(\frac{b_i - \hat\eta_i - \hat g_i}{\hat\sigma_e}\right) - \Phi\!\left(\frac{a_i - \hat\eta_i - \hat g_i}{\hat\sigma_e}\right)\right]} = \frac{\mathbb{E}[y_i^* - \hat\eta_i - \hat g_i \mid y_i^* \in (a_i, b_i]]}{\hat\sigma_e^2},$$
  with working Fisher weight $w_i = -\partial s_i / \partial \eta_i \ge 0$ (which smoothly vanishes when an observation is deeply right-censored beyond $\hat\eta_i$, eliminating phantom ceiling epistasis).
- **Binary R/S Outcomes:** Fit a Logistic-LMM (GMMAT/PQL style) with score residual $s_i = y_i - \hat\pi_i$ and Fisher weight $w_i = \hat\pi_i(1-\hat\pi_i)$.
- **Sub-arm 1B (Paired Multi-Drug Differential Pleiotropy, rescued from killed Pillar 2):** For paired drugs $(A, B)$ measured on the *same* $N$ isolates (e.g., RIF vs. RFB, LEV vs. MXF, INH vs. ETH in CRyPTIC *M. tb*), compute standardized Tobit latent/uncensored within-isolate differences $\Delta y_i = z_A(i) - z_B(i)$ (with explicit censoring sensitivity mask excluding doubly-censored isolates) and pass $\Delta y$ directly into the exact same Pillar 1 engine.
- **Sub-arm 1C (Focal-Locus Conditional Epistasis, rescued from killed Pillar 2):** Restrict shapes to pairs $(i, k_0)$ containing a pre-registered primary resistance driver $k_0 \in \{\text{rpoB}, \text{katG}, \text{gyrA}, \text{mtrR}, \text{23S}\}$ (reducing multiplicity from $\binom{L}{2}$ to $O(L)$), plus pre-registered targeted order-3 panels ($L \le 12$, e.g., `penA × porB × mtrR`).

#### 4. Per-Shape Cholesky Projection $P_{V,S}$ & HC2/HC3 Sandwich Score Statistic (Fixes Global-$P_V$ Leakage!)
Precompute $V^{-1/2} = U(\hat\sigma_g^2 \Lambda + \hat\sigma_e^2 I)^{-1/2} U^\top$ **once** (or working-weight generalization $V_W = \hat\sigma_g^2 K_{\text{LRO}} + W^{-1}$). For **each individual shape** $S = (i, j)$ (order 2) or $(i, j, k)$ (order 3):
1. Construct the shape's **own** lower-order additive design $X_S = [\mathbf{1}, D_i, D_j]$ (order 2, $\le 7$ columns) or $X_S = [\mathbf{1}, D_i, D_j, D_k, D_{ij}, D_{ik}, D_{jk}]$ (order 3, $\le 37$ columns) and pure-interaction block $Z_S$ ($\le 9$ or $\le 27$ columns).
2. Whiten $\tilde y = V^{-1/2} y_{\text{eff}}$ (using working pseudo-response / score residual), $\tilde X_S = V^{-1/2} X_S$, $\tilde Z_S = V^{-1/2} Z_S$.
3. Solve the tiny per-shape Cholesky projection $M_{\tilde X_S} = I - \tilde X_S (\tilde X_S^\top \tilde X_S)^+ \tilde X_S^\top$ (matching `WEFT/rust/src/hoeffding.rs` exactly when $K_{\text{LRO}} = 0$!), obtaining residualized interaction block $\tilde Z_{S,\perp} = M_{\tilde X_S} \tilde Z_S$ and residual $\tilde r_S = M_{\tilde X_S} \tilde y$.
4. Compute exact rank $\text{df}_{\text{int}}(S) = \operatorname{rank}(\tilde Z_{S,\perp}^\top \tilde Z_{S,\perp})$ (matching bipartite cycle rank $\beta_1$ when cells are empty; if $\text{df}_{\text{int}} = 0$, immediately emit $T_S = 0$, `unidentifiable`).
5. Compute the **HC2/HC3 heteroscedasticity-robust Wald/score statistic**:
   $$T_S = (\tilde Z_{S,\perp}^\top \tilde r_S)^\top \, \widehat\Sigma_{S,\text{HC3}}^{-1} \, (\tilde Z_{S,\perp}^\top \tilde r_S), \qquad \widehat\Sigma_{S,\text{HC3}} = \sum_{n=1}^N \frac{\tilde r_{S,n}^2}{(1 - h_{S,nn})^2} \, \tilde z_{S,\perp,n}\tilde z_{S,\perp,n}^\top.$$
   *(Order-decomposed auditing: Order-1 misses in an external predictor $\hat f$ are tested separately via $X_i$ and projected out by $M_{\tilde X_S}$ before testing Order-2/3, guaranteeing Order-1 misses never leak into Order-2/3 calls.)*

#### 5. Decomposed Kinship-Wild Max-$T$ Calibration & Mandatory Certificates
Replace homoscedastic MVN draws with $R = 2{,}000$ **Decomposed Kinship + Wild (Mammen/Rademacher) Bootstrap** replicates under the fitted additive null:
$$y^{(b)} = \hat\mu_{\text{null}} + \hat\sigma_g L_{K_{\text{LRO}}} z_g^{(b)} + w^{(b)} \odot \hat\varepsilon_{\text{BLUP}}, \qquad z_g^{(b)} \sim \mathcal{N}(0, I_N),\; w_i^{(b)} \in \{-1, +1\} \text{ (or Mammen)},$$
applying the same interval censoring operator (for Tobit mode) and evaluating $M_k^{(b)} = \max_{|S|=k} T_S^{(b)}$ per order $k$ for Westfall–Young max-$T$ FWER + Knijnenburg GPD deep-tail calibration.

Every tested shape $S$ emits a mandatory **Epidemiological Identifiability & Censoring Certificate**:
- `df_int`: exact GLS interaction rank (equals bipartite cycle rank $\beta_1$ on discrete cells; `0` $\implies$ unidentifiable);
- `eff_clades` & `top2_clade_var_frac`: effective number of phylogenetically independent clades contributing to off-diagonal interaction cells (via $\mathbf{1}_c^\top K_{\text{LRO},cc}^{-1}\mathbf{1}_c$ and leave-one-clade-out variance share);
- `cell_floor_frac` & `cell_ceil_frac`: fraction of floor- and ceiling-censored isolates in each interaction cell (quarantining boundary-saturated calls);
- `same_hgt_block`: boolean flag for cis-locus pairs within the species' 99th-percentile recombination tract length ($50\text{ kb}$ in *N. gonorrhoeae*/*S. pneumoniae*) or same plasmid/ICE;
- `h2_LRO_resid`: residual clonal heritability $\hat h^2_{\text{LRO}}(e)$ on external predictor audits (warning whenever $> 0.85$).

---

### B. Pillar 2 — `Phylo-Origin-WEFT` (Core Estimator #2, Strictly Clonal *M. tuberculosis* Only)

1. **Frozen External Panel (Zero Double-Dipping):** Restrict strictly to the **WHO Catalogue of *M. tuberculosis* Resistance Mutations** (frozen external gene/variant list, never selected on `DEV`), avoiding `DEV` post-selection inference bias.
2. **Non-Overlapping Independent-Origin Sister-Clade Contrasts:** On the strictly clonal, zero-recombination *M. tb* CRyPTIC phylogeny (no Gubbins recombination-masking paradox):
   - Reconstruct discrete ancestral presence/absence of each focal WHO mutation $g_0$ (`PastML` / parsimony with ambiguity exclusion — ambiguous nodes dropped, never guessed).
   - Extract all **phylogenetically non-overlapping independent acquisition clades** $e = 1, \dots, M_{g_0}$ where $g_0$ transitions $0 \to 1$, paired with each acquisition's closest mutation-free ancestral/sister wild-type clade (disjoint tip sets $\implies$ strictly independent contrasts, avoiding Brownian continuous-ASR edge correlation!).
   - For each independent origin $e$, compute the sister-clade MIC shift $\Delta y_e = \bar y_{\text{gain}}(e) - \bar y_{\text{sister}}(e)$ (using Tobit-censored latent means or uncensored interior medians, weighted by inverse within-clade variance $w_e$), record the pre-existing parent-node background genotype $x_{e,i}$ across remaining WHO loci, and test whether $\Delta y_e$ depends on background $x_{e,i}$ via exact weighted ANOVA stratified by **parent-branch-length quantile × major lineage**, calibrated by within-stratum Westfall–Young max-$T$ permutation ($R = 2{,}000$).
   - **Mandatory Baselines:** Benchmark directly against additive LMM (`pyseer`-style) and `treeWAS`/`epics`-style branch baselines; require `rpoB × rpoC` on RIF MIC to stay null (`p_adj > 0.05`, while using sequential `rpoB -> rpoC` genotype ordering solely as an ancestral-reconstruction sanity check, never a novelty claim).

---

## 3. Stage-1 vs. Stage-2 Engine Boundaries (Aligned with `ROADMAP.md` & `docs/META_PLAN.md` §2)

- **Stage 1 (`CP0`–`CP1`, Class-B Sovereign-Math Track — Zero Rust Forks):**
  - Implemented cleanly in Python/NumPy/SciPy (`pilot/`), strictly verifying `< 1e-8` numerical parity of the per-shape Cholesky kernel against frozen read-only `WEFT v1.0.0` (`../WEFT` @ `587df09`) on diagonal/uncorrelated test fixtures (`pilot/cp0_verify_parity.py`).
  - Zero modifications to `../WEFT`. Zero Rust forks until `CP1` (including Gate 4) passes Fable audit and O.J.R. sign-off.
- **Stage 2 (`CP2+`, Strictly Gated on `CP1` Go/Pivot Sign-Off):**
  - Build sovereign bit-transposed SIMD Rust crate `weft-epi` (optionally sharing `gpd`/`eb` utilities from `weft-core`) *strictly* for surviving pillar(s).

---

## 4. Candidate Public Datasets (`[agent-web]` — Unverified Pre-`CP0`)

> **Verification Law (`AGENTS.md` §2.7):** None of the URLs, byte sizes, schemas, or sample counts below have been live-probed by committed code yet. During `CP0`, `pilot/cp0_verify_datasets.py` MUST verify every live URL, header, row count, core-SNP matrix availability for `K_LRO`, MIC censoring fraction, total byte size (`< 15 GB` ceiling), and transfer rate before locking manifests.

1. **Primary Cohort 1 — CRyPTIC *Mycobacterium tuberculosis* (`[agent-web]`, Unverified Pre-`CP0`):**
   - **Candidate Sources:** EMBL-EBI FTP (`ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/reuse/CRyPTIC_reuse_table_20221019.csv` & `pubs/gwas2022/`) and Zenodo CC-BY 4.0 (`zenodo.org/records/15679731`, schema `15679730`: `GENOMES.csv.gz`, `MUTATIONS.csv.gz`, `VARIANTS.csv.gz`, `DST_MEASUREMENTS.csv.gz`).
   - **Candidate Scale:** $N \approx 12{,}289\text{–}15{,}211$ isolates, 13 paired quantitative UKMYC5/6 MICs, $\sim 3.5\text{–}5.0\text{ GB}$ compressed.
   - **`CP0` Must-Verify Checks:** Confirm genome-wide core SNPs (or precomputed kinship/phylogeny) outside WHO candidate genes are present for `K_LRO` and Pillar 2 tree construction; measure exact per-drug floor/ceiling censoring fractions; confirm site/country & lineage columns exist for atomic clade-blocked splits; measure `n_11` for `Rv0678 × mmpL5/mmpS5` and `eis` promoter × `eis` LoF.
2. **Primary Cohort 2 — *Neisseria gonorrhoeae* GISP + External Confirmatory (`[agent-web]`, Unverified Pre-`CP0`):**
   - **Candidate Sources:** GISP ($n = 1{,}102$, Grad et al. 2016 *JID* / Wadsworth et al. 2018 *mBio* / Schubert et al. 2019 *Nat Microbiol*) via `Zenodo 2618836` & `github.com/c2-d2/rase-db-ngonorrhoeae-gisp` ($\sim 0.7\text{–}1.0\text{ GB}$ assemblies, RAxML tree, BAPS clusters, quantitative AZM/CFM/CRO/CIP/PEN MICs); external non-US validation via Schubert et al. (2019) $n=495$ / Euro-GASP / Ma et al. (2020, `github.com/gradlab/mtrD-resistance`).
   - **`CP0` Must-Verify Checks:** Confirm exact quantitative MIC columns, BAPS cluster IDs, mosaic `mtrp`/`mtrD` allele calls, and `< 15 GB` packaged availability of the external non-US `VAULT_FINAL` cohort.
3. **Conditional Cohort 3 — *Streptococcus pneumoniae* (`[agent-web]`, Unverified Pre-`CP0` — Drop at `CP0` If `> 15 GB`):**
   - **Candidate Sources:** CDC ABCs / GPS quantitative $\beta$-lactam broth-microdilution MICs + `pbp1a/2b/2x` alleles (`pathogenwatch-oss/spn-resistance-pbp`), plus Massachusetts ($n = 616$, `figshare.com/files/14091179`, `pyseer_tutorial.tar.bz2`, `< 1 GB`) strictly as external geographic `VAULT_FINAL` holdout. *(Note: Maela $N = 3{,}085$ uses binary 1 µg oxacillin disc diffusion as primary penicillin screen rather than universal quantitative MICs and is NOT assumed quantitative.)*
   - **`CP0` Abort Clause:** If direct-download core SNPs + quantitative MICs for CDC ABCs/GPS exceed 15 GB or require TB-scale raw FASTQ harvesting, drop *S. pneumoniae* cleanly at `CP0`.

---

## 5. Pre-Registered Stage-1 Gates (`CP0` & `CP1`, Synchronized 1-to-1 with `ROADMAP.md`)

### Checkpoint `CP0` — Live Data Verification, Power Abort Rules & Gate 1 Null-Oracle Lock
- **`CP0` Abort Rules (Evaluated Before Touching `CP1` Positive Data):** Drop any pathogen/drug/control arm at `CP0` if post-filter `N_dev < 500`, double-mutant cell count `n_11 < 10`, `eff_clades < 3.0`, or analytical/simulated `MDE_80% > 2.0` $\log_2$ MIC dilutions.
- **Gate 1 (Real-Genome / Real-MIC Neutral-Panel Nulls + 5 Toggle-Off Oracle-Fails, $M \ge 500$ runs):**
  - **Passing arm:** Real observed discrete/censored MICs tested against 50–100 disjoint real neutral synonymous core-SNP panels ($L = 64$, MAF- and clade-clustering-matched, $> 100\text{ kb}$ from AMR genes) + supplementary synthetic additive-polygenic + 20–30 kb HGT + censored-MIC stress-test MUST hold empirical **order-2 FWER $\le 0.065$** at nominal $\alpha = 0.05$ (and Pillar 2 sister-clade null MUST hold FWER $\le 0.065$ on clonal *M. tb* neutral panels).
  - **Five mandatory same-code toggle-off oracle-fails (each MUST inflate FWER $> 0.50$):** (1) `--no-kinship`, (2) `--iid-perm`, (3) `--no-main-projection` (global $P_{V,\mathbf{1}}$), (4) `--gaussian-mvn` (homoscedastic MVN on censored bimodal MICs), (5) `--no-identifiability-gate` on planted single-clade-locked neutral pairs.

### Checkpoint `CP1` — Real-Data Kill-Gate Smoke Panel (`DEV` + Pre-Registered `VAL_DEV`)
- **Gate 2 (Paired Identifiability Discrimination on GISP $n = 1{,}102$, `DEV`):**
  - **Unidentifiable / Clade-Locked Arm:** Binary `(mosaic mtrp, mosaic mtrD)` ($n_{10} = 0$), BAPS-cluster-locked neutral pairs, and cis-HGT tract pairs MUST be flagged (`df_int == 0` OR `eff_clades < 3.0` OR `top2_clade_var_frac > 0.85` OR `same_hgt_block == True`).
  - **Identifiable Convergent Arm:** Recurrent multi-clade pairs (`porB × mtrR`, `gyrA × parC`, `penA × mtrR`) MUST clear identifiability (`df_int >= 1`, `eff_clades >= 4.0`, `top2_clade_var_frac < 0.80`).
- **Gate 3 (Positive-Control Recovery, Negative-Control Quarantine & Held-Out $\Delta R^2$ / Clinical ME-VME Audit):**
  - **Pillar 1A (*M. tb* CRyPTIC):** Recover $\ge 1$ primary masking control (`Rv0678 × mmpL5/mmpS5` on BDQ/CFZ or `eis` promoter × `eis` LoF on KAN) at `p_adj <= 0.05` on `DEV`, replicating in sign on `VAL_DEV` with held-out $\Delta R^2 \ge 0.015$ or significant clinical ME/VME reduction on WHO/TB-Profiler audit; biological negative control `rpoB × rpoC` on RIF MIC (conditioned on exact `rpoB` allele) MUST stay null (`p_adj > 0.05`). Secondary: `embB × embA/ubiA` (EMB) & Tobit-audited `inhA × katG` (INH).
  - **Pillar 1A (*N. gonorrhoeae*):** Recover `porB (penB) × mtrR` (PEN/CRO/CFM) and/or `gyrA × parC` (CIP) at `p_adj <= 0.05` replicating in sign on `VAL_DEV`; evaluate targeted small-panel ($L \le 12$) multi-allelic order-3 `penA × porB × mtrR`.
  - **Pillar 1B (Paired Multi-Drug $\Delta y$ in CRyPTIC *M. tb*) & 1C (Focal-Locus Conditional):** Report `DEV` hits (`p_adj <= 0.05`) replicating in sign on `VAL_DEV`.
  - **Pillar 1A (*S. pneumoniae*, conditional on surviving `CP0`):** Recover `pbp2x × pbp1a × pbp2b` on CDC ABCs/GPS quantitative $\beta$-lactam MICs.
  - **Pillar 2 (`Phylo-Origin-WEFT`, strictly clonal *M. tb*):** Recover $\ge 1$ WHO-panel independent-origin sister-clade $\Delta\log_2(\text{MIC})$ interaction (`p_adj <= 0.05` on `DEV`, same-sign on `VAL_DEV`) with `rpoB × rpoC` null on RIF MIC (`p_adj > 0.05`), benchmarked against additive LMM and `treeWAS`/branch baseline.
- **Gate 4 (Hardened Existential Value-Over-Incumbent Kill Gate):**
  - Benchmark Pillar 1 head-to-head on identical panels & splits against **(a) 20-line homoscedastic Gaussian pairwise LMM + Bonferroni** and **(b) 30-line HC3-sandwich pairwise LMM + Bonferroni**.
  - **Pass:** Must beat (a) on real-MIC censored/bimodal null calibration (`FWER <= 0.05` vs. `> 0.25`) AND beat (b) on **$\ge 2$ of**: (i) eliminating phantom ceiling epistasis on censored MICs, (ii) multi-allelic / targeted order-3 held-out $\Delta R^2 \ge +0.015$ or statistically significant ME/VME reduction on clinical AMR predictor audits, (iii) strictly higher precision quarantining negative controls (`rpoB × rpoC`, single-clade confounds) at matched recall.
  - **Hard Kill:** If the 30-line HC3 pairwise LMM matches Pillar 1 within $\pm 0.005$ held-out $\Delta R^2$ across cohorts with no censoring/calibration advantage, **KILL Pillar 1** (zero Stage-2 Rust code).

*(Track-level Go / Pivot / Kill Decision Matrix is registered identically in `ROADMAP.md`.)*

---

## 6. Risk Register

| Risk Area | Concrete Mitigation Built Into `CP0`–`CP1` |
|---|---|
| **Circular-chromosome proximal contamination / MDR clade absorption** | `K_LRO` excludes all panel loci $\pm W_{\text{rec}}$ + PE/PPE; REML variance components fitted conditional on additive resistome baseline; $\hat h^2_{\text{LRO}}(e)$ reported on every audit |
| **Order-1 main effects leaking into Order-2/3 tests** | Exact per-shape Cholesky projection $P_{V,S}$ (verified against `WEFT v1.0.0` on diagonal fixtures) + `--no-main-projection` oracle-fail |
| **MIC floor/ceiling phantom epistasis & bimodal heteroscedasticity** | Interval-censored Tobit-LMM Fisher score residuals + HC2/HC3 sandwich + decomposed kinship-wild max-$T$ bootstrap + `cell_floor_frac`/`cell_ceil_frac` quarantine + `--gaussian-mvn` oracle-fail |
| **Empty cells & kb-scale HGT block unidentifiability (Wadsworth trap)** | Exact `df_int`, `eff_clades`, `top2_clade_var_frac`, `same_hgt_block` certificates + Gate 2 paired discrimination test |
| **Clonal/transmission leakage across splits or OOF ML audits** | Atomic clade-blocked geographic/study splits (`splits/SPLIT_PROTOCOL.md`) + first-line vault guard + phylogeny-blocked CV for external ML predictors |
| **Double-dipping in locus selection** | Frozen external locus panels (WHO Catalogue / pre-registered resistome); zero `DEV`-selected nomination on the same split |
| **Redundancy with simple pairwise LMM (`pyseer`/GEMMA)** | Existential Gate 4 head-to-head against 20-line Gaussian LMM & 30-line HC3-sandwich LMM with binding Hard Kill rule |
