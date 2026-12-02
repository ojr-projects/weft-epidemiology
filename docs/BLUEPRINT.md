# `WEFT-Epidemiology` — Scientific Blueprint, Mathematical Specification & Kill-Gate Registry

> **Origin:** Motivated by testing whether `WEFT` (`v1.0.0`, `../WEFT` @ `587df09`) can be radically reconfigured for long-range bacterial epistasis in molecular epidemiology, benchmarked conceptually against Skwark, Croucher, Aurell & Corander (2017, *PLOS Genetics*, `DOI: 10.1371/journal.pgen.1006508`) and Wadsworth, Arnold, Abdul Sater & Grad (2018, *mBio*, `DOI: 10.1128/mBio.01419-18`).
> **Scope (Post Pass-0 Reconfiguration, 2026-12-02):** Stage 1A (`CP0`–`CP1`) focuses strictly on **one core estimator** — **Pillar 1 (`LMM-Residual WEFT`)** (including embedded Sub-arm 1B paired multi-drug $\Delta y$ and Sub-arm 1C focal-locus screening) — tested against **four pre-registered kill gates** including an exhaustive 8-cell Gate-4 value-over-incumbent partition. **Pillar 2 (`Phylo-Origin-WEFT`, strictly clonal *M. tuberculosis*)** is fully pre-registered below (including Steer-5 power, stratification-fallback, and variance-floor rules) and **deferred to Stage 1B / Stage 2** strictly gated on Pillar 1 achieving Full Go at Gate 4 (per Fable Pass-0 Steer 10).
> **Standing Constraint:** **ZERO CRISPR-Cas real-data analyses.** All hypotheses below are **Untested Pre-`CP1`** and all external dataset URLs/sizes/schemas are **`[agent-web]` Unverified Pre-`CP0`** until probed live by `pilot/cp0_verify_datasets.py`.

---

## 1. Competitive Landscape, Explicitly Killed Regimes & Untested Hypotheses

### A. Regimes Explicitly Killed / Out-of-Scope Pre-Pass-0 (`docs/PRE_PASS0_REVIEWS.md`)
1. **Unsupervised, phenotype-free pairwise bacterial GWES (`Skwark et al. 2017` literal task):** On a 1-sample cohort, order-2 IPF matching 1D marginals reduces identically to scaled Mutual Information ($G^2_{ij} = 2N\,\hat I(X_i; X_j)$), duplicating `SpydrPick` (Pensar et al. 2019) and `LDWeaver` (Mallawaarachchi et al. 2024) while losing `SuperDCA`'s (Puranen et al. 2018) global inverse-covariance disentanglement.
2. **Observational conjuring of cis-HGT block epistasis with empty cells (`Wadsworth et al. 2018` GISP $n=1{,}102$):** Reported cell counts (`n_10 = 0`, 109 full-length mosaic `mtrD`, 29 `mtrp+mtrD`, 9.5–31.4 kb transformation tracts — to be confirmed directly against raw GISP files at `CP0`) yield unweighted bipartite cycle rank $\beta_1 = 3 - 3 = 0 \implies F_2 \equiv 0$. Observational statistics must **certify unidentifiability** (`beta1 == 0`, `df_int_eff == 0`), not hallucinate epistasis.
3. **Standalone tip-level IPF `Epi-dd` (pre- vs. post-vaccine/guideline, invasive vs. carriage, independent-cohort multi-drug):** Killed by the **Subclade-Expansion Mixture Counterexample** (`docs/PRE_PASS0_REVIEWS.md` §2): expansion of a derived subclone inside clonal stratum $s$ shifts $P_s(\cdot \mid c)$ as an additive mixture violating log-odds collapsibility ($\Delta\theta = +2.418$, $11.2\times$ spurious OR shift with zero epistasis) while informative lineages collapse to $S_{\text{eff}} \in [0, 5]$. Paired multi-drug outcomes on the same isolates also violate independent-cohort IPF assumptions. *(Rescued kernels folded into Pillar 1 as Sub-arms 1B & 1C.)*
4. **Tip-level `L = 64–300` pure order-3 genotype $G^2_{(3)}$:** Killed simultaneously by **Fréchet–Hoeffding power bounds** and the **Neutral Clade-Marginalization Bias Theorem** (neutral 2–4 clade trees with zero epistasis induce $\text{OR}_3 = 25.8\text{–}92.2$ that scalar $N_{\text{eff}}$ never removes).
5. **Pairwise discrete `Branch-WEFT` novelty & recombinogenic branch-anchoring:** Duplicates `epics`/`epocs` (`EvoScope`, Behdenna et al. 2016 *Syst Biol*) and `Kryazhimskiy et al. (2011)`; `Gubbins`/`ClonalFrameML` recombination masking creates a Catch-22 on *S. pneumoniae* and *N. gonorrhoeae*.

### B. Untested Hypotheses (Stage-1A Pillar 1 & Deferred Stage-2 Pillar 2)
- **Stage-1A Pillar 1 (`LMM-Residual WEFT` — Clinical AMR Residual Auditing, Paired Multi-Drug $\Delta y$ & Focal-Locus Epistasis):**
  - *Incumbent gap:* Bacterial GWAS tools (`pyseer`, `treeWAS`, `Bugwas`, `DBGWAS`) are predominantly additive order-1 tests; Schubert et al. (2019) and simple pairwise LMMs are biallelic ($q=2$), order-2 only, and unadjusted for MIC floor/ceiling censoring and bimodal heteroscedasticity; deployed clinical AMR catalogs (WHO Catalogue / TB-Profiler / ResFinder) and ML predictors (XGBoost / RF) lack calibrated order-decomposed residual audits separating missed main effects, pure epistasis, censoring artifacts, and clonal heritability.
  - *Hypothesis (Untested Pre-`CP1`):* Combining Leave-Resistome-Out kinship (`K_LRO`), per-shape Cholesky projection $P_{V,S}$ across mixed alphabets ($q \in \{2,3,4\}$) up to targeted order-3, interval-censored Tobit-LMM / Logistic-LMM Fisher score residuals, HC2/HC3 sandwich + decomposed kinship-wild max-$T$ bootstrap, and explicit quantitative identifiability/censoring certificates (`beta1`, `df_int_eff`, `rho_info`, `eff_clades`, `top2_clade_var_frac`, `cell_ceil_frac_max`, `cell_floor_frac_nonbase_max`) will beat homoscedastic Gaussian LMMs on real-MIC null calibration and beat a 30-line HC3-sandwich pairwise LMM on $\ge 2$ of: ceiling censoring control, multi-allelic/order-3 held-out $\Delta R^2$ or clinical ME/VME reduction, and negative-control quarantine precision.
- **Deferred Stage-2 Pillar 2 (`Phylo-Origin-WEFT` — Independent-Origin Sister-Clade Continuous $\Delta\log_2(\text{MIC})$ Contrasts, Clonal *M. tb* Only):**
  - *Hypothesis (Untested; Locked Pre-Stage-2 Until Pillar 1 Clears Gate 4):* On the strictly clonal, zero-recombination *M. tuberculosis* CRyPTIC phylogeny over the frozen external WHO Catalogue locus panel (zero `DEV` double-dipping), non-overlapping independent-acquisition sister-clade contrasts directly test whether acquiring mutation $g_0$ shifts $\log_2(\text{MIC})$ non-additively conditional on pre-existing background $x_i$, providing phylogenetic confirmation complementary to Pillar 1.

---

## 2. Exact Mathematical Specification

### A. Pillar 1 — `LMM-Residual WEFT` (Stage-1A Sole Core Estimator)

#### 1. Feature Representation (Arbitrary kb–Mb Coordinates, Mixed Alphabet $q \in \{2, 3, 4\}$)
Let $N$ isolates carry a pre-registered panel of $L$ loci/domains (e.g., $L \le 64$ resistome/domain/ancestry slots, or $L \le 200$ focal-anchored pairs in Sub-arm 1C), spanning arbitrary chromosomal distances (kb–Mb) and accessory/plasmid presence, with cardinality $q_j \in \{2, 3, 4\}$:
- $q_j = 2$: binary variant, gene LoF, promoter mutation, or accessory gene/plasmid presence;
- $q_j = 3$: `{Ref, Alt, Missing/Other}` or `{WT, minor-allele-1, minor-allele-2}`;
- $q_j = 4$: semantic evolutionary-ancestry/functional state (e.g., for *N. gonorrhoeae* `mtr` tiles: `0 = WT`, `1 = N. meningitidis-like mosaic`, `2 = N. lactamica-like mosaic`, `3 = other commensal / classic non-mosaic derepressor or LoF`).

#### 2. Leave-Resistome-Out Kinship (`K_LRO`) & Null Variance Estimation
Construct **one fixed kinship matrix $K_{\text{LRO}}$** from genome-wide core SNPs **excluding all $L$ panel loci plus a species-specific LD/HGT buffer $\pm W_{\text{rec}}$**:
- Recombinogenic pathogens (*N. gonorrhoeae*, *S. pneumoniae*): $W_{\text{rec}} = 50\text{ kb}$ around every panel locus.
- Strictly clonal *M. tuberculosis*: $W_{\text{rec}} = 5\text{ kb}$ around all WHO Catalogue AMR genes + standard PE/PPE/repeat mask.

Eigendecompose $K_{\text{LRO}} = U \Lambda U^\top$ **once**. Estimate null variance components $(\hat\sigma_g^2, \hat\sigma_e^2)$ via REML conditional on an additive resistome baseline $X_{\text{base}}$ (or, when auditing a fixed external predictor $\hat f(x)$, on $e_i = y_i - \hat f(x_i)$, reporting residual clonal heritability $\hat h^2_{\text{LRO}}(e) = \hat\sigma_g^2 / (\hat\sigma_g^2 + \hat\sigma_e^2)$). For trained ML predictors (`pyseer` ElasticNet, XGBoost), $\hat f(x_i)$ MUST be strictly **phylogeny-blocked out-of-fold** (never random $k$-fold CV).

#### 3. Interval-Censored Tobit-LMM & Logistic-LMM Fisher Score Residuals
Clinical MICs are discrete 2-fold dilutions observed as intervals $y_i^* \in (a_i, b_i]$ on the $\log_2(\text{MIC})$ scale ($a_i = -\infty$ for left-censored floor `<= c_min`; $b_i = +\infty$ for right-censored ceiling `> c_max`):
- **Quantitative Interval-Censored MICs:** Under the null Tobit-LMM ($y_i^* = \eta_i + g_i + \varepsilon_i$, $g \sim \mathcal{N}(0, \sigma_g^2 K_{\text{LRO}})$, $\varepsilon \sim \mathcal{N}(0, \sigma_e^2 I)$), the exact conditional score residual and working Fisher weight are:
  $$s_i = \frac{\phi\!\left(\frac{a_i - \hat\eta_i - \hat g_i}{\hat\sigma_e}\right) - \phi\!\left(\frac{b_i - \hat\eta_i - \hat g_i}{\hat\sigma_e}\right)}{\hat\sigma_e \left[\Phi\!\left(\frac{b_i - \hat\eta_i - \hat g_i}{\hat\sigma_e}\right) - \Phi\!\left(\frac{a_i - \hat\eta_i - \hat g_i}{\hat\sigma_e}\right)\right]} = \frac{\mathbb{E}[y_i^* - \hat\eta_i - \hat g_i \mid y_i^* \in (a_i, b_i]]}{\hat\sigma_e^2}, \qquad w_i = -\frac{\partial s_i}{\partial \eta_i} \ge 0.$$
  Both $s_i \to 0$ and $w_i \to 0$ smoothly for deeply right-censored observations ($\alpha = (c_{\max} - \hat\eta_i)/\hat\sigma_e \to -\infty$). For numerical invertibility in $V_W = \hat\sigma_g^2 K_{\text{LRO}} + W_{\text{floor}}^{-1}$, apply the **pre-registered working-weight floor** $w_{i,\text{floor}} = \max(w_i, w_{\min})$ with **$w_{\min} = 10^{-4}$** (while recording raw $w_i < 0.05$ as censored/low-information).
- **Binary R/S Outcomes:** Logistic-LMM (GMMAT/PQL) with $s_i = y_i - \hat\pi_i$ and $w_i = \hat\pi_i(1-\hat\pi_i)$ (same $w_{\min} = 10^{-4}$).
- **Sub-arm 1B (Paired Multi-Drug Differential Pleiotropy):** For paired drugs $(A, B)$ on the same $N$ isolates (RIF vs. RFB, LEV vs. MXF, INH vs. ETH in CRyPTIC *M. tb*), compute standardized Tobit latent/uncensored within-isolate differences $\Delta y_i = z_A(i) - z_B(i)$ (with explicit sensitivity mask excluding doubly-censored isolates) and run through the exact same Pillar 1 estimator.
- **Sub-arm 1C (Focal-Locus Conditional Epistasis):** Restrict order-2 shapes to pairs $(i, k_0)$ containing a pre-registered primary resistance driver $k_0 \in \{\text{rpoB}, \text{katG}, \text{gyrA}, \text{mtrR}, \text{23S}\}$, plus pre-registered targeted small-panel ($L \le 12$) order-3 shapes (`penA × porB × mtrR`).

#### 4. Per-Shape Cholesky Projection $P_{V,S}$, Dual Rank Fields (`beta1` vs. `df_int_eff`) & HC3 Score Statistic (Steer 3 Fix)
Let $V_W = \hat\sigma_g^2 K_{\text{LRO}} + W_{\text{floor}}^{-1}$ and $V_I = \hat\sigma_g^2 K_{\text{LRO}} + \hat\sigma_e^2 I$ (uncensored reference covariance). For **each individual shape** $S = (i, j)$ (order 2) or $(i, j, k)$ (order 3):
1. Construct the shape's **own** lower-order additive design $X_S = [\mathbf{1}, D_i, D_j]$ (order 2, $\le 7$ columns) or $X_S = [\mathbf{1}, D_i, D_j, D_k, D_{ij}, D_{ik}, D_{jk}]$ (order 3, $\le 37$ columns) and pure-interaction block $Z_S$ ($\le 9$ or $\le 27$ columns).
2. Whiten $\tilde y = V_W^{-1/2} y_{\text{eff}}$, $\tilde X_S^{(W)} = V_W^{-1/2} X_S$, $\tilde Z_S^{(W)} = V_W^{-1/2} Z_S$, and compute the uncensored reference projection $\tilde Z_{S,\perp}^{(W=I)} = M_{\tilde X_S^{(I)}} V_I^{-1/2} Z_S$.
3. Solve the tiny per-shape Cholesky projection $M_{\tilde X_S^{(W)}} = I - \tilde X_S^{(W)} (\tilde X_S^{(W)\top} \tilde X_S^{(W)})^+ \tilde X_S^{(W)\top}$ (verified to `< 1e-8` parity against `WEFT v1.0.0` `hoeffding.rs` on uncorrelated diagonal fixtures at `CP0`), obtaining $\tilde Z_{S,\perp}^{(W)} = M_{\tilde X_S^{(W)}} \tilde Z_S^{(W)}$ and $\tilde r_S = M_{\tilde X_S^{(W)}} \tilde y$.
4. **Emit two strictly separate rank fields (Steer 3 Fix):**
   - **`beta1(S)`:** Unweighted combinatorial cell-support cycle rank ($\beta_1 = n_{\text{nonempty}} - (n_{\text{rows}} + n_{\text{cols}} - c)$ for order 2; unweighted design interaction rank for order 3).
   - **`df_int_eff(S; \tau)` (Primary Identifying Degrees of Freedom):** Effective numerical rank of the **weighted, projected interaction block** $\tilde Z_{S,\perp}^{(W)}$ relative to the uncensored reference norm $\sigma_0(S) = \max\!\left(\sigma_1(\tilde Z_{S,\perp}^{(W=I)}),\; 10^{-12}\right)$:
     $$\text{df}_{\text{int,eff}}(S; \tau) = \#\left\{k : \sigma_k\!\left(\tilde Z_{S,\perp}^{(W)}\right) \ge \tau \cdot \sigma_0(S)\right\}, \qquad \tau = 0.10 \text{ (pre-registered primary)},$$
     together with the continuous **effective information ratio** $\rho_{\text{info}}(S) = \sigma_{\min}^{+}(\tilde Z_{S,\perp}^{(W)}) / \sigma_0(S)$ (zero if $\text{df}_{\text{int,eff}} = 0$). On a ceiling-saturated cell where $w = 0.0133$ drops $\sigma_1$ by $19.5\times$ ($\sigma_1/\sigma_0 = 0.0513 < 0.10$), `beta1 = 1` while `df_int_eff = 0` — making the divergence explicit rather than silent. Gate 2 reports sensitivity across $\tau \in \{0.05, 0.10, 0.20\}$.
   - Whenever `df_int_eff(S; 0.10) == 0`, set $T_S = 0$ and mark the shape `unidentifiable`.
5. Compute the **HC3 heteroscedasticity-robust score/Wald statistic** on the retained $\text{df}_{\text{int,eff}}$-dimensional right singular subspace of $\tilde Z_{S,\perp}^{(W)}$:
   $$T_S = (\tilde Z_{S,\perp}^\top \tilde r_S)^\top \, \widehat\Sigma_{S,\text{HC3}}^{-1} \, (\tilde Z_{S,\perp}^\top \tilde r_S), \qquad \widehat\Sigma_{S,\text{HC3}} = \sum_{n=1}^N \frac{\tilde r_{S,n}^2}{(1 - h_{S,nn})^2} \, \tilde z_{S,\perp,n}\tilde z_{S,\perp,n}^\top.$$
   *(Order-decomposed auditing: Order-1 misses in an external predictor $\hat f$ are tested separately via $X_i$ and projected out by $M_{\tilde X_S^{(W)}}$ before testing Order-2/3.)*

#### 5. Decomposed Kinship-Wild Max-$T$ Calibration & Quantitative Certificates (Steers 4 & 9 Fixes)
Generate $R = 2{,}000$ **Decomposed Kinship + Wild (Mammen/Rademacher) Bootstrap** replicates under the fitted additive null:
$$y^{(b)} = \hat\mu_{\text{null}} + \hat\sigma_g L_{K_{\text{LRO}}} z_g^{(b)} + w^{(b)} \odot \hat\varepsilon_{\text{BLUP}}, \qquad z_g^{(b)} \sim \mathcal{N}(0, I_N),\; w_i^{(b)} \in \{-1, +1\} \text{ (or Mammen)},$$
applying the exact interval censoring operator (for Tobit mode) and evaluating $M_k^{(b)} = \max_{|S|=k} T_S^{(b)}$ per order $k$ for Westfall–Young max-$T$ FWER + Knijnenburg GPD deep-tail calibration.

Every tested shape $S$ emits **explicit, separately defined quantitative certificates** (with pre-registered quarantine thresholds):
1. **`beta1` & `df_int_eff` & `rho_info`:** Unweighted support rank vs. weighted effective rank ($w_{\min}=10^{-4}, \tau=0.10$). **Quarantine if `df_int_eff == 0`.**
2. **`eff_clades(S)` (Ridge-Regularized Effective Phylogenetic Sample Size — Steer 9 Fix):** For each interaction cell $c$ with isolate index set $I_c$ ($|I_c| \ge 1$), form the strictly positive-definite ridge-regularized kinship sub-block
   $$\widetilde K_{cc} = K_{\text{LRO}, cc} + \lambda_K I_{|I_c|}, \qquad \lambda_K = 10^{-3} \text{ (pre-registered constant; flag condition number } \kappa(\widetilde K_{cc}) > 10^6\text{)},$$
   and compute cell effective clade count $n_{\text{eff}}(c) = \mathbf{1}_{|I_c|}^\top \widetilde K_{cc}^{-1} \mathbf{1}_{|I_c|} \in [1, |I_c|]$ (for $m$ identical clones $K_{cc} = \mathbf{1}\mathbf{1}^\top$, $n_{\text{eff}}(c) = m/(m + 10^{-3}) \approx 1.00$). **Cell-to-shape aggregation rule:**
   $$\text{eff\_clades}(S) = \min_{c \in \mathcal{C}_{\text{int}}(S)} n_{\text{eff}}(c),$$
   where $\mathcal{C}_{\text{int}}(S)$ is the set of non-baseline / off-diagonal identifying cells with nonzero leverage in $\tilde Z_{S,\perp}^{(W)}$ (for a $2 \times 2$ biallelic pair, specifically $\min\{n_{\text{eff}}(1,0), n_{\text{eff}}(0,1), n_{\text{eff}}(1,1)\}$). **Quarantine if `eff_clades < 3.0`.**
3. **`top2_clade_var_frac(S)` (Leave-Top-2-Clades-Out Statistic Drop — Distinct Formula, Steer 9 Fix):** Partition isolates into deterministic `CP0` phylogenetic clades $g \in \{1, \dots, G\}$ (BAPS / PopPUNK / sub-lineage clusters defined at `CP0`). Identify the two clades $g_1, g_2$ whose individual removal produces the largest drops in $T_S$, and compute:
   $$\text{top2\_clade\_var\_frac}(S) = \begin{cases} 1.0 & \text{if } T_S = 0 \text{ or } \text{df}_{\text{int,eff}}^{(-g_1,-g_2)} = 0, \\ \max\!\left(0,\; 1 - \dfrac{T_S^{(-g_1, -g_2)}}{T_S}\right) & \text{otherwise.} \end{cases}$$
   **Quarantine if `top2_clade_var_frac > 0.85`.**
4. **Censoring Certificates (`cell_ceil_frac(c)`, `cell_ceil_frac_max`, & `cell_floor_frac_nonbase_max` — Steers 4 & 13 Fixes):**
   - For any populated interaction cell $c$, define **`cell_ceil_frac(c)`** as the fraction of isolates in cell $c$ whose observed MIC is right-censored at the assay ceiling (`> c_max`), and **`cell_floor_frac(c)`** as the fraction left-censored at the assay floor (`<= c_min`). On a biallelic $2 \times 2$ control pair, `cell_ceil_frac(1,1)` is `cell_ceil_frac(c)` evaluated at the double-mutant cell $c = (1,1)$; on a multi-allelic ($q \in \{3, 4\}$) shape, the `CP0` abort rule evaluates `cell_ceil_frac(c_primary)` on the **pre-registered primary double-mutant control cell** $c_{\text{primary}}$ (e.g., `(mosaic penA, mut porB, mut mtrR)`).
   - `cell_ceil_frac_max` = $\max_c \text{cell\_ceil\_frac}(c)$ across all populated interaction cells of shape $S$;
   - `cell_floor_frac_nonbase_max` = $\max_{c \neq (0,\dots,0)} \text{cell\_floor\_frac}(c)$ across all non-baseline cells of shape $S$ (excluding the wild-type baseline `(0,...,0)` cell, which is naturally left-censored on susceptible isolates).
   - **Pre-registered per-shape quarantine thresholds:** Quarantine if **`cell_ceil_frac_max >= 0.50`** OR **`cell_floor_frac_nonbase_max >= 0.90`**.
5. **`same_hgt_block` (Descriptive Annotation ONLY — Excluded From Gate-2 Credit, Steer 2 Fix):** Boolean flag indicating cis-locus pairs within $50\text{ kb}$ (recombinogenic species) or co-located on the same plasmid/ICE. Reported strictly for biological interpretation; never credited as statistical discrimination.
6. **`h2_LRO_resid`:** Residual clonal heritability $\hat h^2_{\text{LRO}}(e)$ on external predictor audits (warning whenever $> 0.85$).

---

### B. Pillar 2 — `Phylo-Origin-WEFT` (Deferred to Stage 1B / Stage 2; Fully Pre-Registered Per Steer 5)

*Unlocked ONLY if Pillar 1 achieves Full Go at `CP1` Gate 4 (per Steer 10). Restricted strictly to clonal, zero-recombination *M. tuberculosis* (CRyPTIC) over the frozen external WHO Catalogue locus panel (zero `DEV` double-dipping).*

1. **Non-Overlapping Independent-Origin Sister-Clade Contrasts:** Reconstruct discrete ancestral states (`PastML`/parsimony, dropping ambiguous nodes) for each focal WHO mutation $g_0$. Extract all $M_{g_0}$ **phylogenetically non-overlapping** independent $0 \to 1$ acquisition clades paired with their closest mutation-free ancestral/sister wild-type clade (disjoint tip sets $\implies$ strictly independent contrasts).
2. **Variance-Shrunk Clade Weight $w_e$ (Steer 5 Fix — Finite for Singletons & Size-2 Clades):** For acquisition clade $e$ with $n_{\text{gain}}(e) \ge 1$ tips and sister clade with $n_{\text{sis}}(e) \ge 1$ tips, compute $\Delta y_e = \bar y_{\text{gain}}(e) - \bar y_{\text{sis}}(e)$ (Tobit latent means or uncensored interior medians) and Empirical-Bayes shrunk inverse-variance weight $w_e = 1 / \hat v_e$:
   $$\hat v_e = \frac{\tilde s^2_{\text{gain}}(e)}{n_{\text{gain}}(e)} + \frac{\tilde s^2_{\text{sis}}(e)}{n_{\text{sis}}(e)}, \qquad \tilde s^2_{\text{clade}} = \frac{\nu_0 \hat\sigma^2_{\text{assay}} + (n - 1) s^2_{\text{clade}}}{\nu_0 + (n - 1)},$$
   with **pre-registered constants fixed at `CP0`**: prior pseudocount $\nu_0 = 4$ and assay dilution variance floor $\hat\sigma^2_{\text{assay}} = 0.25$ ($\text{SD} = 0.5\ \log_2$ dilution; so a singleton clade $n=1$ cleanly receives $\tilde s^2 = 0.25$, never undefined or explosive!).
3. **Deterministic 3-Tier Stratification Fallback Rule (Steer 5 Fix — Selected Strictly From Origin Counts Before Viewing $\Delta y_e$):**
   - **Tier 1 (`4 parent-branch-length quartiles × 4 major lineages = 16 strata`):** Used iff $\ge 80\%$ of populated strata hold $\ge 2$ origins AND total within-stratum permutation support $\prod_s n_s! \ge 10^5$.
   - **Tier 2 Fallback (`4 major lineages only`, or `4 branch-length quartiles only` if $< 2$ lineages have $\ge 4$ origins):** Selected deterministically whenever Tier 1 fails the support rule, provided $\prod_s n_s! \ge 10^4$ and every retained stratum holds $\ge 2$ origins.
   - **Tier 3 Abort:** If Tier 2 fails $\prod_s n_s! \ge 10^4$, drop focal mutation $g_0$ before testing.
4. **Pre-Registered Pillar-2 `CP0`-Equivalent Abort Rules (Evaluated Per Focal Mutation $g_0$ on `DEV` Before Any Positive Test):** Drop $g_0$ if `M_{g_0} < 32`, OR `min_origins_per_stratum < 2` after Tier-2 fallback, OR `MDE_80%_origin > 1.5` $\log_2$ MIC dilutions, OR `MDE_80%_dR2 > 0.015` (for $\Delta R^2$-scored focal arms). Calibrate by within-stratum Westfall–Young max-$T$ permutation ($R = 2{,}000$) and benchmark against additive LMM and `treeWAS`/`epics`-style baselines.

---

## 3. Stage-1 vs. Stage-2 Engine Boundaries (Aligned with `ROADMAP.md`)

- **Stage 1A (`CP0`–`CP1`, NumPy/SciPy Python Prototype Pattern per `docs/META_PLAN.md` §2 Layer-1 Tracks 2/3/5 — Zero Rust Forks):**
  - Strictly **1 core estimator (`LMM-Residual WEFT`)** implemented in Python/NumPy/SciPy (`pilot/`), verifying `< 1e-8` numerical parity of the per-shape Cholesky projection kernel against frozen read-only `WEFT v1.0.0` (`../WEFT` @ `587df09`) on diagonal/uncorrelated fixtures (`pilot/cp0_verify_parity.py`).
  - Zero modifications to `../WEFT`. Zero Rust forks until `CP1` (including exhaustive Gate 4) clears.
- **Stage 2 (`CP2+`, Strictly Gated on `CP1` Full-Go Sign-Off):**
  - Build sovereign bit-transposed SIMD Rust crate `weft-epi` (optionally sharing `gpd`/`eb` utilities from `weft-core`) and unlock Pillar 2 (`Phylo-Origin-WEFT`) confirmation strictly on clonal *M. tb*.

---

## 4. Candidate Public Datasets (`[agent-web]` — Unverified Pre-`CP0`)

> **Verification Law (`AGENTS.md` §2.7):** None of the URLs, byte sizes, schemas, GISP cell counts, or sample counts below have been live-probed by committed code yet. During `CP0`, `pilot/cp0_verify_datasets.py` MUST verify every live URL, header, row count, core-SNP matrix availability for `K_LRO`, MIC censoring fraction, total byte size (`< 15 GB` ceiling), and transfer rate before locking manifests.

1. **Primary Cohort 1 — CRyPTIC *Mycobacterium tuberculosis* (`[agent-web]`, Unverified Pre-`CP0`):**
   - **Candidate Sources:** EMBL-EBI FTP (`ftp.ebi.ac.uk/pub/databases/cryptic/release_june2022/reuse/CRyPTIC_reuse_table_20221019.csv` & `pubs/gwas2022/`) and Zenodo CC-BY 4.0 (`zenodo.org/records/15679731`, schema `15679730`: `GENOMES.csv.gz`, `MUTATIONS.csv.gz`, `VARIANTS.csv.gz`, `DST_MEASUREMENTS.csv.gz`).
   - **Candidate Scale:** $N \approx 12{,}289\text{–}15{,}211$ isolates, 13 paired quantitative UKMYC5/6 MICs, $\sim 3.5\text{–}5.0\text{ GB}$ compressed.
   - **`CP0` Must-Verify Checks:** Confirm genome-wide core SNPs (or precomputed kinship/phylogeny) outside WHO candidate genes for `K_LRO`; measure exact per-drug floor/ceiling censoring fractions; confirm site/country & lineage columns; measure `n_11`, `eff_clades`, `MDE_80%_dilutions`, `MDE_80%_dR2`, and `MDE_80%_ME` for `Rv0678 × mmpL5/mmpS5` and `eis` promoter × `eis` LoF.
2. **Primary Cohort 2 — *Neisseria gonorrhoeae* GISP + External Confirmatory (`[agent-web]`, Unverified Pre-`CP0`):**
   - **Candidate Sources:** GISP ($n = 1{,}102$, Grad et al. 2016 *JID* / Wadsworth et al. 2018 *mBio* / Schubert et al. 2019 *Nat Microbiol*) via `Zenodo 2618836` & `github.com/c2-d2/rase-db-ngonorrhoeae-gisp` ($\sim 0.7\text{–}1.0\text{ GB}$); external non-US validation via Schubert et al. (2019) $n=495$ / Euro-GASP / Ma et al. (2020, `github.com/gradlab/mtrD-resistance`).
   - **`CP0` Must-Verify Checks:** Directly confirm raw GISP `mtrp`/`mtrD` cell counts (`n_10`, `n_01`, `n_11`), BAPS clusters, quantitative MIC columns, and `< 15 GB` packaged availability of the external non-US `VAULT_FINAL` cohort.
3. **Conditional Cohort 3 — *Streptococcus pneumoniae* (`[agent-web]`, Unverified Pre-`CP0` — Drop at `CP0` If `> 15 GB`):**
   - **Candidate Sources:** CDC ABCs / GPS quantitative $\beta$-lactam broth-microdilution MICs + `pbp1a/2b/2x` alleles (`pathogenwatch-oss/spn-resistance-pbp`), plus Massachusetts ($n = 616$, `figshare.com/files/14091179`, `pyseer_tutorial.tar.bz2`, `< 1 GB`) strictly as external geographic `VAULT_FINAL` holdout. *(Maela $N = 3{,}085$ uses binary 1 µg oxacillin disc diffusion as primary screen and is NOT assumed quantitative.)*

---

## 5. Pre-Registered Stage-1A Gates (`CP0` & `CP1`, Synchronized 1-to-1 with `ROADMAP.md`)

### Checkpoint `CP0` — Live Verification, Assumed Control Effect Sizes, Commensurate Abort Rules & Gate 1 Null-Oracle Lock

#### Assumed Biological Effect Sizes for Primary Controls (Steer 7 — For Auditable `MDE_80%` Power Pre-Checks)
| Primary Control Arm | Pathogen & Drug | Assumed Interaction Effect Size (Source — `[inference; verify in CP0]`) | Primary `CP1` Currency |
|---|---|---|---|
| `Rv0678 × mmpL5/mmpS5` | *M. tb* (BDQ / CFZ) | Masking reversion $|\Delta_{\text{int}}| \approx 2.0\text{–}3.0\ \log_2$ dilutions (4–8× reversion to susceptible; CRyPTIC 2022 / WHO Catalogue v2) | Clinical **ME reduction** ($\ge 1.0\%$) + `MDE_80%_dilutions <= 1.5` |
| `eis` promoter × `eis` LoF | *M. tb* (KAN) | Masking reversion $|\Delta_{\text{int}}| \approx 2.0\text{–}3.0\ \log_2$ dilutions (4–8× reversion; WHO Catalogue v2) | Clinical **ME reduction** ($\ge 1.0\%$) + `MDE_80%_dilutions <= 1.5` |
| `porB (penB) × mtrR` | *N. gonorrhoeae* (PEN / CRO / CFM) | Obligate synergy $|\Delta_{\text{int}}| \approx 1.5\text{–}2.5\ \log_2$ dilutions (Olesky et al. 2006) | Held-out **$\Delta R^2 \ge 0.015$** + `MDE_80%_dilutions <= 1.5` |
| `gyrA × parC` | *N. gonorrhoeae* (CIP) | Stepwise synergy $|\Delta_{\text{int}}| \approx 2.0\text{–}4.0\ \log_2$ dilutions (Schubert et al. 2019) | Held-out **$\Delta R^2 \ge 0.015$** + `MDE_80%_dilutions <= 1.5` |
| `penA × porB × mtrR` ($L \le 12$) | *N. gonorrhoeae* (CRO / CFM / PEN) | Multi-allelic order-3 $|\Delta_{\text{int}}| \approx 1.5\text{–}2.5\ \log_2$ dilutions (Grad et al. 2016 / Schubert et al. 2019) | Held-out **$\Delta R^2 \ge 0.015$** + `MDE_80%_dilutions <= 1.5` |

#### `CP0` Pre-Registered Abort Rules (Evaluated on `DEV` Before Touching `CP1` Positive Data — Steers 4 & 7)
Drop any pathogen/drug/control arm before `CP1` if ANY of the following holds:
- `N_dev < 500`, OR
- `n_11 < 10`, OR
- `eff_clades < 3.0`, OR
- `cell_ceil_frac(1,1) >= 0.80` OR `cell_floor_frac_nonbase_max >= 0.90`, OR
- `MDE_80%_dilutions > 1.5` $\log_2$ MIC dilutions, OR
- For $\Delta R^2$-scored arms: `MDE_80%_dR2 > 0.015`; for rare clinical masking arms (`Rv0678 × mmpL5`, `eis`): `MDE_80%_ME > 0.010` (minimum detectable Major-Error reduction at 80% power).

#### Gate 1 — Real-Genome / Real-MIC Neutral-Panel Nulls + 5 Toggle-Off Oracle-Fails (Steer 8 Fix)
- **Unit of Replication:** One **disjoint neutral synonymous core-SNP panel** $p \in \{1, \dots, P_{\text{panels}}\}$ ($L = 64$ loci per panel, non-overlapping windows $\ge 50\text{ kb}$ apart in recombining species / disjoint core SNPs in *M. tb*, MAF- and clade-matched, $> 100\text{ kb}$ from all AMR genes), $P_{\text{panels}} = 100$, tested against real observed discrete/censored `DEV` MICs. Report **per-drug panel-level FWER** and **drug-averaged FWER with a panel-cluster-bootstrap 95% CI** (resampling panels with replacement to account for cross-drug dependence within panels). Pair with $M_{\text{syn}} = 500$ **independent-trait** synthetic additive-polygenic + 20–30 kb HGT + censored-MIC stress replicates on the real genotype matrix & tree (exact binomial SE $= 0.0098$).
- **Pre-Registered Pass / Expand / Fail Rule (Zero CI-Straddling Ambiguity):**
  - **PASS:** Real-MIC panel-clustered point estimate $\hat\alpha \le 0.065$ **AND** upper 95% CI $\le 0.090$ **AND** independent-trait synthetic $\hat\alpha_{\text{syn}} \le 0.065$ (upper 95% CI $\le 0.080$).
  - **ADD-PANELS (one pre-registered expansion only):** If real-MIC $\hat\alpha \le 0.065$ but upper 95% CI $> 0.090$ at $P_{\text{panels}} = 100$, double once to $P_{\text{panels}} = 200$ unused neutral panels and re-apply the exact same pass/fail rule.
  - **FAIL (Hard Stop):** If $\hat\alpha > 0.065$ OR (after any single panel doubling) upper 95% CI $> 0.090$ OR $\hat\alpha_{\text{syn}} > 0.065$.
- **Five Mandatory Same-Code Toggle-Off Oracle-Fails (Each MUST Inflate Empirical FWER $> 0.50$):**
  1. `--no-kinship` ($K = 0$) on real neutral panels vs. real MICs;
  2. `--iid-perm` (naive tip permutation ignoring $K$) on real neutral panels;
  3. `--no-main-projection` (global $P_{V,\mathbf{1}}$ instead of per-shape $P_{V,S}$) under strong additive resistance main effects;
  4. `--gaussian-mvn` (homoscedastic MVN without Tobit/HC3/wild correction) on real/planted ceiling-censored bimodal MICs;
  5. `--no-identifiability-gate` on planted single-clade-locked neutral pairs.

### Checkpoint `CP1` — Real-Data Kill-Gate Smoke Panel (`DEV` + Pre-Registered `VAL_DEV`, Pillar 1 Only)

- **Gate 2 — Paired Identifiability Discrimination on GISP $n = 1{,}102$ (Steers 2 & 3 Fixes):**
  - Emit full per-criterion attribution (`beta1`, `df_int_eff`, `rho_info`, `eff_clades`, `top2_clade_var_frac`, `cell_ceil_frac_max`, `cell_floor_frac_nonbase_max`, `same_hgt_block`) across sensitivity grid $\tau \in \{0.05, 0.10, 0.20\}$. **`same_hgt_block` receives ZERO Gate-2 discrimination credit.**
  - **Empty-cell sub-arm:** binary `(mosaic mtrp, mosaic mtrD)` MUST fire **`beta1 == 0` AND `df_int_eff == 0`**.
  - **BAPS-cluster-locked neutral sub-arm** (`beta1 >= 1`): MUST fire **`eff_clades < 3.0` OR `top2_clade_var_frac > 0.85`**.
  - **Identifiable convergent arm** (`porB × mtrR`, `gyrA × parC`, `penA × mtrR`): MUST clear **`df_int_eff >= 1` AND `eff_clades >= 4.0` AND `top2_clade_var_frac < 0.80`**.
  - **Incumbent Contrast (Mandatory):** Run both Gate-4 incumbent LMMs on the exact same unidentifiable pairs to demonstrate which false pairs incumbents call at `p_adj <= 0.05` while Pillar 1 quarantines them.
- **Gate 3 — Positive-Control Recovery, Discriminative Negative Control, Held-Out $\Delta R^2$ & Clinical ME/VME Audit (Steer 12 Fix):**
  - **Pillar 1A (*M. tb* CRyPTIC):** Recover $\ge 1$ primary masking control (`Rv0678 × mmpL5/mmpS5` on BDQ/CFZ or `eis` promoter × `eis` LoF on KAN, surviving `CP0` aborts) at `p_adj <= 0.05` on `DEV`, replicating in sign on `VAL_DEV` with significant clinical ME/VME reduction (McNemar $p \le 0.01$ and $\ge 1.0\%$ absolute ME/VME drop on WHO/TB-Profiler audit) or held-out $\Delta R^2 \ge 0.015$. Secondary: `embB × embA/ubiA` (EMB) & Tobit-audited `inhA × katG` (INH).
  - **Discriminative Biological Negative Control (`rpoB × rpoC` on CRyPTIC RIF MIC, Steer 12):** Conditioned on exact `rpoB` allele, Pillar 1 MUST stay null (`p_adj > 0.05`) **AND** at least one toggle-off oracle (`--no-main-projection` / `--no-kinship`) or Gate-4 incumbent MUST call `rpoB × rpoC` at `p_adj <= 0.05`. If no broken configuration or incumbent flags it, record it strictly as **`UNINFORMATIVE`** (and exclude it from Gate 4(iii) credit).
  - **Pillar 1A (*N. gonorrhoeae*):** Recover `porB (penB) × mtrR` (PEN/CRO/CFM) and/or `gyrA × parC` (CIP) at `p_adj <= 0.05` replicating in sign on `VAL_DEV`; evaluate targeted small-panel ($L \le 12$) multi-allelic order-3 `penA × porB × mtrR`.
  - **Pillar 1B (Paired Multi-Drug $\Delta y$) & 1C (Focal-Locus Conditional):** Report `DEV` hits (`p_adj <= 0.05`) replicating in sign on `VAL_DEV` (RIF vs. RFB, LEV vs. MXF, INH vs. ETH).
  - **Pillar 1A (*S. pneumoniae*, conditional on surviving `CP0`):** Recover `pbp2x × pbp1a × pbp2b` on CDC ABCs/GPS quantitative $\beta$-lactam MICs.
- **Gate 4 — Exhaustive Value-Over-Incumbent Partition (Steers 4 & 6 Fixes):**
  - Benchmark Pillar 1 head-to-head on identical panels & splits against **(a) 20-line homoscedastic Gaussian pairwise LMM + Bonferroni** and **(b) 30-line HC3-sandwich pairwise LMM + Bonferroni**.
  - **Condition `(a)`:** `Pillar 1 FWER <= 0.065` AND `Gaussian LMM FWER >= 0.25` on real-MIC censored/bimodal nulls.
  - **Criteria `(i)–(iii)` vs. 30-line HC3 LMM (count `k ∈ {0, 1, 2, 3}` passed):**
    - **`(i)` Ceiling-Saturated Censoring Control:** Empirical order-2 FWER on the identical ceiling-saturated stratum ($\hat\eta_{11} > c_{\max} - 1.0$ / ceiling-heavy real drug MICs + additive-truth ceiling stress pairs): `Pillar 1 FWER <= 0.065` vs. `HC3 FWER >= 0.20` (pre-registered margin $\ge 0.135$).
    - **`(ii)` Held-Out Predictive / Clinical Gain:** Multi-allelic / targeted order-3 held-out $\Delta R^2 \ge +0.015$ over HC3 pairwise LMM OR statistically significant clinical ME/VME reduction (McNemar $p \le 0.01$ and $\ge 1.0\%$ absolute drop) on WHO/TB-Profiler/ResFinder audits.
    - **`(iii)` Negative-Control Quarantine Precision:** Strictly higher precision ($\ge +0.10$ precision at matched recall $\ge 0.80$) quarantining discriminative negative controls (BAPS-locked neutral pairs + ceiling-saturated nulls + discriminative `rpoB × rpoC`).
  - **Binding 8-Cell Exhaustive Partition (Identical to `ROADMAP.md`):**
    - `(a) = FAIL` (any `k`): **FULL TRACK KILL**.
    - `(a) = PASS, k = 0`: **FULL TRACK KILL**.
    - `(a) = PASS, k = 1` via `(i)` ONLY: **NARROW ZERO-RUST AUDIT NOTE PIVOT** (KILL Stage-2 Rust engine & Pillar 2).
    - `(a) = PASS, k = 1` via `(ii)` or `(iii)` ONLY: **KILL STANDALONE ENGINE** (`KILL_REPORT.md`).
    - `(a) = PASS, k ∈ {2, 3}`: **FULL GO TO STAGE 2** (`weft-epi` Rust + unlock Pillar 2 confirmation).

---

## 6. Risk Register

| Risk Area | Concrete Mitigation Built Into `CP0`–`CP1` |
|---|---|
| **Circular-chromosome proximal contamination / MDR clade absorption** | `K_LRO` excludes all panel loci $\pm W_{\text{rec}}$ + PE/PPE; REML variance components fitted conditional on additive resistome baseline; $\hat h^2_{\text{LRO}}(e)$ reported |
| **Order-1 main effects leaking into Order-2/3 tests** | Exact per-shape Cholesky projection $P_{V,S}$ (verified `< 1e-8` vs `WEFT v1.0.0` on diagonal fixtures) + `--no-main-projection` oracle-fail + discriminative `rpoB × rpoC` |
| **MIC ceiling phantom epistasis, rank collapse & bimodal heteroscedasticity** | Tobit-LMM Fisher scores ($w_{\min}=10^{-4}$) + HC3 sandwich + decomposed kinship-wild max-$T$ + separate `beta1` vs `df_int_eff` ($\tau=0.10$) + numeric `cell_ceil_frac_max >= 0.50` / `cell_floor_frac_nonbase_max >= 0.90` quarantine + Gate 4(i) FWER margin |
| **Singular kinship on exact clones & clade dominance** | Ridge-regularized $\widetilde K_{cc} = K_{\text{LRO},cc} + 10^{-3}I$ ($\kappa$ check) for `eff_clades` + distinct leave-top-2-clades-out `top2_clade_var_frac` + Gate 2 incumbent contrast |
| **Clonal/transmission leakage & double-dipping** | Atomic clade-blocked geographic/study splits (`splits/SPLIT_PROTOCOL.md`) + first-line vault guard + frozen external panels + phylogeny-blocked OOF CV for ML audits |
| **Incommensurate power or dependent null panels** | Commensurate `CP0` `MDE_80%_dR2 <= 0.015` / `MDE_80%_ME <= 0.010` / `MDE_80%_dilutions <= 1.5` aborts + Gate 1 panel-cluster-bootstrap 95% CI + independent-trait $M_{\text{syn}}=500$ |
| **Redundancy with simple pairwise LMM (`pyseer`/GEMMA)** | Exhaustive 8-cell Gate 4 partition head-to-head against 20-line Gaussian LMM & 30-line HC3 LMM before any Stage-2 Rust or Pillar 2 work |
