# Pre-Pass-0 Feasibility & Adversarial Review Archive — `WEFT-Epidemiology`

*Compiled 2026-12-02 prior to writing any `CP0` code. Summarizes two source-paper deep dives (`papers/jukka.pdf`, `papers/wadsworth-et-al-2018-...pdf`) and three independent adversarial reviews conducted to pre-empt Pass-0 `[BLOCKING]` failures and prune unviable directions before spending compute.*

---

## 1. Source-Paper Feasibility Synthesis (Phase A — 2 Agents)

### Case 1: Skwark, Croucher, Aurell & Corander (2017, *PLOS Genetics*, `papers/jukka.pdf`)
- **System:** *S. pneumoniae* Maela ($N=3{,}156$, $81{,}560$ core biallelic SNPs, low background LD; $5{,}199$ `genomeDCA` couplings, mean span $587.4\text{ kb}$, recovering `pbp2x–1a–2b`, `dyr` MDR co-selection, `pheS–SPN23F19340`) and *S. pyogenes* M1 global epidemic ($N=3{,}442$, clonal sweep; raw `genomeDCA` swamped with $5{,}952$ couplings among $324$ loci, rescued only via post-hoc phylogenetic homoplasy ranking).
- **Verdict on literal WEFT port:** **KILLED.** On a 1-sample unsupervised cohort, order-2 IPF matching 1D marginals satisfies $G^2_{ij} = 2N\,\operatorname{KL}(\hat p_{ij}\,\|\,q_i q_j) = 2N\,\hat I(X_i; X_j)$ — mathematically identical to unpruned `SpydrPick`/`LDWeaver` while losing `SuperDCA`'s global inverse-covariance disentanglement. Tip-level shuffling is invalid on clonal trees (`jukka.pdf` S3 Fig itself shuffled columns independently, an invalid linkage-equilibrium null).

### Case 2: Wadsworth, Arnold, Abdul Sater & Grad (2018, *mBio*, `papers/wadsworth-et-al-2018-...pdf`)
- **System:** *N. gonorrhoeae* GISP ($n=1{,}102$, $\ge 12$ independent interspecific HGT acquisitions of mosaic `mtrRCDE`, ~6.9 kb span) + laboratory transformations proving both intra-`mtrD` (~2.5 kb, PN1 × PC2) and inter-locus regulatory × structural (`mtrp × mtrD`, ~1.5–4.5 kb) epistasis on azithromycin MIC ($\Delta\log_2 \ge +2$ super-additivity in *N. lactamica*-like GCGS0402).
- **Algebraic Identifiability Proof:** In GISP ($n=1{,}102$), $109$ isolates carry full-length mosaic `mtrD` ($80$ `mtrD`-only + $29$ `mtrp+mtrD`) and **$0$ isolates** carry mosaic `mtrp` with wild-type `mtrD` ($n_{10} = 0$). In `WEFT/rust/src/hoeffding.rs`, interaction degrees of freedom equal bipartite cycle rank $\beta_1 = n_{\text{nonempty}} - (n_{\text{rows}} + n_{\text{cols}} - c) = 3 - 3 = 0 \implies F_2 \equiv 0$ identically (even under a 4-state donor-ancestry alphabet, the observed haplotype graph is a tree). Meanwhile, in vitro transformation tracts span **$9.5\text{–}31.4\text{ kb}$** ($> 6.9\text{ kb}$ operon).
- **Verdict:** No observational statistical method can conjure `mtrp × mtrD` epistasis out of GISP $n=1{,}102$ without recombinants populating cell $(1,0)$ or wet-lab transformations; instead, an epidemiological tool must **certify unidentifiability** (`df_int = 0`, `same_hgt_block = True`) and focus on large global surveillance ($N \ge 5{,}000\text{–}30{,}000$) where convergent evolution populates all corners.

---

## 2. Three Independent Adversarial Pre-Pass-0 Reviews (Phase B — 3 Agents)

### Review #1 — Pillar 1 (`LMM-Residual WEFT`) & All 4 Gates
- **Four Mathematical Defects Identified & Fixed Before Pass 0:**
  1. **Circular-chromosome LOCO is undefined:** Bacteria have one circular chromosome. Replaced with fixed Leave-Resistome-Out kinship (`K_LRO`, excluding all panel loci $\pm W_{\text{rec}}$ + PE/PPE) with REML variance components fitted conditional on an additive resistome baseline.
  2. **Global-$P_V$ main-effect leakage:** Computing $T_S = (Z_S^\top r)^\top(Z_S^\top P_V Z_S)^{-1}(Z_S^\top r)$ with a single global $P_{V,\mathbf{1}}$ leaks order-1 additive main effects into order-2/3 whenever $X_S^\top V^{-1} Z_S \neq 0$. Replaced with whitened **per-shape Cholesky projection** $M_{\tilde X_S}$ (exact analogue of `WEFT/rust/src/hoeffding.rs`).
  3. **MIC censoring phantom epistasis & bimodal MVN failure:** Discrete 2-fold MICs with heavy WT floor ($>70\%$) and assay ceiling censoring induce huge fake negative epistasis ($\Delta = -3.0$ for purely additive $+4/+4$ alleles capped at ceiling $5$) and break homoscedastic MVN bootstraps. Replaced with **interval-censored Tobit-LMM / Logistic-LMM Fisher scores + HC2/HC3 sandwich + decomposed kinship-wild max-$T$ bootstrap + `cell_floor_frac`/`cell_ceil_frac` quarantine**.
  4. **External predictor auditing under kinship:** Residual clonal heritability $\hat h^2_{\text{LRO}}(e)$ must be reported explicitly; trained ML predictors (`pyseer` ElasticNet, XGBoost) must use phylogeny-blocked OOF predictions; Order-1 misses must be projected out before testing Order-2/3.
- **Biological & Gate Fixes:**
  - Killed `rpoB × rpoC` as an RIF MIC positive control (`rpoC` is fitness-compensatory with zero systematic RIF MIC shift); repurposed strictly as a **biological negative control**. Added primary *M. tb* masking controls (`Rv0678 × mmpL5/mmpS5` on BDQ/CFZ; `eis` promoter × `eis` LoF on KAN) and primary *N. gonorrhoeae* controls (`porB × mtrR`, `gyrA × parC`, `penA × porB × mtrR`).
  - Replaced synthetic-only Gate 1 with real-genome/real-MIC neutral-panel nulls + 5 same-code toggle-off oracle-fails ($M \ge 500$, `FWER <= 0.065`).
  - Replaced contradictory magic-number Gate 2 with **paired unidentifiable vs. convergent discrimination** on GISP $n=1{,}102$.
  - Hardened existential **Gate 4** head-to-head against both a 20-line Gaussian pairwise LMM and a 30-line HC3-sandwich pairwise LMM.

### Review #2 — Pillar 2 (`Epi-dd WEFT`: Stratified IPF Factorial `dd`)
- **Mathematical Proof of the Subclade-Expansion Trap (`KILL` Verdict):**
  - Inside a clonal lineage stratum $s$, expansion of a single derived subclone carrying $(x_i=1, x_j=1)$ from proportion $\pi_s(0)=0.05 \to \pi_s(1)=0.50$ creates an additive probability mixture $P_s(\cdot \mid c) = (1-\pi_s(c))P_A + \pi_s(c)\mathbf{1}[1,1]$. Because log-odds ratios are non-collapsible under mixtures, fixing $(s,c,x_i)$, $(s,c,x_j)$, and $(s,x_i,x_j)$ fails to cancel subclade expansion: for $a_3=0.04$, $\Delta\theta_{ij}(s) = +2.418$ (**$11.2\times$ spurious OR shift**, $G^2 = 20.8$, $p \approx 5\times 10^{-6}$ at $N_{s,0}=N_{s,1}=200$) with **zero epistasis**, and the same proof breaks 4-way phenotype tables ($\Delta\theta_{g,ij} = +1.235$).
  - Informative independent lineages polymorphic in both eras collapse to $S_{\text{eff}} \in [0, 5]$, giving near-zero power under lineage-level calibration.
- **Mode-by-Mode Kills & Rescues:**
  - Temporal pre-/post-PCV or pre-/post-guideline IPF `dd` and invasive-vs-carriage IPF `dd`: **KILLED** (subclade trap + ascertainment bias + Massachusetts $N_{2001}=133$ fails power floor).
  - Paired Drug A vs. Drug B in IPF `dd`: **KILLED** (paired-sample violation + breakpoint dichotomization artifacts) and **FOLDED into Pillar 1 (Sub-arm 1B)** as paired continuous $\Delta y_i = z_A(i) - z_B(i)$.
  - Genetic-background conditioning: **FOLDED into Pillar 1 (Sub-arm 1C)** as focal-locus conditional screening.

### Review #3 — Pillar 3 (`Phylo-WEFT`) & Pre-Pass-0 Fable Audit Simulation
- **Component 3A (`L = 64–300` Tip-Level Pure Order-3 $G^2_{(3)}$) — `KILL` Verdict:**
  1. **Fréchet–Hoeffding Power Wall:** Exact non-central $\chi^2$ + IPF calculations show that at $f=0.20$ ($\text{KL}_{\max}^{(3)} = 0.1405\text{ nats}$; $0.1241$ under strong positive pairwise LD), even $\text{OR}_3 = \infty$ is **mathematically undetectable** at 80% power for $L=64$ ($\text{NCP}_{80\%}=32.46$) whenever $N_{\text{eff}} \le 130$; at $f=0.10$, even $N_{\text{eff}}=300$ cannot detect $\text{OR}_3 = \infty$.
  2. **Neutral Clade-Marginalization Bias Theorem:** The no-3-way-interaction log-linear family is not closed under clade mixtures. Neutral 2-clade (10:90) and 4-clade trees with **zero epistasis** induce $\text{KL}_{\text{clade}} = 0.012\text{–}0.138\text{ nats}$ ($\text{OR}_3 = 25.8\text{–}92.2$), which scalar "$N_{\text{eff}}$" scaling never removes.
  3. **Post-Selection Clade-Depth Bias & Collider Bias:** Screening on `DEV` via `SpydrPick`/`pyseer` preferentially selects clade-deep loci (maximizing $\text{KL}_{\text{clade}}$) and induces breakpoint-scale 3-way artifacts.
- **Component 3B (`Branch-WEFT`) — Narrowed to Stage-1 Pillar 2 (`Phylo-Origin-WEFT`, Clonal *M. tb* Only):**
  - Pairwise discrete directional transitions reinvent `epics`/`epocs` (`EvoScope`, Behdenna et al. 2016 *Syst Biol*) and `Kryazhimskiy et al. (2011)`.
  - **Gubbins Recombination-Masking Paradox:** Masking recombinant tracts in *S. pneumoniae*/*N. gonorrhoeae* deletes causal mosaic AMR imports (`pbp`, `mtrRCDE`); retaining SNP transitions inside tracts creates $\binom{100}{2}$ cis-linkage false positives per HGT import.
  - **Continuous Brownian ASR edge deltas** ($\hat y_{\text{child}} - \hat y_{\text{parent}}$) are correlated across adjacent edges. Replaced by **non-overlapping independent-acquisition sister-clade contrasts** strictly on clonal, zero-recombination *M. tuberculosis* over the frozen external WHO Catalogue panel.
- **Pre-Pass-0 Fable Inoculation Applied:** Marked all candidate datasets `[agent-web]` Unverified Pre-`CP0`, aligned Stage-1 Class-B estimator accounting explicitly in `AUDIT_STATE.md`, locked track-level Go/Pivot/Kill matrix in `ROADMAP.md`, and eliminated cross-file contradictions and hype wording before Commit 1.
