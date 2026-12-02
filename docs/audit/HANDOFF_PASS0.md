# Audit Handoff Packet — `Pass 0` (Pre-`CP0` Seed Repository) — `WEFT-Epidemiology`

## 1. Commit & Scope
- **Repository:** `weft-epidemiology` (`../WEFT` @ `587df09` read-only frozen foundation)
- **Commit Hash:** *(Pending O.J.R. initial seed commit — run `git log -1 --oneline` after committing)*
- **Files Created (Planning & Governance Only — Zero Code / Zero Data Downloaded):**
  - `README.md`, `ROADMAP.md`, `AUDIT_STATE.md`, `AGENTS.md`, `CLAUDE.md`, `.gitignore`
  - `docs/BLUEPRINT.md`, `docs/PRE_PASS0_REVIEWS.md`, `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`
  - `docs/audit/AUDIT_LOG.md`, `docs/audit/HANDOFF_PASS0.md`
  - `splits/SPLIT_PROTOCOL.md`
- **Explicitly Untouched / Empty:** `../WEFT` (strictly read-only), `pilot/` (`.gitkeep` only), `results/` (`.gitkeep` only), `data/` (does not exist yet; gitignored).

## 2. Summary of Pre-Pass-0 Pruning (Anticipating Audit Steers)
Before requesting Pass 0, two source-paper deep dives (`papers/jukka.pdf`, `papers/wadsworth-et-al-2018-...pdf`) and three adversarial reviews (`docs/PRE_PASS0_REVIEWS.md`) were run. The seed repo already kills or fixes six major traps upfront:
1. Killed unsupervised pairwise GWES (1-sample IPF collapses identically to `SpydrPick` MI).
2. Killed standalone tip-level IPF `Epi-dd` (proved within-stratum subclade-expansion mixture breaks log-odds collapsibility; paired multi-drug MICs violate independent-cohort IPF) — folded paired continuous $\Delta y_i = z_A(i) - z_B(i)$ (Sub-arm 1B) and focal-locus screening (Sub-arm 1C) into Pillar 1.
3. Killed tip-level `L = 64–300` pure order-3 $G^2_{(3)}$ (proved Fréchet–Hoeffding power impossibility & Neutral Clade-Marginalization Bias Theorem).
4. Replaced circular-chromosome LOCO, leaky global $P_V$, and homoscedastic MVN bootstrap with `K_LRO` + per-shape Cholesky $P_{V,S}$ + interval-censored Tobit/Logistic-LMM Fisher scores + HC2/HC3 sandwich + decomposed kinship-wild max-$T$ + censoring/identifiability certificates.
5. Repurposed `rpoB × rpoC` from RIF MIC positive control to **biological negative control**; replaced with *M. tb* masking controls (`Rv0678 × mmpL5/mmpS5`, `eis` promoter × LoF) and *N. gonorrhoeae* `porB × mtrR` / `gyrA × parC` / `penA × porB × mtrR`.
6. Restricted Pillar 2 (`Phylo-Origin-WEFT`) strictly to clonal, zero-recombination *M. tuberculosis* using non-overlapping independent-acquisition sister-clade contrasts over the frozen external WHO Catalogue panel (avoiding Gubbins recombination masking, Brownian edge-delta correlation, and `DEV` double-dipping).

## 3. Open Governance Questions for O.J.R. & Claude Fable at Pass 0
1. **Class-B Stage-1 Estimator & LOC Cap Accounting (`AUDIT_STATE.md`):** Unlike `weft-microbe` (Class A, running unmodified frozen `weft v1.0.0`), `weft-epidemiology` is a Class-B Sovereign-Math track (`docs/META_PLAN.md` §2 Layer-1 Track-2/3/5) running NumPy/SciPy prototypes in Stage 1. Stage 1 has **2 core estimators** (`LMM-Residual WEFT` and `Phylo-Origin-WEFT`) plus **2 Gate-4 incumbent comparators** (20-line Gaussian LMM, 30-line HC3 LMM) and `CP0` real-genome null/oracle scripts. Please clarify whether the Gate-4 incumbent comparators and `CP0` diagnostic scripts are exempt from the 2-estimator / 500-LOC caps (or if Pillar 2 should be deferred until Pillar 1 passes Gate 4).
2. **All Candidate Datasets Are Explicitly `[agent-web]` Unverified Pre-`CP0`:** No URL, core-SNP matrix availability, or MIC censoring rate is claimed verified until `pilot/cp0_verify_datasets.py` runs in `CP0`.

## 4. Known Weaknesses / Remaining Risks
1. **CRyPTIC Core-SNP Availability for `K_LRO` & Tree (`< 15 GB`):** `VARIANTS.csv.gz` on Zenodo may or may not cover whole-genome core SNPs outside candidate AMR genes; `pilot/cp0_verify_datasets.py` must check this first in `CP0` (and locate the CRyPTIC GWAS kinship/tree archive if needed).
2. **Rare Masking Double-Mutant Power ($n_{11}$):** `Rv0678 × mmpL5/mmpS5` and `eis` promoter × LoF are biologically clean masking controls, but `n_11` inside `DEV` (50% of CRyPTIC) could still trip the `n_11 < 10` or `eff_clades < 3.0` `CP0` abort rule.
3. **Existential Gate-4 Risk:** A 30-line HC3-sandwich pairwise LMM is a legitimately strong competitor on biallelic pairs; Pillar 1 lives or dies on censoring elimination, multi-allelic/targeted order-3 gain, and clinical ME/VME audit value.

## 5. Copy-Paste Prompt for Claude Fable (Pass 0 Audit)
```text
Read CLAUDE.md, AUDIT_STATE.md, docs/audit/HANDOFF_PASS0.md, docs/BLUEPRINT.md,
ROADMAP.md, and splits/SPLIT_PROTOCOL.md in weft-epidemiology at commit <COMMIT_HASH>
(with ../WEFT @ 587df09 read-only). Run Pass 0 pre-CP0 planning, mathematical,
and split-design audit (checking docs/PRE_PASS0_REVIEWS.md for rejected designs).
Append numbered [BLOCKING]/[WORDING] steers to docs/audit/AUDIT_LOG.md.
```
