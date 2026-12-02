# WEFT-Epidemiology *(Closed at `CP0` — See [`KILL_REPORT.md`](KILL_REPORT.md))*

**Phylogenetically Calibrated AMR Model Residual Auditing & Interval-Censored MIC Epistasis**

*Part of the broader [WEFT](https://github.com/ojr-projects/WEFT) (`v1.0.0`) research ecosystem (new post-Meta-Plan track). Initialized 2026-12-02, audited across Passes 0–1 (`docs/audit/AUDIT_LOG.md`), and **closed cleanly at `CP0` on 2026-12-02** after Gate 1 failed and `CP0` power/abort rules eliminated all *N. gonorrhoeae* arms, *S. pneumoniae*, and all primary *M. tb* masking controls. Zero `CP1` discovery, zero Stage-2 Rust code, and `VAULT_FINAL` permanently sealed. See [`KILL_REPORT.md`](KILL_REPORT.md).*

---

## Overview
- **Stage-1A Scope (`CP0`–`CP1`, Post Pass-0 Narrowing):** Strictly **one core estimator** (**Pillar 1 — `LMM-Residual WEFT`**): phylogenetically calibrated, interval-censored residual auditing of clinical AMR predictors and additive GWAS baselines across kb–Mb resistome/ancestry slots, with embedded Sub-arm 1B (paired continuous multi-drug differential pleiotropy $\Delta y_i = z_A(i) - z_B(i)$) and Sub-arm 1C (focal-locus conditional screening).
- **Deferred Confirmation Arm (Stage 1B / Stage 2 Only — Gated on Pillar 1 Clearing Gate 4):** **Pillar 2 (`Phylo-Origin-WEFT`)** — non-overlapping independent-acquisition sister-clade continuous $\Delta\log_2(\text{MIC})$ epistasis contrasts on strictly clonal *Mycobacterium tuberculosis* over the frozen external WHO Catalogue panel (fully pre-registered with power/stratification/variance-floor rules in `docs/BLUEPRINT.md`, deferred until Pillar 1 proves value over incumbents at Gate 4).
- **Explicitly Killed Pre-Pass-0 (Zero Stage-1 Compute):** Unsupervised pairwise GWES (redundant with `SpydrPick`/`LDWeaver`/`SuperDCA`), standalone tip-level IPF `Epi-dd` (broken by within-stratum subclade expansion and paired-sample violations), tip-level `L = 64–300` pure order-3 $G^2_{(3)}$ (DOA on Fréchet–Hoeffding power and neutral clade-marginalization bias), pairwise discrete `Branch-WEFT` novelty (`epics`/`EvoScope` overlap), and recombinogenic species in branch-anchored contrasts (Gubbins recombination-masking paradox).
- **Stage-1 Engine (`CP0`–`CP1`, NumPy/SciPy Prototype Pattern per `docs/META_PLAN.md` §2 Layer-1 Tracks 2/3/5):** Zero Rust forks in Stage 1. Prototypes run in NumPy/SciPy Python (`pilot/`), using frozen read-only `WEFT v1.0.0` (`../WEFT` @ `587df09`) strictly as a numerical parity oracle on uncorrelated/diagonal weighted-ANOVA fixtures (`hoeffding.rs`).
- **Stage-2 Engine (`CP2+`, Strictly Gated on `CP1` Go Sign-Off + Gate 4 Value-Over-Incumbent Clearance):** Bit-transposed SIMD Rust engine (`weft-epi`, optionally sharing `gpd`/`eb` utilities from `weft-core`) built *only* if Pillar 1 clears the exhaustive Gate-4 decision partition against a 20-line Gaussian LMM and a 30-line HC3-sandwich pairwise LMM.
- **Candidate Public Datasets (`[agent-web]` — Unverified Pre-`CP0`):**
  - **CRyPTIC *M. tuberculosis*** (EMBL-EBI FTP / Zenodo CC-BY, $N \approx 12{,}289$, 13 quantitative MICs + variant tables; candidate size $\sim 3.5\text{–}5\text{ GB}$).
  - ***N. gonorrhoeae* GISP + External** (`Zenodo 2618836` / `c2-d2/rase-db-ngonorrhoeae-gisp`, $n = 1{,}102$, plus Schubert et al. 2019 $n = 495$ / Ma et al. 2020 external cohorts).
  - ***S. pneumoniae* (Optional Conditional Arm):** CDC ABCs / GPS quantitative $\beta$-lactam MICs + Massachusetts (`Figshare 14091179`, $n = 616$, external vault only); dropped at `CP0` if direct-download core SNPs + quantitative MICs exceed the 15 GB local ceiling. *(All accessions, schemas, sizes, censoring fractions, and transfer rates remain unverified until `pilot/cp0_verify_datasets.py` runs live in `CP0`.)*
- **Compute Policy (Local macOS, 10 cores / 16 GB RAM):** Hard local ceiling `<= 8T / 1h`, `< 12 GB` RAM, `< 15 GB` raw scratch (tightened from `META_PLAN.md` §4.1's 24T WSL2 ceiling to avoid oversubscribing 10 cores). Any job exceeding local ceilings escalates to an AWS EC2 spot box.

## Governance & Live State
- **Live Audit & Debt Status:** [`AUDIT_STATE.md`](AUDIT_STATE.md) *(Pass 1 audited @ `566f8de`: Steers 1–12 verified closed; O.J.R. exemption @ `42c55d2`; `CP0` authorized)*
- **Master Roadmap & Kill Gates:** [`ROADMAP.md`](ROADMAP.md)
- **Scientific Blueprint & Exact Math:** [`docs/BLUEPRINT.md`](docs/BLUEPRINT.md)
- **Pre-Pass-0 Review Archive:** [`docs/PRE_PASS0_REVIEWS.md`](docs/PRE_PASS0_REVIEWS.md)
- **3-Way Locked Splits (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md)
- **Implementer & Auditor Charters:** [`AGENTS.md`](AGENTS.md) (Neon) · [`CLAUDE.md`](CLAUDE.md) (Fable)
- **Audit Handoffs & Log:** [`docs/audit/HANDOFF_PASS1.md`](docs/audit/HANDOFF_PASS1.md) · [`docs/audit/HANDOFF_PASS0.md`](docs/audit/HANDOFF_PASS0.md) · [`docs/audit/AUDIT_LOG.md`](docs/audit/AUDIT_LOG.md)

## Target End-State (Conditional on Surviving `CP1`–`CP4`)
1. Technical Report (`paper/weft_epidemiology_technical_report.pdf`)
2. Development & Process Report (`paper/weft_epidemiology_process_report.pdf`)
3. Interactive GitHub Pages Showcase Site (`explainer/index.html`, linked from the master WEFT Hub)

*(If falsified at `CP0` or `CP1` — including failing Gate 4 against a 30-line HC3 pairwise LMM — closes cleanly with an honest 1-page `KILL_REPORT.md` and zero Rust sunk cost.)*

## License
MIT (see [`LICENSE`](LICENSE)).
