# Running Cross-Model Adversarial Audit Log — `WEFT-Epidemiology`

*Maintained by External Auditor (Claude Fable) across Checkpoints `Pass 0` and `CP0`–`CP4`. Each steer is tagged `[BLOCKING]` or `[WORDING]` by the auditor; the tag stands unless O.J.R. overrides it or marks the steer `[WAIVED — O.J.R.]`.*

---

## Pass 0 — Pre-`CP0` Scope, Mathematics & Split Design Pre-Check

**Audited:** working tree of `weft-epidemiology` at `2026-12-02` (see Steer 1 — there is no commit containing the audited files). `../WEFT` @ `587df09` confirmed present, clean except an untracked `.DS_Store`, tag `v1.0.0` present.

**Verdict:** The seed repository is unusually strong for a Pass 0. The pre-Pass-0 pruning is real mathematics, not throat-clearing: the Wadsworth bipartite cycle-rank argument is correct (3 nonempty cells, 2 rows, 2 cols, 1 component → β₁ = 3 − 3 = 0), the IPF-to-mutual-information collapse is correct, and the Tobit score/weight specification in `BLUEPRINT.md` §2.A.3 is correct as written — I checked it against the truncated-normal identity and numerically, including the claim that the Fisher weight vanishes for a deeply right-censored observation (α = (c_max − η̂)/σ̂ → −∞ gives both s_i → 0 and w_i → 0; at α = −3, w = 0.0133) `[code]`. I had expected that claim to be backwards and it is not.

What is not yet ready is the **pre-registration**, which is the entire point of `CP0`. Four of the gates can be passed or failed by a choice made after seeing data: Gate 2's unidentifiable arm passes from a coordinate lookup, `df_int` has two inequivalent definitions that diverge exactly in the censoring regime Pillar 1 exists to handle, the censoring certificates that Gate 4 is scored on have no numeric threshold anywhere in the repository, and Pillar 2 has no power rule at all. Twelve steers follow; nine `[BLOCKING]`, all fixable in documents before any `CP0` code is written.

---

### Steer 1 `[BLOCKING]` — There is no commit to audit.

`HEAD` is `8b54e34 Initial commit` and contains exactly two files: `.gitignore` and `LICENSE` `[code]`. Every file this pass was asked to audit — `README.md`, `ROADMAP.md`, `AUDIT_STATE.md`, `AGENTS.md`, `CLAUDE.md`, all four `docs/*.md`, both `docs/audit/*.md`, `splits/SPLIT_PROTOCOL.md` — is untracked (`??`), and `.gitignore` itself is modified-uncommitted `[code]`. `HANDOFF_PASS0.md` §1 carries `Commit Hash: *(Pending O.J.R. initial seed commit)*` and `AUDIT_STATE.md` carries `Last Audited Commit: —`.

Charter rule 1 (`CLAUDE.md`) is "Read-Only Audit of Named Commits". It cannot be satisfied, so this pass audits a mutable working tree and its findings are not anchored to anything reproducible. Required: commit by explicit paths (never `git commit -a`, per `AGENTS.md` §5), write the hash into `HANDOFF_PASS0.md` §1 and `AUDIT_STATE.md`, and treat this pass as re-anchored to that hash. If any audited text changes in the commit, say so and I will re-read those files.

---

### Steer 2 `[BLOCKING]` — Gate 2's unidentifiable arm is passed by a coordinate lookup, not by the estimator.

Gate 2 (`BLUEPRINT.md` §5, `ROADMAP.md` `CP1`.1) requires the unidentifiable arm to be flagged by `df_int == 0` **OR** `eff_clades < 3.0` **OR** `top2_clade_var_frac > 0.85` **OR** `same_hgt_block == True`. Two of the three named sub-arms satisfy the last disjunct by construction `[code; doc]`: `mtrp × mtrD` sits inside the 6.9 kb `mtrRCDE` operon, well inside the 50 kb `same_hgt_block` window that `BLUEPRINT.md` §2.A.5 defines for *N. gonorrhoeae*, and "cis-HGT tract pairs" are cis-HGT tract pairs by definition. So the arm passes from a BED-interval comparison with no statistic evaluated, which is precisely the vacuous-gate failure mode `META_PLAN.md` §3.7.3 was written to forbid, and the same shape as `weft-microbe` Steer 3.

Required: (a) emit and report per-criterion attribution for every shape, (b) pre-register which criterion must fire for which sub-arm — `df_int == 0` for the empty-cell pair `mtrp × mtrD`, and `eff_clades`/`top2_clade_var_frac` for the BAPS-cluster-locked neutral pairs — (c) exclude `same_hgt_block` from discrimination credit entirely, since it is prior genomic annotation rather than evidence, and (d) require the two Gate-4 incumbent LMMs to be run on the same unidentifiable pairs, so the gate demonstrates that Pillar 1 quarantines something the incumbents call. Without (d) the gate shows only that Pillar 1 is silent, not that silence is informative.

---

### Steer 3 `[BLOCKING]` — `df_int` has two inequivalent definitions, and they diverge exactly in the censoring regime Pillar 1 exists for.

`BLUEPRINT.md` §2.A.4 step 4 defines `df_int(S) = rank(Z̃_{S,⊥}ᵗ Z̃_{S,⊥})` and asserts it matches the bipartite cycle rank β₁. Those agree for an unweighted design. They do not agree once the working weights of §2.A.4's own parenthetical (`V_W = σ̂_g² K_LRO + W^{-1}`) are applied, because a fully saturated cell has w → 0 and is therefore removed from the design while remaining non-empty in raw counts.

Demonstrated on a 2×2 biallelic shape with all four cells occupied (n = 40 per cell), β₁ = 4 − (2 + 2 − 1) = 1 `[code]`:

| double-mutant cell state | Fisher weight | effective rank | leading singular value |
|---|---:|---:|---:|
| uncensored | 1.0 | 1 | 1.00e+01 |
| fully ceiling-saturated (α = −3, from the verified Tobit weight) | 0.0133 | 1 | 5.13e-01 |
| deeply saturated | → 0 | **0** | — |

So: at w = 0.0133 the certificate still reports `df_int = 1` while the leading singular value has fallen 19.5×, meaning `Σ̂_{S,HC3}^{-1}` inflates and the shape carries almost no identifying information yet is certified identifiable; and as w → 0 the effective rank drops to 0 while β₁ still reports 1, so β₁ overstates `df_int`. The certificate's value also flips with the rank tolerance, which is specified nowhere. On near-singular clonal kinship this is not a corner case.

Required: one definition — the effective rank of the weighted, projected interaction block — with a pre-registered numerical tolerance and a declared weight floor; report β₁ and the effective rank as two separate fields so the divergence is visible rather than silently resolved; and add a Gate 2 sensitivity check across the tolerance.

---

### Steer 4 `[BLOCKING]` — The censoring certificates Gate 4 is scored on have no threshold anywhere in the repository.

`cell_floor_frac` and `cell_ceil_frac` appear in ten places across `BLUEPRINT.md`, `ROADMAP.md`, `AGENTS.md`, `AUDIT_STATE.md`, `CLAUDE.md`, `SPLIT_PROTOCOL.md` and `PRE_PASS0_REVIEWS.md`, described every time as "quarantine" certificates. A numeric threshold appears zero times, and neither is in the `CP0` abort rule list, which is `N_dev < 500`, `n_11 < 10`, `eff_clades < 3.0`, `MDE_80% > 2.0` `[code: grep across all tracked and untracked `.md`]`. Meanwhile Gate 4's first pass criterion is "eliminating phantom ceiling epistasis on censored MICs" — scored against an unquantified certificate with no decision rule, which means the verdict is a judgement call made after the numbers are in.

Required: pre-register numeric thresholds for both fractions at `CP0`; add them to the abort rules alongside `n_11` and `eff_clades`; and give Gate 4 criterion (i) a measurable definition — the natural one is empirical order-2 FWER restricted to a ceiling-saturated real-MIC stratum, Pillar 1 versus the 30-line HC3 incumbent on the identical stratum, with a pre-registered margin.

---

### Steer 5 `[BLOCKING]` — Pillar 2 has no `CP0` power check and no abort rule, and its stratification can make the test unable to fire.

All four `CP0` abort rules are Pillar-1 interaction-cell quantities. Nothing anywhere constrains `M_{g_0}`, the number of independent acquisition clades, which is Pillar 2's actual unit of analysis `[doc]`. `BLUEPRINT.md` §2.B.2 then stratifies the weighted ANOVA by **parent-branch-length quantile × major lineage** and calibrates by within-stratum Westfall–Young max-T at R = 2,000. With 4 quantiles × 4 lineages = 16 strata `[code]`:

| `M_{g_0}` | origins/stratum | per-stratum support | joint support | min attainable p |
|---:|---:|---:|---:|---:|
| 20 | 1.2 | 1 | 1 | **1.0** |
| 30 | 1.9 | 2 | 65,536 | 1.5e-05 |
| 50 | 3.1 | 3 | 4.3e+07 | 2.3e-08 |

At `M_{g_0}` = 20 the within-stratum permutation distribution is degenerate — every stratum holds roughly one origin, there is nothing to permute, and the minimum attainable p-value is 1.0. The test cannot return a hit regardless of the biology. Adequacy arrives only above roughly two origins per stratum (`M_{g_0}` ≳ 32 at 16 strata), and for most individual WHO Catalogue mutations in a 12,289–15,211-isolate CRyPTIC tree I would not assume that many independent origins survive the `DEV` split and the ambiguity-exclusion rule `[inference]`.

Separately, `Δy_e` is weighted by inverse within-clade variance `w_e`, which is undefined for a singleton gain- or sister-clade and explosive for a clade of two `[doc]`.

Required: pre-register as `CP0` aborts both an `M_{g_0}` floor and an origins-per-stratum floor, computed on `DEV` per focal mutation before `CP1`; pre-register a coarser fallback stratification (lineage only, or branch-length quantile only) and the rule that selects it, so the choice is not made after seeing the origin counts; and give `w_e` a variance floor or shrinkage with the constant fixed at `CP0`.

---

### Steer 6 `[BLOCKING]` — Gate 4's outcomes are not an exhaustive partition, leaving the verdict to post-hoc choice.

Pass requires beating (a) the Gaussian LMM on censored-MIC null calibration **AND** beating (b) the HC3 LMM on **≥ 2 of 3** criteria. Hard Kill requires (b) matching Pillar 1 within ±0.005 held-out ΔR² across cohorts **AND** no censoring/calibration advantage. Beating (a) while beating (b) on exactly one of three criteria is neither a pass nor a hard kill, and `ROADMAP.md`'s decision matrix row reads only "Gate 4 fails" without defining failure `[doc]`. The most likely real outcome therefore falls in an undefined region, which is where pre-registration stops doing its job.

Required: an exhaustive mapping from every (a)-outcome × (b)-criteria-count combination to Go / Pivot-to-Pillar-2 / Kill, written before `CP0` closes. State explicitly what happens on 1-of-3.

---

### Steer 7 `[BLOCKING]` — The `CP0` abort currency and the `CP1` success currency are different quantities.

`CP0` drops an arm on `MDE_80% > 2.0` log₂ MIC dilutions; Gate 3 and Gate 4 require held-out `ΔR² ≥ 0.015` (or a significant ME/VME reduction). These are not commensurable — ΔR² depends on allele frequency and total phenotypic variance, so an arm can clear the MDE abort and still be unable to reach the ΔR² criterion. The threshold is also permissive to the point of near-futility in the direction that matters: `MDE_80% = 2.0` means only interactions of ≥ 4-fold MIC shift are detectable, while the two primary masking controls (`Rv0678 × mmpL5/mmpS5` on BDQ/CFZ, `eis` promoter × `eis` LoF on KAN) are expected to sit around 2–4 fold `[inference]`. An arm that barely passes `CP0` can thus be structurally incapable of passing Gate 3.

Required: compute at `CP0`, in the same currency as the `CP1` criteria, the minimum detectable held-out ΔR² at 80% power per arm, and abort on that as well; and state the assumed effect size for each primary control with its source, so the power calculation is auditable rather than assumed.

---

### Steer 8 `[BLOCKING]` — Gate 1's unit of replication is undefined, so `FWER ≤ 0.065` at `M ≥ 500` has no stated uncertainty.

The passing arm tests 50–100 disjoint neutral locus panels against the real observed `DEV` MICs. The panels are disjoint in loci, but they share the same isolates, the same `K_LRO`, and the same 13 MIC vectors, so the replicates are strongly dependent and `M ≥ 500 runs` is not 500 independent FWER trials `[doc]`. A nominal binomial standard error at p = 0.05, M = 500 is 0.0098, which would put the 0.065 threshold a comfortable 1.5 SE out; the true standard error is larger by an unstated factor, and the margin may not survive it.

Required: define the unit of replication explicitly (panel, or drug × panel); report the FWER estimate with a panel-clustered interval rather than a binomial one; and pre-register the decision when the interval straddles 0.065 — pass, fail, or add panels — since that is the realistic outcome.

---

### Steer 9 `[BLOCKING]` — `eff_clades` is not well-defined on clonal data as written.

`BLUEPRINT.md` §2.A.5 defines `eff_clades` "via `1_cᵗ K_LRO,cc^{-1} 1_c` and leave-one-clade-out variance share". The inverse of a kinship sub-block does not generically exist here: *M. tuberculosis* and GISP collections contain near-identical outbreak clones, which make `K_LRO` numerically singular and, for exact duplicates, exactly singular `[inference]`. No generalized inverse, ridge term, or conditioning tolerance is specified. The quantity is also written per interaction cell while the thresholds that consume it are per shape (`< 3.0` aborts an arm at `CP0`, `>= 4.0` is required of Gate 2's convergent arm), and no aggregation rule is given — minimum over cells, minimum over off-diagonal cells, or something else changes which shapes pass.

Required: the complete definition — generalized inverse or ridge with the constant declared at `CP0`, a conditioning tolerance, and the cell-to-shape aggregation rule — plus the second term ("leave-one-clade-out variance share") written as a formula, since `eff_clades` and `top2_clade_var_frac` currently share one prose clause and it is not clear they are distinct quantities.

---

### Steer 10 `[WORDING]` — The "Class-B Sovereign-Math Track" citation does not exist in the section cited, and the exception request should be narrowed.

`AUDIT_STATE.md`, `AGENTS.md` §1, `README.md`, `ROADMAP.md` and `BLUEPRINT.md` all cite `docs/META_PLAN.md` §2 for "Class-B Sovereign-Math Track". `META_PLAN.md` §2 names tracks 01–07 (plus 08 `WEFT-TSS` riding inside `WEFT-Audit`, 09 `WEFT-Prot` deferred), uses no Class-A/Class-B nomenclature anywhere, and does not list `weft-epidemiology` as a track at all `[code]`. The Layer-1 row does distinguish tracks that invoke the frozen binary from tracks 2/3/5 that run NumPy/SciPy prototypes, which is evidently the intended distinction, but the label and the track entry are both absent. The `weft-microbe` Steer 3 precedent the request invokes is real, and worth reading before relying on it: the exception there was granted narrowly, covering three named contrasts and the permutation driver that calibrates them "and nothing else" `[code: weft-microbe/docs/audit/AUDIT_LOG.md:73]`.

Required: either add `weft-epidemiology` and the Class-A/Class-B definition to `META_PLAN.md` §2, or drop the citation and state the exception request on its own terms. On the merits, for O.J.R.'s decision: exempting the **two Gate-4 incumbent comparators** is sound — they are the instrument that falsifies the track's own value claim, and counting them against the cap penalises the project for building its own executioner. Exempting the **`CP0` null/oracle driver** is sound — it is diagnostic machinery, not an estimator making claims. Exempting **Pillar 2** is not sound: it is a genuinely separate estimator with its own unit of analysis, its own calibration, and (per Steer 5) its own unaddressed power problem, and it should count against the cap. Deferring Pillar 2 until Pillar 1 clears Gate 4, which `HANDOFF_PASS0.md` §3.1 offers as an alternative, is the cleaner path and costs nothing if Pillar 1 dies.

---

### Steer 11 `[WORDING]` — The compute envelope is inherited from a different machine.

`AUDIT_STATE.md` gives the compute target as local macOS, 10 cores / 16 GB RAM, with a `<= 12T / 1h`, `< 12 GB` RAM, `< 15 GB` scratch ceiling. That envelope comes from `META_PLAN.md` §4.1 and `DEV_INSIGHTS.md` §5, both of which derive it from a WSL2 box with a Ryzen 9 7900X (24 threads) and ~15 GB visible RAM `[code]`. Twelve threads oversubscribes a 10-core machine, and the `< 12 GB` RAM clause is a ceiling this repository adds which the otherwise-identical line in `weft-microbe/AUDIT_STATE.md` omits `[code]`.

Required: restate the envelope for the machine the work will actually run on, and reconcile it with `weft-microbe` so the two tracks do not carry different ceilings for the same hardware.

---

### Steer 12 `[WORDING]` — The `rpoB × rpoC` negative control needs a discriminativeness requirement.

Repurposing `rpoB × rpoC` from positive to negative control is correct, and the stated reason — `rpoC` is fitness-compensatory with no systematic RIF MIC shift — is right `[inference]`. But Gate 3 and the Pillar 2 baselines require only that it "stay null" (`p_adj > 0.05`). Nothing requires that any broken configuration actually calls it, so as written the control cannot fail and contributes no evidence; and Gate 4 criterion (iii), "strictly higher precision quarantining negative controls at matched recall", is scored partly on it. The pair should in fact be discriminative — `rpoB` carries large RIF main effects and `rpoC` compensatory mutations co-occur with them in a strongly clade-structured way, so it is a genuine test of main-effect leakage and clade confounding `[inference]` — which is an argument for requiring the demonstration, not for assuming it.

Required: pre-register that at least one of the five toggle-off oracle arms (`--no-main-projection` being the natural one) or at least one Gate-4 incumbent baseline **does** flag `rpoB × rpoC`, and report that call alongside Pillar 1's null. If nothing flags it, record it as uninformative rather than as a passed control.

---

### Note, not a steer

`README.md` links the two source papers as `../papers/jukka.pdf` and `../papers/wadsworth-....pdf`. Both files exist at `WEFT_all/papers/` but are outside the repository `[code]`, so the links resolve only on this machine and will break for any clone. Worth a one-line pointer to the DOIs instead.

---

### Scope declaration

**Read in full `[code]`:** `README.md`, `ROADMAP.md`, `AUDIT_STATE.md`, `AGENTS.md`, `CLAUDE.md`, `.gitignore`, `docs/BLUEPRINT.md`, `docs/PRE_PASS0_REVIEWS.md`, `docs/META_PLAN.md`, `docs/audit/HANDOFF_PASS0.md`, `docs/audit/AUDIT_LOG.md` (prior state), `splits/SPLIT_PROTOCOL.md`.

**Read in part `[code]`:** `weft-microbe/docs/audit/AUDIT_LOG.md` and `weft-microbe/AUDIT_STATE.md` (targeted greps for the Steer-3 debt-cap precedent cited by `AUDIT_STATE.md`); `docs/DEV_INSIGHTS.md` (grep only — line 165 and the §5 hardware description reached via `META_PLAN.md` §4.1).

**NOT read:** `docs/DEV_INSIGHTS.md` in full (37,559 bytes); `papers/jukka.pdf` and `papers/wadsworth-et-al-2018-*.pdf` (the pre-Pass-0 arithmetic drawn from them was re-derived independently rather than checked against the sources — the GISP cell counts `n_10 = 0`, 109 mosaic `mtrD`, 29 `mtrp+mtrD`, and the 9.5–31.4 kb tract lengths are **unverified against the paper** and should be confirmed at `CP0`); `../WEFT/rust/src/hoeffding.rs` and all other `../WEFT` source (line count only — the §2.A.4 claim that the per-shape Cholesky projection "matches `hoeffding.rs` exactly when `K_LRO = 0`" is therefore **unverified** and is the natural subject of the `CP0` parity check); `../WEFT/adventures/*.md`; `pilot/` and `results/` (`.gitkeep` only); `LICENSE`.

**Inspection scripts run (read-only, not committed, in session scratch):** Tobit score/weight asymptotics against the truncated-normal identity; bipartite cycle rank versus weighted effective rank on a 2×2 shape; within-stratum permutation support enumeration for Pillar 2. All three are small enough to re-derive; if O.J.R. wants them as committed `CP0` fixtures I can restate them in the handoff rather than hand over scratch files.

**Not audited this pass:** nothing in `AUDIT_STATE.md` is marked `[WAIVED — O.J.R.]`, and no prior steers exist, so charter rules 2 and 3 are vacuous at Pass 0. Note that `weft-microbe`'s waiver of non-failing oracle-fail arms is recorded in that repository only and does **not** carry over here; the five oracle-fails in `AGENTS.md` §2.5 stand as written.

**Outcome:** `CP0` should not start until Steers 1–9 are addressed in the documents. None requires code or data — all nine are pre-registration repairs, which is the cheapest moment in the project to make them. Steers 10–12 are prose and can ride along. The two questions `HANDOFF_PASS0.md` §3 puts to O.J.R. are answered in Steer 10.

---

## Pass 1 — Verification of Pass-0 Steers 1–12 (Pre-`CP0` Gate)

**Audited:** `566f8de` ("Pass 0 steer fixes (Steers 1-12 + DOI note): ready for Pass 1 verification"), diffed against the Pass-0 anchor `4301018`. Working tree clean at audit time `[code]`. `docs/audit/HANDOFF_PASS1.md` §1's claim that only planning/governance files changed is confirmed exactly: nine files, `+339 / -242`, zero files under `pilot/` or `results/`, zero data `[code: git diff --stat 4301018 566f8de]`.

**Verdict:** All 12 steers are **verified closed**. This is a clean pass. The fixes are not cosmetic re-wordings around the original claims — in the three places where closing a steer required giving up something (Steer 5/10's Pillar 2, Steer 7's permissive MDE threshold, Steer 2's free Gate-2 pass), the narrower option was taken. Two new `[WORDING]` steers follow; neither blocks `CP0`.

### Steer-by-Steer Verification

**Steer 1 `[BLOCKING]` → CLOSED.** `HANDOFF_PASS0.md` §1 now reads `Commit Hash (Pass-0 Anchor — Steer 1): 4301018`, and `AUDIT_STATE.md` line 9 carries the same hash `[code]`. Pass 0's findings are retroactively anchored: I re-read all six audited documents at `4301018` via the diff and confirm no audited text changed *before* the steer fixes, so no Pass-0 finding was invalidated by the anchoring commit itself. Charter rule 1 is now satisfiable and was satisfied this pass.

**Steer 2 `[BLOCKING]` → CLOSED, all four parts.** (a) Per-criterion attribution across all eight certificates is mandated in both `BLUEPRINT.md` §5 Gate 2 and `ROADMAP.md` `CP1`.1 `[code]`. (b) Sub-arm criteria are pre-registered and now distinguish the two failure mechanisms correctly: the empty-cell pair must fire `beta1 == 0 AND df_int_eff == 0` (combinatorial unidentifiability), the BAPS-locked pairs must fire `eff_clades < 3.0 OR top2_clade_var_frac > 0.85` *with* `beta1 >= 1` (phylogenetic confounding at full combinatorial support) — the `beta1 >= 1` conjunct is what stops the second sub-arm from being passed by the first mechanism, and it was not in the Pass-0 text. (c) `same_hgt_block` is demoted to "Descriptive Annotation ONLY" in `BLUEPRINT.md` §2.A.5 item 5, with "never credited as statistical discrimination," and both Gate-2 statements repeat the zero-credit rule `[code]`. (d) The incumbent contrast is mandatory in both documents, and `AGENTS.md` §2.7(e) was extended to "and on Gate 2 unidentifiable pairs" so the rule also binds the implementer's own standing checklist. The gate can now fail.

**Steer 3 `[BLOCKING]` → CLOSED, and closed better than I asked.** I asked for one definition plus two reported fields; `BLUEPRINT.md` §2.A.4 step 4 gives `beta1(S)` (unweighted cycle rank) and `df_int_eff(S; τ)` (effective rank of the weighted projected block) as separate emissions, with `df_int_eff` primary and the quarantine keyed to it. Three details I checked specifically:
- The tolerance normalises against the **uncensored reference** $\sigma_1(\tilde Z_{S,\perp}^{(W=I)})$ built from $V_I$, not against the weighted block's own leading singular value. This is the right choice and the non-obvious one: self-normalising would have made the ratio scale-invariant and blind to exactly the information loss the certificate exists to detect.
- The worked example reproduces my Pass-0 arithmetic: at $w = 0.0133$, $\sigma_1/\sigma_0 = 0.0513 < 0.10$, giving `beta1 = 1` while `df_int_eff = 0` `[code; re-derived]`. The divergence I demonstrated is now the documented behaviour rather than a silent disagreement.
- $w_{\min} = 10^{-4}$ is declared, $\tau = 0.10$ is pre-registered primary, $\rho_{\text{info}}$ carries the continuous information ratio, and Gate 2 reports $\tau \in \{0.05, 0.10, 0.20\}$ sensitivity. All four of my required items are present.

**Steer 4 `[BLOCKING]` → CLOSED.** Numeric thresholds exist in all the places that consume them `[code]`: per-shape quarantine `cell_ceil_frac_max >= 0.50` / `cell_floor_frac_nonbase_max >= 0.90` (`BLUEPRINT.md` §2.A.5 item 4), `CP0` abort `cell_ceil_frac(1,1) >= 0.80` / `cell_floor_frac_nonbase_max >= 0.90` (`BLUEPRINT.md` §5, `ROADMAP.md` `CP0`, `SPLIT_PROTOCOL.md` §1), and Gate 4(i) is now measurable — empirical order-2 FWER on an identically-defined ceiling-saturated stratum, `Pillar 1 <= 0.065` vs `HC3 >= 0.20`, pre-registered margin $\ge 0.135$. The floor certificate correctly excludes the `(0,0)` baseline cell, which is the one cell that is left-censored for reasons that carry no information about the shape.

**Steers 5 & 10 `[BLOCKING]` / `[WORDING]` → CLOSED.** Pillar 2 is deferred to Stage 1B/2 behind Gate-4 Full Go (`BLUEPRINT.md` §2.B header, `ROADMAP.md` `CP2`, `AGENTS.md` §1, `README.md`), which is the path I recommended, and it is deferred *without* dropping the pre-registration — all four Steer-5 items are locked now rather than deferred with it: `M_{g_0} >= 32`, `min_origins_per_stratum >= 2`, a deterministic 3-tier stratification fallback selected from origin counts "before viewing $\Delta y_e$", and the EB variance floor $\nu_0 = 4$, $\hat\sigma^2_{\text{assay}} = 0.25$. On the two numbers I can check: the $M_{g_0} \ge 32$ floor matches my Pass-0 enumeration (≳2 origins/stratum at 16 strata), and the EB floor does what it claims — a singleton clade receives $\tilde s^2 = 0.25$ exactly, finite, so the explosive-$w_e$ failure is gone `[code; re-derived]`. The Tier-1 support rule ($\ge 80\%$ of populated strata with $\ge 2$ origins AND $\prod_s n_s! \ge 10^5$) is stated as a rule on counts only, which is what makes it non-post-hoc. Separately, the invented "Class-B Sovereign-Math Track" citation is gone from all five files that carried it and is replaced by an accurate `META_PLAN.md` §2 Layer-1 Track-2/3/5 reference plus an explicit "new post-Meta-Plan track outside original Tracks 01–09" `[code: grep -r 'Class-B' returns nothing]`. The exemption request is narrowed to the two Gate-4 comparators and the `CP0` diagnostic driver, with zero Pillar-2 exemption — matching the `weft-microbe` Steer-3 precedent's scope rather than exceeding it.

**Steer 6 `[BLOCKING]` → CLOSED.** The 8-cell partition is written out in `ROADMAP.md` as a table and restated identically in `BLUEPRINT.md` §5 `[code; compared cell by cell]`. It is genuinely exhaustive over $(a) \in \{\text{PASS}, \text{FAIL}\} \times k \in \{0,1,2,3\}$, and the `k = 1` region I flagged is split on *which* criterion fired: `(i)` only → narrow zero-Rust audit-note pivot; `(ii)` or `(iii)` only → kill standalone engine. That asymmetry is defensible and pre-registered, which is all I required. `AGENTS.md` §6 gained the matching deliverable for the pivot branch, so the outcome has somewhere to go.

**Steer 7 `[BLOCKING]` → CLOSED.** `MDE_80%_dR2 > 0.015` and `MDE_80%_ME > 0.010` now abort in the same currency as the Gate-3/Gate-4 criteria, and `MDE_80%_dilutions` was tightened from `> 2.0` to `> 1.5`. The sourced effect-size table in `BLUEPRINT.md` §5 is the part that makes the power claim auditable. Note the consequence, which is the right one: the 1.5-dilution threshold now sits strictly below the 2.0–3.0 assumed masking effects, so an arm can no longer clear `CP0` while being structurally incapable of clearing Gate 3. The table is correctly marked `[inference; verify in CP0]` rather than asserted.

**Steer 8 `[BLOCKING]` → CLOSED.** Unit of replication is the disjoint neutral panel, $P_{\text{panels}} = 100$, with panel-cluster-bootstrap 95% CI resampling panels to absorb cross-drug dependence — which is the dependence I flagged. The straddling rule has no gap: PASS needs $\hat\alpha \le 0.065$ AND upper CI $\le 0.090$ AND synthetic $\hat\alpha_{\text{syn}} \le 0.065$; ADD-PANELS fires only on $\hat\alpha \le 0.065$ with upper CI $> 0.090$, exactly once, to 200 *unused* panels; everything else is a hard fail. The $M_{\text{syn}} = 500$ replicates are now explicitly **independent-trait**, which was the actual defect — 500 dependent runs on 13 shared MIC vectors were never 500 trials. The binomial SE 0.0098 is retained but labelled as the exact binomial SE rather than as the reported uncertainty, so it no longer overstates precision.

**Steer 9 `[BLOCKING]` → CLOSED.** The two quantities are now unambiguously distinct formulas `[code]`. `eff_clades`: ridge $\widetilde K_{cc} = K_{\text{LRO},cc} + \lambda_K I$ with $\lambda_K = 10^{-3}$ declared, $\kappa > 10^6$ flagged, $n_{\text{eff}}(c) = \mathbf{1}^\top \widetilde K_{cc}^{-1} \mathbf{1}$, aggregated as $\min_{c \in \mathcal{C}_{\text{int}}(S)}$ over identifying cells with nonzero leverage — the aggregation rule I asked for, and restricting to identifying cells is the correct choice over a blind minimum. The clone limit is stated and checks out: $m$ identical clones give $n_{\text{eff}} = m/(m + 10^{-3}) \approx 1.00$, so the singularity I raised is resolved rather than hidden `[code; re-derived]`. `top2_clade_var_frac`: $\max(0, 1 - T_S^{(-g_1,-g_2)}/T_S)$ with an explicit degenerate branch returning 1.0 when $T_S = 0$ or the leave-out rank collapses — that branch matters, since it is the case where the ratio is undefined and quarantine is the safe direction.

**Steer 11 `[WORDING]` → CLOSED.** `<= 8T / 1h`, `< 12 GB` RAM, `< 15 GB` scratch, consistent across `README.md`, `ROADMAP.md`, `AUDIT_STATE.md` and `AGENTS.md` §4, each stating the macOS 10-core basis and the departure from `META_PLAN.md` §4.1's 24T WSL2 figure `[code: grep '12T' returns nothing]`. The provenance is now documented rather than inherited silently, which was the substance of the steer.

**Steer 12 `[WORDING]` → CLOSED.** `rpoB × rpoC` requires Pillar 1 null **AND** $\ge 1$ toggle-off oracle or Gate-4 incumbent calling it at `p_adj <= 0.05`, else recorded `UNINFORMATIVE` with zero Gate-4(iii) credit — in both `BLUEPRINT.md` §5 Gate 3 and `ROADMAP.md` `CP1`.2 `[code]`. The zero-credit clause is the operative part: it removes the incentive to count a silent control as a passed one.

**DOI note → CLOSED.** `README.md` now carries resolvable DOIs (`10.1371/journal.pgen.1006508`, `10.1128/mBio.01419-18`) in place of `../papers/*.pdf`, and `BLUEPRINT.md`'s origin note carries the same two `[code]`.

---

### Steer 13 `[WORDING]` — `cell_ceil_frac(1,1)` and `cell_ceil_frac_max` are two different statistics sharing a family name, and only one is defined.

`BLUEPRINT.md` §2.A.5 item 4 defines `cell_ceil_frac_max` as the maximum right-censored fraction across populated interaction cells. The `CP0` abort rule in `BLUEPRINT.md` §5, `ROADMAP.md` `CP0`, `SPLIT_PROTOCOL.md` §1 and `AGENTS.md` §2.7(b) instead tests `cell_ceil_frac(1,1) >= 0.80`, which appears nowhere as a definition `[code: grep -n 'cell_ceil_frac' across all tracked .md]`.

I read the intent as deliberate and correct — the `CP0` rule is a per-arm pre-check on the double-mutant cell that carries the control's power, the quarantine is a per-shape check over all cells during discovery, and `0.80` vs `0.50` reflects that difference. But `cell_ceil_frac(1,1)` is implied by its subscript rather than stated, and on a $q \in \{3, 4\}$ multi-allelic shape "the `(1,1)` cell" is not uniquely determined by the notation. Required: one sentence in `BLUEPRINT.md` §2.A.5 defining `cell_ceil_frac(c)` for an arbitrary cell $c$ and naming which cell the `CP0` rule evaluates for multi-allelic shapes (the pre-registered primary double-mutant cell, presumably). No threshold needs to change.

### Steer 14 `[WORDING]` — `AUDIT_STATE.md`'s steer counter still reads `12` against a hard cap of `1`.

The "Unresolved `[BLOCKING]` / `[WORDING]` steers" row reads `Current: 12`, `Hard Cap (RED Halt): 1`, annotated "Over cap (`RED`)," and the triage table marks all twelve `Audit Status: OPEN` with `Verified Commit: —` `[code]`. That was the correct state to hand me. It is now stale: this pass closes all twelve. Required, as the mechanical part of accepting this pass: set the counter to `0`, set each of Steers 1–12 to `CLOSED (Pass 1)` with `Verified Commit: 566f8de`, add Steers 13–14 as `OPEN` (counter `2` if O.J.R. prefers to carry them, which exceeds the cap of 1 — so either waive them to ride along into `CP0`, as `[WORDING]` steers normally do, or close them in the `CP0` commit), and flip `AUDIT_DEBT` per the `CP0` authorization below. Also update `Last Audited Commit` to `566f8de` and the `Pass 1` row of the Checkpoint Progress table.

---

### `CP0` Authorization

**`CP0` is cleared to start**, subject to one condition that is O.J.R.'s and not mine:

1. **Cleared on the audit:** Steers 1–12 are verified closed at `566f8de`. The four gates that Pass 0 found passable by post-hoc choice (Gate 2's coordinate lookup, `df_int`'s double definition, the threshold-free censoring certificates, Pillar 2's absent power rule) now each have a pre-registered rule that can return a failure. That was the whole content of the `CP0` lock, and it is discharged.
2. **Outstanding, O.J.R. only:** the narrowed debt-cap exemption in `AUDIT_STATE.md` — the two Gate-4 incumbent comparators (20-line Gaussian LMM, 30-line HC3 LMM) and the `CP0` real-genome null/oracle diagnostic driver, exempt from the 2-estimator / 500-LOC caps; zero Pillar-2 exemption. My Pass-0 recommendation stands and the request now matches it exactly. This is a governance decision, so I record it as outstanding rather than resolved; `CP0` should not begin until it is written into `AUDIT_STATE.md` either way, since the LOC counter's meaning depends on it.
3. **Steers 13–14 ride along:** both are `[WORDING]`. Fix them in the `CP0` commit. Neither affects what `CP0` computes.

Two things I will be checking at `CP0`, flagged now so they are not a surprise — both are Pass-0 items that were correctly deferred to `CP0` rather than fixed in documents, and neither is a steer:
- The GISP cell counts (`n_10 = 0`, 109 mosaic `mtrD`, 29 `mtrp+mtrD`, 9.5–31.4 kb tracts) remain **unverified against Wadsworth et al. 2018**. `BLUEPRINT.md` §1.A item 2 and `ROADMAP.md` `CP0` both now carry the obligation to confirm them against raw GISP files, which is the right place for it. Gate 2's empty-cell sub-arm depends on $n_{10} = 0$ actually holding.
- The claim that the per-shape Cholesky projection matches `hoeffding.rs` when $K_{\text{LRO}} = 0$ is still unverified; `pilot/cp0_verify_parity.py` is the named check at `< 1e-8`.

---

### Scope declaration

**Read in full `[code]`:** `CLAUDE.md`, `AUDIT_STATE.md`, `docs/audit/HANDOFF_PASS1.md`, `docs/BLUEPRINT.md`, `ROADMAP.md`, `splits/SPLIT_PROTOCOL.md` (all at `566f8de`); `docs/audit/AUDIT_LOG.md` (prior Pass-0 state); full diff `4301018..566f8de` for `README.md`, `AGENTS.md`, `CLAUDE.md`, `docs/audit/HANDOFF_PASS0.md`.

**Read in part `[code]`:** `README.md` and `AGENTS.md` at `566f8de` via the diff plus targeted greps (`Class-B`, `12T`, `cell_ceil_frac`, `same_hgt_block`) rather than full re-reads — both were read in full at Pass 0 and their changes are wholly contained in the diff.

**NOT read this pass:** `docs/META_PLAN.md`, `docs/PRE_PASS0_REVIEWS.md`, `docs/DEV_INSIGHTS.md` (all unchanged since `4301018`, confirmed by `git diff --stat`; `META_PLAN.md` §2 was re-checked at Pass 0 and the Class-B claim it refuted is now withdrawn, so no re-read was needed); `../WEFT` source including `rust/src/hoeffding.rs` (unchanged, strictly read-only, and the parity claim remains a `CP0` check rather than a documentary one); `papers/*.pdf` (outside the repository; the GISP counts stay `[inference]`-flagged and `CP0`-deferred as noted above); `LICENSE`, `.gitignore`, `pilot/`, `results/` (`.gitkeep` only, unchanged).

**Verification method:** this pass is documentary by necessity — there is no code at `566f8de` to inspect, which is itself consistent with the handoff's claim of zero `CP0` execution `[code: git diff --stat shows no files under pilot/ or results/]`. Charter rule 1 is satisfied against a named immutable commit. Charter rule 2 was executed first and occupies the bulk of this entry. Charter rule 3 is vacuous: nothing in `AUDIT_STATE.md` is marked `[WAIVED — O.J.R.]`, so nothing was skipped as waived. The three Pass-0 inspection scripts (Tobit weight asymptotics, weighted effective rank, permutation support) were re-derived rather than re-run from scratch where the fixed documents quote their numbers; all three quoted figures match.
