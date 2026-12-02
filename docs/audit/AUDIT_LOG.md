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
