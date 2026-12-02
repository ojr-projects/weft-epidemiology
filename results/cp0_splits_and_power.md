# CP0 Splits, Raw GISP Verification & Power/Abort Summary — `WEFT-Epidemiology`

*Generated programmatically by `pilot/cp0_splits_and_power.py` at `2026-12-02T18:38:44Z`. `VAULT_FINAL` phenotypes/MICs were never read (vault genotypes used only for <=50-SNP component assignment).*

## 1. CRyPTIC *M. tuberculosis*

- Universe (phenotyped isolates at the 12 split sites): `12494`.
- Distance: position-level whole-genome SNP distance over all filter-pass, non-het, non-null VARIANTS SNP calls outside PE/PPE gene spans; missing calls (null/het/filter-fail) at a position are not counted; different alt bases at one position count as equal. Positions `406710`, median alt calls/isolate `804.0`.
- Components at `<= 50` SNPs: `5681` components, largest `324` (`0.0259` of isolates), `109` straddling, `421` isolates moved ({'DEV->VAL_DEV': 182, 'DEV->VAULT_FINAL': 25, 'VAL_DEV->DEV': 139, 'VAL_DEV->VAULT_FINAL': 13, 'VAULT_FINAL->DEV': 53, 'VAULT_FINAL->VAL_DEV': 9}); cross-split pairs `<= 50` SNPs after assignment: `0`.
- Rule: single linkage over ALL isolate pairs with d<=50; straddling components go wholly to the split holding most of their isolates; ties -> VAULT_FINAL > VAL_DEV > DEV. MIC-blind.
- Fractions DEV/VAL_DEV/VAULT_FINAL: site-level `{'DEV': 0.5063, 'VAL_DEV': 0.191, 'VAULT_FINAL': 0.3027}` -> realized `{'DEV': 0.5051, 'VAL_DEV': 0.1941, 'VAULT_FINAL': 0.3008}` (target `{'DEV': 0.5, 'VAL_DEV': 0.2, 'VAULT_FINAL': 0.3}`); counts `{'DEV': 6311, 'VAL_DEV': 2425, 'VAULT_FINAL': 3758}`.
- `K_LRO`: `4631` DEV SNPs (AF >= 1%; excludes PE/PPE spans, +-5 kb WHO AMR genes, all neutral-panel SNPs).
- Neutral panels: pool `457` synonymous SNPs (>100 kb from WHO genes, 0.8023 of genome excluded; MAF [0.004, 0.43907]) -> **`7` disjoint L=64 panels** (100 required, 200 with expansion).

| Arm | Currency | $N_{dev}$ | $n_{00}/n_{01}/n_{10}/n_{11}$ | $\beta_1$ | `eff_clades` (unit-diag K diag.) | Ceil($c_{primary}$) | Nonbase floor max | `MDE_80%` dil / $\Delta R^2$ / ME | max ME drop (diag.) | Verdict |
|---|---|---:|---|---:|---:|---:|---:|---|---:|---|
| `mtb_Rv0678_x_mmpL5_BDQ` | ME | 5137 | 4974/40/97/26 | 1 | 0.483 (1.026) | 0.0 | 0.95 | 1.9693 / 0.01028 / 0.002 | 0.00509 | **ABORT** (eff_clades=0.483<3.0; cell_floor_frac_nonbase_max=0.950>=0.90; MDE_80%_dilutions=1.969>1.5) |
| `mtb_Rv0678_x_mmpL5_CFZ` | ME | 5096 | 4939/42/90/25 | 1 | 0.488 (1.027) | 0.0 | 1.0 | 1.6174 / 0.01204 / 0.00202 | 0.00494 | **ABORT** (eff_clades=0.488<3.0; cell_floor_frac_nonbase_max=1.000>=0.90; MDE_80%_dilutions=1.617>1.5) |
| `mtb_eis_prom_x_eis_lof_KAN` | ME | 5686 | 5501/6/177/2 | 1 | 3.245 (1.268) | 0.0 | 1.0 | 10.3362 / 0.02684 / 0.00194 | 0.00038 | **ABORT** (n_11=2<10; cell_floor_frac_nonbase_max=1.000>=0.90; MDE_80%_dilutions=10.336>1.5) |
| `mtb_embB_x_embA_ubiA_EMB` | dR2 | 4740 | 3368/436/736/200 | 1 | 111.306 (85.266) | 0.565 | 0.0069 | 0.4935 / 0.00308 / — | — | **CONTINUE** (all rules pass) |
| `mtb_inhA_x_katG_INH` | dR2 | 5710 | 1850/3237/194/429 | 1 | 31.061 (21.538) | 0.697 | 0.1755 | 1.1628 / 0.00364 / — | — | **CONTINUE** (all rules pass) |
| `mtb_rpoB_x_rpoC_RIF_negctrl` | dR2 | 5430 | 2655/1241/337/1197 | 1 | 51.746 (35.955) | 0.9507 | 0.4287 | 1.4127 / 0.00792 / — | — | **ABORT** (cell_ceil_frac(c_primary)=0.951>=0.80) |
| `mtb_gyrA_x_gyrB_LEV` | dR2 | 4942 | 3739/466/685/52 | 1 | 29.934 (26.584) | 0.4231 | 0.0215 | 0.6917 / 0.00186 / — | — | **CONTINUE** (all rules pass) |

## 2. *N. gonorrhoeae* GISP

- DEV `882` / VAL_DEV `218` = `0.8018` / `0.1982` (target 0.70 / 0.30; BAPS sets fixed by the previous implementer; realized ratio reported, NOT re-tuned.); VAULT_FINAL (non-US, IDs only) `2837`.
- Pairwise core-SNP distances for GISP are not available locally (only 19 query strains in ngon_mtrd/distances); the >=20-SNP DEV/VAL_DEV buffer and the >=20-SNP vault dedup are UNVERIFIED.
- Wadsworth 2018 raw check (`n=1100`): mosaic mtrp `29`, mosaic mtrD (>=10 aa) `1`, (mtrp, mtrD_seq) `{'n_00': 1070, 'n_01': 1, 'n_10': 29, 'n_11': 0}`, (mtrp, mtrD_BAPS) `{'n_00': 856, 'n_01': 215, 'n_10': 0, 'n_11': 29}`; claimed `{'n_10': 0, 'n_mosaic_mtrD': 109, 'n_mtrp_and_mtrD': 29}`.

| Arm | Currency | $N_{dev}$ | $n_{00}/n_{01}/n_{10}/n_{11}$ | $\beta_1$ | `eff_clades` (unit-diag K diag.) | Ceil($c_{primary}$) | Nonbase floor max | `MDE_80%` dil / $\Delta R^2$ / ME | max ME drop (diag.) | Verdict |
|---|---|---:|---|---:|---:|---:|---:|---|---:|---|
| `ngon_porB_x_mtrR_CRO` | dR2 | 882 | 47/127/30/678 | 1 | 26.214 (3.811) | 0.0 | 0.0 | 1.4354 / 0.01986 / — | — | **ABORT** (MDE_80%_dR2=0.0199>0.015) |
| `ngon_porB_x_mtrR_CFX` | dR2 | 825 | 44/124/29/628 | 1 | 25.876 (3.8) | 0.0 | 0.0 | 1.6238 / 0.01537 / — | — | **ABORT** (MDE_80%_dilutions=1.624>1.5; MDE_80%_dR2=0.0154>0.015) |
| `ngon_penA_x_mtrR_CRO` | dR2 | 882 | 68/512/9/293 | 1 | 2.049 (1.508) | 0.0 | 0.0 | 1.5829 / 0.01177 / — | — | **ABORT** (eff_clades=2.049<3.0; MDE_80%_dilutions=1.583>1.5) |
| `ngon_pbp2_542_551_x_porB_CRO` | dR2 | 882 | 121/394/53/314 | 1 | 2.244 (2.395) | 0.0 | 0.0 | 0.9116 / 0.01559 / — | — | **ABORT** (eff_clades=2.244<3.0; MDE_80%_dR2=0.0156>0.015) |
| `ngon_gyrA_x_parC_CIP` | dR2 | 882 | 303/0/29/550 | 0 | 1.719 (—) | 0.0 | 0.0 | — / — / — | — | **ABORT** (beta1==0 (empty cell; MDE undefined)) |
| `ngon_mtrp_x_mtrD_AZI_gate2_empty` | dR2 | 882 | 799/73/0/10 | 0 | 9.684 (—) | 0.0 | 0.0 | — / — / — | — | **UNIDENTIFIABLE_EMPTY_CELL** (beta1==0 (empty cell; MDE undefined)) |

## 3. Conditional *S. pneumoniae*
- **DROPPED_AT_CP0:** No packaged <15 GB direct-download core-SNP + quantitative beta-lactam MIC bundle (GPS_metadata probe failed; see results/cp0_dataset_verification.json).
