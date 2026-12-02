# CP0 Gate-4 Incumbent Comparators — Sanity Calibration on Identical Units

*Generated programmatically by `pilot/cp0_baselines.py` at `2026-12-02T19:02:41Z` (DEV only; no control pairs tested).*

| Unit set | Gaussian LMM FWER | HC3 LMM FWER |
|---|---:|---:|
| Real *M. tb* DEV neutral panels (`P=7` x 5 drugs; same panels as Gate 1) | 0.0857 `[0.0, 0.2]` | 0.5714 `[0.4, 0.7714]` |
| Independent-trait synthetic, GISP (`M=500`, same seeds as Gate 1) | 0.876 `[0.8442, 0.9021]` | 0.686 `[0.644, 0.7251]` |
| Ceiling-censored bimodal additive (oracle-4 data, `100` reps) | 0.98 `[0.93, 0.9945]` | 0.87 `[0.7902, 0.9224]` |
