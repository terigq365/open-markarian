# Phase 0 expansion step (mixture model): validation on fresh synthetic skies

Frozen `src/phase0_expansion_mix.py` (SHA 95d50ff11618b772…) on groups from the frozen finder, fresh seeds from 600000, pre-registered in DECISIONS.md before this ran. Script: `src/phase0_validate_expansion.py`. Synthetic groups: 25 pc per axis, 2.5 km/s internal dispersion.

Groups found: 237/240.

| N | d (kpc) | p true | found | median p_l, p_b | median σ(p) | expanding (≥ 3σ) |
|---|---|---|---|---|---|---|
| 60 | 1.6 | 30 | 20/20 | 29.1, 31.9 | 12.5 | 55% |
| 60 | 2.3 | 0 | 20/20 | 2.3, 7.1 | 11.3 | 15% |
| 60 | 2.3 | 30 | 17/20 | 19.2, 23.5 | 11.5 | 47% |
| 60 | 3.5 | 30 | 20/20 | 23.4, 40.5 | 11.0 | 80% |
| 100 | 1.6 | 30 | 20/20 | 26.3, 30.1 | 10.1 | 60% |
| 100 | 2.3 | 0 | 20/20 | -1.0, -2.8 | 9.8 | 0% |
| 100 | 2.3 | 30 | 20/20 | 31.8, 30.7 | 9.2 | 85% |
| 100 | 3.5 | 30 | 20/20 | 30.9, 28.0 | 8.9 | 85% |
| 150 | 1.6 | 30 | 20/20 | 26.7, 32.6 | 8.4 | 95% |
| 150 | 2.3 | 0 | 20/20 | 1.5, 0.3 | 7.8 | 10% |
| 150 | 2.3 | 30 | 20/20 | 28.2, 26.8 | 6.5 | 90% |
| 150 | 3.5 | 30 | 20/20 | 29.4, 31.4 | 7.6 | 95% |

## Pass marks (fixed before this ran)

- False expansion at p = 0: 8.3% of 60 (FAIL; mark ≤ 5%)
- Median bias against a fit to the true members in the same field: +0.10 km/s/kpc; median σ(p) 9.1; |bias| < σ/3: pass
- 1σ coverage of the truth (p_true): 50% (FAIL; mark 55–80%)

Median bias against the true p: -1.2 (p = 30), +1.5 (p = 0) km/s/kpc.

## Reading the power

In these synthetic groups the expansion signal across one group dispersion is p·σ_x = 0.75 km/s, against 2.5 km/s internal motion, so single-group detections are hard by construction. Real associations are often larger (Markarian lists 50–170 pc), which raises the signal. Power is reported, not used as a pass mark.
