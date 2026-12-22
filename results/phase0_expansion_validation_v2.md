# Phase 0 expansion step (mixture model, v2: bootstrap errors): validation on fresh synthetic skies

Frozen `src/phase0_expansion_mix.py` (SHA 3dac2617e0a784ec…) on groups from the frozen finder, fresh seeds from 700000, pre-registered in DECISIONS.md before this ran. Script: `src/phase0_validate_expansion.py`. Synthetic groups: 25 pc per axis, 2.5 km/s internal dispersion.

Groups found: 237/240.

| N | d (kpc) | p true | found | median p_l, p_b | median σ(p) | expanding (≥ 3σ) |
|---|---|---|---|---|---|---|
| 60 | 1.6 | 30 | 19/20 | 27.8, 28.9 | 17.3 | 11% |
| 60 | 2.3 | 0 | 20/20 | 9.1, -4.7 | 20.0 | 0% |
| 60 | 2.3 | 30 | 19/20 | 30.4, 22.4 | 19.7 | 11% |
| 60 | 3.5 | 30 | 19/20 | 24.9, 30.8 | 17.3 | 26% |
| 100 | 1.6 | 30 | 20/20 | 27.2, 27.7 | 13.6 | 35% |
| 100 | 2.3 | 0 | 20/20 | 0.5, -3.1 | 15.5 | 0% |
| 100 | 2.3 | 30 | 20/20 | 25.3, 19.9 | 14.6 | 25% |
| 100 | 3.5 | 30 | 20/20 | 32.2, 29.2 | 11.5 | 50% |
| 150 | 1.6 | 30 | 20/20 | 27.7, 26.3 | 9.8 | 70% |
| 150 | 2.3 | 0 | 20/20 | 2.9, -1.6 | 11.9 | 0% |
| 150 | 2.3 | 30 | 20/20 | 31.0, 28.3 | 11.7 | 45% |
| 150 | 3.5 | 30 | 20/20 | 25.9, 31.7 | 9.2 | 75% |

## Pass marks (fixed before this ran)

- False expansion at p = 0: 0.0% of 60 (pass; mark ≤ 5%)
- Median bias against a fit to the true members in the same field: -0.95 km/s/kpc; median σ(p) 14.1; |bias| < σ/3: pass
- 1σ coverage of the truth (p_true): 70% (pass; mark 55–80%)

Median bias against the true p: -2.2 (p = 30), +0.5 (p = 0) km/s/kpc.

## Reading the power

In these synthetic groups the expansion signal across one group dispersion is p·σ_x = 0.75 km/s, against 2.5 km/s internal motion, so single-group detections are hard by construction. Real associations are often larger (Markarian lists 50–170 pc), which raises the signal. Power is reported, not used as a pass mark.
