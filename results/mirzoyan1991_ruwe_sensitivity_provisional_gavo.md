# What the RUWE cut removes: post hoc check of the two-association test

> **PROVISIONAL and post hoc** (2026-12-23). Same GAVO data and constant parallax bias as `mirzoyan1991_two_associations_provisional_gavo.md`. Written after that result was seen; it can't change the verdict.

Script: `src/mirzoyan_ruwe_sensitivity.py`. Near = the paper's Table 2; far = Tables 3–4. Parallaxes in mas, bias-corrected.

| sample | N near / far | median near / far | near stars > 0.70 | near stars 0.70–1.10 | ΔBIC | components (mean, σ) | stars in larger-parallax component (≥ 15 needed) |
|---|---|---|---|---|---|---|---|
| as run: RUWE < 1.4 | 22 / 77 | 0.450 / 0.440 | 1 | 0 | 206.9 | 1.025, 0.493; 0.437, 0.040 | 4 |
| RUWE < 1.4 or missing | 26 / 91 | 0.457 / 0.442 | 5 | 2 | 292.1 | 1.145, 0.454; 0.439, 0.039 | 9 |
| no RUWE cut | 30 / 101 | 0.457 / 0.443 | 6 | 3 | 292.4 | 1.088, 0.451; 0.440, 0.041 | 10 |

- Matched stars: 131 of 168 have a parallax. RUWE is missing for 18 (4 near, 14 far) and ≥ 1.4 for 14.
- The missing-RUWE near stars are Blanco 1904 (B2e, 1.79 mas), Blanco 2033 (B1Vpe, 1.02 mas), Blanco 2233 (B2e, 1.42 mas), Blanco 2520 (B2pe, 0.72 mas).
- Bound: with no RUWE cut, 6 near stars are above 0.70 mas. 8 of the 38 are unmatched. Even if all 8 were nearby, at most 14 of 38 would be.
