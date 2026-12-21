# Per OB1 distance from Gaia DR4 parallaxes

| version | group parallax (mas) | distance (kpc) | stars kept / used | ratio to paper's 1.83 kpc |
|---|---|---|---|---|
| raw DR4 parallax | 0.3817 ± 0.0016 | 2.620 (+0.011/−0.011) | 115 / 131 | 1.432 |
| corrected: parallax − tentative_parallax_bias | 0.4383 ± 0.0052 | 2.282 (+0.028/−0.027) | 115 / 131 | 1.247 |

Stars with no bias value: 0. The 3σ clip removes interlopers (see 'kept').

## Step 3b fit rerun at each distance (DR4 proper motions, same 146 stars)

| distance | p_l (km/s/kpc) | p_b (km/s/kpc) | ũ_l (km/s) | ũ_b (km/s) | e₁ (km/s) | V_dc at shell (km/s) |
|---|---|---|---|---|---|---|
| paper 1.83 kpc | 50.2 ± 8.2 | 68.0 ± 9.3 | 1.7 ± 0.5 | 2.8 ± 0.6 | 1.51 | 1.8 ± 0.6 (n=11) |
| DR4 corrected 2.28 kpc | 50.2 ± 8.2 | 68.0 ± 9.3 | 2.5 ± 0.7 | 3.9 ± 0.7 | 1.51 | 2.5 ± 0.8 (n=11) |
| DR4 raw 2.62 kpc | 50.2 ± 8.2 | 68.0 ± 9.3 | 3.1 ± 0.8 | 4.7 ± 0.9 | 1.51 | 3.0 ± 0.9 (n=11) |

The shell is taken at the same angular radius (40 pc × r/1.83).

Status: `new-unconfirmed`. Caveat: the Gaia team labels the DR4 bias correction tentative (arXiv:2612.02792), so the raw-parallax row is kept as the other bound.
