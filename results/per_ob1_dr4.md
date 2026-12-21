# Step 3b: Per OB1 on Gaia DR4, same stars, method and constants as Step 3a

| quantity | DR2 (Step 3a, reproduced) | DR4 (this step) |
|---|---|---|
| p_l (km/s/kpc) | 51.0 ± 8.6 | 50.2 ± 8.2 |
| p_b (km/s/kpc) | 65.3 ± 9.7 | 68.0 ± 9.3 |
| ũ_l (km/s) | 1.8 ± 0.6 | 1.7 ± 0.5 |
| ũ_b (km/s) | 2.7 ± 0.6 | 2.8 ± 0.6 |
| V_dc at 40 pc (km/s) | 1.4 ± 0.6 | 1.8 ± 0.6 |
| N stars | 149 | 146 (outliers removed: 0) |
| median proper-motion error (mas/yr) | 0.123 | 0.006 |

DR4 − DR2 difference: p_l -0.06σ, p_b +0.21σ (combined errors; the two releases share many observations, so these errors are not fully independent).
Stars: 146 of the 149 Step 3a stars have DR4 proper motions (3 without).

Caveats (open, see DECISIONS.md):
- The distance r = 1.83 kpc is the paper's adopted value. DR4 parallaxes suggest a larger distance, and since velocities scale with r, p, ũ and V_dc would scale too. Not changed here.
- No DR4 parallax-bias correction is applied (it isn't used by this method).
- Status: `new-unconfirmed` (DR4 values are new numbers from the reproduced method, not yet independently confirmed).
