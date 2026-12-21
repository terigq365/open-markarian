# Step 3a: Per OB1 reproduction on Gaia DR2 (Melnik & Dambis 2020)

Data: the paper's own Table 1 (Gaia DR2), with cuts n_vis > 8, RUWE < 1.4 and |V'| ≤ 50 km/s. Constants from their Table 2: l0 = 134.70°, b0 = −3.14°, r = 1.83 kpc, a = 0.064 kpc, V_r = −43.2 km/s. Rules: `prereg/phase0_reproduction_target.md`.

| quantity | ours | published | difference | verdict |
|---|---|---|---|---|
| p_l | 49.8 ± 8.6 | 51 ± 9 | 0.13σ | PASS |
| p_b | 81.7 ± 11.6 | 65 ± 10 | 1.67σ | FLAG |
| ut_l | 1.7 ± 0.6 | 1.8 ± 0.6 | 0.20σ | PASS |
| ut_b | 3.7 ± 0.7 | 2.7 ± 0.6 | 1.70σ | FLAG |
| e1 | 1.51 | 1.52 ± 0.02 |  | check |
| N | 150 (outliers removed: 0) | 149 |  | PASS |
| V_dc at 40 pc (±3 pc) | 1.4 ± 0.7 (n=11) | 5.0 ± 1.7 | 2.12σ | secondary |
| V_dc at 40 pc (±5 pc) | 1.6 ± 0.6 (n=14) | 5.0 ± 1.7 | 1.99σ | secondary |

**Overall (primary targets p_l, p_b and N): FLAG**

Sensitivity: the paper's table lists two stars twice (Hiltner 301 = HD 14645; OOS 1781 = HD 14321). Without the duplicates: p_l = 50.1 ± 8.3, p_b = 81.9 ± 11.7 km/s/kpc, N = 148.

## Diagnostic (not the official result)

The paper's Appendix lists the stars it excluded as |V'| > 50 km/s; for Per OB1 that is **HD 12323**. Measured against the median, mean or fitted group velocity, our code finds HD 12323 at V_b' ≈ −42 to −43 km/s, under the 50 km/s cut, so the pre-registered rule keeps it. Removing it, as the paper documents:

- p_l = 51.0 ± 8.6 (paper 51 ± 9)
- p_b = 65.3 ± 9.7 (paper 65 ± 10)
- ũ_l = 1.8, ũ_b = 2.7 km/s (paper 1.8, 2.7)
- N = 149 (paper 149)
- shell V_dc at 40 pc = 1.4 ± 0.6 km/s, n = 11 (paper 5.0 ± 1.7): still not reproduced

Open questions: (1) which reference velocity puts HD 12323 above 50 km/s in the paper; (2) how the paper defined the shell velocity V_dc. Our reading of Section 3.5 gives about 1.4 km/s, not 5.0.

Status of these numbers: `reproduced` (a published result recomputed from the same data). Nothing here is new.
