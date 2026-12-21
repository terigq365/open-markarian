# Step 3a: Per OB1 reproduction on Gaia DR2 (Melnik & Dambis 2020)

Official run: the paper's own documented method, including its exclusion of HD 12323 (Appendix), adopted 2026-12-20 after an audit (see DECISIONS.md). Data: the paper's own Table 1 (Gaia DR2), with cuts n_vis > 8, RUWE < 1.4, |V'| ≤ 50 km/s, and the Appendix exclusion. Constants from their Table 2: l0 = 134.70°, b0 = −3.14°, r = 1.83 kpc, a = 0.064 kpc, V_r = −43.2 km/s. Rules: `prereg/phase0_reproduction_target.md`.

| quantity | ours | published | difference | verdict |
|---|---|---|---|---|
| p_l | 51.0 ± 8.6 | 51 ± 9 | 0.00σ | PASS |
| p_b | 65.3 ± 9.7 | 65 ± 10 | 0.03σ | PASS |
| ut_l | 1.8 ± 0.6 | 1.8 ± 0.6 | 0.08σ | PASS |
| ut_b | 2.7 ± 0.6 | 2.7 ± 0.6 | 0.06σ | PASS |
| e1 | 1.51 | 1.52 ± 0.02 |  | check |
| N | 149 (outliers removed: 0) | 149 |  | PASS |
| V_dc at 40 pc (±3 pc) | 1.4 ± 0.6 (n=11) | 5.0 ± 1.7 | 2.13σ | secondary |
| V_dc at 40 pc (±5 pc) | 1.6 ± 0.6 (n=14) | 5.0 ± 1.7 | 1.97σ | secondary |

**Overall (primary targets p_l, p_b and N): PASS**

**Pre-registered rule as written** (HD 12323 kept, because it measures 43 km/s, under the 50 km/s cut): p_l = 49.8 ± 8.6, p_b = 81.7 ± 11.6 (1.67σ, FLAG), N = 150. This was the first result and stays on record.

Sensitivity: the paper's table lists two stars twice (Hiltner 301 = HD 14645; OOS 1781 = HD 14321). Without the duplicates: p_l = 51.2 ± 8.3, p_b = 65.4 ± 9.8 km/s/kpc, N = 147.

## Audit behind the decision (2026-12-20)

- HD 12323 is the only single star whose removal reproduces p_l, p_b **and** their errors (out of 150).
- The paper's Appendix explicitly lists HD 12323 (Per OB1) among the 17 stars it excluded.
- Alternative tested, not adopted: an error-weighted fit with HD 12323 kept gives p_b = 68.3 (within 1σ), but doesn't reproduce the errors or N, and contradicts the Appendix.
- The paper's Table 1 values agree with the live Gaia DR2 archive (`src/verify_dr2_table.py`) for the first 73 of 161 stars checked, HD 12323 included (parallax identical, proper motions within 0.001 mas/yr). The full check is still running.
- Open: which reference velocity puts HD 12323 above 50 km/s in the paper (ours: about 43 km/s).
- Not reproduced (secondary): shell V_dc at 40 pc; ours 1.4 ± 0.6 (pre-registered run: 1.4), paper 5.0 ± 1.7. Open: how the paper defined V_dc.

Status of these numbers: `reproduced` (a published result recomputed from the same data). Nothing here is new.
