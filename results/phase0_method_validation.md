# Phase 0 group finder: final validation on synthetic skies

Frozen code `src/phase0_groups.py` (SHA-256 2d13321891210d7b…), S_min = 6.0, fresh seeds from 500000, pre-registered in DECISIONS.md before this ran. Synthetic sky: `src/phase0_simulate.py` (calibrated on the already-seen Per OB1 field; planted groups 25 pc per axis, 2.5 km/s internal dispersion, bulk velocity equal to the field median at their distance). Script: `src/phase0_validate.py`.

## Fields with any false group (pass mark ≤ 5%)

| fields | false-group rate | pass |
|---|---|---|
| N=100, d=1.0 kpc (20) | 0% | yes |
| N=100, d=1.6 kpc (20) | 0% | yes |
| N=100, d=2.3 kpc (20) | 5% | yes |
| N=100, d=2.3 kpc, p=0 (20) | 0% | yes |
| N=100, d=3.0 kpc (20) | 10% | NO |
| N=100, d=3.5 kpc (20) | 0% | yes |
| N=150, d=1.0 kpc (20) | 0% | yes |
| N=150, d=1.6 kpc (20) | 0% | yes |
| N=150, d=2.3 kpc (20) | 5% | yes |
| N=150, d=3.0 kpc (20) | 0% | yes |
| N=150, d=3.5 kpc (20) | 0% | yes |
| N=25, d=1.0 kpc (20) | 0% | yes |
| N=25, d=1.6 kpc (20) | 0% | yes |
| N=25, d=2.3 kpc (20) | 0% | yes |
| N=25, d=3.0 kpc (20) | 0% | yes |
| N=25, d=3.5 kpc (20) | 0% | yes |
| N=40, d=1.0 kpc (20) | 0% | yes |
| N=40, d=1.6 kpc (20) | 5% | yes |
| N=40, d=2.3 kpc (20) | 0% | yes |
| N=40, d=3.0 kpc (20) | 5% | yes |
| N=40, d=3.5 kpc (20) | 5% | yes |
| N=60, d=1.0 kpc (20) | 25% | NO |
| N=60, d=1.6 kpc (20) | 0% | yes |
| N=60, d=2.3 kpc (20) | 0% | yes |
| N=60, d=3.0 kpc (20) | 0% | yes |
| N=60, d=3.5 kpc (20) | 0% | yes |
| null, 100/deg2 (50) | 0% | yes |
| null, 200/deg2 (50) | 0% | yes |

All 620 fields: 1.9% have at least one false group.

## Recovery of planted expanding groups (p = 30 km/s/kpc), 20 fields per cell

| hot members \ distance | 1.0 kpc | 1.6 kpc | 2.3 kpc | 3.0 kpc | 3.5 kpc |
|---|---|---|---|---|---|
| 25 | 0% | 30% | 5% | 5% | 0% |
| 40 | 25% | 90% | 70% | 85% | 90% |
| 60 | 60% | 100% | 100% | 100% | 100% |
| 100 | 100% | 100% | 95% | 90% | 100% |
| 150 | 100% | 100% | 95% | 100% | 100% |

Pass mark: ≥ 90% for N ≥ 40 at ≤ 2.5 kpc (cells 40–150 × 1.0–2.3 kpc):

**FAIL** in N=40 at 1.0 kpc (25%), N=40 at 2.3 kpc (70%), N=60 at 1.0 kpc (60%)

## Quality of recovered groups (medians)

| hot members | purity | completeness | distance error | expansion detected (≥ 3σ) | median p_l, p_b (true 30) |
|---|---|---|---|---|---|
| 25 | 0.89 | 0.74 | 0.3% | 0% of 8 | 9.8, 14.3 |
| 40 | 0.93 | 0.72 | 0.4% | 6% of 72 | 14.4, 13.3 |
| 60 | 0.95 | 0.73 | 0.3% | 10% of 92 | 16.0, 14.2 |
| 100 | 0.97 | 0.74 | 0.2% | 24% of 97 | 18.0, 19.6 |
| 150 | 0.97 | 0.73 | 0.1% | 32% of 99 | 15.4, 16.3 |

## False-expansion control (N = 100, 2.3 kpc, p = 0)

Recovered 20/20; graded expanding (≥ 3σ): 0/20; median p_l, p_b = 1.8, 1.9 km/s/kpc.

## Detection limit (for the rules amendment)

Cells with recovery ≥ 90%: N=40 at 1.6 kpc, N=40 at 3.5 kpc, N=60 at 1.6 kpc, N=60 at 2.3 kpc, N=60 at 3.0 kpc, N=60 at 3.5 kpc, N=100 at 1.0 kpc, N=100 at 1.6 kpc, N=100 at 2.3 kpc, N=100 at 3.0 kpc, N=100 at 3.5 kpc, N=150 at 1.0 kpc, N=150 at 1.6 kpc, N=150 at 2.3 kpc, N=150 at 3.0 kpc, N=150 at 3.5 kpc.
Outside these cells, a missing group is reported as **below detection limit**, never as evidence that the association isn't real.

## Limits of this test

- The synthetic field is a model calibrated on one region (Per OB1). Real fields differ in density, extinction and kinematic structure, so these rates are guides, not guarantees.
- Planted groups are round Gaussians. Real associations are clumpy and elongated.
- The bulk velocity equals the field median, the hardest case for kinematic detection.
