# Phase 0 side test: do the 14 closer hot stars belong to Cam OB1?

Written and pushed **before** the 14 stars are compared with Cam OB1 (2026-12-24). Later changes go in `DECISIONS.md`.
Code: `src/cam_ob1_test.py`, pushed with this file.

## Question

The test of Mirzoyan et al. (1991) found 14 hot stars at 0.70-1.10 mas that move alike (Sample B). Cam OB1, a known
association at about 1 kpc, partly overlaps that field. Are the 14 stars consistent with being part of it?

## Data (nothing new is downloaded)

- **Targets:** the same 14 stars, rebuilt with the same cuts. If the code doesn't return exactly 14, stop and report.
- **Control:** all other Sample B stars at 0.70-1.10 mas in the same field.
- **Reference:** Cam OB1 stars listed by Melnik & Dambis 2020 (arXiv:2002.05044, Table 1, Gaia DR2) with RUWE < 1.4,
  n_vis > 8 (their cuts) and corrected parallax 0.70-1.10 mas. DR2 zero point: -0.029 mas (arXiv:1804.09366).
- Gaia DR4 comes from the GAVO mirror with a constant parallax correction, so the result is **provisional**.

## Method

1. Turn each star's proper motion into km/s at its own parallax distance. Subtract solar motion and a flat rotation curve
   (astropy Galactocentric v4.0 solar values; 233.4 km/s). Repeat at +-10 km/s.
2. Reference centre = median; scatter = 1.4826 x MAD on each axis. A star **matches the motion** if its chi-square on the
   two axes is <= 5.99.
3. A star **matches the position** if it is within 5 deg of l, b = 140.0, +1.5, the centre of subgroup 1A, which is about
   10 x 10 deg (arXiv:1308.6162, Table 1).

## Verdict (fixed now)

| verdict | condition |
|---|---|
| can't tell | fewer than 10 reference stars |
| not consistent as a group | fewer than 8 of 14 match the motion, or fewer than 7 of 14 match the position |
| consistent | at least 8 match the motion, at least 7 match the position, at most 50% of control stars match the motion, and targets match more often than control (Fisher one-sided p < 0.05) |
| can't tell | anything else |

"Consistent" doesn't mean "members". Membership would need an independent check, such as radial velocities.
No verdict here changes the result of the 1991 test.

## What was already known, and the limits

- **Seen before these rules:** the reference stars, their motions and scatter; that there are 14 targets; and that they
  were chosen for moving alike. Not looked at: how the targets or control compare with Cam OB1 in motion or position.
- **One mark changed before the run.** The first draft, never pushed, needed 11 of 14 motion matches. The reference run
  then showed that only 11 of 15 reference stars pass their own test. At that rate a true group would reach 11 of 14 only
  about half the time, and 8 of 14 about 95% of the time. So the mark is 8, and the Fisher condition was added.
- **The targets were chosen by proper motion**, so their matches aren't independent of each other. The Fisher p-value is a
  minimum hurdle, not a true probability.
- **The reference is weak.** It has 15 stars with a wide scatter (7.9 / 3.3 km/s), all at l >= 140, while the 1991 field lies
  mostly at lower longitudes. Many listed Cam OB1 stars below l = 139 have parallaxes near 0.4 mas, far beyond 1 kpc.
- DR2 (reference) and DR4 (targets) proper motions may differ slightly in frame.
