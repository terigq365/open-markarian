# Would the 1991 test have found a real near group? (planted-group check)

Written and pushed **before** any planted sample was run (2026-12-24). Code: `src/mirzoyan_injection.py`, pushed with this
file. Later changes go in `DECISIONS.md`.

## Why

Our test of Mirzoyan et al. (1991) said "not confirmed". That only counts against the 1991 claim if the test would have
found the near group had it been real. We should have checked this before the test ran, and didn't. This check comes
**after** the result is known, and must be described that way.

## Method

- The decision rule is the Sample A part of the published test, unchanged. The code first has to reproduce the real result.
- Each simulated sample has 99 stars, like the real one: 77 drawn from the real far-group stars, plus 22 "listed near" stars.
- Planted near stars sit at 1160 pc (the 1991 value) and use the real parallax and proper-motion errors of the listed near stars. They share the median
  proper motion of real hot field stars at that distance, plus a random spread. Listed near stars that aren't planted
  are drawn from the real far group.
- Eight cases, 200 samples each, seeds from 910000. They vary the number of true near stars (22, 18, 15, 11, 0), the depth
  (50 pc, or the full published spread of 250 pc) and the velocity spread (2, 4, 6 km/s). For comparison, Melnik & Dambis
  2020 (arXiv:2002.05044, Table 3) give 3.3 / 2.9 km/s for Cam OB1.
- The main case is 22 of 22 near, 50 pc, 4 km/s. Sample B isn't simulated.

## Marks (fixed now)

1. **Main case found in at least 90% of samples.**
2. **False alarms, with no near group, in at most 5%.**

The other cases are reported without a mark.

## What each outcome means (fixed now)

- **Both pass:** the paper may say the test was able to find such a group.
- **Mark 1 fails:** the paper must say that its formal test could miss a real near group, name the criterion responsible, and
  not use the formal verdict as evidence against the 1991 claim.
- **Mark 2 fails:** the test gives false alarms and must be redesigned before use.
- The criteria and verdict of the original test are not changed in any case.

**Direct count, reported either way:** how many of the 22 listed near stars have parallaxes above 0.70 mas (1 in the real
data), against the number expected if the 1991 distances were right (1160 pc, spread 250 pc). It doesn't use the formal
criteria. It was chosen after the real count was known.

## Stated in advance

One criterion rejects a near group whose velocity spread is at least 0.8 times that of field hot stars on both axes. The
field spread we measured is small (4.7 / 3.6 km/s), similar to that of a real association. We expect this may reject real
groups, so mark 1 may fail.
