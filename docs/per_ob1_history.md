# Per OB1 through 77 years: the history of two numbers

How the distance and expansion speed of the Perseus association around h and χ Persei were estimated, from Byurakan
in 1949 to Gaia DR4 in 2026. Every row is from a primary source read for this project (page numbers in the linked
notes). No row is a verdict. The question each era could answer depended on its data.

| year | source | distance | expansion speed | how it was estimated |
|---|---|---|---|---|
| 1949 | Ambartsumian, AZh 26, 3 (as reported by Gurzadyan 1949, p. 17) | — | "of order 10 km/s" for associations in general | "indirect considerations". **Original not yet read.** |
| 1949 | Gurzadyan, CoBAO 4 (May 1949), p. 17 | — | **15.9 km/s** (Perseus; 60 stars, 16 with radial velocities; mean RV −41.7 km/s) | V₀ = 1.73 × radial-velocity dispersion (uniform expanding sphere); measurement errors not removed, so an overestimate (his own caveat) |
| 1951 | Markarian, CoBAO 9, Table 1 | **1800 pc** (h and χ Per) | — | photometric distances of early-type stars |
| 1952 | Markarian, DAN Arm. SSR 15, 11 | **1510 pc** (true modulus 10.9 ± 0.49), size 150 pc, 75 members | — | true distance modulus of member stars (as printed in his table) |
| 1955 | Ambartsumian, Observatory 75, 72, p. 74 | (diameter 180 pc) | **at least 6 km/s** | lower limit: radius / age ceiling of ~15 Myr from galactic tides |
| 1991 | Mirzoyan, Ambaryan & Garibdzhanyan, Astrofizika 34, 357 | two groups: **1160 pc** and **2340 pc** | ~25 and ~14 km/s | radial velocity vs distance from centre; 20 and 37 stars with RVs |
| 2020 | Melnik & Dambis, MNRAS 493, 2339 (arXiv:2002.05044) | 1.83 kpc (adopted, short scale) | ũ = 1.8 and 2.7 km/s; V_dc = 5.0 ± 1.7 km/s at 40 pc | Gaia DR2 proper motions, linear expansion fit |
| 2026 | this project, blind test of the 1991 split (`results/mirzoyan1991_two_associations_provisional_gavo.md`) | most of the 1991 "near" stars are at ~2.2 kpc like the rest; a few are foreground. Near association **not confirmed** (provisional) | — | Gaia DR4 parallaxes of the paper's own stars |
| 2026 | this project, `results/per_ob1_dr4.md`, `results/per_ob1_distance.md` | **2.28 ± 0.03 kpc** (DR4, bias-corrected; 2.62 raw) | ũ = 2.5 ± 0.7 and 3.9 ± 0.7 km/s at 2.28 kpc | Gaia DR4 proper motions, same method as 2020; `new-unconfirmed` |

## What stands out (observations, not conclusions)

1. **Speeds fall as the data improve.** Radial-velocity-dispersion estimates (1949, 1991) give 14–25 km/s. Proper-motion
   fits (2020, 2026) give a few km/s. One candidate explanation is that dispersion methods count measurement errors,
   binary orbits and runaway stars as expansion. Gurzadyan flagged the first of these in 1949. This is a hypothesis
   to test, not a finding.
2. **The distance has moved by a factor of ~1.5.** Byurakan's 1952 value (1.5 kpc) is far below Gaia DR4 (2.28 kpc);
   the 1991 far group (2.34 kpc) is close to it.
3. **Ambartsumian's 1955 statement is a lower limit tied to an age ceiling.** Modern ages for h and χ Per are often
   quoted near 14 Myr (to be cited from a specific paper before use). Whether the limit holds is the subject of the
   pre-registered comparison (`prereg/phase0_ambartsumian_comparison.md`, section 6), not of this table.
4. **Byurakan's two-association claim (1991) is directly testable with Gaia DR4.** The rules are in
   `prereg/phase0_mirzoyan1991_two_associations.md`, written before looking.

## Sources still to read

- Ambartsumian 1949, AZh 26, 3 (the original "~10 km/s" or "~5 km/s" statement; not in ADS scans or the Armenian
  library).
- Ambartsumian, Doklady AN SSSR 68, 21 (1949): the first ("preliminary") list of associations, per Markarian 1952.
- Ambartsumian & Markarian 1949, CoBAO 2 (P Cygni association): downloaded, not yet read.
