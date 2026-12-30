# Per I (Perseus OB1): first graded association

*30 December 2026. Gaia DR4 rows from ESA's bulk files (rules section 15). Rules: `prereg/phase0_rules.md`. Code:
`src/phase0_grade.py`, `src/phase0_sensitivity.py`. Tables: `data/derived/phase0_Per_I_grade.csv`,
`data/derived/phase0_Per_I_groups.csv`.*

**Per I was seen before the rules were written, so this is a check of the pipeline, not a blind test.** The rules said in
advance what to expect: a real group at about 2.2–2.3 kpc. That is what came out.

| Question | Verdict | Numbers |
|---|---|---|
| G1. Is there a real group? | **Real group**, *confirmed* as section 10 defines it | 343 members, excess S = 18.7 (6 needed); 51 members within ±10 km/s of the median radial velocity (5 needed) |
| G2. At Markarian's distance? | **Consistent**, but only because his window is wide, and it depends on the parallax correction | 2258 ± 26 pc against his 1514 pc (ratio 1.49); distance modulus 11.77 against 10.9 ± 0.98 (2σ). Raw parallaxes: 2584 pc, *farther* |
| G3. Is it expanding? | **Mixed**, *new-unconfirmed* | See below |

## Why "mixed"

The rules call a group *expanding* only if two member lists both show it.

- **Published O–B2 stars (M1, 298 stars): passes.** 2.98 and 3.30 km/s along l and b, ± 0.27, at a typical radius of 75 pc (8.8σ).
- **Gaia-found members (M2, 343 stars): counts as not detected.** The main fit shows expansion at 22σ, but the group is
  flagged *unstable*: a simpler fit to the same members gives 41.7 and 35.3 km/s/kpc, against 69.5 ± 2.1 and 47.6 ± 2.1.
  The rules allow a difference of at most 3σ on each axis.
- Expansion along the line of sight, the independent check, isn't seen: 0.8σ (2σ needed) from 147 stars.

No kinematic age is given, because the verdict isn't *expanding*.

**A limit of the rule, found here and then measured.** The rules already say the simpler fit is biased low. We planted 72
made-up groups that truly expand at 60 km/s/kpc (`src/phase0_stability_check.py`,
`data/derived/phase0_stability_check.csv`); 70 were found. The flag went up although nothing was wrong:

| Group size | Internal velocity spread 1.2 km/s | 2.5 km/s |
|---|---|---|
| 100 stars | 9 of 12 | 0 of 10 |
| 300 stars | 9 of 12 | 9 of 12 |
| 500 stars | 10 of 12 | 10 of 12 |

In the groups of 300 and 500 stars the main fit gave a median of 57 to 59, close to the true 60, while the simpler fit gave
34 to 45. So the flag mostly reacts to the simpler fit's known bias, and *mixed* for Per I should not be read as evidence
against expansion. **The verdict stays *mixed***, because the rule was set before the result. The made-up groups are
simpler than real ones, so this doesn't prove that Per I's main fit is right.

## Sensitivity checks (13.8 and 14.3)

| Run | G1 | G2 | G3 | Distance (pc) | M2 significance | Groups in the control boxes |
|---|---|---|---|---|---|---|
| Main | real | consistent | mixed | 2258 | 22.5 | 0, 2 |
| Raw parallaxes | real | **farther** | mixed | 2584 | 16.4 | 0, 3 |
| S_min 5 | real | consistent | mixed | 2258 | 22.5 | 0, 3 |
| S_min 7 | real | consistent | mixed | 2258 | 22.5 | 0, 2 |
| 400 bootstrap repeats | real | consistent | mixed | 2258 | 23.1 | 0, 2 |
| Second bootstrap seed | real | consistent | mixed | 2258 | 19.1 | 0, 2 |
| Stars with no RUWE kept | real | not recorded | mixed | 2257 | not recorded | not recorded |

## Other groups

Two more accepted groups lie inside the association's region: 163 stars at 2293 pc and 23 stars at 2710 pc. The rules
list them as *extra groups, unconfirmed*. One control box holds two accepted groups (27 stars at 1295 pc, 20 at 1583 pc)
and the other holds none. If both had held groups, the verdict would have been *ambiguous*.

## Limits

- Of 5,536 hot stars in the search region, 1,091 have no RUWE and are left out of the main run. 240 have no parallax or
  proper motion.
- The radial-velocity rule needs only 5 matching stars, a low bar for a group this large.
- The joining step of the group finder is tested only on simple made-up clumps (`tests/test_phase0_merging.py`).
- ESA's archive is the authoritative source. The same rows will be compared with it when it works again.
- No professional astronomer has reviewed this.
