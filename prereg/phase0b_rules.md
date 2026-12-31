# Phase 0B rules: a second, separate group test (published 30 December 2026)

**This is a post-result analysis.** It was designed after all 25 Phase 0 grades were seen, because of faults they exposed.
Phase 0 grades stay as published. Phase 0B results are always labelled "method designed after the Phase 0 results", are
reported for all 25 associations, and never replace a Phase 0 grade.

## 1. Faults being fixed

| Fault in Phase 0 | How we know | Fix |
|---|---|---|
| A group was compared with a background that included itself | Orion: 79 co-moving stars, "expected" 54.8, S = 3.0 (6 needed) | background is measured outside the candidate |
| "Empty" control boxes held groups: 37 of 50 | Phase 0 results | false-alarm level comes from shuffling the field's own star motions |
| Starting points depended on HDBSCAN; under 1 kpc never tested | design | every star is tried as a centre; tested at 0.3-2.5 kpc |
| "Is it real?" and "is it Markarian's?" were one question | Phase 0 rules | two separate grades (section 3) |

## 2. The finder (`phase0b/phase0b_finder.py`)

1. Input stars as in Phase 0 (RUWE < 1.4, parallax_over_error > 10, bias-corrected parallax).
2. A smooth trend in velocity across the field is removed.
3. Around every star: sky radius 20, 40 or 80 pc; velocity radius 3, 4.5 or 6 km/s. Used pairs: 20 and 40 pc with 3 and 6 km/s; 80 pc
   with 3 and 4.5 km/s.
4. Score: how unlikely it is that this many of the co-moving stars at that distance fall in this patch by chance.
5. Threshold: the highest score in 99 shuffles of the field (chance of any false alarm from random motions about 1%).
6. A group also needs at least 20 stars and a local score of at least 4 against its surroundings (three times the radius). For 80 pc with
   4.5 km/s: at least 25 stars and a local score of at least 6.

## 3. Two grades

- **R, is there a real group?** Accepted by the finder inside the association region.
- **I, is it Markarian's?** His table names at least one star cluster in every one of the 25 associations (a few in brackets or hard to read). *Identified* = the group matches the position,
  distance and proper motion of a cluster he named, taken from an independent published catalogue. Exact conditions: `phase0b_identity_rule.md`.
  If none of the named clusters is in that catalogue: *not testable*, not a failure.
- Radial velocities aren't used by the finder, so they are a separate check. They can reject chance groups, but not streams.
- Expansion isn't covered here. It gets its own rules, after R and I are settled.

## 4. Development record (all runs, made-up skies)

| Version | Compact groups found | Loose (60 stars, 50 pc) | False groups, empty skies | False groups, streaming skies (3 / 6 / 10 km/s) |
|---|---|---|---|---|
| Phase 0 finder, same skies | 0-70% | 3-5% | 0% | 0 / 0 / 0% |
| A: at least 8 stars, no local check | 92-100% (N >= 25) | 98% | 0-3% | 10 / 45 / 57% |
| B: E without the 80 pc, 4.5 km/s search; fresh skies | see below | 42% | 0% of 180 | 0 / 2 / 2% (60 each) |

Version B by case: 80 stars at 0.4 kpc 97%; 40 at 0.4 kpc 97%; 40 at 0.7 kpc 100%; 40 at 1.5 kpc 97%; clumpy 60 at 1.5 kpc 97%;
60 at 2.5 kpc 87%; 40 at 2.5 kpc 70%; 25 at 1.5 kpc 37%; 20 at 0.3 kpc 17%. (30 skies each, 60 for clumpy.)

- Version A was abandoned because streams fooled it. The local check alone did not fix that; the 20-star minimum and dropping
  the widest setting did most of the work. These choices were made on development skies, then tried once on fresh ones.
- Real streaming (`phase0b/phase0b_streams.py`; no group search was run): shared motion at 100-200 pc is a median 1.1 km/s in l and
  0.3 in b, like the made-up 3 km/s skies (0.7, 0.6). Cyg (2.6) and Per II (2.3) are stronger than the typical 6 km/s sky (1.8 in l).

- **Version E replaced B** (it adds the 80 pc, 4.5 km/s search). Final check, passed: `prereg/phase0b_validation.md`. Every number quoted for
  the method must come from that final check, not from this development table.

## 5. Known weaknesses

- Medium streams give false groups in 5.0% of skies (up to 8.1% allowed by the statistics). Most real fields look milder (2.0%), but Cyg and
  Per II don't, so a group found there needs more caution. Across 25 fields, roughly half a false group is expected.

- Loose or small associations are often missed. "Not found" will never mean "not real". Markarian's lists hold 11-85 stars.
- We wrote the made-up skies ourselves. Success on them isn't proof of success on the real sky.
- Star clusters pass R as easily as associations. Size must be reported, and compact groups (such as Aur) labelled.
- The method was designed knowing that it should find Orion, so finding Orion is a check, not a discovery.
- The streaming measurement averages over a field, so a strong local stream could be hidden.
- Groups with about 20 hot stars at 0.3 kpc are almost never found (3%), so a sparse one like Per II may stay untestable.

## 6. Before anything is graded

1. DONE. Settle the open items. (Loose groups: 60% found; accepted as a limit.)
2. DONE 30 December, all marks met, one exactly at the limit. Freeze the code (SHA-256). Validate once on fresh seeds: at least 300 skies for each false-alarm test.
   Pass marks, fixed now: false groups in at most 5% of empty skies and of 6 km/s streaming skies; at least 90% found for 40 stars
   at 0.4-1.5 kpc. Any failed cell is published as a limit.
3. DONE. Publish these rules, the identity rule and the real-sky plan together, with the lead's agreement.
4. Real-sky test on published associations whose centres are outside the Phase 0 sky: `phase0b_realsky_plan.md` (5 main fields, at least 3 must
   be found; 8 smaller ones reported). Replaces the earlier idea of Sco-Cen, Vela OB2 and Lac OB1: Sco-Cen is nearer than the tested range and
   Lac OB1 has too few members. If the test fails, the finder isn't used on Markarian's list.
5. Only then all 25, in one run, all reported.

## 7. Seen before publication (stated so nobody has to guess)

- All Phase 0 grades and groups, and the stars of the 75 Phase 0 boxes with the old finder. The new finder has not been run on any real star.
- The cluster table, searched by name for the clusters Markarian lists. Result, exploratory: they are farther than his distances in 21 of 22
  associations, median ratio 1.37 (95% 1.23-1.69), for firm and unambiguous names (`phase0b_cluster_distances.py`). So "identified" groups are likely to be farther too.
  This says nothing about whether the new finder will find them.
