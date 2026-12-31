# Phase 0B, second real-sky exam: plan (published 31 December 2026, before any star in the fresh fields is opened)

**Why a second exam.** The first was a formal pass at the minimum (3 of 5), but one match was very probably wrong, because the matching rule was too
loose. This plan was written after seeing that result. The finder itself is **not changed** (same fingerprint).

## 1. Stricter matching rule (replaces section 3 of phase0b_identity_rule.md from here on)

A found group is credited to a listed cluster only if all of these hold:
1. sky separation no larger than the group's search radius (20, 40 or 80 pc);
2. distances within 10% (at least 30 pc allowed);
3. sky motions within 3 km/s;
4. **each is the other's best fit** among all listed clusters and all found groups (the three offsets, each divided by its limit, combined).

Chosen among four versions on made-up skies and on the 13 used fields. The version allowing 5 km/s gave more than four times as many false credits when the
true cluster was missing from the list (37 against 8 on 60 skies); the version with 5% in distance gave slightly fewer (5) but lost a rich cluster.

| Check | Old rule | New rule |
|---|---|---|
| 220 made-up skies, 984 found groups: true matches kept | 984 | 984 |
| same: false credits | 120 | 0 |
| 160 of those skies (710 groups), true clusters removed from the list: false credits | 85 | 20 |
| 13 used fields: credits to clusters with 3 or fewer hot stars | 16 | 2 |
| first exam's main set, re-marked | 3 of 5 | **2 of 5** |

So when a group's true cluster isn't in the list, about 3% of groups are still credited to a wrong one. This must be said wherever the rule is used.

## 2. Fields

- **Fresh sky, 17 fields:** around open clusters of Hunt & Reffert 2023 with 200 or more members, younger than 200 Myr (log age < 8.3), at 500-3000 pc, whose centres
  lie outside every Phase 0 box and every field of exam 1. Edges may overlap.
- **Old sky, 50 fields:** the Phase 0 control boxes. The *old* finder was run there, so they aren't unseen, but the new finder and rule never were.
- Markarian's 25 regions are hidden in all of them.

## 3. Targets: counted first, published before the finder runs

"Found" only means something if the stars are there. So, before the finder is run, hot stars are counted at each listed cluster's published position,
distance and motion (within 20 pc and 4 km/s, minus the local level). **Target = 25 or more hot stars, 300-3000 pc.** Listed clusters that can't be told apart count as one.
The list is published, then the finder runs once.

## 4. Pass marks, all needed

1. at least 80% of all targets found;
2. at least two thirds of the fresh-sky targets found;
3. at most 10% of credits go to clusters with 3 or fewer hot stars.

Fewer than 12 targets, or fewer than 5 in fresh sky: *inconclusive*, which counts as not passed. With 20 targets, a finder that truly finds 60% passes 5% of
the time; one that finds 90% passes 96% of the time (mark 1 alone). Shuffle seed 20270101.

**Rehearsal** on the 13 used fields, to check the script (not evidence): 15 of 16 targets, 1 of 49 credits to a nearly empty cluster.

## 5. What a pass would and wouldn't show

- It would show that the finder recovers *clusters* rich in hot stars out to about 3 kpc and credits them to the right name. That is what "is it Markarian's?" needs.
- It would **not** show that loose associations are found: made-up loose groups are found 60% of the time, and exam 1 missed 6 of 13 associations.
  "No group found" for one of Markarian's associations therefore never means it isn't real.
- The cluster list is also from Gaia (DR3): agreement, not independent proof.
- The threshold comes from random shuffles, so borderline groups depend on the seed: the 13 used fields gave 63 groups with one seed and 70 with another.
- If it fails, the finder isn't used on Markarian's list, and that is published. No third version on the same sky.

## 6. Order

Publish this plan, rule and script; read the fresh data (299 files, about 18 GB from ESA, about 80 MB kept); completeness check; count and publish the targets; run once;
publish. Only after a pass: Markarian's 25, once, all reported, with its script published first.

Code: `phase0b/exam2/` (`exam2.py`, `match2.py`, `complete.py`; development: `sky.py`, `fields2.py`, `calib.py`, `dev_real.py`, `twin.py`, `sim_match.py`).

Fingerprints at publication:

    ae090d57f1a1dabb5d1f3cfadbba404983e44525143d3c0ecc79d0bf4c5c780b  phase0b/phase0b_finder.py
    607b4466e84e47c55f2ba83183da31fa23e7389588214305f7025631b6e158fd  phase0b/phase0b_realsky.py
    9a8a8c8293b05b99f226d242a257af8f9b687a997951e39568bbec8833a34859  phase0b/exam2/exam2.py
    e4541c0965dec29c9fe1cbd0b3b19f03891ca5ac6d74c5f17790ea37f44ae528  phase0b/exam2/match2.py
    65a2d6f2383e479a308ea0cff8e99e69638a52185133c5456b0c4866f7e98b8f  phase0b/exam2/complete.py
    33d8b3d75234177add09389f4a54c290fe9e7be22824a83a7ab6778a9c3342c2  phase0b/exam2/fields_fresh.csv

## Change 1, 31 December 2026: after the targets were counted, before the finder was run

Section 2 wrongly said the new finder had never been used on the old sky. Several control boxes, and the edges of some fresh fields, overlap the fields of exam 1. **Listed clusters
inside any exam-1 field no longer count**, as targets or as nearly empty clusters. This removes 14 of 35 targets, all from sky where the finder had already done well, so it makes the exam harder.
Left: **21 targets, 15 in fresh sky, 18 beyond 1 kpc** (`phase0b/exam2/exam2_targets.csv`; 1,093 clusters measured). To pass: at least 17 of 21, at least 10 of 15 fresh, at most 10%
of credits to nearly empty clusters. New fingerprints:

    d968db48109db361a4975b77c551b62f01e5126dbfbc5d70a09362099f4a449b  phase0b/exam2/exam2.py
    d509c0843fc14bdc4ea4d38079930b0dd9f74b48c3855f6d394908f3a04ecc8e  phase0b/exam2/exam2_targets.csv
