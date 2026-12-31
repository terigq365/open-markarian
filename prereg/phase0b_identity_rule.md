# Phase 0B, grade I: "is it Markarian's group?" Rule written 30 December 2026, BEFORE the cluster table was downloaded

Published 30 December 2026. Known when written: all Phase 0 grades and groups, and the clusters Markarian 1952 names. Not seen: the cluster table.

1. **Clusters used:** those Markarian 1952 names for the association (data/derived/markarian1952_associations.csv). *Firm* = printed without
   brackets or question mark. *Bracketed* = the rest.
2. **Reference:** Hunt & Reffert 2023, A&A 673, A114 (arXiv:2303.13424), main table, matched by catalogue name in any of its listed names.
   No substitute catalogue and no matching by position alone. A name with no entry is *not in the catalogue*.
3. **A found group matches a named cluster if all three hold:**
   - sky separation, at the cluster's distance, no larger than the group's own search radius (20, 40 or 80 pc);
   - distances differ by at most 100 pc or 10% of the cluster's distance, whichever is larger;
   - the motions across the sky differ by at most 5 km/s at the cluster's distance.
4. **Grades:** *identified* = matches a firm cluster. *Possibly identified* = matches only a bracketed one. *Different group* = named clusters
   are in the catalogue but none matches. *Not testable* = no named cluster is in the catalogue.
5. Named clusters that lie at clearly different distances from each other are reported, since then Markarian's association may mix groups.
6. Cluster ages are reported, not used. The number of unnamed clusters that also match a group is reported beside it.
7. "Different group" does not mean that Markarian's association is unreal.
8. The reference uses Gaia DR3 and ours DR4: overlapping stars, so this is an identification, not independent proof that a group exists.

## Amendment, 30 December 2026: after the name lookup, BEFORE any comparison with our groups

The table has been searched by name only (phase0b_named_clusters.py). Changes:
9. **Shared names.** Some printed names belong to several catalogue entries. If all of them lie within 10% of each other in distance, any of
   them counts. If not (Tr 24: 414, 922, 1593 pc; Tr 37: 601, 820, 906 pc; IC 1805, NGC 1960, NGC 6883 and NGC 7245 are
   decided by the same arithmetic), the name is *ambiguous* and can give at most *possibly identified*.
10. **All accepted groups in the padded region are compared**, not only the one nearest to Markarian's distance. Phase 0 used the nearest one, which can pick
    the wrong group if his distances are too short.
11. Clusters outside the padded region (2 deg margin) are not used.
12. Known doubts, noted now and not acted on: the catalogue puts NGC 6618 at 606 pc with an old age, which doesn't look like the young M17 cluster; NGC 2467 also has an old age.
13. Not found by name, so not used: B1 to B5, H 21, NGC 3772, NGC 4155, NGC 6169, NGC 3601, NGC 6514, NGC 1981, Trapezium, Orion Belt, lambda Ori. The last
    is widely called Collinder 69, which is in the catalogue. It is used only if a published source for that identity is cited first.

## Amendment, 31 December 2026: after the first real-sky exam

Section 3 proved too loose (`results/phase0b_realsky.md`). From here on it is replaced by the stricter rule in `phase0b_exam2_plan.md`, section 1. The new finder
had not been run on any Markarian association when this was written.
