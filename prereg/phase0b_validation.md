# Phase 0B: final check on made-up skies, plan and result (written 30 December 2026 before the setting comparison was read)

One version is chosen from development runs, its code is frozen (SHA-256 below), then this runs **once**, on seeds never used before
(from 20,000,000). Marks are those already in draft 1 of the rules, section 6. They don't change after this point.

| Test | Skies | Pass mark |
|---|---|---|
| Empty patchy sky: 400, 1200 and 2400 stars | 300 each | at most 5% hold a false group, in each |
| Streaming sky, 6 km/s | 300 | at most 5% |
| 40 stars at 0.4, 0.7 and 1.5 kpc | 100 each | at least 90% found, in each |

Reported without a pass mark: streaming at 3 and 10 km/s (300 each); loose, clumpy, crowded, Orion-like, 25 and 20 stars, 2.5 kpc (100 each).

- 95% intervals (Clopper-Pearson) are given for every rate. A mark applies to the observed rate.
- *False* = under 30% of the group's stars are planted. *Mixed* (30-50%) is counted and reported separately.
- **If a false-alarm mark is failed, the method isn't used on real data.** A failed detection mark is stated as a limit.
- No second attempt with these seeds. If the method changes afterwards, it needs a new plan and new seeds, and both results are reported.
- Choice rule for the version: among settings with false groups in at most 3% of 6 km/s and of 3 km/s development skies, take the one
  that finds most loose groups. If two are within 5 points, take the simpler one (nearest to "B now").

## Version chosen and frozen, before the final check (30 December 2026)

Version E. Development run, 150 skies per case: false groups 1/150 (3 km/s) and 4/150 (6 km/s); loose groups found 108/150.
Version B: 3/150, 2/150, 72/150. Version F: 2/150, 13/150, 112/150 (fails the choice rule). A first run of 30 skies each could not settle it.

Wed Dec 30 18:04:22 EST 2026

    ae090d57f1a1dabb5d1f3cfadbba404983e44525143d3c0ecc79d0bf4c5c780b  drafts/phase0b_finder.py
    965487542888cefe9018780940dcc0890629cadff429a69f9f1c2935505d7229  drafts/phase0b_sim.py
    2ce32797bf3295710793773bffeeab5360e640f26436e81a240080ec519b2c00  drafts/phase0b_stress.py
    dee615cd83838f6a0289cf5bc61346e3b54206152591466a81d55c5b0e1e10cb  drafts/phase0b_validate.py
    2d13321891210d7bcb08d8c22fe2f464b9f6a8b713864e542fbde2396e326dfa  src/phase0_groups.py

## Result of the one-time final check (30 December 2026; 2,900 skies, code unchanged)

All seven marks were met. **The 6 km/s streaming mark was met exactly at the limit (5.0%), so the true rate may be above 5%.**

| Test | Result | 95% range | Mark |
|---|---|---|---|
| Empty, 400 / 1200 / 2400 stars: false | 0/300 in each | 0-1.2% | pass, pass, pass |
| Streaming 6 km/s: false | 15/300 = 5.0% | 2.8-8.1% | pass, at the limit |
| 40 stars at 0.4 kpc: found | 97/100 | 91.5-99.4% | pass |
| 40 stars at 0.7 kpc: found | 97/100 | 91.5-99.4% | pass |
| 40 stars at 1.5 kpc: found | 99/100 | 94.6-100% | pass |
| Streaming 3 km/s: false | 6/300 = 2.0% | 0.7-4.3% | none |
| Streaming 10 km/s: false | 20/300 = 6.7% | 4.1-10.1% | none |
| Orion-like, 80 stars at 0.4 kpc: found | 98/100 | 93.0-99.8% | none |
| Clumpy, 60 stars at 1.5 kpc: found | 98/100 | 93.0-99.8% | none |
| 60 / 40 stars at 2.5 kpc: found | 98/100, 87/100 | 93.0-99.8%, 78.8-92.9% | none |
| Loose, 60 stars over 50 pc: found | 60/100 | 49.7-69.7% | none |
| 25 stars at 1.5 kpc: found | 59/100 | 48.7-68.7% | none |
| 20 stars at 0.3 kpc: found | 3/100 | 0.6-8.5% | none |
| Crowded, 5 groups: groups found | 463/500 | | none |

False groups beside a planted one: 1 in 1,100 skies. Mixed groups: 0. In development, loose groups were found in 72% and 6 km/s false
groups in 2.7%; the fresh skies gave 60% and 5.0%. The final figures are the ones to quote.
