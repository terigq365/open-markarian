# Letting in stars with an empty RUWE: check on synthetic skies

Rule and pass marks: `prereg/phase0_rules.md` section 14.4, pushed before this ran. Script: `src/phase0_validate_ruwe.py`. The frozen methods are unchanged. In the worsened skies, 20% of stars have a parallax error × 1.3 and an extra 3 km/s per axis. 100 fields per row, seeds from 800000.

| fields | measure | pass mark | worsened skies | same skies, not worsened | verdict |
|---|---|---|---|---|---|
| null, 100/deg2 | fields with a false group | ≤ 5% | 0.0% | 0.0% | pass |
| null, 200/deg2 | fields with a false group | ≤ 5% | 0.0% | 0.0% | pass |
| N=100, 1.0 kpc | group recovered | ≥ 90% | 92.0% | 99.0% | pass |
| N=60, 1.6 kpc | group recovered | ≥ 90% | 97.0% | 99.0% | pass |
| N=60, 2.3 kpc | group recovered | ≥ 90% | 87.0% | 94.0% | FAIL |
| N=60, 3.5 kpc | group recovered | ≥ 90% | 90.0% | 96.0% | pass |
| N=100, 2.3 kpc, not expanding | called expanding, of recovered groups | ≤ 5% | 3.1% | 1.0% | pass |

**Overall: at least one mark failed, so the old cut (RUWE < 1.4 only) stays the main result.**

Extra false groups in fields that also hold a planted group (reported, no pass mark; see section 13.3 item 5): N=100, 1.0 kpc 8% (not worsened 1%); N=60, 1.6 kpc 3% (not worsened 1%); N=60, 2.3 kpc 12% (not worsened 6%); N=60, 3.5 kpc 8% (not worsened 4%); N=100, 2.3 kpc, not expanding 3% (not worsened 1%).
