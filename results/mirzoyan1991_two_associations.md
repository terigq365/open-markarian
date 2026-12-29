# Blind Gaia DR4 test: is Per OB1 two associations? (Mirzoyan, Ambaryan & Garibdzhanyan 1991)

> **Run of record** (2026-12-29): official DR4 rows from ESA's bulk-download store, checked against archive rows (`prereg/phase0_rules.md` section 15). Note added after the run; everything below it is the script's own output.
>
> **How to read the verdict:** a planted-group check (2026-12-24, on the provisional data) showed that these criteria miss a real group in 38% of cases, so "not confirmed" alone isn't evidence against the 1991 claim. The direct count (1 of 22) is the stronger evidence, but it was chosen after the data were seen.

Rules: `prereg/phase0_mirzoyan1991_two_associations.md` + `DECISIONS.md` (2026-12-21), pushed before this ran.
Parallax corrected as parallax − tentative_parallax_bias (arXiv:2612.03167). Script: `src/mirzoyan_two_assoc.py`.

## Verdict: **not confirmed**

| criterion | value | needed | pass |
|---|---|---|---|
| BIC prefers two components | ΔBIC = 206.9 | > 10 | True |
| near component mean parallax | 1.019 mas (σ = 0.492; d ≈ 981 pc) | 0.70–1.10 mas | True |
| stars in near component (p > 0.5) | 4 | ≥ 15 | False |
| near group intrinsic PM dispersion | 8.9 / 3.4 km/s (RA/Dec) | both < 10 | True |
| field hot stars, same parallax window (n = 2084) | 4.4 / 3.7 km/s | near ≥ 0.8× field on both = 'like field' | like field: True |
| Sample B: hot stars at 0.70–1.10 mas within 1.82 mas/yr of near PM | 33 (density ratio vs ring 1.94) | ≥ 10 and ≥ 2 | False |

## Mixture fit (Sample A)

Sample A: 99 stars (matched, RUWE < 1.4, duplicates removed: 0).

- one component: mean 0.459 mas, σ 0.159, BIC -73.0
- two components: means 1.019 / 0.434 mas, σ 0.492 / 0.040, weights 0.04 / 0.96, BIC -279.9

## The paper's own split, seen by DR4 (descriptive, not part of the verdict)

| paper group | paper distance | N in Sample A | DR4 weighted mean parallax | median | implied distance |
|---|---|---|---|---|---|
| Per OB1* (near, Table 2) | 1160 ± 250 pc | 22 | 0.468 mas | 0.448 mas | 2137 pc |
| Per OB1** (far, Tables 3–4) | 2340 ± 730 pc | 77 | 0.452 mas | 0.437 mas | 2213 pc |

Table 2 stars with corrected parallax > 0.70 mas (closer than ~1.4 kpc): 1 of 22.

## Identification and matching (168 stars)

| status | n |
|---|---|
| ok | 132 |
| ambiguous (photometry) | 12 |
| ambiguous (2 sources within 6") | 8 |
| no DR4 source | 6 |
| wrong object (type/V mismatch) | 5 |
| absent from catalogue | 5 |

Per-star table: `data/derived/mirzoyan1991_dr4_crossmatch.csv`.

