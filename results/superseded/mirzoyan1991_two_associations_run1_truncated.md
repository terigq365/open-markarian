> SUPERSEDED: computed on a truncated Gaia download (50,000 of 69,721 rows) and with a blank-spectral-type bug. Kept for the record only; see DECISIONS.md 2026-12-21.

# Blind Gaia DR4 test: is Per OB1 two associations? (Mirzoyan, Ambaryan & Garibdzhanyan 1991)

Rules: `prereg/phase0_mirzoyan1991_two_associations.md` + `DECISIONS.md` (2026-12-21), pushed before this ran.
Parallax corrected as parallax − tentative_parallax_bias (arXiv:2612.03167). Script: `src/mirzoyan_two_assoc.py`.

## Verdict: **not confirmed**

| criterion | value | needed | pass |
|---|---|---|---|
| BIC prefers two components | ΔBIC = 149.9 | > 10 | True |
| near component mean parallax | 1.012 mas (σ = 0.491; d ≈ 988 pc) | 0.70–1.10 mas | True |
| stars in near component (p > 0.5) | 4 | ≥ 15 | False |
| near group intrinsic PM dispersion | 9.0 / 3.4 km/s (RA/Dec) | both < 10 | True |
| field hot stars, same parallax window (n = 1368) | 4.4 / 3.8 km/s | near ≥ 0.8× field on both = 'like field' | like field: True |
| Sample B: hot stars at 0.70–1.10 mas within 1.82 mas/yr of near PM | 24 (density ratio vs ring 2.32) | ≥ 10 and ≥ 2 | True |

## Mixture fit (Sample A)

Sample A: 70 stars (matched, RUWE < 1.4, duplicates removed: 0).

- one component: mean 0.465 mas, σ 0.188, BIC -26.6
- two components: means 1.012 / 0.430 mas, σ 0.491 / 0.041, weights 0.06 / 0.94, BIC -176.6

## The paper's own split, seen by DR4 (descriptive, not part of the verdict)

| paper group | paper distance | N in Sample A | DR4 weighted mean parallax | median | implied distance |
|---|---|---|---|---|---|
| Per OB1* (near, Table 2) | 1160 ± 250 pc | 20 | 0.470 mas | 0.448 mas | 2128 pc |
| Per OB1** (far, Tables 3–4) | 2340 ± 730 pc | 50 | 0.458 mas | 0.432 mas | 2181 pc |

Table 2 stars with corrected parallax > 0.70 mas (closer than ~1.4 kpc): 1 of 20.

## Identification and matching (168 stars)

| status | n |
|---|---|
| ok | 90 |
| no DR4 source | 39 |
| wrong object (type/V mismatch) | 24 |
| ambiguous (photometry) | 7 |
| absent from catalogue | 5 |
| ambiguous (2 sources within 6") | 3 |

Per-star table: `data/derived/mirzoyan1991_dr4_crossmatch.csv`.

