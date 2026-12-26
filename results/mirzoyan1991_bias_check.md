# Constant correction against ESA's per-star values (1991 stars)

Script: `src/mirzoyan_bias_check.py`. A check on part of the field, not the ESA run of record.

- Matched 1991 stars with parallaxes: 131. With an ESA row on disk: 111. With an ESA correction: 109.
- Measured parallax, mirror minus ESA: largest difference 5.1e-08 mas.
- Corrected parallax, ESA per-star minus constant: median -0.0026 mas, range -0.0038 to -0.0003 mas.

| sample (stars with ESA corrections) | N | median, constant | median, ESA | > 0.70 mas, constant | > 0.70 mas, ESA |
|---|---|---|---|---|---|
| near, RUWE < 1.4 | 21 | 0.449 | 0.447 | 0 | 0 |
| far, RUWE < 1.4 | 69 | 0.441 | 0.438 | 1 | 1 |
| near, no RUWE cut | 26 | 0.452 | 0.450 | 4 | 4 |
| far, no RUWE cut | 83 | 0.442 | 0.439 | 2 | 2 |

- All 22 near stars with RUWE < 1.4: the count above 0.70 mas is 1. It would stay the same for any correction up to 0.071 mas larger or 0.524 mas smaller.
- Near stars with RUWE < 1.4 and no ESA row on disk: 1.
