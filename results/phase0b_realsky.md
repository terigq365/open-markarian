# Phase 0B real-sky test: a formal pass at the minimum, and not a convincing one

30 December 2026. Run once, with the plan, finder and script published first (commit 8064095, fingerprints unchanged). *new-unconfirmed*

**Formal verdict: PASS, 3 of 5 main fields (3 needed).** Nothing was changed after the result.
**Our reading: weak.** One of the three, Vela OB2, is very probably a wrong match. Counted strictly, it would be 2 of 5, a fail.

| Set | Field | Hot stars | Groups accepted | Found? | Closest related cluster matched |
|---|---|---|---|---|---|
| main | Vela OB2 | 6600 | 8 | yes, **doubtful** | OC_0479, see below |
| main | Car OB3b | 5029 | 4 | no | |
| main | Sge OB1 | 1863 | 3 | yes | UPK 56 (and UPK 54) |
| main | Sct OB4 | 1862 | 1 | no | |
| main | Cam OB1 | 216 | 1 | yes | Collinder 463 |
| second | Ori OB1a | 7500 | 9 | no | |
| second | Her OB1b | 3551 | 6 | yes | Stephenson 1 |
| second | Tr. 10b | 5541 | 8 | yes | NGC 2516 |
| second | Sco OB3 | 9238 | 12 | no | |
| second | Aql OB2 | 2012 | 4 | yes | CWNU_313, OC_0069 |
| second | Sco OB6 | 3131 | 4 | no | |
| second | Sgr OB2b | 977 | 1 | yes | Collinder 394 |
| second | Cep OB7 | 1420 | 2 | no | |

The second set (4 of 8) never had a pass mark. "Hot stars" excludes stars in Markarian's regions, which were hidden.

## Checks made after the result (description only; `phase0b/phase0b_realsky_after.py`)

1. **Vela OB2.** The group found (478 pc) lies 0.4 pc on the sky and 0.4 km/s from Alessi 34 (486 pc), which isn't one of Vela OB2's clusters. It also
   matches OC_0479 (399 pc), but at the edge: 79 pc nearer (limit 100) and 5.0 km/s apart (limit 5). It is almost certainly Alessi 34.
2. **Luck.** Drawing the same number of clusters at random from each field and distance range gives 1.3 of 5 on average, and 3 or more of 5 in about 8% of
   draws. For all 13 fields: 3.2 expected, 7 found, about 0.6%. Neighbouring fields share some groups, so these figures are approximate.
3. **Are the groups real?** 61 of 63 match some catalogued cluster. That alone proves little, because the match is loose: moved 5 to 8 degrees along the
   Galaxy, 35-54% still match; given another group's motion, 21% do. The real rate is well above both.
4. **Hidden sky** explains no miss: no related cluster lay in a hidden region.

## What it means

- The finder does find real groups on the real sky, mostly known clusters.
- It is **not shown** to recover published *associations* reliably: 6 of 13 were missed. Why hasn't been studied.
- **The matching rule is too loose.** A group can be credited to a cluster when another cluster fits it far better. The same rule was to decide
  "is it Markarian's group?", so it could give false identifications there too.
- The answer list also comes from Gaia, so agreement isn't independent proof.

The rules would now allow the run on Markarian's 25. **It hasn't been done.** The result, and the flaw it exposed, are published first.

Files: `phase0b/phase0b_realsky_result.csv`, `phase0b_realsky_groups.csv`, `phase0b_realsky_after.csv`; completeness: `phase0b_realsky_complete.py`.
