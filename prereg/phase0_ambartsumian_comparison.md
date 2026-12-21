# Phase 0: rules for comparing results with Ambartsumian's predictions

Written and pushed **before** any association other than Per OB1 is fitted, and before any
comparison with Ambartsumian is stated anywhere. Changes after this go in `DECISIONS.md` with the date and the reason.

## 1. What exactly is being tested

Ambartsumian (1947–49) made two separate claims about stellar associations. They are graded separately.

| | Claim | Kind |
|---|---|---|
| A1 | Associations are not gravitationally bound and are expanding (dispersing). | qualitative |
| A2 | The typical expansion speed is about 5 km/s. | quantitative |

**Source check required first.** The "about 5 km/s" figure (and the year, 1949) comes from secondary
sources. Before any comparison is run, the claim must be confirmed in Ambartsumian's original paper(s):
exact wording, value, what velocity it refers to, and any range given. Record this in
`docs/ambartsumian_claims.md` with the full citation and a translated quote. If the original gives a
different number or meaning, A2 below is updated to match it, the change is logged, and the update is
pushed before the comparison runs.

## 2. Which measured quantity is compared

- **Primary:** the corrected expansion speed at the association's specific radius, ũ = p·a − e₁
  (Melnik & Dambis 2020 method, arXiv:2002.05044), for each axis (ũ_l, ũ_b) and their mean, at the
  **Gaia DR4 bias-corrected distance** (corrected parallax = parallax − tentative_parallax_bias; arXiv:2612.03167).
- **Bounds:** the same quantity at the raw-DR4-parallax distance, and at the historical distance where
  one exists. Always reported next to the primary value.
- **Secondary:** the shell speed V_dc, and any traceback-based expansion speed (Phase 0 traceback step).
  These are reported but never used alone for a verdict.

## 3. Verdicts

**A1, expanding?** Per association:
- *Expanding:* p_l or p_b > 0 at ≥ 3σ, after the e₁ correction, under **both** membership choices
  (historical list and Gaia-redefined). Rule from `prereg/phase0_rules.md` once written; until then, this.
- *Not detected:* neither axis is ≥ 3σ under either membership choice.
- *Mixed:* ≥ 3σ under one membership choice only. Reported as such, never rounded up.
- *Not a real group:* fails the "real group" test (Session 2 rules). A1 isn't graded for these.

**A2, about 5 km/s?** Ambartsumian's value was an order-of-magnitude estimate with no stated
uncertainty, so a factor-of-2 band around the confirmed value is used (2.5–10 km/s if 5 km/s is confirmed):
- *Consistent:* the 95% interval of the primary ũ (mean of the two axes) lies inside or overlaps the band.
- *Lower / higher than predicted:* the whole 95% interval lies below or above the band.
- The band is fixed by this file. It isn't widened after results are seen.

**Whole-list summary:** counts of each verdict across the 1947–51 list, with the full table. No single
yes/no "he was right" verdict is given.

## 4. Per OB1 has already been seen

Per OB1's DR4 numbers (ũ ≈ 2.5 and 3.9 km/s at 2.28 kpc; `results/per_ob1_distance.md`) were computed
**before** these rules were written. Per OB1 is therefore graded under these rules but marked
*"seen before rules"* in every table. The rules were not tuned to it: the factor-of-2 band follows from
Ambartsumian's value having no stated uncertainty, not from Per OB1's result.

## 5. Language rules for anything public

- State what was measured and how it compares, e.g. "Per OB1 expands at X ± Y km/s; Ambartsumian estimated about 5 km/s."
- Never say "proved him right" or "proved him wrong". Say "consistent with", "lower than", "higher than".
- Credit modern work properly. Expansion of associations is already well established
  (e.g. Quintana et al., arXiv:2512.05854; Wright 2020, arXiv:2011.09483). What's new here is the grading of
  the original Byurakan list with Gaia DR4, not the discovery of expansion.
- Describe the family link exactly: Ambartsumian was the lead's great-grandfather's first cousin.
- Every number carries its status label: `reproduced`, `new-unconfirmed` or `confirmed`.

## 6. Amendment, 2026-12-21 (before any comparison was run)

**What changed:** the source check in section 1 found Ambartsumian's own statement for Per OB1 in his 1955 English
lectures (`docs/ambartsumian_claims.md`): an expansion velocity of **at least 6 km/s**, derived from a 180 pc diameter
and an age ceiling of ~15 Myr. It is a lower limit, not a measured value with a range. The 1949 "about 5 km/s"
figure is still unverified.

**Rule for claims stated as limits:** a limit is tested as a limit, with no factor-of-2 band. Verdicts: *consistent*
(the 95% interval of the measured quantity reaches the limit), *below the limit* (the whole interval is below it),
*not testable* (the quantity can't be measured).

**Which measured quantity, for a limit derived from size and age:** Ambartsumian's number is the velocity of the
association's edge (radius / age). The closest measured equivalent is the expansion velocity **at his radius**,
v(R) = p × R (p = the linear expansion rate, R = his radius at the distance he used, rescaled to the Gaia distance).
That is reported **alongside** the primary ũ from section 2, not instead of it.

**Honesty note:** Per OB1's p and ũ were computed before this amendment (Steps 3a, 3b, distance), so Per OB1 stays
marked *seen before rules*. Every candidate quantity (ũ, v(R), traceback velocity when available) is reported for it,
with no single one picked. The rules in this section bind every other association in full.
