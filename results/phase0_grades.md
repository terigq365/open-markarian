# Markarian's 25 associations graded with Gaia DR4

*30 December 2026. Gaia DR4 rows from ESA's bulk files (rules section 15). Rules: `prereg/phase0_rules.md`, published before
these results. Nothing was tuned. Code: `src/phase0_grade.py`, `src/phase0_sensitivity.py`; table made by
`src/phase0_report.py`. Data: `data/derived/phase0_grades.csv`, `phase0_grades_rawplx.csv`, `phase0_all_grade.csv`,
`phase0_all_groups.csv`, `phase0_members.csv`. No professional astronomer has reviewed this.*

## In short

- **Real group: 6 of 25.** Ambiguous: 12. No group above the detection limit: 3. Not testable with this method: 4.
- **Expanding by the published rules: none.** Of the 6 real groups, 4 are *mixed* and 2 *not detected*.
- **Most of the list is undecided, and mainly because of our method.** This is not evidence that the associations are unreal,
  and it does not show that Ambartsumian or Markarian was wrong.

## Results

<!-- TABLE -->
| Association | G1: real group? | G1 holds in every check? | Markarian (pc) | Gaia (pc) | G2: distance | G3: expanding? | G3 without flag | Members | Groups in control boxes |
|---|---|---|---|---|---|---|---|---|---|
| Cas I | no group above limit | yes | 2754 | – | – | – | – | – | 0, 1 |
| Per I | **real group** | yes | 1514 | 2258 | consistent | mixed | expanding | 343 | 0, 2 |
| Cas VI | **real group** | no | 794 | 1083 | consistent | mixed | mixed | 23 | 0, 2 |
| Per II | not testable | yes | 288 | – | – | – | – | – | 0, 0 |
| Aur | **real group** | yes | 871 | 1094 | consistent | not detected | not detected | 44 | 2, 0 |
| Ori | not testable | no | 380 | – | – | – | – | – | 1, 0 |
| Gem | ambiguous | no | 1047 | 1746 | consistent | not graded | not graded | 38 | 2, 1 |
| Mon II | ambiguous | yes | 1202 | 1418 | shared, not given | not graded | not graded | 155 | 5, 3 |
| CMa | not testable | no | 955 | – | – | – | – | – | 2, 2 |
| Pup | **real group** | no | 2512 | 2907 | consistent | mixed | mixed | 41 | 0, 2 |
| Car | ambiguous | yes | 1096 | 1049 | consistent | not graded | not graded | 33 | 9, 5 |
| Cen | ambiguous | yes | 1148 | 1261 | consistent | not graded | not graded | 17 | 3, 6 |
| Sco | ambiguous | yes | 1259 | 1565 | consistent | not graded | not graded | 156 | 2, 4 |
| Sgr I | ambiguous | yes | 955 | 1187 | consistent | not graded | not graded | 98 | 7, 10 |
| Sgr II | ambiguous | yes | 1514 | 1934 | consistent | not graded | not graded | 27 | 6, 5 |
| Cyg | ambiguous | yes | 1202 | 1678 | consistent | not graded | not graded | 44 | 2, 2 |
| Cep II | not testable | no | 631 | – | – | – | – | – | 1, 0 |
| Cas II | no group above limit | no | 2512 | – | – | – | – | – | 0, 1 |
| Cas V | **real group** | no | 1585 | 2756 | farther | mixed | expanding | 33 | 0, 1 |
| Mon I (probable) | ambiguous | yes | 550 | 1424 | shared, not given | not graded | not graded | 165 | 9, 1 |
| Vel (probable) | ambiguous | yes | 1445 | 1840 | consistent | not graded | not graded | 47 | 7, 4 |
| Ara-Nor (probable) | ambiguous | yes | 501 | 1144 | farther | not graded | not graded | 38 | 8, 3 |
| Sgr III (probable) | ambiguous | yes | 501 | 1602 | farther | not graded | not graded | 61 | 2, 8 |
| Cep-Lac (probable) | no group above limit | no | 1738 | – | – | – | – | – | 0, 1 |
| Cep I? (probable) | **real group** | yes | 2089 | 3118 | consistent | not detected | mixed | 32 | 0, 2 |
<!-- /TABLE -->

Per I had been seen before the rules were written; the other 24 had not. *Shared*: Mon I and Mon II claim the same Gaia group,
so by the rules neither gets a distance grade from it. "G1 holds in every check" covers raw parallaxes, S_min 5 and 7, 400
bootstrap repeats, a second seed, and keeping stars with no RUWE.

## How firm the six real groups are

- **The verdict holds in every check for three:** Per I, Aur and Cep I?.
- **Cas V** is lost at the stricter threshold (S_min 7).
- **Cas VI and Pup are not firm.** They *depend on the binary-star rule* (14.3). Pup also disappears with raw parallaxes.
- **Aur may be a compact star cluster, not an association.** Its members spread over only 2.6 pc per axis, and just one
  published O–B2 star matches it. This wasn't checked against cluster catalogues.
- Five of the six are *confirmed* as section 10 defines it (5 or more members sharing a radial velocity). Cep I? is not.
  **That is a low bar:** 114 of the 134 groups found in the control boxes pass it too.
- *Real group* means that stars moving together were found inside the association's region. It doesn't prove that they are
  the stars Markarian had in mind.

## Why so many are ambiguous

The rules call a group *ambiguous* when both control boxes, placed beside it on the sky, also hold accepted groups. We found
groups in 37 of the 50 control boxes. Most of those share a radial velocity, so many are probably real. The Milky Way's disc
is so full of young groups that "empty sky for comparison" hardly exists there. The rule guarded against false groups, but it
can't tell a false group from a real neighbour. That is a weakness of our design, and we didn't foresee how strong it would be.

## Why four could not be tested

Per II, Ori, CMa and Cep II are nearer than 1 kpc on Markarian's scale, where the method was never validated. **Orion is among
the best-known young associations, so missing it shows a blind spot of the method, not a fact about Orion.** For Cas I, Cas II
and Cep-Lac, no compact group with at least 60 hot members was found. Cas II and Cep-Lac do show a group in some checks.

## Expansion

- *Mixed*: Per I, Cas VI, Pup and Cas V. In Per I and Cas V, both star lists show expansion, but the stability flag cancels
  one of them. That flag often goes up on good fits (`phase0_per_i_grade.md`), so both would read *expanding* without it.
- None shows expansion along the line of sight, the independent check (too few stars to test it in Cep I?).
- *Not detected* often means too few stars to tell (13.6).

## Distances

All six real groups are farther than Markarian's values, by 16% to 74% (median 43%). Five are still *consistent*, because his
windows are wide. Counting the ambiguous ones, 17 of 18 are farther. This fits a distance scale that was too short in 1952,
but it isn't proof: our method is blind below about 1 kpc, which favours finding farther groups.

## Other limits

- All 25 fields have fewer than 100 hot stars per square degree. The method was validated at 100 and 200.
- Among the six, Per I and Cep I? become *farther* with raw parallaxes, so their distance grade depends on the correction.
- ESA calls its archive the only authoritative source. The rows will be compared with it when it works again.
- 113 groups were accepted in the search regions and 134 in the control boxes. None was matched with known catalogues.
