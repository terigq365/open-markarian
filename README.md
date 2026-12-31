# Open Markarian Program

**Lead researcher:** Vemir Michael Ambartsoumean ([@terigq365](https://github.com/terigq365)). Analysis code written with AI assistance (Claude, Anthropic); every result is checked against pre-registered rules.

An open, AI-assisted research program that tests two ideas of the Armenian astrophysicist
Viktor Ambartsumian (1908–1996), founder of the Byurakan Astrophysical Observatory, with
modern public data.

**Status:** Phase 0 is under way; see [Progress](#progress). No new result is confirmed yet, and no professional
astronomer has reviewed the work.

## What we're testing

1. **Stellar associations (Phase 0, Jan–Mar 2027).** In 1947 Ambartsumian proposed that
   loose groups of young, massive stars ("OB associations") are not held together by gravity
   and are drifting apart, at roughly 5 km/s. We check the associations named at Byurakan in
   1947–1951 against Gaia DR4, the European Space Agency's newest star catalogue.
2. **Switching black holes (Phase 1, 2027–2028).** Ambartsumian also argued that galaxy
   centres can be active or quiet. His student Benjamin Markarian led the survey that catalogued 1,469 galaxies
   with unusual blue light. We compare their 1970s–80s spectra with today's, and the brightest
   ones' light curves back to about 1890, to find which central black holes have switched on
   or off, and whether that switching is random or cyclic.

Later phases compare the whole First Byurakan Survey with modern data, and work with
Byurakan's unscanned photographic plates.

## Progress

*Last updated 31 December 2026. Details and dates are in [`DECISIONS.md`](DECISIONS.md).*

| Step | Status |
|---|---|
| Reproduce a published study of the Perseus OB1 association (Melnik & Dambis 2020, Gaia DR2) | **Reproduced** for the expansion rates and star count, after leaving out one star the paper also excludes. The paper's separate 5.0 ± 1.7 km/s shell speed was **not** reproduced: we get 1.4 ± 0.6 ([result](results/per_ob1_reproduction_dr2.md)) |
| Same stars and method with Gaia DR4 | Done, unconfirmed: the expansion rates agree with DR2 ([result](results/per_ob1_dr4.md)) |
| Grading method tested on simulated skies | Done. It can miss small groups, so the rules set detection limits ([groups](results/phase0_method_validation.md), [expansion](results/phase0_expansion_validation_v2.md)) |
| Test of a 1991 claim that Perseus OB1 is two associations | **Not confirmed**, on official Gaia DR4 data. The formal test can miss a real group, so the main evidence is the distances: 1 of 22 "near" stars is actually near ([test](results/mirzoyan1991_two_associations.md), [check of the test, on provisional data](results/mirzoyan_injection_provisional_gavo.md)) |
| Grade the 25 Byurakan associations | **First grading done.** 6 are real groups, 12 are ambiguous, 3 show no group above our detection limit, and 4 are too close for our method. None passes our test for expansion; 4 are mixed. Most of the undecided ones reflect limits of our method: it even misses Orion, a well-known association. This does not show the associations are unreal ([results](results/phase0_grades.md), [Per I in detail](results/phase0_per_i_grade.md)) |
| Second, separate group test (Phase 0B), designed after those grades | Rules public ([rules](prereg/phase0b_rules.md)). It passed its check on made-up skies, one mark exactly at the limit ([check](prereg/phase0b_validation.md)). On 13 published associations it **passed at the bare minimum, 3 of 5**, and one of the three is probably a wrong match, so we call it weak ([result](results/phase0b_realsky.md)). A stricter second exam **failed**: 13 of 21 known clusters found, 17 needed ([result](results/phase0b_exam2.md)). So it isn't used on Markarian's list |
| Phase 1 (switching black holes) | Planning only. Rules are being drafted and aren't public yet; no old and new galaxy types have been compared |

"Provisional" means the numbers come from a mirror of the Gaia data and will be redone with the official archive.

## How we work

- **Reproduce before discovering.** Code has to reproduce a published result before any new
  number is trusted.
- **Rules before results.** The tests are written and pushed publicly (in `prereg/`) before
  the analysis is run on the data they apply to.
- **Everything public.** Code, queries, small data products and a dated decision log
  (`DECISIONS.md`).

## Layout

| Folder | Contents |
|---|---|
| `src/` | reusable code |
| `notebooks/` | numbered exploration notebooks |
| `queries/` | every archive query, as text |
| `data/derived/` | small, committed outputs (raw downloads are not committed) |
| `prereg/` | rules written before each analysis |
| `phase0b/` | second group test: code and results |
| `results/` | figures and tables, each with a script that regenerates it |
| `tests/` | tests for the core calculations |

## Licence

Code: MIT (`LICENSE`). Text and derived data: CC BY 4.0 (`LICENSE-data`).
