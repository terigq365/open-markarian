# Open Markarian Program

**Lead researcher:** Vemir Michael Ambartsoumean ([@terigq365](https://github.com/terigq365)). Analysis code written with AI assistance (Claude, Anthropic); every result is checked against pre-registered rules.

An open, AI-assisted research program that tests two ideas of the Armenian astrophysicist
Viktor Ambartsumian (1908–1996), founder of the Byurakan Astrophysical Observatory, with
modern public data.

**Status:** just started (December 2026). Nothing here is a result yet.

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
| `results/` | figures and tables, each with a script that regenerates it |
| `tests/` | tests for the core calculations |

## Licence

Code: MIT (`LICENSE`). Text and derived data: CC BY 4.0 (`LICENSE-data`).
