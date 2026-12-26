# Open Markarian Program: instructions for Claude Code

Claude Code reads this file at the start of every session. Keep it in the repo root.

## What this project is

An open, AI-assisted research program led by Vemir Michael Ambartsoumean (GitHub: terigq365). Viktor Ambartsumian, the astrophysicist who founded the Byurakan Observatory, was his great-grandfather's first cousin. The program tests two of Ambartsumian's ideas with modern public data.

- **Phase 0 (now, Jan–Mar 2027): the warm-up paper.** Grade the OB associations named at Byurakan in 1947–1951 (Ambartsumian 1947–49, Markarian 1951) with Gaia DR4 (released 2 Dec 2026). For each one: is it a real group, is it expanding, how fast, and was Ambartsumian's ~5 km/s estimate right?
- **Phase 1 (Apr 2027–Mar 2028): the 50-year census.** Built in two layers.
  - Layer A, all 1,469 Markarian galaxies (Markarian et al. 1989, VizieR VII/172, table 7; numbers run to 1515, but some were dropped; revised classes in Petrosian et al. 2007, VizieR J/ApJS/170/33, 1,544 objects): compare spectral types from 1970s–80s published spectra with SDSS and DESI DR1 spectra.
  - Layer B, the bright subset only: light curves going back to about 1890. Harvard DASCH DR7 plates reach only about B 14 at about 0.1 mag precision, and Markarian galaxies go to about 17.5. Fill the gap years with Gaia DR4 photometry (2014–2020) and Catalina, ASAS-SN and ZTF (confirm access first).
  - Goal: find galaxies whose central black hole switched state ("changing-look" AGN), and test whether the switching is random flicker or a repeating cycle.
  - Prior work to beat: decade-baseline local surveys (arXiv:2102.07351), Gaia alerts (arXiv:2601.14932), and single-object histories (Mrk 590, Mrk 1018, Mrk 926, Mrk 6). The edge is the 50–100-year baseline across the whole catalogue.
- **Phase 2 (2028): the time machine.** Compare the full Digitized First Byurakan Survey (about 20M objects, 1965–1980) with Gaia DR4 and modern surveys to find objects that vanished, appeared or changed.
- **Phase 3 (2028 onward):** Byurakan's unscanned plates (about 37,000, from 1947–1991) and new spectra of candidates on the Byurakan 2.6 m telescope.

The lead is not a professional astronomer. Explain astronomy steps in plain words when asked, and never skip a validation step to save time.

## Non-negotiable rules

1. **Reproduce before you discover.** No new number is trusted until the same code reproduces a published result. Phase 0 must match Melnik & Dambis 2020 (arXiv:2002.05044): Per OB1 expanding at 5.0 ± 1.7 km/s, from Gaia DR2. Phase 1 must recover the known histories of Mrk 590 and Mrk 1018 without being told about them.
2. **Rules first, results second.** Write each phase's definitions (membership, expansion test, what counts as a switch, what counts as confirmed) to `prereg/`, then commit them and push them to the public GitHub repo before running the analysis on target data. Only the public push counts as a timestamp, because a local commit can be backdated. Changes after that get logged in `DECISIONS.md` with the date and the reason.
3. **Never present an unverified claim as fact.** Mark each result as `reproduced`, `new-unconfirmed` or `confirmed` (confirmed means two independent data sets agree).
4. **Say plainly when something doesn't match.** If a published result isn't reproduced, stop and report the difference. Don't tune settings until it matches without saying so.
5. **Everything is public.** Code, small data products, notebooks and the decision log are all committed. Large raw downloads stay out of git (see `.gitignore`), but the exact query that fetched them is committed.
6. **Cite sources** in code comments and docs (arXiv ID or DOI) for every method, threshold and comparison value.
7. **Ask before doing anything costly or irreversible:** large archive downloads (over 5 GB), deleting data, force-pushing, or anything that spends money.

## Tech conventions

- Python 3.11+, managed with `uv` (or `pip` + `venv` if uv isn't available). Dependencies go in `pyproject.toml`.
- Core libraries: `astroquery` (Gaia archive and others), `astropy`, `numpy`, `pandas`, `scipy`, `scikit-learn` (use its built-in `sklearn.cluster.HDBSCAN`, not the separate `hdbscan` package, which often fails to install on new Python versions), `matplotlib`.
- Gaia DR4: the main table is expected to be `gaiadr4.gaia_source` in the ESA Gaia Archive (ADQL via `astroquery.gaia`). Confirm the table name, and check the DR4 data model before writing queries, because column names may differ from DR3. Also check two things that differ from release to release: the reference epoch of positions (DR3 used J2016.0), and the recommended parallax zero-point correction. Apply that correction and cite it.
- Gaia DR2 (`gaiadr2.gaia_source`) stays in the archive and is used to reproduce DR2-based papers on the same data they used.
- Layout:
  - `src/` reusable code
  - `notebooks/` exploration, numbered (`00_`, `01_`, …)
  - `queries/` every ADQL/SQL query as a .sql file
  - `data/raw/` downloads, git-ignored
  - `data/derived/` small, committed outputs
  - `prereg/` pre-registered rules, one file per phase
  - `results/` figures and tables
  - `DECISIONS.md` dated log of every analysis choice
  - `README.md` public overview
- Every figure gets a script that regenerates it. No hand-made figures.
- Tests in `tests/`, at minimum for coordinate transforms and the expansion fit.

## Science notes to keep in mind

- Don't select OB stars with a raw colour cut (such as BP–RP < 0.5). Dust reddens distant hot stars, and a raw cut drops real members at ~2 kpc. Use the published member lists, or colours corrected for dust.
- DASCH photometry is built for point sources, so galaxy measurements need care. Validate on Mrk 1018, which has a published DASCH light curve (arXiv:2510.25156).
- Expansion tests need the Sun's motion, Galactic rotation and perspective effects removed first. These can mimic or hide expansion.
- Historical associations defined only by sky position often fail modern kinematic tests (Quintana, Wright and Jeffries 2023, arXiv:2304.08370). Always report results for more than one membership choice.
- Kinematic age: tau [Myr] = 0.978 / slope [km/s/pc].
- Reference census to compare against: Quintana et al. 2025, arXiv:2512.05854 (published v3, MNRAS 2026: 56 associations within 1 kpc, 38 expanding, Gaia DR3; v1 said 57/41).
- For Phase 1, host-galaxy starlight is constant and must be modelled out before judging changes in the nucleus. Plate defects are the main source of false alarms (VASCO: Solano et al. 2022, arXiv:2206.00907).

## How to work with the lead

- Start each session by reading `DECISIONS.md` and the latest notebook.
- End each session by updating `DECISIONS.md` and listing what's next.
- Keep explanations short and concrete. When something is uncertain, say so and say how to check it.
