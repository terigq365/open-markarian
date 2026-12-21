# Decision log

Every analysis choice, dated, with the reason. Newest at the bottom.

## 2026-12-20

- Project started.
- Python 3.12 via uv, in `.venv` (system Python is 3.7, too old). Libraries: astroquery 0.4.12, astropy 8.0.3, scikit-learn 1.10.0.
- Confirmed the main DR4 table is `gaiadr4.gaia_source` (ESA Gaia Archive, checked live). Column list saved to `data/derived/gaia_dr4_columns.txt` by `src/check_gaia_schema.py`.
- DR4 positions are at reference epoch J2017.5 (DR3: J2016.0). Any DR3/DR2 cross-match must propagate positions to a common epoch.
- DR4 drops `phot_bp_rp_excess_factor` and `astrometric_params_solved` (replaced by `astrometric_params`) and adds `ag`, `ebpminrp`, `teff`, `logg`, `tentative_parallax_bias` and reliability flags. Still to check against the DR4 documentation: what `tentative_parallax_bias` means, and whether it replaces the external parallax zero-point correction.
- Read Melnik & Dambis 2020 (arXiv:2002.05044) from its LaTeX source. Finding: the quoted 5.0 ± 1.7 km/s is the expansion velocity at a 40 pc shell (Section 3.5, shell significance about 1.4σ). Their linear expansion fit for Per OB1 gives p_l = 51 ± 9 and p_b = 65 ± 10 km/s/kpc (ũ_l = 1.8 ± 0.6, ũ_b = 2.7 ± 0.6 km/s). Decision: make the linear-fit values the primary reproduction target and the shell value secondary. Written to `prereg/phase0_reproduction_target.md` before any fitting.
- Member list: their online Table 1 (Blaha & Humphreys 1989 members cross-matched to Gaia DR2), taken from the arXiv source. Per OB1 extract (163 stars, 160 with proper motions) saved to `data/derived/per_ob1_members_melnik_dambis2020.csv`. The full table stays in `data/raw/` (not committed).
- Step 2 field query (`queries/per_ob1.sql`, run by `src/per_ob1_query.py`): Gaia DR4, 5° around the Per OB1 centre (RA 35.2431°, Dec 57.6716°), parallax_over_error > 10, G < 13, no colour cut. 26,480 rows (~11 MB as ECSV, not committed).
- Cross-match (`src/crossmatch.py`): DR4 positions moved back to the DR2 epoch J2015.5, 1″ radius. 149 of 161 members with positions matched (median separation 0.02″, max 0.10″). The 12 unmatched stars are all in DR4 but fail parallax_over_error > 10 (mostly RUWE 3–8, likely binaries, or non-standard solutions). Decision: for Step 3b, fetch members from DR4 by source_id instead of relying on the field cuts.
- Found 2 duplicate entries in the paper's Table 1: Hiltner 301 = HD 14645 and OOS 1781 = HD 14321 (identical DR2 data). Decision: keep both copies in Step 3a, to reproduce the paper as published, and report the effect of removing them.
- First look (`results/per_ob1_first_look.png`): members form a tight group in proper motion (median μ_l cos b = −0.21, μ_b = −1.25 mas/yr, scatter about 0.6–0.7 mas/yr) and in parallax (median 0.381 mas). About 8 members have parallax > 0.5 mas, probably foreground interlopers in the 1989 list.
- Distance note, to settle before Step 3b: the median DR4 member parallax (0.381 mas, about 2.6 kpc raw) disagrees with the paper's adopted 1.83 kpc (short distance scale). DR4's `tentative_parallax_bias` has a member median of −0.056 mas. Its sign convention and intended use must be checked in the DR4 documentation before any correction is applied. Step 3a uses the paper's r = 1.83 kpc regardless.

## Next session
- Step 3: implement corrections and the p_l, p_b fit in `src/` with tests; run 3a on DR2 against `prereg/phase0_reproduction_target.md`.
- Check the DR4 documentation for `tentative_parallax_bias` and the `astrometric_params` codes (95, 31, 2079).
