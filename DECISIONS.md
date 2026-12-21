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

## 2026-12-20 (Step 3)
- Implemented the paper's method exactly (`src/expansion.py`, 8 tests in `tests/`): v = 4.74·μ·r with a single r = 1.83 kpc, unweighted least-squares p_l and p_b, e₁ = −V_r·a/r. The sample cuts n_vis > 8 and RUWE < 1.4 come from the paper's Section 2, which I hadn't read when writing the pre-registration. They are the paper's own cuts, not a change of method.
- Step 3a result (`results/per_ob1_reproduction_dr2.md`), as pre-registered: **FLAG**. p_l = 49.8 ± 8.6 (0.13σ), p_b = 81.7 ± 11.6 (1.67σ), N = 150 (paper 149).
- Diagnosis: the paper's Appendix lists HD 12323 (Per OB1) among the 17 stars it excluded as |V'| > 50 km/s. Our code measures it at about 43 km/s from the group velocity, so the pre-registered rule keeps it. Removing it as the paper documents gives p_l = 51.0 ± 8.6, p_b = 65.3 ± 9.7, ũ = 1.8 and 2.7 km/s, N = 149, an exact match on every primary target. **Not adopted**: under rule 4, the decision waits for the lead.
- Not reproduced: the secondary shell velocity, V_dc at 40 pc (ours about 1.4 ± 0.6, paper 5.0 ± 1.7). Open question: how the paper defined V_dc.
- The ESA archive's DR2 table timed out on cone searches today and VizieR returned 404, so the archive check of the paper's table (`src/verify_dr2_table.py`) runs one 1″ search per star.
- **Decision (lead approved, after an audit): Step 3a follows the paper's own documented exclusion of HD 12323.** Reason: the paper's Appendix lists it as excluded. It is the only single-star removal out of 150 that reproduces p_l, p_b and their errors. The code review found no deviation from the paper's method. The paper's table matches the live DR2 archive for the 73 stars checked so far, HD 12323 included. Result: p_l = 51.0 ± 8.6, p_b = 65.3 ± 9.7, ũ = 1.8 and 2.7 km/s, N = 149: **PASS** (status `reproduced`). The first result under the rule as written (FLAG, p_b = 81.7) stays on record in `results/per_ob1_reproduction_dr2.md` and in git history.
- Considered and not adopted: an error-weighted fit (p_b = 68.3 with HD 12323 kept). It doesn't reproduce the errors or N, and it contradicts the Appendix.
- Not confirmed: whether HD 12323 is a known runaway star (a web search found nothing). Not needed for the decision.
- Still open: the shell velocity V_dc (secondary, not reproduced), and why the paper put HD 12323 above 50 km/s.
- DR2 archive check complete (`data/derived/per_ob1_dr2_archive_check.csv`): all 161 Per OB1 members with positions match the live Gaia DR2 archive within 0.5″. Parallaxes are identical, proper motions agree within 0.001 mas/yr (rounding), and visibility periods are identical. The paper's Table 1 is a faithful copy of DR2.

## 2026-12-21
- Literature corrections, from the novelty search: Quintana et al. (arXiv:2512.05854) published version has 56 associations, 38 expanding (v1 had 57/41). VizieR VII/172 is Markarian et al. 1989 (1,515 objects). The revised catalogue is Petrosian et al. 2007, VizieR J/ApJS/170/33 (1,544 objects), not "VII/250". CLAUDE.md is updated.
- Step 3b (`src/per_ob1_dr4.py`, `results/per_ob1_dr4.md`): the same 149 stars, method and constants on Gaia DR4. 146 have DR4 proper motions. p_l = 50.2 ± 8.2, p_b = 68.0 ± 9.3 km/s/kpc; ũ = 1.7 and 2.8 km/s. All within 0.25σ of DR2. Status `new-unconfirmed`.
- Observation: DR4 proper-motion errors are about 20× smaller (median 0.006 vs 0.123 mas/yr), but the fit errors barely shrink. The scatter in this fit is dominated by the stars' real internal motions, not by measurement error. DR4's precision should matter most for the star-by-star traceback (the paper's Method 2, kinematic age), not for the linear fit.
- Open before any DR4 claim: the distance (paper's r = 1.83 kpc vs DR4 parallaxes), and DR4's `tentative_parallax_bias`.
- Distance (`src/per_ob1_distance.py`, `results/per_ob1_distance.md`): DR4 group parallax for Per OB1 (RUWE < 1.4, 3σ-clipped, 115 of 131 stars) is 0.4383 ± 0.0052 mas after subtracting `tentative_parallax_bias` (corrected = parallax − bias; arXiv:2612.03167, 2612.10109, 2612.03619; 5 µas systematic floor added), giving **2.28 ± 0.03 kpc**. Raw parallax gives 2.62 kpc. The bias correction is labelled tentative by the Gaia team (arXiv:2612.02792), so both are reported. The paper's 1.83 kpc is about 25% too small by DR4.
- Method fix (caught before committing): speeds can't simply be rescaled with distance, because e₁ = −V_r·a/r stays fixed while u = p·a scales. The fit is rerun at each distance. At 2.28 kpc: ũ_l = 2.5 ± 0.7, ũ_b = 3.9 ± 0.7 km/s; shell (same angular radius) V_dc = 2.5 ± 0.8 km/s. p_l and p_b don't depend on distance. Status `new-unconfirmed`.
