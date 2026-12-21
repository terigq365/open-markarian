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
