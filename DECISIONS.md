# Decision log

Every analysis choice, dated, with the reason. Newest at the bottom.

## 2026-12-20

- Project started.
- Python 3.12 via uv, in `.venv` (system Python is 3.7, too old). Libraries: astroquery 0.4.12, astropy 8.0.3, scikit-learn 1.10.0.
- Confirmed the main DR4 table is `gaiadr4.gaia_source` (ESA Gaia Archive, checked live). Column list saved to `data/derived/gaia_dr4_columns.txt` by `src/check_gaia_schema.py`.
- DR4 positions are at reference epoch J2017.5 (DR3: J2016.0). Any DR3/DR2 cross-match must propagate positions to a common epoch.
- DR4 drops `phot_bp_rp_excess_factor` and `astrometric_params_solved` (replaced by `astrometric_params`) and adds `ag`, `ebpminrp`, `teff`, `logg`, `tentative_parallax_bias` and reliability flags. Still to check against the DR4 documentation: what `tentative_parallax_bias` means, and whether it replaces the external parallax zero-point correction.
