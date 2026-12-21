-- Field of Mirzoyan, Ambaryan & Garibdzhanyan 1991 (Astrofizika 34, 357): RA 1h25m-3h00m, Dec 45-70 deg (B1900),
-- as an ICRS bounding box with 0.5 deg margin (computed by src/mirzoyan_two_assoc.py:field_box_icrs).
-- G < 12.5 covers their faintest stars (V <= 11.4). No colour or quality cut here; cuts are applied in code.
-- Positions at DR4 reference epoch J2017.5.
SELECT source_id, ra, dec, l, b, parallax, parallax_error, parallax_over_error, tentative_parallax_bias,
       pmra, pmdec, pmra_error, pmdec_error, ruwe, phot_g_mean_mag, bp_rp, teff
FROM gaiadr4.gaia_source
WHERE ra BETWEEN {ra0} AND {ra1} AND dec BETWEEN {de0} AND {de1}
  AND phot_g_mean_mag < {glim}
