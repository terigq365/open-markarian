-- Per OB1 field, Gaia DR4. Centre l0 = 134.70 deg, b0 = -3.14 deg
-- (Melnik & Dambis 2020, arXiv:2002.05044, Table 2), converted to ICRS by src/per_ob1_query.py.
-- Cuts: within 5 deg; parallax_over_error > 10; G < 13.
-- Deliberately NO colour cut (e.g. bp_rp < 0.5): dust reddens Per OB1's hot stars at ~1.8-2.3 kpc.
-- OB stars are selected afterwards by cross-match to the published member list.
-- Positions are at DR4 reference epoch J2017.5.
SELECT source_id, ref_epoch, ra, dec, ra_error, dec_error, l, b,
       parallax, parallax_error, parallax_over_error, tentative_parallax_bias,
       pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, ruwe,
       unreliable_astrometry, blended, astrometric_params, nu_eff_used_in_astrometry, pseudocolour, ecl_lat,
       phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
       radial_velocity, radial_velocity_error, has_systemic_rv,
       teff, logg, ag, ebpminrp
FROM gaiadr4.gaia_source
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra0}, {dec0}, 5.0))
  AND parallax_over_error > 10
  AND phot_g_mean_mag < 13
