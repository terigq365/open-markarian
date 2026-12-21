-- Row count for the Per OB1 field query (Gaia DR4). See queries/per_ob1.sql.
SELECT COUNT(*) AS n
FROM gaiadr4.gaia_source
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra0}, {dec0}, 5.0))
  AND parallax_over_error > 10
  AND phot_g_mean_mag < 13
