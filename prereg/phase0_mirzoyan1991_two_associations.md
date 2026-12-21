# Phase 0 test: is "Per OB1" two associations at different distances? (Mirzoyan et al. 1991)

Written and pushed **before** any Gaia data is examined for this question (2026-12-21). Changes after this get
logged in `DECISIONS.md`.

## The Byurakan claim being tested

Mirzoyan, Ambaryan & Garibdzhanyan 1991, *Astrofizika* 34, 357 ("Distribution and motions of OB stars in the
direction of h and χ Persei"), building on Garibdzhanyan 1984 and Balazs & Garibdzhanyan 1987:
- **Per OB1\***: 38 O–B2 stars at 1160 ± 250 pc (distance modulus 8.5–10.85), mean radial velocity −31 ± 17 km/s,
  expanding at ~25 km/s.
- **Per OB1\*\***: 130 O–B2 stars at 2340 ± 730 pc (distance modulus 10.85–13.5), mean radial velocity −43 ± 9 km/s,
  expanding at ~14 km/s; nuclei h and χ Per, IC 1805, IC 1848.
- Field: RA 1h25m–3h00m, Dec 45°–70° (1900), with 50 stars in the Cassiopeia corner excluded (their Fig. 1).
- Star lists: their Tables 2–4, identified by Blanco et al. (US Naval Obs. Publ. 2nd ser. v. 21) catalogue numbers (to be transcribed and
  cross-matched by name/position before the test runs).

## Data and sample (fixed now)

- Gaia DR4 `gaiadr4.gaia_source`. Parallax corrected as `parallax − tentative_parallax_bias` (arXiv:2612.03167).
- **Sample A (theirs):** their 168 listed stars (Tables 2–4), cross-matched to DR4 within 2″ after epoch propagation.
- **Sample B (independent):** DR4 stars in their field with `teff` ≥ 15000 K or a published O–B2 type, RUWE < 1.4,
  parallax_over_error > 5. Purpose: guard against their selection.
- Quality cut for both: RUWE < 1.4.

## What counts as a result

1. **Two groups in distance (A1-type test).** In Sample A, compare a one-component and a two-component Gaussian
   mixture in corrected parallax (with each star's error deconvolved). "Two associations confirmed" requires
   **all** of:
   - BIC prefers two components by ΔBIC > 10.
   - The near component's mean parallax is within 3σ of 1/1.16 kpc = 0.862 mas (allowing their ±250 pc:
     0.70–1.10 mas).
   - The near component holds ≥ 15 stars.
   - The near component's stars are co-moving: their proper-motion dispersion, converted at their distance,
     is < 10 km/s (as a group, not a random field mix).
   - "Not confirmed" if the near stars are spread in parallax/proper motion like the field.
     "Partly" if a distance group exists but isn't co-moving.
2. **Sample B** must show the same near group (≥ 10 co-moving hot stars at 0.70–1.10 mas) for the label `confirmed`;
   otherwise the best label is `new-unconfirmed`.
3. **Their expansion speeds (25 and 14 km/s)** are compared as point estimates with their stated method:
   radial-velocity-based, therefore including measurement error and runaway stars. We report our
   proper-motion-based ũ and v(R) beside them. A difference is reported as a difference in method and data,
   not as an error by the authors, unless the cause is demonstrated.

## Honesty notes

- The far group's distance (2340 pc) is already "seen": our DR4 Per OB1 distance (2.28 kpc) was measured before this
  file. Only the **near group** test is blind.
- The authors were Byurakan colleagues of Ambartsumian. Results are reported in the same neutral language as
  everything else (`prereg/phase0_ambartsumian_comparison.md`, section 5).
