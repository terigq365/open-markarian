# Phase 0 rules: grading Markarian's 1952 O-associations with Gaia DR4

Written and pushed **before** any Gaia data is looked at for any association on this list except Per I (Per OB1),
which is marked *seen before rules* everywhere. Changes after the push go in `DECISIONS.md` with the date and the
reason, and are pushed before the affected analysis runs.

Companion rules: `prereg/phase0_ambartsumian_comparison.md` (comparison with Ambartsumian's claims A1 and A2),
`prereg/phase0_reproduction_target.md` (method validation, passed), and
`prereg/phase0_mirzoyan1991_two_associations.md` (Per OB1 split test).

## 1. The list being graded

Markarian 1952, "Revised list of O-type stellar associations", DAN Arm. SSR 15, 11 (Byurakan): **25 associations,
19 "certain" and 6 "probable"**, transcribed to `data/derived/markarian1952_associations.csv` and position-checked by
`src/check_markarian1952_table.py`. All 25 are graded. None may be dropped after results are seen.

Markarian 1951's 50 O-cluster "nuclei" (`data/derived/markarian1951_table1.csv`) are cluster-level objects. They get
their own rules file before they are graded. Ambartsumian's 1949 preliminary list (DAN SSSR 68, 21) will be added
if it's found, under these same rules, with an amendment pushed first.

## 2. Data

- Gaia DR4 `gaiadr4.gaia_source` from the ESA archive. Corrected parallax = parallax − `tentative_parallax_bias`
  (arXiv:2612.03167; usage arXiv:2612.10109 eq. 2), with a 5 µas systematic floor on group parallaxes. Raw-parallax
  results are always reported too, because the Gaia team calls the bias "tentative" (arXiv:2612.02792).
- If the ESA archive is unavailable, a mirror (e.g. GAVO `gaia.dr4lite`) may be used **only** for results
  labelled *provisional*. Its row count and values must first be checked against ESA, as on 2026-12-21.
- Quality: RUWE < 1.4 for every star used in a fit or a cluster search.
- Each query is saved in `queries/`, and the downloads stay in git-ignored `data/raw/`.

## 3. Regions

- Markarian gives longitude and latitude ranges in the **pre-1958 galactic system**. These are converted with
  l_II = l_I + 32.31°, b unchanged (the offset already used by both table checks), and the box is padded by 2° on every
  side to absorb the old pole's ~1–2° differences. This padded box is the **search region**. The unpadded converted
  box is the **association region**.
- His true distance modulus m₀ − M (with σ where printed; 0.5 mag where blank) gives the **historical distance**
  d_M = 10^(dm/5+1) pc and the **historical distance window**, dm ± 2σ.

## 4. Who counts as a hot star (no raw colour cuts)

Hot = DR4 `teff` ≥ 10,000 K, **or** a published O, B0–B9 type in Skiff's catalogue (VizieR B/mk) or Blanco et al.
1968 (VizieR II/4) within 3″ (Skiff) or 6″ (II/4, B1950 positions). G < 13. Reddening makes raw colour cuts drop
distant OB stars, so none are used (CLAUDE.md).

## 5. Two membership choices (both always reported)

- **M1, historical:** published O–B2 stars (Skiff or II/4) inside the association region whose corrected parallax
  is within 3σ (per star, plus 0.05 mas) of the group parallax found in section 6. If section 6 finds no group, M1 uses
  the historical distance window instead.
- **M2, Gaia-defined:** members of the Gaia group from section 6 (HDBSCAN label), restricted to hot stars.

## 6. Grade G1: is there a real group?

1. **Search.** Hot stars in the search region with parallax_over_error > 5 and RUWE < 1.4. Features: l, b (deg),
   corrected parallax (mas), μ_l*, μ_b (mas/yr), each scaled by its robust spread (1.4826 × MAD) over the region's
   hot stars. Clustering: `sklearn.cluster.HDBSCAN(min_cluster_size=10, min_samples=5)`, defaults otherwise, fixed
   random state where relevant.
2. **Candidate:** a cluster with ≥ 15 members whose median (l, b) lies inside the association region.
3. **Controls.** The same search runs on two control boxes of the same size and the same b range, shifted in l by
   ±(box width + 5°). For overlapping or adjacent listed associations, the shift continues outward until the box
   misses every listed region.
4. **Verdict:**
   - *Real group:* the richest candidate has more members than the richest cluster in **either** control box.
   - *Not recovered:* no candidate, or no candidate richer than the controls.
   - *Ambiguous:* a candidate exists but a control cluster is at least as rich. Reported as such, never rounded up.
5. If several candidates exist at different distances, each one is reported. For G2–G4, the one used is the
   candidate whose distance is closest to d_M. Two listed associations may not claim the same Gaia group. A
   group claimed by both is reported as **shared**, and neither gets G2–G4 from it.

## 7. Grade G2: at Markarian's distance?

- Group distance = 1 / weighted mean corrected parallax of M2 members (3σ MAD clip, as in `src/per_ob1_distance.py`).
- *Consistent:* the group distance modulus lies inside his window (dm ± 2σ).
- *Nearer / farther:* it lies outside the window. The ratio d_Gaia / d_M is always reported.
- Context, stated in advance: Per I came out at 2.28 kpc versus his 1.51 kpc. A systematic offset in the 1952
  distance scale is a finding to report across the list, not a reason to adjust anything.

## 8. Grade G3: expanding? (claim A1)

The Melnik & Dambis 2020 linear method (arXiv:2002.05044), as implemented in `src/expansion.py`, reproduced on Per OB1
(`results/per_ob1_reproduction_dr2.md`, PASS). It is applied at the **Gaia group distance** to M1 and M2 separately.
- The group centre is the M2 median (l, b). The specific radius a = the RMS angular distance of the members from the
  centre × distance. V_r is the median Gaia DR4 radial velocity of the members if ≥ 5 have one, otherwise 0, with
  a note.
- Verdicts follow `prereg/phase0_ambartsumian_comparison.md` section 3 exactly (*expanding* = ≥ 3σ under **both** M1
  and M2; *mixed*; *not detected*). Groups that aren't graded "real" in G1 get G3 = *not graded*.
- If expanding: kinematic age τ = 0.978 / p [Myr, p in km/s/pc], reported with its error.
- **Too few stars:** if M1 or M2 has fewer than 10 stars, that choice is reported but can't count toward
  *expanding* (so the best possible verdict is *mixed*).

## 9. Grade G4: how fast? (claim A2)

ũ (primary), v(R) at Markarian's radius rescaled to the Gaia distance, and the raw-parallax bounds, exactly as in
`prereg/phase0_ambartsumian_comparison.md` sections 2, 3 and 6. The band for A2 is fixed only after the 1949 figure
(~5 vs ~10 km/s, currently disputed) is settled from the original, by an amendment pushed before any comparison.
Until then, G4 reports the numbers and no A2 verdict.

## 10. Status labels and confirmation

- Every G1–G4 result is `new-unconfirmed`.
- *Confirmed* needs agreement from an independent data set. For G1/G2: DR4 radial velocities show the group as a
  peak (≥ 5 members within ±10 km/s of the group median), or an independent spectroscopic membership study agrees.
  For G3: DR4 radial velocities show expansion along the line of sight (a positive slope of V_r against corrected
  line-of-sight offset, ≥ 2σ, ≥ 15 stars).
- Nothing is called confirmed on proper motions alone.

## 11. Reporting

- One table row per association, all 25, in Markarian's order, with G1–G4, both membership choices, counts, and
  the *seen before rules* flag (Per I only).
- Summary counts only, with no single "he was right" verdict (comparison rules section 5).
- Overlapping pairs are listed in advance: **Sgr II / Sgr III** (same l range; dm 10.9 vs 8.5), **Mon I / Mon II**,
  and **Cep II / Cep-Lac / Cep I?**. They are separated only by the distance rule in section 6.5.
- Every figure comes from a script.
- Language rules: `prereg/phase0_ambartsumian_comparison.md` section 5.

## 12. Known limits, stated in advance

- Markarian's regions are a few degrees across. At ≥ 2 kpc, hot stars with G < 13 are reddened and sparse, so the most
  distant entries (Cas I dm 12.2, Pup 12.0, Cas II 12.0, Cep I? 11.6) may be *not recovered* for lack of
  stars, not because the group is unreal. This is reported as a power limit.
- The far southern entries (Car, Cen, Sco, Ara-Nor, Vel, Pup) depend on Skiff/II/4 coverage for M1, which is thinner in
  the south.
- HDBSCAN settings are fixed here. A second setting (min_cluster_size 20) is run **only** as a reported sensitivity
  check, never to replace the result.
