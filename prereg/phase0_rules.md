# Phase 0 rules: grading Markarian's 1952 O-associations with Gaia DR4

**Amended 2026-12-22 (section 13): the group finder and the Gaia-member expansion fit are replaced by validated methods.**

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

---

## 13. Amendment 1 (2026-12-22): validated methods replace sections 6 and 8 (M2)

Written and pushed **before** any real association is graded. No Gaia data for any association except Per I has been
looked at. Reasons and the full test record are in `DECISIONS.md` (2026-12-21 entries). In short, synthetic tests showed that
the HDBSCAN set-up in section 6 finds phantom groups and misses real ones. The replacement methods were then frozen
and validated once each, on fresh random seeds, against pass marks fixed beforehand. The sections below **replace**
the old text where they say so. Everything else above still applies unchanged.

### 13.1 Frozen code (checked by SHA-256 before every grading run; a mismatch stops the run)

| file | role | SHA-256 |
|---|---|---|
| `src/phase0_groups.py` (`find_groups_v3`, S_min = 6.0) | group finder, G1 | `2d13321891210d7bcb08d8c22fe2f464b9f6a8b713864e542fbde2396e326dfa` |
| `src/phase0_expansion_mix.py` (`fit_mixture_boot`, `expansion_verdict`) | expansion on Gaia-defined members, G3/G4 | `3dac2617e0a784ec88da1d30aab37e556cde5a822f5136148f76afd73118d612` |
| `src/phase0_simulate.py` | synthetic sky used to validate both | `d19a336076ed1dffaab22c229f2b990d1ce854b3c03cad03aa6e00a89c068b38` |

Validation reports: `results/phase0_method_validation.md` (finder) and `results/phase0_expansion_validation_v2.md`
(expansion). The bootstrap random seed for real fits is fixed at **20261222**.

### 13.2 Input stars (replaces section 6.1, "Search")

These are hot stars (section 4) in the search region with **parallax_over_error > 10** and RUWE < 1.4. That is the
cut used in the validation (the old rule said > 5). The **field density** is the number of input stars per deg² of
the search region, and it is reported for each region. The validation tested 100 and 200 per deg².

### 13.3 Grade G1 (replaces sections 6.1–6.4; section 6.5 still applies)

1. `find_groups_v3` runs on the input stars, with Galactic l, b, corrected parallax and its error, μ_l* and μ_b.
2. **Candidate:** an *accepted* group (co-moving excess S ≥ 6, member position dispersion < 100 pc, velocity
   dispersion < 4 km/s) whose centre (l₀, b₀) lies inside the association region.
3. **Controls:** the finder also runs on the two control boxes of section 6.3. Their accepted groups are reported
   as an empirical check on false groups in that part of the sky.
4. **Verdict:**
   - *Real group:* a candidate exists and **not both** control boxes contain an accepted group.
   - *Ambiguous:* a candidate exists, but both control boxes also contain accepted groups. It is reported as
     ambiguous and never rounded up.
   - *No group above the detection limit:* there is no candidate, the field density is ≤ 200 per deg², and the
     distance is inside the tested range (13.4). The finding is worded exactly as "no compact group with ≥ N_lim hot
     members was found", never as "not real".
   - *Below detection limit / outside tested conditions:* there is no candidate, and the density or the distance is
     outside what was tested.
5. **Extra groups.** The validation found extra accepted groups in fields that also hold a real group: 25% of
   fields at N = 60, 1.0 kpc, and 10% at N = 100, 3.0 kpc. Both cells failed the ≤ 5% mark. So when an association
   region holds more than one candidate, section 6.5 picks the one used, and each other candidate is reported as an
   *extra group, unconfirmed*. Extra groups don't count as real groups in the whole-list summary unless DR4 radial
   velocities confirm them (section 10).

### 13.4 Detection limit (from the validation map; never changed after real results)

N_lim is the number of hot input stars a compact group needs for ≥ 90% recovery at every larger tested size:

| group distance | N_lim |
|---|---|
| 1.0–1.6 kpc | 100 |
| 1.6–3.5 kpc | 60 |
| < 1.0 or > 3.5 kpc | not tested, no limit stated |

These limits hold for groups like the simulated ones (25 pc per axis, 2.5 km/s internal dispersion, moving with the
field). Larger or looser associations, and fields much sparser than 100 per deg², were **not** tested. For them, a
non-detection is reported with that caveat. The validation's recovery failures (N = 40 at 1.0 and 2.3 kpc, N = 60 at
1.0 kpc) are quoted in the paper alongside this table.

### 13.5 M2 and G3/G4 on Gaia-defined members (replaces the M2 part of sections 5 and 8)

- **M2** = the members of the candidate used, as returned by `find_groups_v3`. The group distance (G2) is still
  computed from them as in section 7.
- **M2 expansion:** `fit_mixture_boot` with the finder's centre and its best-scale σ_pos, run on all input stars.
  The validation showed that a plain fit to the finder's members is biased low, so it is not the M2 result.
  `expansion_verdict` gives ũ and the significance: the larger of the two axes' ũ / σ(ũ), with σ from the bootstrap.
  *Expanding under M2* means a significance ≥ 3, the same rule the validation used.
- **Perspective term e₁:** if ≥ 5 members have a DR4 radial velocity, V_r is their median, used as in section 8.
  The v_r = 0 result is always reported too, because the synthetic validation used v_r = 0.
- **Too few stars:** M2 needs an effective member count (`n_eff`) ≥ 10 to count toward *expanding*. Section 8's
  rule otherwise applies.
- **Stability flag (only ever downgrades a verdict):** the validation logged one likely EM failure on a development
  sky. So the plain `src/expansion.py` fit to the M2 members is also computed. If the two values of p differ on
  either axis by more than 3 × the bootstrap σ, the M2 fit is flagged *unstable* and counts as *not detected*. Both
  values are reported.
- **M1 is unchanged:** published O–B2 stars, fitted with `src/expansion.py` (reproduced on Per OB1).
- The G3 verdicts (*expanding* only if ≥ 3σ under **both** M1 and M2, then *mixed*, then *not detected*) and G4
  are unchanged.

### 13.6 Power, stated in advance

On the small, slow synthetic groups, M2 found expansion in 25–75% of groups with N = 100–150 and in 11–26% with
N = 60. *Not detected* therefore often means "too little signal", not "not expanding". This is stated in the paper.

### 13.7 Order of work before any grading

1. Rewire `src/phase0_grade.py` to these functions only. The retired HDBSCAN code from section 6 is removed from
   the grading path.
2. **Regression test:** on three fields from the finder validation set and three from the expansion validation
   set, the rewired pipeline must reproduce the saved validation outputs exactly (the same accepted groups and the
   same p and σ(p)). Otherwise nothing is graded.
3. **Per I first (seen before rules).** Expected in advance: Per OB1 is a *real group* at about 2.2–2.3 kpc, the
   distance found from DR4 earlier. If the pipeline doesn't find it, the run stops and the difference is reported,
   with nothing tuned.
4. Then all 25, in Markarian's order, with ESA data (not the mirror), corrected parallaxes and the raw-parallax
   repeat.

### 13.8 Sensitivity checks (reported only, never replacing the result; replaces the last bullet of section 12)

S_min = 5 and S_min = 7 are reported. So are N_BOOT = 400 and a second bootstrap seed, 20261223.

## 14. Amendment 2 (2026-12-23): stars with no RUWE value

Written and pushed **before** any association is graded and before the check in 14.4 is run. Only the Per I field
(already seen) was used to write it.

### 14.1 Why

DR4 leaves `ruwe` empty on purpose for some stars. The DR4 data model (Gaia documentation, `gaia_source`, `ruwe`) lists
them: stars with only a two-parameter solution, and stars whose astrometry comes from the source-environment or
crowded-field pipelines or from a **non-single-star (binary) solution**. "RUWE < 1.4" silently drops them all. In the
Per I field that is 657 of 3,987 stars with teff ≥ 10,000 K (16%). By their `astrometric_params` code, 511 of the 657
have a binary-type solution (508 orbital, code 2079; 3 VIM, code 4127). The other 146 (code 31) have no
`tentative_parallax_bias`. Hot stars are often binaries, so dropping binaries for being binaries would bias the sample.

A second fault was found in the grading code: a missing `tentative_parallax_bias` was treated as zero. That would shift a
star at 2.3 kpc by about 0.06 mas, to about 2.6 kpc.

### 14.2 The rule (replaces "RUWE < 1.4" in sections 3, 5 and 13.2)

A star has **usable astrometry** if parallax, proper motion and `tentative_parallax_bias` are all present, **and** RUWE is
either < 1.4 or empty. All other cuts are unchanged. In particular:

- RUWE ≥ 1.4 is still rejected.
- A star with no `tentative_parallax_bias` is not used, in the raw-parallax repeat too, so both runs use the same stars.
  No star is ever given a correction of zero by default.
- A known DR4 fault leaves about 3.5 million binary sources with no parallax or proper motion in `gaia_source`
  (Gaia DR4 known issues, "MissingPMParallax"; their values are in the `nss_*` tables). They are **not** recovered,
  because most have acceleration (jerk) fits, whose proper motion includes orbital motion. The number of hot stars lost
  this way is reported for each field.
- The number of stars let in with an empty RUWE is reported for each field and each group.

### 14.3 Always reported beside it

Every association is also graded with the old cut (RUWE < 1.4 only). If G1 or G3 differs between the two, the
association is marked *depends on the binary-star rule* and isn't counted as a firm result in the whole-list summary.

### 14.4 Check on synthetic skies, with pass marks fixed now

The validation in section 13 had no such stars. `src/phase0_validate_ruwe.py` repeats it with 20% of all stars, group
members included, made worse: parallax error × 1.3, and an extra 3 km/s of random velocity on each sky axis. In the Per I
field the parallax errors are 1.26 times larger (medians 0.0089 and 0.0071 mas), and hot stars with an empty RUWE near the
Per OB1 distance show about 1.0–1.6 km/s of extra scatter, so 3 km/s is about twice what is seen. The frozen code isn't
changed. Seeds start at 800000, and it runs once.

| test | fields | pass mark |
|---|---|---|
| no planted group, 100 and 200 stars per deg² | 100 each | ≤ 5% of fields with a false group, at each density |
| group at the stated limit: N = 100 at 1.0 kpc; N = 60 at 1.6, 2.3 and 3.5 kpc | 100 each | ≥ 90% recovered, in every cell |
| planted group not expanding (N = 100, 2.3 kpc, p = 0) | 100 | ≤ 5% of recovered groups called expanding |

The same skies without the extra errors are run beside them, for comparison only. **If any mark is failed, the old cut
(RUWE < 1.4 only) stays the main result**, the new rule is reported as the sensitivity check, and the missing bias is
still never set to zero.

### 14.5 Outcome of the check (2026-12-23, added after it ran)

One mark was failed: N = 60 at 2.3 kpc was recovered in 87% of fields, below the 90% required
(`results/phase0_validation_ruwe.md`). The other six passed. So, as fixed in 14.4:

- **The main result uses RUWE < 1.4 only.** Stars with an empty RUWE are left out of it.
- Every association is also graded with the 14.2 rule, as a sensitivity check. If G1 or G3 differs, it is marked *depends
  on the binary-star rule* and isn't counted as a firm result (14.3, with the two roles swapped).
- A star with no `tentative_parallax_bias` is never used, and no correction is ever set to zero.
- N_lim (13.4) counts only stars that pass RUWE < 1.4. Because that cut removes about one hot star in six in the Per I
  field, a real group needs more members than N_lim in total. Every non-detection is reported with this caveat.

## 15. Amendment 3 (2026-12-29): official DR4 rows from ESA's bulk-download store

Written and pushed **before** any association is graded and before any data are downloaded this way. Only the data route
changes. No cut, method, pass mark or random seed changes.

### 15.1 Why

ESA's archive query service has failed every real download tried since 22 December 2026. ESA also publishes the whole
`gaia_source` table as Parquet files (https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource/). ESA's disclaimer there says that
the files are a data dump, that the archive is the only authoritative reference, and that every effort was made to make the
contents identical to the archive at the numerical precision level. Any paper must say that this route was used.

### 15.2 The rule

1. When the query service fails, `gaia_source` rows may come from the bulk store (`src/gaia_bulk.py`). They count as ESA data
   in sections 2 and 13.7, not as a mirror. The same goes for `phase0_mirzoyan1991_two_associations.md`.
2. **Check first, and stop if it fails** (`src/gaia_bulk.py check`):
   - Every archive row already on disk (26,480 stars around Per OB1 and two strips of 649 and 633) must be in the bulk rows
     and agree in every column used. Empty values must be empty in both. Numbers must agree to 3 parts in 10 million
     (single precision) or 1 part in 10^12 (double precision).
   - The Per OB1 query's own cuts, applied to the bulk rows, must return the same stars.
   - The Mirzoyan 1991 field must hold 69,721 rows, which is the archive's own COUNT.
   - A mismatch that can't be explained stops the work.
3. Files are chosen by sky area with a 0.05 deg margin. Only stars with G < 13 are kept, which is the rules' limit already.
4. Each file's row count is compared with its header. Because only some columns are read, ESA's MD5 sums can't be checked.
5. When the archive works again, Per I is downloaded from it too and compared. Any difference is reported.

### 15.3 Limits

- The archive rows used for the check are all in the Perseus field. Other parts of the sky aren't checked this way.
- `astrometry_origin` isn't in the archive rows on disk, so it isn't checked. No cut uses it.
- The box is cut on l and b directly, where the query route used a polygon first and then the same cut.
- The match of published hot stars to Gaia still uses the GAVO copy for source identifiers only, as before. All values come
  from ESA's files. *(Replaced by 15.4.)*

### 15.4 Update (2026-12-29, after the 15.2 check passed and before any association is graded)

GAVO's matching query timed out three times for Per I. The same match (nearest Gaia star with G < 13 inside the same 3 or
6 arcsec radius) is now made on ESA's bulk rows already on disk. The mirror is no longer used in grading.

## 16. Amendment 4 (2026-12-30): a second expansion column, without the stability flag

Written and pushed after Per I was graded and **before** the bulk data for any of the other 24 associations are read. No cut,
method, pass mark, seed or verdict changes.

1. **Why.** Per I came out *mixed* only because the M2 fit was flagged *unstable* (13.5). On made-up groups that truly expand,
   the flag went up in 47 of 70 (`src/phase0_stability_check.py`). It mostly reacts to the plain fit's known low bias. This was
   measured after Per I was seen, so the flag isn't removed.
2. **What is added.** Beside G3, the table also gives **G3 without the flag**: the same verdict if the *unstable* flag is ignored.
3. **How it may be used.** G3 as registered stays the result, in every table, count and abstract. The second column is a
   sensitivity check. It can't turn a result into *expanding*. If the two differ, the text says so and gives both.
4. For Per I the second column would read *expanding*. That was known when this was written.
