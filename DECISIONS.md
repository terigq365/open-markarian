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
- Pushed `prereg/phase0_ambartsumian_comparison.md` before any comparison with Ambartsumian is made. His claims are split into A1 (expanding) and A2 (about 5 km/s), graded separately. Primary quantity: ũ at the DR4 bias-corrected distance. A2 uses a fixed factor-of-2 band, because his estimate has no stated uncertainty. Per OB1 is marked "seen before rules". Prerequisite: confirm the 5 km/s figure and its meaning in Ambartsumian's original papers (`docs/ambartsumian_claims.md`) before running any comparison.
- Source hunt for Ambartsumian 1949 and Markarian 1951: citations recorded in `docs/ambartsumian_claims.md` from secondary sources. Neither original could be read: ADS scan URLs return 403 to scripts, and ADS/SciXplorer shows a human-verification page, which I don't bypass. The comparison stays blocked until the lead (or a co-author) obtains the originals.
- Sources found (2026-12-21): ADS confirms `1949AZh....26....3A` but has no scan. Markarian's 1951 list is `1951CoBAO...9....3M`, "The Preliminary List of O Type Galactic Star Clusters" (his term for associations at the time). A free scan is in the Pan-Armenian Digital Library (1.9 MB PDF), not yet downloaded or read. Note: an automated probe of that library's file IDs gave meaningless "found" answers and was stopped; nothing was taken from it.
- Read Markarian 1951 (CoBAO 9, 3–40) from the Armenian national library scan (PDF kept in git-ignored data/raw/). Key finding: the 1951 list is 50 **O-type clusters**, which Markarian calls the **nuclei** of O-associations, not a list of associations. Phase 0 therefore has two lists to grade: the 50 nuclei, and the associations they're assigned to (Per, Cas I/II/VI, Ori, Mon I/II, Vela, Car, Sco, Sgr I, Cyg, Cep I/II), which mostly come from Ambartsumian 1949 and colleagues. To be built into `prereg/phase0_rules.md` before any grading. Table 1 transcribed to `data/derived/markarian1951_table1.csv`; positions verified by `src/check_markarian1951_table.py` (all 50 consistent). Other columns still need a second reader. Markarian gives 1800 pc for h and χ Per.
- Read Ambartsumian 1955, "Stellar systems of positive total energy" (Observatory 75, 72; English; ADS scan). For Per OB1 he states an expansion velocity of **at least 6 km/s**, from a 180 pc diameter and an age ceiling of ~15 Myr (tidal argument). It's a lower limit, not a measurement. He also tabulates other people's measurements (Per II 11, Cep II 8, Lac 8, Sco 16 km/s) and gives Orion < 5 km/s. The reviews' "~5 km/s (1949)" is still unverified. Prereg amended (section 6) before any comparison: limits are tested as limits, and v(R) = p·R at his radius is reported alongside ũ. Per OB1 stays "seen before rules", with all candidate quantities reported.
- Found in the Pan-Armenian Digital Library (not yet downloaded): Markarian 1952 "Revised list of O-type stellar associations" (DAN Arm SSR; the actual association list); Ambartsumian & Markarian 1949 "The stellar association in the P Cygni region" (CoBAO 2); Gurzadyan 1949 "On the kinematics of stellar associations"; Mirzoyan, Ambaryan & Garibdzhanyan 1991 "Distribution and motions of OB stars toward h and χ Persei" (Byurakan's own Per OB1 kinematics; to cite).
- Downloaded and read (Pan-Armenian Digital Library, PDFs kept private in data/raw/sources/): **Markarian 1952** (DAN Arm. SSR 15, 11), the revised list of **25 O-associations** (19 certain, 6 probable), transcribed to `data/derived/markarian1952_associations.csv` and position-checked by `src/check_markarian1952_table.py` (all 25 centres inside their printed l ranges). This, plus Ambartsumian's 1949 preliminary list (DAN SSSR 68, 21; not yet found), is what Phase 0 grades. **Gurzadyan 1949** (CoBAO 4): reports Ambartsumian's 1949 estimate as **~10 km/s**, contradicting the ~5 km/s in modern reviews; recorded as disputed until the original is read. **Mirzoyan et al. 1991** (Astrofizika 34, 357): Per OB1 = two associations at 1160 and 2340 pc. Its near-group claim is pre-registered as a blind Gaia DR4 test (`prereg/phase0_mirzoyan1991_two_associations.md`) before any look. CoBAO 2 (1949, P Cyg association) downloaded but not yet read.
- New doc `docs/per_ob1_history.md`: Per OB1 distance and speed estimates 1949–2026 from primary sources, as observations, not conclusions.

## 2026-12-21 (two-associations test: details fixed before any Gaia data is looked at)
- Transcribed Mirzoyan et al. 1991 Tables 2–4 to `data/derived/mirzoyan1991_members.csv` (168 stars: 38 near, 79 + 51 far). The counts match the paper (38/130 members, 20/37 radial velocities). Arithmetic check dm = V − M_V − A_V: 166 rows agree within 0.015 mag. Two rows don't, **as printed**: Blanco 2502 (off by 0.18) and 2873 (off by 0.05). They are kept as printed, and only the paper's group assignment is used.
- Star identification: the paper's numbers are running numbers ("Seq") in Blanco et al. 1968 (VizieR II/4; =1968PUSNO..21.....B). SIMBAD and the main VizieR site (Strasbourg) were down today. II/4 is not queryable on the Harvard mirror, only as its data file. Route: Seq → II/4 B1950 position → ICRS → Gaia DR4. II/4 positions are good to about 1–2″, so the prereg's "2″ after epoch propagation" becomes: **6″ cone, nearest DR4 source with G < 12.5**. Flagged as ambiguous if a second G < 12.5 source lies within 6″. Ambiguous stars are reported and excluded from the test.
- Operational definitions for `prereg/phase0_mirzoyan1991_two_associations.md`:
  - **Mixture model:** 1-D Gaussian mixture on corrected parallax (parallax − tentative_parallax_bias). Each star's likelihood uses σ_k² + e_i², where e_i is its parallax error (deconvolution). Fit by EM. BIC = p·ln n − 2 ln L, with p = 2 for K = 1 and p = 5 for K = 2. Sample A uses RUWE < 1.4 and no parallax_over_error cut.
  - **Near component:** the component with the larger mean parallax. Its members are stars with posterior > 0.5.
  - **Co-moving:** for each axis (pmra, pmdec), intrinsic dispersion = sqrt(max(std² − mean err², 0)), converted with 4.74 × d, where d = 1/near-component mean parallax. Passes if both axes are < 10 km/s.
  - **"Spread like the field":** field = Sample B stars in the same parallax window (near mean ± 2σ_near) that are not in Sample A. If the near group's dispersion is ≥ 0.8× the field's on both axes, the near group is "like the field" → not confirmed.
  - **Sample B:** hot DR4 stars in the field box (RA 1h25m–3h00m, Dec 45°–70°, B1900, converted to ICRS), RUWE < 1.4, parallax_over_error > 5. "Hot" = DR4 GSP-Phot-type teff ≥ 15000 K (column to be confirmed in the DR4 data model), OR an O–B2 type in II/4 or Skiff's B/mk.
  - **Sample B co-moving group:** stars with 0.70 ≤ corrected parallax ≤ 1.10 mas whose proper motion is within 1.82 mas/yr (10 km/s at 1.16 kpc) of the near component's mean proper motion from Sample A. "Confirmed" needs ≥ 10 such stars AND a density in that circle ≥ 2× the density in the surrounding ring (1.82–3.64 mas/yr).
- Blanco catalogue downloaded with the lead's approval (II/4 `catalog.dat.gz`, 1.0 MB, Harvard VizieR mirror; git-ignored; reader `src/blanco1968.py`). The catalogue is ordered by B1900 RA. Checking the 168 numbers against it, **before any Gaia look**:
  - 158 agree in spectral class, with median |ΔV| = 0.00.
  - 5 numbers aren't in this edition: 2259, 2368, 2404, 2440, 2777.
  - 2 point to a clearly different object: 2745 (paper O7, V 7.06; catalogue F2 star at Dec −23°) and 1743 (paper B1V, V 10.50; catalogue G5V at Dec −46°). Seq 1746 is a B1V, V 10.50, +55° star, so 1743 is probably a misprint for 1746. It's **not substituted** in the primary test; that's a sensitivity check only.
  - 52 have only B1900 positions (~1′ precision).
- Matching rules (fixed now, before any Gaia look):
  - "Wrong object" (catalogue type not O/B, or |ΔV| > 0.5) and absent numbers are excluded from Sample A and listed.
  - Stars with B1950 positions (FK4 → ICRS): nearest DR4 source with G < 12.5 within 6″. Ambiguous if a second such source is within 6″.
  - B1900-only stars: DR4 sources with G < 12.5 within 90″; pick the one with the smallest |G − V|. Accept if that is < 0.5 mag and the runner-up's is worse by > 0.3 mag; otherwise ambiguous.
  - Ambiguous stars are excluded and listed.
  - Paper's V vs catalogue V differing by 0.1–0.5 mag (e.g. 1862: 7.77 vs 9.77 is > 0.5, so excluded as "wrong object") is flagged.
- Sample B magnitude limit (the prereg didn't fix one): G < 12.5, matching the faintest paper stars (V ≤ 11.4). One Gaia DR4 query covers the B1900 field box (+0.5° margin), G < 12.5, saved to `data/raw/`.
- **Run 1 of the two-associations test (superseded, kept in `results/superseded/`):** verdict "not confirmed". Two implementation bugs were then found. Neither is a rule change:
  1. The Gaia archive silently capped the result at 50,000 of 69,721 rows, so ~30% of the field was missing. Bright members such as HD 16429 (Blanco 2612) then had "no DR4 source". Fix: query in Dec strips, check each is below the cap, de-duplicate at strip edges.
  2. Catalogue entries with a **blank** spectral type were labelled "wrong object". The logged rule says wrong object only when a type is present and isn't O/B (or |ΔV| > 0.5). Fix: blank types no longer count.
  Run 1 already showed the paper's near-group stars at DR4 parallaxes like the far group's (weighted 0.470 vs 0.458 mas). The rerun on the complete download is the result of record.
- Rerun blocked by the Gaia archive: async jobs return HTTP 500, and sync jobs time out (408), with the archive's own "performing poorly" notice. The download code (`fetch_field`) now uses sync Dec strips with a cap check (split and refetch any strip that reaches 2,000 rows). The rerun should print a row total equal to the archive COUNT of 69,721. No result of record yet.
- Read **Ambartsumian & Markarian 1949** (CoBAO 2, 3–17; dated 30 March 1949), the P Cygni association. Notes in `docs/ambartsumian_markarian1949.md`. Key points:
  - It confirms AZh 26, 3 (1949) as the paper that introduced T- and O-associations.
  - Byurakan already had a list of "more than twenty" O-associations, 7 of them published by March 1949.
  - It joins two Cygnus groups (moduli 10.3 and 10.1) into one association at 1100 pc. This is the mirror image of the Mirzoyan 1991 Per OB1 split, and a candidate Phase 0 test.
  - It defines Trapezium-type systems and proposes "protostars".
  - **No expansion velocity** appears, so the ~5 vs ~10 km/s question stays open.
  - Its modern Cyg OB identification is to be checked against the literature before any rule is written.
- The `fetch_field` download is now resumable: finished strips are cached in git-ignored `data/raw/mirzoyan1991_strips/`, with retries spaced up to 10 min.
- **ESA archive down; provisional route (logged before any result from it).** ESA's async jobs fail (500), its sync jobs time out (408) or are rejected (503, "150 queued jobs"), and Heidelberg ARI returns 503. GAVO (dc.g-vo.org) serves `gaia.dr4lite`, the DR4 gaia_source cut down to basic columns, without `tentative_parallax_bias` or `teff`. Provisional run:
  1. Field from GAVO in 1° Dec strips (`src/fetch_gavo_field.py`), cut to the exact box of the ESA COUNT. The total must equal 69,721, and values must match the 2 ESA strips already downloaded.
  2. Bias: a constant −0.0587 mas, the median `tentative_parallax_bias` of the 26,480 ESA DR4 stars (G < 13) in the Per OB1 field. The 16–84% range is −0.0613 to −0.0559, and by G bin: 6–9: −0.0569, 9–11: −0.0570, 11–13: −0.0592. Raw parallax is also reported.
  3. Sample B "hot" uses the II/4 and Skiff legs only; the teff leg waits for ESA.
  Outputs are labelled **provisional**. The result of record is the exact pre-registered recipe on ESA data, once the archive accepts jobs.
- **Provisional result (GAVO route): not confirmed**, the same with the constant bias and with raw parallax (`results/mirzoyan1991_two_associations_provisional_gavo*.md`).
  - The GAVO download is validated: 69,721 rows, equal to the ESA COUNT, and values identical to ESA's to 1e-6 mas.
  - 132 of 168 stars matched (median separation ~1″; G − V median −0.08 far / −0.14 near); 99 in Sample A after RUWE < 1.4.
  - The paper's near group (Table 2): 22 matched; DR4 weighted parallax 0.470 mas (~2.1 kpc), the same as its far group (0.455 mas). Only 1 of 22 is closer than ~1.4 kpc (Blanco 2863).
  - BIC does prefer two components, but the second is 4 scattered stars (σ = 0.49 mas), not a group. The near-component criterion (≥ 15 stars) fails, and those stars move like the field.
  - The main component is at 0.437 mas (≈ 2.29 kpc), consistent with our Per OB1 distance (2.28 kpc).
  - Sample B finds 14 hot co-moving stars at 0.70–1.10 mas, but around a centre set by those 4 stragglers. Reported as is; it doesn't change the verdict, because Sample B is only the confirmation step.
- Pushed `prereg/phase0_rules.md`: the rules for grading all 25 Markarian 1952 associations. They were written before any Gaia data was looked at for any of them except Per I (flagged *seen before rules*). There are four grades:
  - **G1, real group:** HDBSCAN on hot DR4 stars, required to be richer than two control boxes.
  - **G2, at Markarian's distance:** dm ± 2σ.
  - **G3, expanding:** the Melnik & Dambis method, ≥ 3σ under both membership choices.
  - **G4, speed:** the A2 band waits until the 1949 figure is settled.
  Membership choices: M1 historical (published O–B2 stars), M2 Gaia-defined. "Confirmed" needs DR4 radial velocities or an independent spectroscopic study.

## 2026-12-21 (Phase 0 grading: implementation details fixed before any Gaia look at the 24 blind associations)
- The ESA archive is accepting sync jobs again, so the grading uses ESA DR4 (results of record, not provisional).
- **Hot-star download per box:**
  - (a) ESA: `teff ≥ 10000 AND G < 13` inside the box polygon. Boxes that hit the 2,000-row sync cap are split in l and refetched.
  - (b) Catalogue hot stars: Skiff B/mk (Harvard VizieR mirror) and II/4 (local), types O and B0–B9, magnitude < 13. Matched to DR4 by GAVO `gaia.dr4lite` positional upload (Skiff ≤ 3″, II/4 ≤ 6″, nearest G < 13 source). Their full ESA columns (bias, teff, RV) are then fetched by source_id.
  - The hot set is the union of (a) and (b).
- **Box geometry:** l_II = l_I + 32.31°, with l handled relative to the box centre to avoid wrap-around. The search box is padded by 2°. **Control boxes** are the same size as the padded search box, shifted in l by ±(padded width + 5°), and then moved further in 1° steps until they overlap no listed association region.
- **Expansion significance** (G3, rules section 8): "≥ 3σ" means ũ / σ(u) ≥ 3 on at least one axis, where ũ = p·a − e₁ and σ(u) = σ(p)·a. This matches comparison-rules section 3 ("after the e₁ correction"). Proper motions are raw Galactic μ_l*, μ_b, exactly as in the reproduced Per OB1 fit; the paper's method handles bulk motion with the intercept.
- **R for v(R):** half of Markarian's printed size (mean of the two numbers when given as A×B), scaled by d_Gaia/d_M.
- **Shared group:** if the chosen candidates of two listed associations share > 50% of their members (by source_id), the group is reported as shared.
- **Raw-parallax bounds:** the whole grading is rerun with bias = 0 and reported beside the main run.
- **Sensitivity check:** HDBSCAN with min_cluster_size = 20, for G1 only, reported but not used for the verdict.
- 2026-12-21 ~22:05: the ESA sync queue rejected jobs again ("Server overloaded"), while async worked. `src/phase0_grade.py` now uses async queries. Async silently caps results at 50,000 rows, so any box reaching that cap is split, and source_id lists go in chunks of 2,000. This changes only how data is fetched, not what's measured or how it's graded.
- **2026-12-21 ~23:00: the Phase 0 grading method fails its synthetic test. No real data has been graded.** `tests/test_phase0_grade.py` plants a 70-star expanding group (2.27 kpc, 40 km/s/kpc) in a random field of 400 hot stars in the Per I box. The rules in `prereg/phase0_rules.md` section 6, as written, then gave:
  - **Recovery:** in 10 fields with different random seeds, the planted group was graded *real group* 4 times, *ambiguous* 2 times and *not recovered* 4 times (in those 4 fields HDBSCAN labelled every planted star as noise).
  - **Phantom clusters:** in the control boxes, which hold random stars only, HDBSCAN found "clusters" of 28–135 stars.
  - **Contamination:** when the group was found, 29–66 field stars were mixed in, with parallaxes 0.2–0.3 mas off (more than 10× the 0.015 mas errors). They diluted the expansion fit, so the planted expansion came out *not detected*.
  - **Likely causes:** (a) each feature is scaled by the field's robust spread, so parallax (spread ~0.35 mas) is weighted far below its 0.015 mas precision; (b) HDBSCAN's defaults on uniform 5-D noise.
  - **The fit itself is fine:** on the planted stars alone it gives p_l = 33 ± 7, p_b = 56 ± 12 (true 40).
  - **Bug found by the same test:** `df.mul` returns the DataFrame's multiply method, not the column, so the script would have crashed on real data. It now uses `df["mul"]`.
  - The rules will be amended **before** any real grading: a revised group-finding step that must pass a synthetic recovery test and a false-positive test, with the amendment pushed first. The planted-group test is marked `xfail(strict=True)` until then.
- **2026-12-21 ~23:30: group-finder redesign, development notes (no real data graded).**
  - **Literature read** (via the arXiv HTML; parts read only as fetch-tool summaries are marked):
    - Quintana et al. 2025 (arXiv:2512.05854 v3), Sec. 2.1–2.2 and App. A–B: HDBSCAN on X, Y, Z [pc] plus 6·V_l, 6·V_b [pc per km/s], LSR-corrected; min_cluster_size 15, min_samples 10, leaf selection, epsilon 30; bootstrap group probability > 0.5; position dispersion < 100 pc and velocity dispersion < 4 km/s; reported false-positive rate ~0.5%; census within 1 kpc.
    - Hunt & Reffert 2021 (arXiv:2012.04267) Sec. 2.3 (verbatim): features (λ, ϕ, μ, ϖ) RobustScaled, no reweighting. Sec. 3.3, 4.2, 5.2 (summary only): min_samples 10, leaf selection better; HDBSCAN gives many false positives in dense fields; a CST significance test ≥ 3σ is needed (precision 0.47 without it).
    - Hunt & Reffert 2023 (arXiv:2303.13424) Sec. 3.1–3.3: CST > 3σ kept; members with probability < 50% dropped.
  - **Implemented:** `src/phase0_groups.py`, the Quintana recipe. The LSR correction matches astropy to 0.001 km/s.
  - **Simulator:** `src/phase0_simulate.py`, a synthetic field calibrated on the already-seen Per OB1 field. The earlier "nan" percentiles came from 626 stars without parallaxes; corrected-parallax percentiles 5/25/50/75/95 = 0.277/0.456/0.877/1.605/3.72 mas.
  - **Smoke run** (2 seeds per scenario, 10 bootstraps; `data/derived/phase0_method_dev_smoke_trials.csv`): the recipe as published **does not meet the bar at 1–4 kpc in these fields.**
    - Every null field had 1–4 accepted false groups.
    - Planted groups were recovered in about half the trials, with purity 0.5–0.65.
    - The planted expansion was detected in 1 of 6 recoveries.
  - **Diagnostics** (3 seeds): false groups often reach bootstrap probability 1.0 (the astrometric errors are too small for the bootstrap to break them). Most have velocity dispersion 5–10 km/s, but some pass the 4 km/s cut. True groups pick up ~30% field contaminants.
  - **Next, by design:**
    - (a) A null calibrated on each field itself: shuffle velocities among stars at similar distance and rerun, with a threshold from the shuffles (in the spirit of the Hunt & Reffert CST).
    - (b) Member cleaning by per-star bootstrap probability (Quintana App. B.1) and kinematic clipping.
    - (c) **Freeze the design, then run the final validation on fresh random seeds not used in development**, with the pass marks fixed beforehand: ≥ 90% recovery for N ≥ 40 at ≤ 2.5 kpc; ≤ 5% of null fields with any accepted group.
    - (d) Amend `prereg/phase0_rules.md` and push before any real grading.
  - The seeds used in development so far (0–1, 1000–1001, …, 8000–8001; 77–79) are excluded from the final validation.
- **2026-12-21 ~23:00 (misdated 2026-12-22 ~00:30 in the first push; corrected): group finder v3, development results** (development seeds 100–109 per scenario; `src/phase0_dev_scan.py`, `data/derived/phase0_method_dev_v3_candidates.csv`; no real data graded).
  - **Changes, in the order tried, kept or dropped:**
    1. Co-moving excess test (ours, in the spirit of the Hunt & Reffert CST): stars in the candidate's sky and distance window whose velocity lies within r_v of the centre, compared with the number expected if they moved like field stars at the same distance (±20%). **Kept.**
    2. Window sized from the candidate's own dispersions: **dropped.** Field stars inflate the dispersions, so contamination feeds itself (traced on seed 3100: the window grew from 329 to 938 stars).
    3. Seeding from HDBSCAN per-star probability ≥ 0.5: **dropped**; every star in the blobs scored ≥ 0.5.
    4. Quintana's cluster_selection_epsilon = 30 vs 0: **no effect** on these fields. Kept at 30 as published. I briefly blamed epsilon before testing it; that was wrong and is corrected here.
    5. Matched filter over fixed scales σ_pos ∈ {15, 25, 40, 60} pc × σ_v ∈ {1.5, 2.5, 4} km/s, re-centring twice: **kept.**
    6. Significance first as (N − E)/√E: **wrong for small counts** (false S up to 16). Replaced by the exact Poisson tail converted to a one-sided Gaussian σ, with N ≥ 15 members. **Kept.**
  - **Result at S_min = 6** (90 development fields):
    - Fields with any false group: 3/90 (3%).
    - Recovery per 10: N = 100 at 2.3 kpc: 10 (not expanding), 10 (expanding), 9 (200/deg²). N = 40: 8 at 2.3 kpc, 6 at 3.5 kpc, 3 at 1.0 kpc. N = 25 at 2.3 kpc: 1.
    - Median purity 0.71–0.97, completeness 0.68–0.80.
  - **Against the pass marks fixed beforehand** (≥ 90% recovery for N ≥ 40 at ≤ 2.5 kpc; ≤ 5% false fields): the false-group rate **passes** and N = 100 **passes**. N = 40 at 2.3 kpc (80%) and at 1.0 kpc (30%) **fail**. The pass marks are not being changed.
  - **Not yet done:** the expansion-fit check on recovered groups (p = 30 vs p = 0), the final validation on fresh seeds, and the rules amendment. **Open question for the lead:** either more development for 40-star groups, or freeze and state a detection limit (groups below ~100 hot G < 13 members can't be graded "not real", only "below detection limit").
- **2026-12-21 23:11: group finder FROZEN** (first pushed as 2026-12-22; date corrected from the commit clock) (lead's decision: freeze and state a detection limit rather than develop further).
  - Frozen code: `src/phase0_groups.py` `find_groups_v3`, SHA-256 `2d13321891210d7bcb08d8c22fe2f464b9f6a8b713864e542fbde2396e326dfa`, with **S_min = 6.0**.
  - Final validation (`src/phase0_validate.py`) uses **fresh seeds 500000–599999**, never used in development, and runs once.
  - **Grid:** N ∈ {25, 40, 60, 100, 150} hot members × distance ∈ {1.0, 1.6, 2.3, 3.0, 3.5} kpc, expansion p = 30 km/s/kpc, field 100/deg², 20 fields per cell. Controls: 50 null fields at 100/deg², 50 at 200/deg², and 20 fields of N = 100 at 2.3 kpc with p = 0 (false-expansion check).
  - **Reported:**
    - recovery (purity ≥ 0.5 and completeness ≥ 0.5) per cell;
    - fraction of fields with any accepted false group;
    - purity, completeness and recovered distance;
    - the expansion verdict on recovered groups (fit of `src/expansion.py`; ≥ 3σ on at least one axis, per the rules), with the bias of p.
  - **Pass marks** (unchanged from before development): ≤ 5% fields with a false group; ≥ 90% recovery for N ≥ 40 at ≤ 2.5 kpc. Each cell is reported as pass or fail. The **detection limit** for the rules amendment is set from this map: cells with recovery ≥ 90% define where "not recovered" may be read as evidence against a group. Elsewhere the verdict is "below detection limit".
- **2026-12-21 ~23:40: final validation of the frozen group finder, run once** (`results/phase0_method_validation.md` and `.png`, trials in `data/derived/phase0_validation_trials.csv`).
  - **Freeze gap closed:** the synthetic-sky generator `src/phase0_simulate.py` was not fingerprinted at the freeze. Its SHA-256 at this run is `d19a336076ed1dffaab22c229f2b990d1ce854b3c03cad03aa6e00a89c068b38`; it has not been edited since the development runs.
  - **Group finding, against the pass marks set before development:**
    - False groups: 1.9% of all 620 fields; 0% of the 100 null fields. **Pass** overall. One cell, N = 60 at 1.0 kpc, had 25% (5 of 20 fields), above the 5% mark, so that cell **fails**.
    - Recovery for N ≥ 40 at ≤ 2.5 kpc: **FAIL** at N = 40 at 1.0 kpc (25%), N = 40 at 2.3 kpc (70%) and N = 60 at 1.0 kpc (60%). It reaches ≥ 90% from N ≥ 60 at 1.6–3.5 kpc and N ≥ 100 everywhere.
    - Recovered groups: purity 0.89–0.97, completeness 0.72–0.74, distance within 0.1–0.4%.
  - **New problem: the expansion measurement on these members is biased low and has low power.**
    - Planted p = 30 km/s/kpc came out at a median 13–20. Expansion was detected (≥ 3σ) in only 24–32% of recovered groups with N ≥ 100, and 0–10% for smaller groups.
    - The fit errors (~9.6 km/s/kpc for N ≥ 100) equal the ideal value for perfectly known members, so the low power is mostly intrinsic to the synthetic groups (25 pc, 2.5 km/s, p·σ_x = 0.75 km/s). The **bias is caused by the method**: the velocity window (2 × σ_v at the best scale) trims the stars whose motion carries the expansion signal.
    - False expansion: 0/20 for p = 0, so the method doesn't invent expansion.
  - **Consequence:** the frozen group finder is fit for G1 (is there a group, where, at what distance), within the detection-limit map. It is **not** fit to supply members for G3/G4 as they stand. A separate expansion-membership step is needed (for example a spatial + distance window with a wider velocity cut and a modelled field background). It will be developed and validated on its own fresh seeds, and pre-registered before any real data is used. M1 (historical members) is unaffected.
- **2026-12-21 (after midnight UTC; local evening): expansion step, development check and freeze** (no real data used).
  - **Development check** (`src/phase0_dev_expansion.py`, seeds 200–229, 30 fields of N = 100 at 2.3 kpc, p = 30 or 0; `data/derived/phase0_dev_expansion.csv`).
    - Per-field difference from a fit to the **true** planted members:
      - finder velocity-window members: −4.5 ± 1.4 km/s/kpc;
      - sky + distance window with no velocity cut: −9.2 ± 3.0;
      - mixture model (`src/phase0_expansion_mix.py`; Hogg, Bovy & Lang 2010, arXiv:1008.4686 Sec. 3): **−0.8 ± 1.8**.
    - With p = 0, the mixture gives ~0.
    - **Correction:** the earlier statement that the window bias was "about half" overstated it. In this matched comparison it is about −4.5 of 30. Part of the low medians in the final validation was sampling noise in small synthetic groups.
  - **FROZEN:** `src/phase0_expansion_mix.py`, SHA-256 `95d50ff11618b772241d6a9c0e937ca044538de5a4c5943591bb70ad18d5ce13`, with R_WIN_K = 3. Applied to the frozen finder's accepted groups (finder SHA `2d1332…6dfa`, simulator SHA `d19a33…8b38`), using the window scale σ_pos from the finder's best scale.
  - **Validation** (`src/phase0_validate_expansion.py`), run once on **fresh seeds 600000–699999**:
    - grid N ∈ {60, 100, 150} × d ∈ {1.6, 2.3, 3.5} kpc, p = 30, 20 fields per cell;
    - p = 0 controls at N ∈ {60, 100, 150} and d = 2.3 kpc, 20 each.
  - **Reported:** the bias of p (against 30, and against a fit to the true members in the same field), the coverage of the 1σ errors, the detection rate (≥ 3σ), and the false-expansion rate.
  - **Pass marks, fixed now:**
    - false expansion at p = 0 ≤ 5%;
    - |median bias against true-member fits| < 1/3 of the median σ(p);
    - 1σ coverage between 55% and 80% (nominal 68%).
    - The detection rate is reported as power, with no pass mark, because it depends on group size and expansion, which nature sets.
- **2026-12-21 ~23:30 local: expansion-step validation, run once** (`results/phase0_expansion_validation.md`, `data/derived/phase0_validation_expansion_trials.csv`).
  - **Passes:**
    - Bias against true-member fits: +0.10 km/s/kpc (mark < σ/3 = 3.0).
    - Bias against the true p: −1.2 (p = 30), +1.5 (p = 0).
    - Groups found: 237/240.
    - Power at p = 30 (reported, no mark): 85–95% for N ≥ 100, 47–80% for N = 60. The window method gave 24–32%.
  - **Fails:**
    - **False expansion 8.3%** (5/60; mark ≤ 5%).
    - **1σ coverage 50%** (mark 55–80%). The pull scatter is 1.58 (robust), not 1.0, so the quoted σ(p) are too small by ~1.6×.
    - Likely cause: the least-squares covariance treats the EM membership weights and s as known. It ignores their uncertainty and the field-model uncertainty. The underestimated errors also explain the false-expansion excess (a quoted 3σ is really ~1.9σ, on either of two axes).
  - **Not used:** this version will not be used for real grading.
  - **Planned fix (v2):** bootstrap errors (resample stars in the window with replacement and refit the whole mixture; σ = robust spread of the bootstrap p). This is the standard remedy when analytic errors ignore fitted nuisance terms. It will be frozen and validated on **fresh seeds 700000–799999**, with the same pass marks unchanged.
- **2026-12-21 late evening local: expansion step v2 (bootstrap errors) FROZEN.**
  - `src/phase0_expansion_mix.py` `fit_mixture_boot`, SHA-256 `3dac2617e0a784ec88da1d30aab37e556cde5a822f5136148f76afd73118d612`, N_BOOT = 200. The v1 functions are unchanged inside the file, which is why the file hash changed.
  - **Development sanity check** (seeds 230–232, p = 0, N = 100, 2.3 kpc): bootstrap σ(p) is 1.0–1.7× the least-squares σ. Seed 232 gave p_l = −42 ± 9.5, a likely EM mode failure; noted, not tuned away.
  - **Validation:** `src/phase0_validate_expansion.py` with the v2 fit, run once on **fresh seeds 700000–799999**, same grid and **same pass marks** as v1.
- **Expansion v2 validation, run once** (fresh seeds 700000+; `results/phase0_expansion_validation_v2.md`, `data/derived/phase0_validation_expansion_v2_trials.csv`): **all three pass marks met.**
  - False expansion at p = 0: 0/60 (mark ≤ 5%).
  - Bias against true-member fits: −0.95 km/s/kpc (mark < σ/3 = 4.7).
  - 1σ coverage: 70% (mark 55–80%).
  - Bias against the true p: −2.2 (p = 30), +0.5 (p = 0).
  - **Power is lower than v1**, because the errors are now honest (median σ(p) 14.1, against v1's 9.1). Expansion was detected (≥ 3σ) in 25–75% of N = 100–150 groups and 11–26% of N = 60 groups, for these deliberately small, slow synthetic groups (p·σ_x = 0.75 km/s).
  - The seed-232-type outlier (a likely EM mode failure) did not produce a false expansion here (0/60). It stays on the list as a known risk to inspect in real fits.
  - **Status:** the group finder v3 (G1, with the detection-limit map) and expansion v2 (G3/G4 on Gaia-defined members) are validated. **Next:** write the amendment to `prereg/phase0_rules.md` that uses them, and push it before any real grading.
- **2026-12-22 morning: rules Amendment 1 written and pushed before any real grading** (`prereg/phase0_rules.md` section 13; lead approved going ahead).
  - The grading rules now use the validated methods: group finder v3 for G1, and the expansion mixture v2 (bootstrap errors) for M2 in G3/G4. Both are pinned by SHA-256.
  - The input cut is now parallax_over_error > 10, as in the validation (it was > 5).
  - The detection limit comes from the validation map: N_lim = 100 hot stars at 1.0–1.6 kpc and 60 at 1.6–3.5 kpc, with no limit stated outside that range. A non-detection is worded "no compact group with ≥ N_lim members", never "not real".
  - Two conservative additions that can only downgrade a verdict, and that were not part of the validation: the control-box check (a region whose two control boxes both hold accepted groups becomes *ambiguous*), and the M2 stability flag.
  - **Correction to an earlier summary:** the finder validation failed the ≤ 5% false-group mark in **two** cells, N = 60 at 1.0 kpc (25%) and N = 100 at 3.0 kpc (10%), not one. Both are written into the rules, together with how extra groups are treated.
  - Before grading: rewire `src/phase0_grade.py`, pass an exact-reproduction regression test on validation fields, then run Per I first (expected in advance: a real group at about 2.2–2.3 kpc). If the Per I check fails, stop and report.
- **2026-12-22 morning: grading pipeline rewired to Amendment 1; the regression gate passed** (`src/phase0_grade.py`, `tests/test_phase0_grade.py`; no real data used).
  - The retired HDBSCAN step is deleted from the grading path. `grade_one` now uses only `find_groups_v3` (S_min 6) and `fit_mixture_boot` (bootstrap seed 20261222), and `main` refuses to grade if any of the three frozen files' SHA-256 differs.
  - **Bug fixed (it predates the amendment, and no real data had passed through it):** M1 is meant to use published **O–B2** stars (rules section 5), but the code used every catalogue hot star (O–B9), because the spectral type was dropped during the catalogue match. The type is now kept, and M1 uses `cat_ob2`. The pattern counts B0.5 and B1.5 as in, B2.5 and B3 as out. A combined type such as "B2/3" counts as B2, i.e. in.
  - **Implementation choices where the rules left a detail open (stated here before any use):**
    - The detection-limit distance for a non-detection is Markarian's d_M, the only distance there is without a group. N_lim at d_M is reported.
    - The field density uses the exact spherical area of the search box.
    - The stability check uses `expansion.ols` slopes of the members' LSR tangential velocities, about the finder's centre. That is the same frame and centre as the mixture fit, and the same comparison the validation used for its "true-member" fits.
    - M1 keeps the section 8 centre (the M2 median l, b).
  - **Regression gate (rules section 13.7 step 2):**
    - Finder, validation seeds 500340, 500202 and 500500 (a recovered group, a field with a false group, a null field): same recovered flag, false-group count, S and member count, to 1e-12.
    - Expansion, seeds 700140, 700200 and 700040: same p_l, p_b, σ(p), n_eff, s and significance, to 1e-12.
    - End to end through `grade_one` with a Gaia-like frame (the proper motions go to ICRS and back): the same M2 values to 1e-6, G1 *real group*, d_G within 2% of 2.3 kpc, G2 *consistent*.
    - Null target fields: never *expanding*.
    - Suite: 21 passed. The old `xfail` test is removed with the method it documented.
  - **Next:** the Per I check on real ESA data (section 13.7 step 3), once ESA works.
- **2026-12-22 10:07–11:20: ESA check.** One small **async** test query worked: 729 rows, as expected, in 17 s. ESA's notice said the archive web interface was "performing poorly". The Mirzoyan 1991 rerun of record then **failed**: its first uncached field strip (Dec 45.323–45.541) gave a 408 "Job timeout/aborted" on all 10 gentle **sync** attempts over about 70 minutes, and the script stopped as designed. No result was produced; `results/mirzoyan1991_two_associations.md` still doesn't exist, and the provisional GAVO result stands, labelled provisional. Not retried. The likely cause is that ESA's sync queue is still timing out while async works. A possible fix is to send the same strip queries async (the strips are ≤ 2,000 rows, far below the 50,000 async cap). It needs the lead's go-ahead and will be logged before use.
- **2026-12-22, before the second ESA attempt: the Mirzoyan field download switches from sync to async** (lead approved). Same SQL, same Dec strips, same splitting rule (a strip that reaches 2,000 rows is halved), same analysis. Only the job type changes. Attempts per strip drop from 10 to 3, to go easier on ESA. The check is unchanged: 69,721 rows in total.
- **2026-12-22 ~11:30–11:39: second ESA attempt (async) failed.** The same strip (Dec 45.323–45.541) returned "Error 500" on all 3 async attempts, and the script stopped. No strips were added (still 2 cached from 21 Dec) and no result was produced. **Correction:** the entry above guessed that only the sync queue was failing; that was wrong, since async fails on this query too. The small test query that worked used a cone search (CONTAINS/CIRCLE), while the strips use RA/Dec ranges. Whether the query form matters or the archive is just unstable is **not tested**. The provisional GAVO result stands, still provisional. The next check should use one real strip as its test, because the small count query didn't predict whether the download would work.
- **2026-12-23 10:07–10:10: third ESA check; the archive still fails on real downloads.** Two async requests, one attempt each, for the same strip (Dec 45.3233–45.5411, RA 21.2793–48.8584, G < 12.5; 680 rows in the GAVO copy):
  - as RA/Dec ranges (the script's own query): "Error 500" after 66 s;
  - as an area search (CONTAINS/POLYGON following the strip, padded 0.02° in Dec): "Error 500" after 81 s.
  - **Reading:** changing the query form did not help, so the range conditions are probably not the (only) problem. With one try each this isn't proof. ESA's notice still says the archive is "performing poorly and recovery investigations are ongoing".
  - The full download was not started, the download code is unchanged, and no result was produced. The Mirzoyan 1991 verdict (*not confirmed*) stays **provisional** (GAVO).
  - **Next:** the ESA rerun of record when the archive recovers, then the Per I check (rules section 13.7 step 3).
- **2026-12-23: missing RUWE values in DR4: post hoc check of the two-association test** (`src/mirzoyan_ruwe_sensitivity.py`, `results/mirzoyan1991_ruwe_sensitivity_provisional_gavo.md`; provisional GAVO data).
  - **Found while preparing a write-up:** DR4 has no RUWE for some stars, and "RUWE < 1.4" silently drops them. In the field, 13,427 of 69,721 stars (19%) have none. The 2 ESA strips on hand show the same (243 of 1,282; no mismatch with GAVO on the 1,280 shared stars), so it comes from DR4 itself, not from the mirror. The reason isn't known: the DR4 validation paper (arXiv:2612.02792), in the parts read, doesn't explain it.
  - **It matters here:** 18 matched stars were dropped this way. Four are in the 1991 near group, and all four have parallaxes above 0.70 mas (0.72–1.79). The cut removed evidence in favour of the 1991 claim.
  - **The verdict doesn't change.** The larger-parallax component has 4 stars as run, 9 with missing RUWE kept and 10 with no RUWE cut; 15 are needed. The pre-registered result stays the primary one, and this check is reported beside it.
  - **Wording corrected:** `docs/per_ob1_history.md` said "one group". It now says most near stars are at the main distance and a few are foreground.
  - **Open, must be settled BEFORE any Phase 0 grading:** `prereg/phase0_rules.md` also uses RUWE < 1.4, so it would drop stars with no RUWE. How to treat them needs an amendment, pushed first. If they are let in, the validated input conditions change, and that has to be checked.
  - Sources read: Hovhannessian, Tovmassian & Epremian 1995 (Astrofizika 38, 528), which repeats the two-association picture; de Burgos et al. 2020 (arXiv:2008.13299), abstract to Sec. 2 only.
- **2026-12-23: why RUWE is missing, and a rule for it** (`prereg/phase0_rules.md` section 14, Amendment 2).
  - **Explained by the Gaia documentation** (DR4 data model, `gaia_source`, `ruwe`): the value is left empty for two-parameter solutions and for astrometry from the source-environment, crowded-field or binary-star pipelines. This replaces "the reason isn't known" in the entry above. In the Per I field, 2,871 of the 3,497 stars with no RUWE have binary-type `astrometric_params` codes. The other 626 have code 31 and no parallax bias. They may be source-environment solutions, but that isn't checked.
  - **Rule:** an empty RUWE no longer rejects a star that has full astrometry and a parallax bias. The old cut is always reported beside it.
  - **Code fault found:** `phase0_grade.py` turned a missing parallax bias into zero. No real association had been graded with it. Such stars are now left out.
  - **Known DR4 issue** (ESA DR4 known-issues page, read 2026-12-23): about 3.5 million binary sources have no parallax or proper motion in `gaia_source`. They are counted, not recovered.
  - The check on synthetic skies and its pass marks are in section 14.4, pushed before it runs.
- **2026-12-23: result of the empty-RUWE check: one mark failed, so the old cut stays** (`results/phase0_validation_ruwe.md`; rules section 14.5).
  - The new rule recovered 87% of N = 60 groups at 2.3 kpc; the mark was 90%. The same skies without the extra errors gave 94%. The other six marks passed (the 3.5 kpc cell exactly at 90%).
  - With 100 fields per cell the uncertainty is about ±3 points, so 87% isn't clearly below 90%. The mark is applied as written, with no rerun and no change to it.
  - **Limits of the check:** it made the errors about twice as bad as seen, on purpose. It also compared skies with equal numbers of stars, so it doesn't count what the old cut loses by dropping about one hot star in six. It therefore doesn't show that the old cut finds more real groups. That is why both versions are reported for every association.
  - Extra false groups beside a real group rose from 1–6% to 3–12% of fields. This is another reason not to make the new rule the main one.
  - **Reporting fault:** the script ran all 700 paired fields and saved them, then crashed writing the table (a column called `expanding` clashed with a pandas method). Only the reporting was fixed. The table comes from the saved trials (SHA-256 `b4ee801b…`) and nothing was rerun.
  - The Mirzoyan 1991 test isn't affected: its pre-registered RUWE < 1.4 result stays the main one. Of its 18 matched stars with no RUWE, 15 have binary-type solutions, including all four near-group stars (Blanco 1904, 2033, 2233, 2520: orbital, code 2079).
- **2026-12-23: literature check for the 1991 two-association question.**
  - **de Burgos et al. 2020** (arXiv:2008.13299): text read from the sample selection through Sec. 5.2.1. With Gaia DR2 they found "no clear subgrouping in terms of parallax" among 88 massive stars, except perhaps h and χ Persei being slightly nearer. The 1991 claim isn't in their reference list. Their sample is mostly supergiants, not the 1991 star list.
  - **Mirzoyan et al. 1991 in English:** Astrophysics 34, 189 (doi:10.1007/BF01004788). Crossref and OpenCitations list no paper citing it. Those lists are incomplete (Hovhannessian et al. 1995 does cite the work), so this isn't proof that nobody did. ADS, the main astronomy database, asked for a human check and hasn't been searched.
  - **No earlier Gaia test of the claim was found** in web, arXiv, OpenAlex and Crossref searches. Shull & Danforth 2019 (arXiv:1907.13148) measured only 9 O stars in Per OB1, for its distance.
  - **Cam OB1** is a known association at about 1 kpc that partly overlaps this field (arXiv:0803.2461, 1308.6162, 2508.09393; abstracts, plus passages of the last). With no RUWE cut, the six 1991 near stars above 0.70 mas lie at 0.56–1.4 kpc with different proper motions, so they don't look like one group. Whether the 14 independent hot stars at 0.70–1.10 mas belong to Cam OB1 hasn't been tested.
- **2026-12-23: ADS search for earlier tests of the 1991 claim** (through scixplorer.org, where ADS now redirects; the lead passed its human check).
  - The Russian edition (Astrofizika 34, 357) has 3 citing papers, from 1995 and 1998, all in the journal Astrophysics: Hovhannessian et al. 1995, Mirzoyan et al. 1995, Vardanyan 1998. The English edition has none. So the claim has no citing paper after 1998 in ADS.
  - 74 papers since 2016 mention Per OB1 in their full text. None of them also contains Mirzoyan, Garibdzhanyan or Garibjanian. Four contain "two associations" or a similar phrase (Wright 2020; Melnik & Dambis 2017, 2020; Ward & Kruijssen 2018). In the arXiv versions of the four, no passage found describes Per OB1 as two associations.
  - Newest related work, abstracts only: de Burgos et al. 2026 (IAU Symp. 402, 56) and Marco et al. 2026 (arXiv:2611.01160). Neither abstract mentions a second association.
  - **Conclusion:** no earlier Gaia test of the claim was found. ADS full text doesn't cover every journal, so this is "none found", not "none exists".
- **2026-12-24: Cam OB1 side test** (rules and code pushed first, commit `585303e`; run once; provisional GAVO data).
  - **Verdict under the rules: not consistent with Cam OB1 as a group.** Only 3 of the 14 stars lie within 5 deg of subgroup 1A's centre (7 needed).
  - **The motion check has no discriminating power.** All 14 match Cam OB1's motion, but so do 14 of 16 control stars (88%), because the published Cam OB1 members have such a wide scatter. The verdict rests on position alone.
  - It doesn't rule out Cam OB1 for the 3 stars that match both checks. None of the 14 is in the 1991 list. The 1991 verdict is unchanged.
  - Rotation speed +-10 km/s: 13-14 targets and 88% of control still match, so the outcome is the same.
  - The motion mark was changed from 11 to 8 of 14 before the run, as the rules file explains. It made no difference: 14 matched, and position decided the verdict.
  - **Seen afterwards, not a result:** 5 of the 14 sit close together near l = 130-132, b = +1.4 to +2.6, at 1.05-1.07 mas. This was noticed by eye, so it needs its own rules and a check against known clusters before anything is claimed.
- **2026-12-24: planted-group check of the 1991 test** (rules and code pushed first, commit `b245ea6`; run once, 1,600 samples; provisional GAVO data).
  - **Mark 1 FAILED:** the main case (22 true near stars, depth 50 pc, 4 km/s) was found in 62.0% of samples; 90% was needed. With the published 250 pc spread it was 20.5%. Mark 2 passed: 0 of 200 false alarms.
  - **Cause:** the "like field stars" criterion failed in 76 of the 76 misses in the main case. Field hot stars at that distance move almost as uniformly as a real association, so the criterion rejects real groups.
  - **Consequence, as fixed in advance:** the formal "not confirmed" can't be used as evidence against the 1991 claim. The original criteria and verdict stay as they were. The draft has been changed to say this.
  - **Direct count:** 1 of the 22 listed near stars is above 0.70 mas. If the 1991 distance and spread were right, 15-22 would be in 200 simulated samples. This is now the main evidence that most listed near stars aren't near. It was chosen after the real count was known, and it covers only the 22 stars that passed the cuts.
  - The star-count criterion (at least 15) was met in every sample with 15 or more true near stars. The real data gave 4. Noted after the fact, so not a verdict.
  - **Lesson:** run a planted-group check before every future test. The Phase 0 grading code already had one.
- **2026-12-26 12:53: fourth ESA check; the archive still fails on real downloads.** One async request through astroquery, one attempt, for the same strip as before (Dec 45.3233-45.5411): "Error 500" after 66 s. ESA's notice still says "performing poorly and recovery investigations are ongoing". Not retried.
  - Nothing official was run: no Mirzoyan rerun and no grading. All Gaia results from the mirror stay **provisional**.
  - **Limit:** every failed download since 22 Dec was for this one strip, so a fault specific to it isn't ruled out. The next check (planned for 29 Dec) uses the next strip (Dec 45.5411-45.7589), still one request.
  - **Local fault, fixed first:** the project's Python was in a temporary folder and the operating system deleted part of it, so the check couldn't start at its planned time. The same version (3.12.16) was reinstalled inside the project. All 23 tests pass, the frozen files match their SHA-256 values, and the provisional 1991 result is reproduced.
