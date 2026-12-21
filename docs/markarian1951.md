# Markarian (1951): what the original paper contains

**Source:** B. E. Markarian, "On the classification of open (galactic) star clusters. II. Preliminary list of
O-type open star clusters", *Communications of the Byurakan Observatory* 9, 3–40 (Yerevan, 1951), in Russian with an
Armenian summary. ADS bibcode `1951CoBAO...9....3M`. Scan: Pan-Armenian Digital Library,
https://arar.sci.am/dlibra/publication/168092/edition/152682 (read 2026-12-21; the PDF isn't redistributed here).

## What the list is (important for Phase 0)

The 1951 list is **not a list of associations**. It's a list of **50 "O-type clusters"**: compact groups whose
brightest stars are O–B0. Markarian argues these are the **nuclei** of O-associations. In his words (translated):
O-clusters are dense formations within the sparse stellar field of the associations, and were therefore called their
nuclei (§2, p. 8). He reports that 30 of the 43 objects with known spectra lie in already-known O-associations, and
proposes that an O-cluster is the first sign that an O-association exists in a region (§2, p. 10).

So Phase 0 has two distinct Byurakan lists to grade:
1. **The 50 nuclei** (Table 1, transcribed in `data/derived/markarian1951_table1.csv`): are they real, young,
   co-moving groups?
2. **The associations they're assigned to** in the notes (§3): Perseus (h and χ Per), Cassiopeia I, II and VI, Orion,
   Monoceros I and II, Vela, Carina, Scorpius, Sagittarius I, Cygnus, Cepheus I and II. These largely come from
   Ambartsumian (1949) and colleagues (refs 3–6, 10, 21, 24, 25), not from Markarian 1951 itself.

Per the paper (p. 4), five objects (Nos. 6, 18, 34, 38, 50) appear in no existing cluster catalogue of the time
(No. 34 is the cluster in the Trifid nebula, NGC 6514, which the note says other cluster researchers didn't list),
and three (Nos. 1, 12, 13) appear only in Collinder's catalogue. Modern identifications of Nos. 6, 18, 38 and 50 are
still to be looked up.

## Table 1 columns

No.; name; RA, Dec (equinox 1900); galactic l, b in the **old pre-1958 system** (l_I ≈ l_II − 32.3°); angular diameter
(arcmin); probable number of members; distance in pc (in parentheses in the original = rough); subtype (я nucleus/
multiple system, ц chain, р split, N nebula; [O+B] = O-cluster superposed on a B-cluster); counts of O, B0, P Cyg and
Wolf–Rayet stars.

## Transcription quality

- Transcribed by hand from the scan. Positions checked by `src/check_markarian1951_table.py`: all 50 rows agree
  with the printed old-system galactic coordinates (max |Δl| = 0.7°), so no RA/Dec/l typos.
- Not independently checked: diameters, member counts, distances, star counts. A second reader should check these
  against the scan before they're used.
- No. 38: printed distance 100 pc, but the note places it in Sgr I (about 1000 pc). Recorded as printed and flagged.

## Notes relevant to Per OB1

- Markarian gives 1800 pc for both h and χ Per and calls them the double nucleus of the rich Perseus association,
  citing Ambartsumian, AZh 26, No. 1 (1949), which is the 1949 "Stellar Associations" paper (ref 3).
- For comparison: Melnik & Dambis (2020) used 1.83 kpc; our Gaia DR4 estimate is 2.28 ± 0.03 kpc
  (`results/per_ob1_distance.md`, `new-unconfirmed`).

## References that point to Ambartsumian's original claims

Ref 3: Ambartsumian, AZh 26, No. 1, 1949. Ref 4: Ambartsumian & Markarian, Communications BAO II, 1949.
Ref 21: Ambartsumian, Doklady AN SSSR 68, 1, 1949. Ref 24: Ambartsumian, Doklady AN Arm. SSR 10, 149, 1949.
Ref 25: Ambartsumian, AZh 28, 4, 1951. Refs 4 and 24 may be in the same Armenian library; the 5 km/s figure is still
to be found.
