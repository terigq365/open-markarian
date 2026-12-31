# Phase 0B real-sky test: plan (written and published 30 December 2026, before any star in these fields is looked at)

**Question:** on the real sky, does the frozen finder recover associations that others have already published? If not, it isn't used on Markarian's list.

1. **Answer list:** Quintana et al. 2025 (arXiv:2512.05854 v3): 56 associations within 1 kpc from Gaia DR3 stars hotter than 10,000 K, our own
   definition. Their related clusters give the positions (Hunt & Reffert 2023).
2. **Fields, by rule:** published member count of 40 or more (what the finder is validated for); median related-cluster distance 300-1000 pc;
   related clusters spread over at most 12 deg in longitude; box centred on them, half-width 100 pc at that distance or 5 deg, whichever
   is larger; the box overlaps none of the 75 boxes already read for Phase 0.
3. **Found:** an accepted group matches at least one related cluster under the three conditions of phase0b_identity_rule.md, section 3.
4. **Pass mark:** at least half of the fields found. This is the promise already made in draft 1 ("if the method misses most of them, it isn't used").
   The expected rate is higher, because made-up 40-star groups were found in 97-99%, but real associations are looser.
5. Reported for every field: found or not, stars, groups accepted, groups that match no related cluster and no other catalogue cluster.
6. Run once. The finder isn't changed afterwards. If it fails, that is reported, and a new version would need new fields.
7. **Limits:** the answer list comes from Gaia too (DR3, overlapping stars), so agreement shows that two methods agree, not independent proof. Associations above
   1 kpc aren't tested here. Fields were chosen from published tables; none was opened.

## Change 1, 30 December 2026, before any star is looked at

Rule 2 as first written left **no field at all** (32 too few members, 18 overlap Phase 0 sky, 5 too spread, 1 wrong distance). The overlap condition
becomes: **the centre of the association lies outside all 75 Phase 0 boxes.** Edges may overlap. Reason: the frozen finder has never been run on
any real star, so no part of the sky was used to tune it; only the old finder saw those stars. Fields that overlap are marked. Nothing else changes.

## Change 2, 30 December 2026, before any star is looked at

- **Markarian's sky is hidden.** Stars inside his 25 padded regions are removed before the finder runs, so this test can't reveal a result for his list.
- **Second set.** Five fields are few, so associations with 25-39 published members are added under the same rule (8 more). They have **no pass mark**,
  because the finder finds only about 59% of made-up groups of 25. The pass mark stays on the main set of 5: at least 3 found.
- Main: Vela OB2, Car OB3b, Sge OB1, Sct OB4, Cam OB1. Second: Ori OB1a, Her OB1b, Tr. 10b, Sco OB3, Aql OB2, Sco OB6, Sgr OB2b, Cep OB7.
- With 5 fields, a pass is weak evidence. It is stated as "3 (or 4, or 5) of 5", never as a percentage alone.
- Input stars: exactly as Phase 0 (hot stars from Gaia plus the Skiff and Blanco catalogues). Shuffle seed 20261231.
- Script: phase0b_realsky.py. Self-test passed on 8 made-up skies.

Fingerprints at publication:

    ae090d57f1a1dabb5d1f3cfadbba404983e44525143d3c0ecc79d0bf4c5c780b  phase0b/phase0b_finder.py
    607b4466e84e47c55f2ba83183da31fa23e7389588214305f7025631b6e158fd  phase0b/phase0b_realsky.py
    ada4ae349246b59e334cd2bf222a8456711298ae36b53eeb497fc684d0d1c5b6  phase0b/phase0b_realsky_fields.csv
    363112ebe49e8d81e247f7dd4dded0fec2bcc1adba4986e40611d94c2873e72a  phase0b/phase0b_q25_positions.csv
