# Phase 0 reproduction target: Per OB1 (Melnik & Dambis 2020)

Written and pushed **before** any fitting. Source: Melnik A. M. & Dambis A. K. 2020,
MNRAS 493, 2339, arXiv:2002.05044. All values below are copied from the paper's LaTeX
source (Tables 2 and 3, Sections 2, 3.3 and 3.5) and its online Table 1.

## What they measured, and how

**Members.** OB stars of Per OB1 from Blaha & Humphreys 1989 (AJ 98, 1598), cross-matched
to Gaia DR2 with a 3″ radius and |G_BH − G| < 3 mag. Their online Table 1 lists 163 Per OB1
members, 160 with DR2 proper motions. We use that table directly:
`data/derived/per_ob1_members_melnik_dambis2020.csv`.

**Cuts.** Stars with RUWE > 1.4 are excluded (10 in Per OB1). Stars with |V_l'| or
|V_b'| > 50 km/s relative to the group are excluded as likely runaways or binaries. Their
fit uses N = 149 stars.

**Association constants (their Table 2):**

| quantity | value |
|---|---|
| centre l₀, b₀ | 134.70°, −3.14° |
| distance r (same for all members, the short distance scale r = 0.8 r_BH) | 1.83 kpc |
| median line-of-sight velocity V_r | −43.2 km/s (80 stars, Barbier-Brossat & Figon 2000) |
| specific radius a | 0.064 kpc |

**Method 1, the linear expansion fit (their Eqs. for p_l, p_b):**
v_l = v_l0 + p_l · r · sin(l − l₀),  v_b = v_b0 + p_b · r · sin(b − b₀),
with v = 4.74 · r · μ (proper motions in Galactic l and b). Then u = p · a, the spurious
expansion from the group's line-of-sight motion is e₁ = −V_r · a / r, and ũ = u − e₁.

**Method 2, the shell analysis (their Section 3.5):** the sky-plane surface density in
6 pc annuli shows a secondary maximum at d = 40 pc (significance about 1.4σ). The mean
radial component of the corrected relative velocity (V_lc', V_bc') at d = 40 pc is
V_dc = 5.0 ± 1.7 km/s.

## Targets

| # | quantity | published value | role |
|---|---|---|---|
| T1 | p_l | 51 ± 9 km/s/kpc | **primary** |
| T2 | p_b | 65 ± 10 km/s/kpc | **primary** |
| T3 | ũ_l, ũ_b | 1.8 ± 0.6, 2.7 ± 0.6 km/s | primary (derived from T1, T2) |
| T4 | e₁ | 1.52 ± 0.02 km/s | check |
| T5 | N stars in the fit | 149 | check |
| T6 | V_dc at d = 40 pc | 5.0 ± 1.7 km/s | secondary |

T6 is the "5.0 km/s" often quoted. It rests on a shell feature that the authors
themselves give only about 1.4σ significance, so it is a secondary target. The primary
targets are the linear-fit values T1–T3.

## Pass / fail (Step 3a, Gaia DR2, their stars and constants)

Because we use the same stars, data and constants, the results should agree closely.

- **Pass:** T1 and T2 each within 1σ of the published value (their quoted σ), and T5 within ±3 stars.
- **Flag (report and explain, don't tune):** T1 or T2 between 1σ and 2σ.
- **Fail (stop and investigate):** T1 or T2 more than 2σ away.
- T6 is reported with its difference from 5.0 ± 1.7 km/s, but doesn't decide pass or fail.

## Step 3b (Gaia DR4, run only after 3a passes)

The same code and members (cross-matched to DR4), with the same constants. Report T1–T6
next to the DR2 values. Differences are reported and explained, not treated as bugs.

## What this does and doesn't test about Ambartsumian

His 1949 estimate was a typical expansion speed of about 5 km/s. The paper's linear-fit
values for Per OB1 (about 2–3 km/s) and its shell value (5.0 ± 1.7 km/s at 40 pc)
measure different things. Any comparison with Ambartsumian in Phase 0 will say which
quantity is being compared.
