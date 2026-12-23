"""Post hoc sensitivity check of the Mirzoyan et al. 1991 two-association test: what the RUWE cut removes.

Gaia DR4 has no RUWE value for some sources. The pre-registered cut 'RUWE < 1.4' silently drops them, because a missing
value fails the comparison. This script repeats the Sample A mixture fit (a) as run, (b) keeping stars with a missing
RUWE, (c) with no RUWE cut. It was written AFTER the provisional result was seen, so it can't change the verdict.

Usage: .venv/bin/python src/mirzoyan_ruwe_sensitivity.py   (reads the provisional GAVO cross-match table)
"""
from pathlib import Path

import numpy as np
import pandas as pd

from mirzoyan_two_assoc import fit_mix

ROOT = Path(__file__).resolve().parents[1]
NEAR_MIN, NEAR_MAX, N_NEEDED = 0.70, 1.10, 15  # prereg/phase0_mirzoyan1991_two_associations.md

d = pd.read_csv(ROOT / "data/derived/mirzoyan1991_dr4_crossmatch_provisional_gavo.csv")
ok = d[(d.match_status == "ok") & d.plx_c.notna()]
cuts = [("as run: RUWE < 1.4", ok[ok.ruwe < 1.4]),
        ("RUWE < 1.4 or missing", ok[(ok.ruwe < 1.4) | ok.ruwe.isna()]),
        ("no RUWE cut", ok)]
L = ["# What the RUWE cut removes: post hoc check of the two-association test", "",
     "> **PROVISIONAL and post hoc** (2026-12-23). Same GAVO data and constant parallax bias as "
     "`mirzoyan1991_two_associations_provisional_gavo.md`. Written after that result was seen; it can't change the verdict.",
     "", "Script: `src/mirzoyan_ruwe_sensitivity.py`. Near = the paper's Table 2; far = Tables 3–4. Parallaxes in mas, "
     "bias-corrected.", "",
     "| sample | N near / far | median near / far | near stars > 0.70 | near stars 0.70–1.10 | ΔBIC | components (mean, σ) | "
     "stars in larger-parallax component (≥ 15 needed) |", "|---|---|---|---|---|---|---|---|"]
for name, s in cuts:
    n = s[s.table == "T2"]
    f = s[s.table != "T2"]
    x, e = s.plx_c.values, s.parallax_error.values
    m1, m2 = fit_mix(x, e, 1), fit_mix(x, e, 2)
    k = int(np.argmax(m2["mu"]))
    nn = int((m2["post"][:, k] > 0.5).sum())
    L.append(f"| {name} | {len(n)} / {len(f)} | {n.plx_c.median():.3f} / {f.plx_c.median():.3f} | "
             f"{(n.plx_c > NEAR_MIN).sum()} | {n.plx_c.between(NEAR_MIN, NEAR_MAX).sum()} | {m1['bic'] - m2['bic']:.1f} | "
             f"{m2['mu'][k]:.3f}, {m2['sd'][k]:.3f}; {m2['mu'][1 - k]:.3f}, {m2['sd'][1 - k]:.3f} | {nn} |")
t2 = d[d.table == "T2"]
n_un = int((t2.match_status != "ok").sum())
n_hi = int((ok[ok.table == "T2"].plx_c > NEAR_MIN).sum())
miss = ok[ok.ruwe.isna()]
L += ["", f"- Matched stars: {len(ok)} of {len(d)} have a parallax. RUWE is missing for {len(miss)} "
      f"({(miss.table == 'T2').sum()} near, {(miss.table != 'T2').sum()} far) and ≥ 1.4 for {(ok.ruwe >= 1.4).sum()}.",
      "- The missing-RUWE near stars are " + ", ".join(f"Blanco {r.blanco_no} ({r.sptype}, {r.plx_c:.2f} mas)"
                                                        for r in miss[miss.table == "T2"].itertuples()) + ".",
      f"- Bound: with no RUWE cut, {n_hi} near stars are above 0.70 mas. {n_un} of the 38 are unmatched. Even if all {n_un} "
      f"were nearby, at most {n_hi + n_un} of 38 would be."]
(ROOT / "results/mirzoyan1991_ruwe_sensitivity_provisional_gavo.md").write_text("\n".join(L) + "\n")
print("\n".join(L))
