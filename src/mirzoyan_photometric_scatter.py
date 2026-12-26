"""Could errors in the 1991 photometric distances alone make a 'near' group? Descriptive, done after the result was known.

Take the 1991 stars that Gaia places at the main association's distance and look at the distance moduli printed for them.
Provisional (GAVO mirror, constant parallax correction)."""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CUT = 10.85  # Mirzoyan et al. 1991, limit between their two groups


def main():
    m = pd.read_csv(ROOT / "data/derived/mirzoyan1991_members.csv")[["blanco_no", "dm"]]
    j = pd.read_csv(ROOT / "data/derived/mirzoyan1991_dr4_crossmatch_provisional_gavo.csv").merge(m, on="blanco_no")
    j = j[(j.match_status == "ok") & (j.ruwe < 1.4) & j.plx_c.notna()]
    c = float(np.median(j.plx_c))
    s = j[(j.plx_c - c).abs() <= 3 * np.hypot(j.parallax_error, 0.040)]   # 0.040 mas: width of the main component
    dm0 = 5 * np.log10(1000 / c) - 5
    near = s[s.table == "T2"]
    sd = s.dm.std(ddof=1)
    x = np.random.default_rng(20261226).normal(s.dm.mean(), sd, (20000, len(s)))
    exp = (x < CUT).sum(1)
    L = ["# Do errors in the 1991 distances explain the near group?", "",
         "> Descriptive, chosen after the result was known, and **provisional**. Script: `src/mirzoyan_photometric_scatter.py`.", "",
         f"- 1991 stars with RUWE < 1.4: {len(j)}. Within 3 sigma of the main association's parallax ({c:.3f} mas): {len(s)}.",
         f"- Their 1991 distance moduli run from {s.dm.min():.2f} to {s.dm.max():.2f}: mean {s.dm.mean():.2f}, scatter {sd:.2f} mag. "
         f"The Gaia modulus is {dm0:.2f}.",
         f"- {len(near)} of the {len(s)} have a modulus below {CUT} and so were listed as near. A normal spread with that mean and scatter gives "
         f"{exp.mean():.0f} (95% range {np.percentile(exp, 2.5):.0f}-{np.percentile(exp, 97.5):.0f}).",
         f"- Of the {int((j.table == 'T2').sum())} near stars in the sample, {len(near)} are at the main association's distance.", "",
         "Reading: one group at one distance, with this much error in the photometric distances, gives about as many 'near' stars as "
         "were listed. The scatter was measured from the same stars, so this shows that the explanation is sufficient, not that it is the cause."]
    (ROOT / "results/mirzoyan1991_photometric_scatter.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
