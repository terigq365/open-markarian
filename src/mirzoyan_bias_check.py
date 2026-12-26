"""Does one constant parallax correction distort the 1991 test? Compare with ESA's own per-star values where we hold them.

The ESA rows are in data/raw/per_ob1_gaiadr4.ecsv (queries/per_ob1.sql, fetched 2026-12-20; it covers only part of the
1991 field). Reported as a check: it doesn't replace the ESA run of record.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

ROOT = Path(__file__).resolve().parents[1]


def main():
    j = pd.read_csv(ROOT / "data/derived/mirzoyan1991_dr4_crossmatch_provisional_gavo.csv")
    ok = j[(j.match_status == "ok") & j.plx_c.notna()]
    g = Table.read(ROOT / "data/raw/per_ob1_gaiadr4.ecsv").to_pandas()
    m = ok.merge(g[["source_id", "parallax", "tentative_parallax_bias", "ruwe", "pmra"]], on="source_id", suffixes=("", "_esa"))
    m["plx_esa"] = m.parallax_esa - m.tentative_parallax_bias_esa
    has = m[m.plx_esa.notna()]
    d = has.plx_esa - has.plx_c
    L = ["# Constant correction against ESA's per-star values (1991 stars)", "",
         "Script: `src/mirzoyan_bias_check.py`. A check on part of the field, not the ESA run of record.", "",
         f"- Matched 1991 stars with parallaxes: {len(ok)}. With an ESA row on disk: {len(m)}. With an ESA correction: {len(has)}.",
         f"- Measured parallax, mirror minus ESA: largest difference {np.abs(m.parallax - m.parallax_esa).max():.1e} mas.",
         f"- Corrected parallax, ESA per-star minus constant: median {d.median():+.4f} mas, range {d.min():+.4f} to {d.max():+.4f} mas.", "",
         "| sample (stars with ESA corrections) | N | median, constant | median, ESA | > 0.70 mas, constant | > 0.70 mas, ESA |", "|---|---|---|---|---|---|"]
    for lab, q in (("near, RUWE < 1.4", (has.table == "T2") & (has.ruwe < 1.4)), ("far, RUWE < 1.4", (has.table != "T2") & (has.ruwe < 1.4)),
                   ("near, no RUWE cut", has.table == "T2"), ("far, no RUWE cut", has.table != "T2")):
        s = has[q]
        L.append(f"| {lab} | {len(s)} | {s.plx_c.median():.3f} | {s.plx_esa.median():.3f} | {(s.plx_c > .7).sum()} | {(s.plx_esa > .7).sum()} |")
    n = ok[(ok.table == "T2") & (ok.ruwe < 1.4)]
    L += ["", f"- All {len(n)} near stars with RUWE < 1.4: the count above 0.70 mas is {(n.plx_c > .7).sum()}. It would stay the same for any correction "
          f"up to {0.70 - np.sort(n.plx_c[n.plx_c <= .7])[-1]:.3f} mas larger or {np.min(n.plx_c[n.plx_c > .7]) - 0.70:.3f} mas smaller.",
          f"- Near stars with RUWE < 1.4 and no ESA row on disk: {len(n) - n.source_id.isin(m.source_id).sum()}."]
    (ROOT / "results/mirzoyan1991_bias_check.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
