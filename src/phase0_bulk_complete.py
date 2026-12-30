"""Completeness check of the bulk files for all 25 associations and their control boxes, before grading.

Counts only: every needed file is on disk, no star appears twice, every star is in the file for its sky pixel (the pixel in
its source_id, which is how ESA files them; a few stars near a border have a DR4 position just across it), and every 0.9-deg HEALPix pixel (order 6) inside each box holds stars with G < 13. No parallax or motion is looked at.
"""
import functools
import re
import sys
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaia_bulk as g  # noqa: E402
import phase0_grade as p  # noqa: E402

t = p.load_list()
regions = [p.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, 0.0) for r in t.itertuples()]
files = sorted({f for k in t.key for f in g.files_for(k)})
miss = [k for k, _ in files if not (g.STORE / Path(k).name).exists()]
print(f"files needed {len(files)}, missing {len(miss)}")
wrong, moved, parts = 0, 0, []
for k, _ in files:
    d = pd.read_parquet(g.STORE / Path(k).name, columns=["source_id", "ra", "dec", "l", "b", "phot_g_mean_mag"])
    code = re.search(r"region=([^/]+)/", k)[1]
    down = 2 * (g.ORDER - len(code) + 1)
    want = functools.reduce(lambda v, c: v * 4 + int(c), code[1:], "0123456789AB".index(code[0]))
    wrong += int(((d.source_id.values >> 43) >> down != want).sum())  # source_id // 2**35 is the order-12 pixel
    moved += int((g.ang2pix_nest(d.ra.values, d.dec.values) >> down != want).sum())
    parts.append(d)
a = pd.concat(parts, ignore_index=True)
print(f"stars G < {a.phot_g_mean_mag.max():.4f}: {len(a)}, repeated ids {int(a.source_id.duplicated().sum())}, "
      f"in the wrong file {wrong}, DR4 position just across the file's border {moved}")
a["pix6"] = g.ang2pix_nest(a.ra.values, a.dec.values, 6)
have = a.groupby("pix6").size()
bad = bool(miss) or wrong > 0 or a.source_id.duplicated().any()
for _, row in t.iterrows():
    bxs = [p.box(row.lc, row.half_w, row.b_old_min, row.b_old_max, p.PAD)] + p.control_boxes(row, regions)
    out = []
    for bx in bxs:
        L, B = np.meshgrid(np.arange(-bx["half_w"], bx["half_w"], 0.1) + bx["lc"], np.arange(bx["b0"], bx["b1"], 0.1))
        c = SkyCoord(L.ravel() * u.deg, B.ravel() * u.deg, frame="galactic").icrs
        px, n = np.unique(g.ang2pix_nest(c.ra.deg, c.dec.deg, 6), return_counts=True)
        px = px[n >= 20]  # at least a fifth of the pixel is inside the box
        cnt = have.reindex(px).fillna(0)
        out.append(f"{int(p.in_box(a.l, a.b, bx).sum())} stars, emptiest pixel {int(cnt.min())} (median {cnt.median():.0f})")
        bad |= cnt.min() == 0
    print(f"{row.key:8s} " + " | ".join(out))
print("COMPLETENESS CHECK FAILED: stop" if bad else "COMPLETENESS CHECK PASSED")
sys.exit(bool(bad))
