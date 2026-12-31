"""Completeness of the bulk files for the 67 fields of exam 2, before anything is counted. Same checks as src/phase0_bulk_complete.py: counts only, no parallax,
motion or temperature is looked at."""
import functools, os, re, sys
from pathlib import Path
os.environ["GAIA_SOURCE"] = "bulk"
R = Path(__file__).resolve().parents[2]; sys.path[:0] = [str(R / "src"), str(R / "phase0b"), str(R / "phase0b/exam2")]
import numpy as np, pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord
import gaia_bulk as g, phase0_grade as p
from exam2 import fields
bxs = {f["name"]: {k: f[k] for k in ("lc", "half_w", "b0", "b1")} for f in fields("targets")}; assert len(bxs) == 67
files = sorted({f for b in bxs.values() for f in g.files_galactic(b)}); miss = [k for k, _ in files if not (g.STORE / Path(k).name).exists()]
print("files needed", len(files), "missing", len(miss)); wrong, parts = 0, []
for k, _ in files:
    d = pd.read_parquet(g.STORE / Path(k).name, columns=["source_id", "ra", "dec", "l", "b", "phot_g_mean_mag"]); code = re.search(r"region=([^/]+)/", k)[1]
    down = 2 * (g.ORDER - len(code) + 1); want = functools.reduce(lambda v, c: v * 4 + int(c), code[1:], "0123456789AB".index(code[0]))
    wrong += int(((d.source_id.values >> 43) >> down != want).sum()); parts.append(d)
a = pd.concat(parts, ignore_index=True); dup = int(a.source_id.duplicated().sum()); print(len(a), "stars, repeated", dup, ", in the wrong file", wrong)
have = pd.Series(g.ang2pix_nest(a.ra.values, a.dec.values, 6)).value_counts(); bad = bool(miss) or wrong or dup
for n, bx in bxs.items():
    L, B = np.meshgrid(np.arange(-bx["half_w"], bx["half_w"], .1) + bx["lc"], np.arange(bx["b0"], bx["b1"], .1)); c = SkyCoord(L.ravel() * u.deg, B.ravel() * u.deg, frame="galactic").icrs
    px, m = np.unique(g.ang2pix_nest(c.ra.deg, c.dec.deg, 6), return_counts=True); cnt = have.reindex(px[m >= 20]).fillna(0); bad = bad or cnt.min() == 0
    print(f"{n:24s} {int(p.in_box(a.l, a.b, bx).sum())} stars, emptiest patch {int(cnt.min())} (median {cnt.median():.0f})")
print("COMPLETENESS CHECK", "FAILED: stop" if bad else "PASSED"); sys.exit(bool(bad))
