"""Check the transcription of Markarian (1952) revised list of O-associations
(data/derived/markarian1952_associations.csv; DAN Arm. SSR 15, 11).

The printed centre (RA, Dec; approximate, equinox not stated, assumed 1900) is converted to old-system
galactic longitude (l_I ~ l_II - 32.31 deg) and checked against the printed l range. Catches typos in RA/Dec/l.
Also converts the true distance modulus to parsecs. Usage: .venv/bin/python src/check_markarian1952_table.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord, FK4
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
t = pd.read_csv(ROOT / "data/derived/markarian1952_associations.csv")
ra = np.asarray((t.ra_h + t.ra_m / 60) * 15, float)
c = SkyCoord(ra=ra * u.deg, dec=np.asarray(t.dec_deg, float) * u.deg,
             frame=FK4(equinox=Time("B1900"), obstime=Time("B1900"))).galactic
t["l_old_calc"] = ((c.l.deg - 32.31) % 360).round(1)
t["b_calc"] = c.b.deg.round(1)
t["dist_pc"] = (10 ** (t.dm0 / 5 + 1)).round(-1)
margin = 3.0  # deg: centres are rounded, and the 1900 equinox is assumed
ok = (t.l_old_calc >= t.l_old_min - margin) & (t.l_old_calc <= t.l_old_max + margin)
print(t[["part", "no", "name", "l_old_min", "l_old_max", "l_old_calc", "b_old_min", "b_old_max", "b_calc", "dist_pc"]].to_string(index=False))
print("\nrows whose centre falls outside the printed l range (+/-3 deg):", "none" if ok.all() else t.loc[~ok, "name"].tolist())
