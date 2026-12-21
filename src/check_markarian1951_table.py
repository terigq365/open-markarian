"""Check the transcription of Markarian (1951) Table 1 (data/derived/markarian1951_table1.csv).

Precesses the printed RA/Dec (FK4, equinox B1900) to modern galactic coordinates and compares
with the printed old-system (pre-1958) galactic coordinates, l_I ~ l_II - 32.31 deg near the plane
(IAU 1958 system change). A typo in RA, Dec or l shows up as an offset of several degrees.
Source: Markarian 1951, CoBAO 9, 3 (1951CoBAO...9....3M). Usage: .venv/bin/python src/check_markarian1951_table.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord, FK4
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
t = pd.read_csv(ROOT / "data/derived/markarian1951_table1.csv")
ra = np.asarray((t.ra1900_h + t.ra1900_m / 60) * 15, float)
dec = np.asarray(np.where(t.dec1900_sign == "-", -1, 1) * (t.dec1900_d + t.dec1900_m / 60), float)
c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame=FK4(equinox=Time("B1900"), obstime=Time("B1900"))).galactic
dl = ((c.l.deg - 32.31 - t.l_old + 180) % 360) - 180
db = c.b.deg - t.b_old
print(f"{len(t)} rows; max |dl| = {np.abs(dl).max():.1f} deg, max |db| = {np.abs(db).max():.1f} deg "
      "(|db| up to ~1.5 deg is expected from the old pole)")
bad = t[(np.abs(dl) > 1.5) | (np.abs(db) > 2.0)]
print("rows failing the check:", "none" if bad.empty else bad[["no", "name"]].to_string())
