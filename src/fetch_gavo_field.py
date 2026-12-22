"""Fallback download of the Mirzoyan 1991 field from GAVO's copy of Gaia DR4 (gaia.dr4lite, dc.g-vo.org),
used while the ESA archive rejects jobs (2026-12-21). Same box and G limit as queries/mirzoyan1991_field.sql.
Each 1-degree strip uses an indexed polygon padded by 1 deg and is then cut to the exact box, so the total can be
checked against the ESA COUNT(*) of 69,721. dr4lite lacks tentative_parallax_bias and teff.
"""
import time
from pathlib import Path

import numpy as np
import pyvo
from astropy.table import Table, unique, vstack

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data/raw/mirzoyan1991_field_gavo_dr4lite.ecsv"
CACHE = ROOT / "data/raw/mirzoyan1991_gavo_strips"
RA0, RA1, DE0, DE1, GLIM = 21.28, 48.86, 44.89, 71.02, 12.5  # rounded field_box_icrs(), as in the ESA COUNT
COLS = "source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, ruwe, phot_g_mean_mag"


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    s = pyvo.dal.TAPService("https://dc.g-vo.org/tap")
    edges = np.arange(DE0, DE1 + 1e-9, 1.0).tolist()
    edges[-1] = DE1 if edges[-1] < DE1 else edges[-1]
    if edges[-1] < DE1:
        edges.append(DE1)
    parts = []
    for a, b in zip(edges[:-1], edges[1:]):
        f = CACHE / f"strip_{a:.2f}_{b:.2f}.ecsv"
        if not f.exists():
            q = (f"SELECT {COLS} FROM gaia.dr4lite WHERE 1=CONTAINS(POINT('ICRS',ra,dec), POLYGON('ICRS', "
                 f"{RA0},{a - 1}, {RA1},{a - 1}, {RA1},{b + 1}, {RA0},{b + 1})) "
                 f"AND ra BETWEEN {RA0} AND {RA1} AND dec BETWEEN {a} AND {b} AND phot_g_mean_mag < {GLIM}")
            for attempt in range(6):
                try:
                    t = s.run_sync(q, maxrec=200000).to_table()
                    break
                except Exception as exc:
                    print(f"strip {a:.2f}-{b:.2f}: attempt {attempt + 1} failed ({str(exc)[:80]})", flush=True)
                    time.sleep(30 * (attempt + 1))
            else:
                raise RuntimeError("GAVO unavailable")
            t.write(f, format="ascii.ecsv", overwrite=True)
            print(f"strip {a:.2f}-{b:.2f}: {len(t)} rows", flush=True)
        parts.append(Table.read(f))
    t = unique(vstack(parts), keys="source_id")
    t.write(OUT, format="ascii.ecsv", overwrite=True)
    print("total unique rows", len(t), "(ESA COUNT(*) for the same box: 69721)")


if __name__ == "__main__":
    main()
