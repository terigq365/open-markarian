"""Reader for Blanco et al. 1968 Photoelectric Catalogue (VizieR II/4; =1968PUSNO..21.....B).

Byte layout from the CDS ReadMe (data/raw/sources/blanco1968/ReadMe). The file has one row per measurement,
so a running number (Seq) can appear several times; positions are per star.
"""
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PATH = ROOT / "data/raw/sources/blanco1968/catalog.dat.gz"


def _f(s):
    s = s.strip()
    return float(s) if s else np.nan


def read_blanco():
    rows = []
    with gzip.open(PATH, "rt", encoding="latin-1") as fh:
        for ln in fh:
            ln = ln.rstrip("\n").ljust(162)
            seq = ln[5:10].strip()
            if not seq:
                continue
            rah, ram, ras = ln[59:61].strip(), ln[61:63].strip(), ln[63:66].strip()
            ded, dem, des = ln[67:69].strip(), ln[69:71].strip(), ln[71:73].strip()
            ra = dec = np.nan
            if rah and ram and ded:
                ra = 15 * (int(rah) + int(ram) / 60 + (int(ras) / 10 if ras else 0) / 3600)
                sgn = -1 if ln[66] == "-" else 1
                dec = sgn * (int(ded) + int(dem or 0) / 60 + int(des or 0) / 3600)
            rows.append(dict(seq=int(seq), HD=ln[10:16].strip(), DM=ln[73:82].strip(), name1=ln[84:98].strip(),
                             name2=ln[98:109].strip(), ra1950=ra, dec1950=dec, V=_f(ln[119:125]),
                             BV=_f(ln[126:132]), UB=_f(ln[133:139]), sptype=ln[146:159].strip(),
                             err=ln[1] == "E"))
    return pd.DataFrame(rows)


def per_star(df):
    """One row per Seq: first non-null position, median V, spectral types joined."""
    g = df.groupby("seq")
    return pd.DataFrame(dict(
        HD=g.HD.first(), DM=g.DM.first(), name1=g.name1.first(), ra1950=g.ra1950.first(), dec1950=g.dec1950.first(),
        V=g.V.median(), BV=g.BV.median(), n_meas=g.size(), sptypes=g.sptype.agg(lambda x: "; ".join(sorted({s for s in x if s}))),
        err_flag=g.err.any()))
