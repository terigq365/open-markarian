"""Cross-match the Melnik & Dambis 2020 Per OB1 members (Gaia DR2 positions, epoch J2015.5)
to the Gaia DR4 field (epoch J2017.5).

DR4 positions are moved back to J2015.5 with their own proper motions before matching
(2 yr x a few mas/yr: a few mas, small next to the 1" radius, but done for correctness).
Match radius 1.0 arcsec: Melnik & Dambis's own DR2 matches all lie within 0.5"
(arXiv:2002.05044, Section 2).

Usage: .venv/bin/python src/crossmatch.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.table import Table
import astropy.units as u

ROOT = Path(__file__).resolve().parents[1]
MATCH_RADIUS = 1.0 * u.arcsec
DR2_EPOCH = 2015.5


def load_field():
    return Table.read(ROOT / "data/raw/per_ob1_gaiadr4.ecsv", format="ascii.ecsv").to_pandas()


def load_members():
    return pd.read_csv(ROOT / "data/derived/per_ob1_members_melnik_dambis2020.csv")


def match(members, field):
    dt = DR2_EPOCH - field["ref_epoch"].to_numpy()  # years, negative
    mas2deg = 1.0 / 3.6e6
    dec_f = field["dec"].to_numpy() + field["pmdec"].to_numpy() * dt * mas2deg
    ra_f = field["ra"].to_numpy() + field["pmra"].to_numpy() * dt * mas2deg / np.cos(np.radians(field["dec"].to_numpy()))
    fc = SkyCoord(ra=ra_f * u.deg, dec=dec_f * u.deg)
    out = members.copy()
    out["dr4_source_id"] = -1
    out["match_sep_arcsec"] = np.nan
    out["matched"] = False
    # 2 Per OB1 members have no Gaia DR2 identification in the paper's Table 1 (no position): skipped.
    has_pos = out["alpha"].notna() & out["delta"].notna()
    mc = SkyCoord(ra=out.loc[has_pos, "alpha"].to_numpy() * u.deg, dec=out.loc[has_pos, "delta"].to_numpy() * u.deg)
    idx, sep, _ = mc.match_to_catalog_sky(fc)
    ok = sep < MATCH_RADIUS
    out.loc[has_pos, "dr4_source_id"] = np.where(ok, field["source_id"].to_numpy()[idx], -1)
    out.loc[has_pos, "match_sep_arcsec"] = sep.arcsec
    out.loc[has_pos, "matched"] = ok
    return out


def main():
    field, members = load_field(), load_members()
    m = match(members, field)
    m.to_csv(ROOT / "data/derived/per_ob1_members_dr4_match.csv", index=False)
    print(f"members: {len(m)}  matched in DR4 field: {m.matched.sum()}  "
          f"median sep: {m.loc[m.matched, 'match_sep_arcsec'].median():.3f}\"  "
          f"max sep: {m.loc[m.matched, 'match_sep_arcsec'].max():.3f}\"")
    dup = m.loc[m.matched, "dr4_source_id"].duplicated().sum()
    print(f"duplicate DR4 matches: {dup}")
    miss = m.loc[~m.matched, ["name", "alpha", "delta", "Gmag", "match_sep_arcsec"]]
    if len(miss):
        print("unmatched (nearest separation shown):")
        print(miss.to_string(index=False))


if __name__ == "__main__":
    main()
