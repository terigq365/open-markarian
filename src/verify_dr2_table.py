"""Check Melnik & Dambis 2020's Table 1 (Per OB1) against the live Gaia DR2 archive.

Fetches Gaia DR2 from the ESA archive with one 1" cone per member (large DR2 cone searches and the
VizieR mirror both failed on 2026-12-20), matches each member within 0.5" (the paper's own DR2
matches are all within 0.5", arXiv:2002.05044 Section 2), and compares the parallax and the
Galactic proper motions (computed here from pmra/pmdec with astropy) and visibility periods.
Writes data/derived/per_ob1_dr2_archive_check.csv. Usage: .venv/bin/python src/verify_dr2_table.py
"""
from pathlib import Path

import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.table import Table
import astropy.units as u
from astroquery.gaia import Gaia

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/per_ob1_gaiadr2_cones.ecsv"
CONE = """SELECT source_id, ra, dec, parallax, pmra, pmdec, visibility_periods_used
FROM gaiadr2.gaia_source
WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.000278))"""


def fetch(members):
    """One 1-arcsec cone per member; results cached row by row so an interrupted run resumes."""
    from astropy.table import vstack
    done = Table.read(RAW, format="ascii.ecsv") if RAW.exists() else None
    seen = set(done["member_idx"]) if done is not None else set()
    parts = [done] if done is not None else []
    for i, r in members.iterrows():
        if i in seen:
            continue
        for attempt in range(3):
            try:
                t = Gaia.launch_job(CONE.format(ra=r.alpha, dec=r.delta)).get_results()
                break
            except Exception as e:  # archive is flaky today; retry, then record as missing
                print(f"  retry {attempt + 1} for {r['name']}: {str(e)[:60]}")
        else:
            t = Table(names=["source_id"], dtype=["int64"])
        t["member_idx"] = i
        parts.append(t)
        vstack(parts).write(RAW, format="ascii.ecsv", overwrite=True)
        print(f"{i + 1}/{len(members)} {r['name']}: {len(t)} source(s)", flush=True)
    f = vstack(parts).to_pandas()
    return f[f.source_id.notna()].reset_index(drop=True)


def main():
    m = pd.read_csv(ROOT / "data/derived/per_ob1_members_melnik_dambis2020.csv")
    m = m[m.alpha.notna()].reset_index(drop=True)
    f = fetch(m)
    fc = SkyCoord(ra=f.ra.values * u.deg, dec=f.dec.values * u.deg)
    mc = SkyCoord(ra=m.alpha.values * u.deg, dec=m.delta.values * u.deg)
    idx, sep, _ = mc.match_to_catalog_sky(fc)
    ok = sep.arcsec < 0.5
    g = f.iloc[idx].reset_index(drop=True)
    gc = SkyCoord(ra=g.ra.values * u.deg, dec=g.dec.values * u.deg,
                  pm_ra_cosdec=g.pmra.values * u.mas / u.yr, pm_dec=g.pmdec.values * u.mas / u.yr).galactic
    out = pd.DataFrame({
        "name": m.name, "dr2_source_id": g.source_id.where(ok), "sep_arcsec": sep.arcsec,
        "par_paper": m.par, "par_archive": g.parallax.where(ok),
        "pml_paper": m["mul"], "pml_archive": pd.Series(gc.pm_l_cosb.to_value(u.mas / u.yr)).where(ok),
        "pmb_paper": m["mub"], "pmb_archive": pd.Series(gc.pm_b.to_value(u.mas / u.yr)).where(ok),
        "nvis_paper": m.n_vis, "nvis_archive": g.visibility_periods_used.where(ok),
    })
    for k in ("par", "pml", "pmb", "nvis"):
        out[f"d_{k}"] = out[f"{k}_paper"] - out[f"{k}_archive"]
    out.to_csv(ROOT / "data/derived/per_ob1_dr2_archive_check.csv", index=False)
    print(f"DR2 rows fetched: {len(f)}; members with positions: {len(m)}; matched within 0.5\": {ok.sum()}")
    for k, unit in (("par", "mas"), ("pml", "mas/yr"), ("pmb", "mas/yr"), ("nvis", "")):
        d = out[f"d_{k}"].dropna()
        print(f"d_{k:5s} max |diff| = {d.abs().max():.4f} {unit}   median = {d.median():+.4f}   n = {len(d)}")


if __name__ == "__main__":
    main()
