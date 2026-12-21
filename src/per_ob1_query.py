"""Step 2: query the Gaia DR4 field around Per OB1.

Centre from Melnik & Dambis 2020 (arXiv:2002.05044), Table 2: l0 = 134.70, b0 = -3.14 deg.
Usage: .venv/bin/python src/per_ob1_query.py [--count-only]
"""
import sys
from pathlib import Path

from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.gaia import Gaia

ROOT = Path(__file__).resolve().parents[1]
L0, B0 = 134.70, -3.14  # deg, Melnik & Dambis 2020 Table 2


def centre_icrs():
    c = SkyCoord(l=L0 * u.deg, b=B0 * u.deg, frame="galactic").icrs
    return c.ra.deg, c.dec.deg


def fill(path, ra0, dec0):
    return (ROOT / path).read_text().format(ra0=f"{ra0:.6f}", dec0=f"{dec0:.6f}")


def main():
    ra0, dec0 = centre_icrs()
    print(f"Per OB1 centre: l={L0} b={B0} -> RA={ra0:.4f} Dec={dec0:.4f} (ICRS)")
    n = Gaia.launch_job(fill("queries/per_ob1_count.sql", ra0, dec0)).get_results()["n"][0]
    print(f"expected rows: {n}  (~{n * 35 * 8 / 1e6:.1f} MB as binary)")
    if "--count-only" in sys.argv:
        return
    job = Gaia.launch_job_async(fill("queries/per_ob1.sql", ra0, dec0))
    t = job.get_results()
    out = ROOT / "data/raw/per_ob1_gaiadr4.ecsv"
    t.write(out, format="ascii.ecsv", overwrite=True)
    print(f"saved {len(t)} rows -> {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
