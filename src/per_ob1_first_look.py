"""Step 2 first-look figure for Per OB1 in Gaia DR4: sky, parallax, proper motion.

Field: data/raw/per_ob1_gaiadr4.ecsv (queries/per_ob1.sql).
Members: Melnik & Dambis 2020 (arXiv:2002.05044) cross-matched by src/crossmatch.py.
Writes results/per_ob1_first_look.png. Usage: .venv/bin/python src/per_ob1_first_look.py
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

from crossmatch import load_field

ROOT = Path(__file__).resolve().parents[1]
L0, B0, R_KPC = 134.70, -3.14, 1.83  # Melnik & Dambis 2020, Table 2


def galactic_pm(df):
    c = SkyCoord(ra=df.ra.values * u.deg, dec=df.dec.values * u.deg,
                 pm_ra_cosdec=df.pmra.values * u.mas / u.yr, pm_dec=df.pmdec.values * u.mas / u.yr,
                 frame="icrs").galactic
    return c.pm_l_cosb.to_value(u.mas / u.yr), c.pm_b.to_value(u.mas / u.yr)


def main():
    field = load_field()
    field["pml"], field["pmb"] = galactic_pm(field)
    m = pd.read_csv(ROOT / "data/derived/per_ob1_members_dr4_match.csv")
    ids = set(m.loc[m.matched, "dr4_source_id"].astype("int64"))
    mem = field[field.source_id.isin(ids)]

    fig, ax = plt.subplots(1, 3, figsize=(16, 5), constrained_layout=True)
    grey = dict(s=1, c="0.75", rasterized=True, label=f"Gaia DR4 field, G<13 (N={len(field):,})")
    red = dict(s=14, c="C3", edgecolor="k", linewidth=0.3, label=f"Per OB1 members (N={len(mem)})")

    a = ax[0]
    a.scatter(field.l, field.b, **grey)
    a.scatter(mem.l, mem.b, **red)
    a.plot(L0, B0, "k+", ms=14, mew=2, label="centre (Melnik & Dambis 2020)")
    a.invert_xaxis()
    a.set(xlabel="Galactic longitude l (deg)", ylabel="Galactic latitude b (deg)", title="Sky position")
    a.legend(loc="lower left", fontsize=8, markerscale=2)

    a = ax[1]
    bins = np.linspace(0, 2.0, 81)
    a.hist(field.parallax, bins=bins, color="0.75", density=True, label="field")
    a.hist(mem.parallax, bins=bins, color="C3", alpha=0.8, density=True, label="members")
    a.axvline(1 / R_KPC, color="k", ls="--", lw=1, label=f"1/r for r = {R_KPC} kpc (paper)")
    a.set(xlabel="parallax (mas)", ylabel="normalised count", title="Parallax (distance)")
    a.legend(fontsize=8)

    a = ax[2]
    a.scatter(field.pml, field.pmb, s=1, c="0.75", rasterized=True)
    a.scatter(mem.pml, mem.pmb, **{k: v for k, v in red.items() if k != "label"})
    a.set(xlim=(-8, 6), ylim=(-5, 4), xlabel="proper motion in l, μ_l cos b (mas/yr)",
          ylabel="proper motion in b, μ_b (mas/yr)", title="Proper motion (sky motion)")

    fig.suptitle("Per OB1 in Gaia DR4: first look (Step 2; no fitting)", fontsize=13)
    out = ROOT / "results/per_ob1_first_look.png"
    fig.savefig(out, dpi=130)

    print(f"members plotted: {len(mem)}")
    print(f"member parallax median {mem.parallax.median():.3f} mas -> ~{1/mem.parallax.median():.2f} kpc "
          f"(paper r = {R_KPC} kpc); median tentative_parallax_bias "
          f"{mem.tentative_parallax_bias.median():.4f} mas")
    print(f"member pm_l cosb median {mem.pml.median():.2f} ± {mem.pml.std():.2f}; "
          f"pm_b median {mem.pmb.median():.2f} ± {mem.pmb.std():.2f} mas/yr")
    print(f"field pm_l cosb median {field.pml.median():.2f} ± {field.pml.std():.2f}; "
          f"pm_b median {field.pmb.median():.2f} ± {field.pmb.std():.2f} mas/yr")
    print(f"member RUWE>1.4: {(mem.ruwe > 1.4).sum()};  sky spread: l {mem.l.min():.1f}..{mem.l.max():.1f}, "
          f"b {mem.b.min():.1f}..{mem.b.max():.1f}")
    print(f"wrote {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
