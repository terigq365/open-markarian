"""Step 3b: rerun the Step 3a fit on Gaia DR4 (same stars, same method, same constants).

Stars: the Step 3a sample (paper's Table 1, n_vis > 8, RUWE < 1.4 in DR2, HD 12323 excluded as in
the paper's Appendix). DR4 counterparts come from the Step 2 field cross-match; members the field
cuts dropped are fetched with a 1" cone each. Constants: Melnik & Dambis 2020 Table 2 (r = 1.83 kpc).
Per prereg/phase0_reproduction_target.md, differences from DR2 are reported, not treated as bugs.
Writes results/per_ob1_dr4.md. Usage: .venv/bin/python src/per_ob1_dr4.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.table import Table
import astropy.units as u
from astroquery.gaia import Gaia

from crossmatch import load_field
from expansion import fit_association
from reproduce_per_ob1 import A, B0, L0, R, VR, run, shell_velocity

ROOT = Path(__file__).resolve().parents[1]
EXTRA = ROOT / "data/raw/per_ob1_dr4_extra_members.ecsv"
COLS = "source_id, ref_epoch, ra, dec, l, b, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, ruwe"


def fetch_extra(missing):
    if EXTRA.exists():
        return Table.read(EXTRA, format="ascii.ecsv").to_pandas()
    rows = []
    for _, r in missing.iterrows():
        q = (f"SELECT {COLS}, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {r.alpha}, {r.delta}))*3600 AS sep "
             f"FROM gaiadr4.gaia_source WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), "
             f"CIRCLE('ICRS', {r.alpha}, {r.delta}, 0.000278))")
        t = Gaia.launch_job(q).get_results().to_pandas().sort_values("sep").head(1)
        t["name"] = r["name"]
        rows.append(t)
    out = pd.concat(rows, ignore_index=True)
    Table.from_pandas(out).write(EXTRA, format="ascii.ecsv", overwrite=True)
    return out


def dr4_sample():
    """The Step 3a stars with DR4 astrometry and Galactic proper motions."""
    s2, _ = run(paper_exclusions=True)
    match = pd.read_csv(ROOT / "data/derived/per_ob1_members_dr4_match.csv")
    s = s2.merge(match[["name", "dr4_source_id", "matched"]], on="name", how="left")
    field = load_field()
    have = field[field.source_id.isin(s.loc[s.matched == True, "dr4_source_id"].astype("int64"))]
    d4 = s.loc[s.matched == True].merge(have, left_on="dr4_source_id", right_on="source_id", suffixes=("_dr2", ""))
    missing = s.loc[s.matched != True]
    extra = fetch_extra(missing)
    extra = s.merge(extra, on="name", suffixes=("_dr2", ""))
    d4 = pd.concat([d4, extra], ignore_index=True)
    ok = d4.pmra.notna() & d4.pmdec.notna()
    d4 = d4[ok].copy()
    c = SkyCoord(ra=d4.ra.values * u.deg, dec=d4.dec.values * u.deg,
                 pm_ra_cosdec=d4.pmra.values * u.mas / u.yr, pm_dec=d4.pmdec.values * u.mas / u.yr).galactic
    d4["mul"], d4["mub"] = c.pm_l_cosb.to_value(u.mas / u.yr), c.pm_b.to_value(u.mas / u.yr)
    d4["l"], d4["b"] = c.l.deg, c.b.deg
    return d4.reset_index(drop=True)


def main():
    s2, res2 = run(paper_exclusions=True)  # Step 3a sample and DR2 result
    d4 = dr4_sample()
    lost = len(s2) - len(d4)
    res4 = fit_association(d4.l.values, d4.b.values, d4["mul"].values, d4["mub"].values, L0, B0, R, A, VR, k=4.74)
    v4 = shell_velocity(d4, res4)[:3]
    v2 = shell_velocity(s2, res2)[:3]
    e2 = np.hypot(s2.e_mul, s2.e_mub).median()
    e4 = np.hypot(d4.pmra_error, d4.pmdec_error).median()

    rows = [("p_l (km/s/kpc)", f"{res2.fit_l.slope:.1f} ± {res2.fit_l.slope_err:.1f}", f"{res4.fit_l.slope:.1f} ± {res4.fit_l.slope_err:.1f}"),
            ("p_b (km/s/kpc)", f"{res2.fit_b.slope:.1f} ± {res2.fit_b.slope_err:.1f}", f"{res4.fit_b.slope:.1f} ± {res4.fit_b.slope_err:.1f}"),
            ("ũ_l (km/s)", f"{res2.ut_l:.1f} ± {res2.u_l_err:.1f}", f"{res4.ut_l:.1f} ± {res4.u_l_err:.1f}"),
            ("ũ_b (km/s)", f"{res2.ut_b:.1f} ± {res2.u_b_err:.1f}", f"{res4.ut_b:.1f} ± {res4.u_b_err:.1f}"),
            ("V_dc at 40 pc (km/s)", f"{v2[0]:.1f} ± {v2[1]:.1f}", f"{v4[0]:.1f} ± {v4[1]:.1f}"),
            ("N stars", f"{res2.n}", f"{res4.n} (outliers removed: {res4.n_outliers})"),
            ("median proper-motion error (mas/yr)", f"{e2:.3f}", f"{e4:.3f}")]
    dpl = (res4.fit_l.slope - res2.fit_l.slope) / np.hypot(res4.fit_l.slope_err, res2.fit_l.slope_err)
    dpb = (res4.fit_b.slope - res2.fit_b.slope) / np.hypot(res4.fit_b.slope_err, res2.fit_b.slope_err)
    md = ["# Step 3b: Per OB1 on Gaia DR4, same stars, method and constants as Step 3a", "",
          "| quantity | DR2 (Step 3a, reproduced) | DR4 (this step) |", "|---|---|---|"]
    md += [f"| {a} | {b} | {c_} |" for a, b, c_ in rows]
    md += ["", f"DR4 − DR2 difference: p_l {dpl:+.2f}σ, p_b {dpb:+.2f}σ (combined errors; the two releases share "
           "many observations, so these errors are not fully independent).",
           f"Stars: {len(d4)} of the {len(s2)} Step 3a stars have DR4 proper motions ({lost} without).", "",
           "Caveats (open, see DECISIONS.md):",
           "- The distance r = 1.83 kpc is the paper's adopted value. DR4 parallaxes suggest a larger distance, "
           "and since velocities scale with r, p, ũ and V_dc would scale too. Not changed here.",
           "- No DR4 parallax-bias correction is applied (it isn't used by this method).",
           "- Status: `new-unconfirmed` (DR4 values are new numbers from the reproduced method, not yet independently confirmed)."]
    (ROOT / "results/per_ob1_dr4.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
