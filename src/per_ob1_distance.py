"""Distance to Per OB1 from Gaia DR4 parallaxes, and its effect on the Step 3b speeds.

Parallax correction: corrected = parallax - tentative_parallax_bias (bias = measured - true;
Gaia DR4 astrometry paper arXiv:2612.03167; usage as in arXiv:2612.10109 eq. 2 and arXiv:2612.03619).
DR4 validation (arXiv:2612.02792) calls this bias "tentative", so results are given with and without it.
Systematic floor on the bias: about 5 µas (arXiv:2612.10109), added in quadrature to the group parallax error.

Members: the Step 3b DR4 sample with RUWE < 1.4. Foreground/background interlopers are removed by an
iterative 3-sigma clip around the median parallax (robust MAD scale). Group distance = 1 / (weighted
mean parallax), valid because the group's parallax error is far below 10%.

Effect on speeds (Melnik & Dambis 2020 method): v = 4.74*mu*r and x = r*sin(l-l0), so p = dv/dx doesn't depend
on r. The specific radius a = (angular size)*r scales with r, so u = p*a scales, but e1 = -V_r*a/r doesn't,
so u-tilde = u - e1 does NOT simply scale. The fit is therefore rerun at the new r with a scaled by r/1.83,
and the shell is taken at 40 pc * r/1.83 (the same angular radius). Writes results/per_ob1_distance.md.
Usage: .venv/bin/python src/per_ob1_distance.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
R_PAPER = 1.83  # kpc, Melnik & Dambis 2020 Table 2 (short distance scale, 0.8 * Blaha & Humphreys)
SYS_UAS = 5.0  # systematic floor of the bias correction, arXiv:2612.10109


def group_parallax(plx, err, clip=3.0):
    keep = np.isfinite(plx) & np.isfinite(err)
    for _ in range(10):
        med = np.median(plx[keep])
        mad = 1.4826 * np.median(np.abs(plx[keep] - med))
        new = keep & (np.abs(plx - med) <= clip * mad)
        if (new == keep).all():
            break
        keep = new
    w = 1.0 / err[keep] ** 2
    mean = np.sum(w * plx[keep]) / np.sum(w)
    stat = 1.0 / np.sqrt(np.sum(w))
    scatter = np.std(plx[keep], ddof=1) / np.sqrt(keep.sum())
    return mean, max(stat, scatter), keep


def main():
    from expansion import fit_association
    from per_ob1_dr4 import dr4_sample
    from reproduce_per_ob1 import A, B0, L0, VR, shell_velocity

    m = dr4_sample()
    m = m[m.ruwe < 1.4]
    out = ["# Per OB1 distance from Gaia DR4 parallaxes", "",
           "| version | group parallax (mas) | distance (kpc) | stars kept / used | ratio to paper's 1.83 kpc |",
           "|---|---|---|---|---|"]
    results = {}
    for label, plx in (("raw DR4 parallax", m.parallax.values),
                       ("corrected: parallax − tentative_parallax_bias", (m.parallax - m.tentative_parallax_bias).values)):
        err = m.parallax_error.values
        mean, e, keep = group_parallax(plx, err)
        e_tot = np.hypot(e, SYS_UAS / 1000.0) if "corrected" in label else e
        d, d_lo, d_hi = 1 / mean, 1 / (mean + e_tot), 1 / (mean - e_tot)
        results[label] = d
        out.append(f"| {label} | {mean:.4f} ± {e_tot:.4f} | {d:.3f} (+{d_hi - d:.3f}/−{d - d_lo:.3f}) | "
                   f"{keep.sum()} / {len(m)} | {d / R_PAPER:.3f} |")
    nb = m.tentative_parallax_bias.isna().sum()

    d4 = dr4_sample()
    out += ["", f"Stars with no bias value: {nb}. The 3σ clip removes interlopers (see 'kept').", "",
            "## Step 3b fit rerun at each distance (DR4 proper motions, same 146 stars)", "",
            "| distance | p_l (km/s/kpc) | p_b (km/s/kpc) | ũ_l (km/s) | ũ_b (km/s) | e₁ (km/s) | V_dc at shell (km/s) |",
            "|---|---|---|---|---|---|---|"]
    for label, r in (("paper 1.83 kpc", R_PAPER),
                     (f"DR4 corrected {results['corrected: parallax − tentative_parallax_bias']:.2f} kpc",
                      results["corrected: parallax − tentative_parallax_bias"]),
                     (f"DR4 raw {results['raw DR4 parallax']:.2f} kpc", results["raw DR4 parallax"])):
        f = r / R_PAPER
        res = fit_association(d4.l.values, d4.b.values, d4["mul"].values, d4["mub"].values, L0, B0, r, A * f, VR, k=4.74)
        v, e, n = shell_velocity(d4, res, d_pc=40.0 * f, half_width_pc=3.0 * f, r=r)[:3]
        out.append(f"| {label} | {res.fit_l.slope:.1f} ± {res.fit_l.slope_err:.1f} | {res.fit_b.slope:.1f} ± "
                   f"{res.fit_b.slope_err:.1f} | {res.ut_l:.1f} ± {res.u_l_err:.1f} | {res.ut_b:.1f} ± {res.u_b_err:.1f} | "
                   f"{res.e1:.2f} | {v:.1f} ± {e:.1f} (n={n}) |")
    out += ["", "The shell is taken at the same angular radius (40 pc × r/1.83).", "",
            "Status: `new-unconfirmed`. Caveat: the Gaia team labels the DR4 bias correction tentative "
            "(arXiv:2612.02792), so the raw-parallax row is kept as the other bound."]
    (ROOT / "results/per_ob1_distance.md").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
