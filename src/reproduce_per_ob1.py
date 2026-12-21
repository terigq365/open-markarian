"""Step 3a: reproduce Melnik & Dambis 2020 (arXiv:2002.05044) for Per OB1 on their own Gaia DR2 data.

Inputs: their Table 1 (data/derived/per_ob1_members_melnik_dambis2020.csv) and their constants
(Table 2). Pass/fail rules: prereg/phase0_reproduction_target.md (pushed before this was run).
Writes results/per_ob1_reproduction_dr2.md and results/per_ob1_reproduction_dr2.png.
Usage: .venv/bin/python src/reproduce_per_ob1.py
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from expansion import fit_association, sky_offsets, velocities

ROOT = Path(__file__).resolve().parents[1]

# Melnik & Dambis 2020, Table 2 (association constants)
L0, B0, R, A, VR = 134.70, -3.14, 1.83, 0.064, -43.2
# Published targets (Table 3, Section 3.5)
T = {"p_l": (51, 9), "p_b": (65, 10), "ut_l": (1.8, 0.6), "ut_b": (2.7, 0.6), "e1": (1.52, 0.02),
     "N": 149, "V_dc40": (5.0, 1.7)}
DUPLICATES = [("HILTNER 301", "HD 14645"), ("OOS 1781", "HD 14321")]  # same star listed twice in their Table 1
# Their Appendix lists the stars they excluded as |V'| > 50 km/s; the Per OB1 one is HD 12323.
PAPER_EXCLUDED = ["HD 12323"]


def sample(drop_duplicates=False, paper_exclusions=False):
    m = pd.read_csv(ROOT / "data/derived/per_ob1_members_melnik_dambis2020.csv")
    s = m[m["mul"].notna() & (m.n_vis > 8) & (m.RUWE < 1.4)].copy()  # Section 2 cuts
    if drop_duplicates:
        s = s[~s.name.isin([a for a, _ in DUPLICATES])]
    if paper_exclusions:
        s = s[~s.name.isin(PAPER_EXCLUDED)]
    return s


def shell_velocity(s, res, d_pc=40.0, half_width_pc=3.0):
    """Section 3.5: mean radial component of the corrected relative velocity in an annulus at d."""
    v_l, v_b = velocities(s["mul"].values, s["mub"].values, R)
    x_l, x_b = sky_offsets(s.l.values, s.b.values, L0, B0, R)  # kpc
    vlc = (v_l - res.fit_l.intercept) + VR * x_l / R
    vbc = (v_b - res.fit_b.intercept) + VR * x_b / R
    d = np.hypot(x_l, x_b) * 1000.0
    v_d = (vlc * x_l + vbc * x_b) / np.hypot(x_l, x_b)
    k = res.keep & (np.abs(d - d_pc) <= half_width_pc)
    return v_d[k].mean(), v_d[k].std(ddof=1) / np.sqrt(k.sum()), int(k.sum()), d, v_d


def verdict(val, target):
    mu, sig = target
    z = abs(val - mu) / sig
    return z, ("PASS" if z <= 1 else "FLAG" if z <= 2 else "FAIL")


def run(drop_duplicates=False, paper_exclusions=False):
    s = sample(drop_duplicates, paper_exclusions)
    res = fit_association(s.l.values, s.b.values, s["mul"].values, s["mub"].values, L0, B0, R, A, VR, k=4.74)
    return s, res


def main():
    s, res = run()
    s2, res2 = run(drop_duplicates=True)
    shell = {hw: shell_velocity(s, res, half_width_pc=hw)[:3] for hw in (3.0, 5.0)}
    _, _, _, d_all, vd_all = shell_velocity(s, res)

    rows = []
    for key, val, err in (("p_l", res.fit_l.slope, res.fit_l.slope_err), ("p_b", res.fit_b.slope, res.fit_b.slope_err),
                          ("ut_l", res.ut_l, res.u_l_err), ("ut_b", res.ut_b, res.u_b_err)):
        z, v = verdict(val, T[key])
        rows.append((key, f"{val:.1f} ± {err:.1f}", f"{T[key][0]} ± {T[key][1]}", f"{z:.2f}σ", v))
    rows.append(("e1", f"{res.e1:.2f}", "1.52 ± 0.02", "", "check"))
    rows.append(("N", f"{res.n} (outliers removed: {res.n_outliers})", "149", "", "PASS" if abs(res.n - 149) <= 3 else "FAIL"))
    for hw, (v, e, n) in shell.items():
        z, _ = verdict(v, T["V_dc40"])
        rows.append((f"V_dc at 40 pc (±{hw:.0f} pc)", f"{v:.1f} ± {e:.1f} (n={n})", "5.0 ± 1.7", f"{z:.2f}σ", "secondary"))

    primary = [r[4] for r in rows if r[0] in ("p_l", "p_b")]
    overall = "FAIL" if "FAIL" in primary else "FLAG" if "FLAG" in primary else "PASS"
    if rows[5][4] == "FAIL":
        overall = "FAIL"

    md = ["# Step 3a: Per OB1 reproduction on Gaia DR2 (Melnik & Dambis 2020)", "",
          "Data: the paper's own Table 1 (Gaia DR2), with cuts n_vis > 8, RUWE < 1.4 and |V'| ≤ 50 km/s. "
          "Constants from their Table 2: l0 = 134.70°, b0 = −3.14°, r = 1.83 kpc, a = 0.064 kpc, V_r = −43.2 km/s. "
          "Rules: `prereg/phase0_reproduction_target.md`.", "",
          "| quantity | ours | published | difference | verdict |", "|---|---|---|---|---|"]
    md += [f"| {a} | {b} | {c} | {d} | {e} |" for a, b, c, d, e in rows]
    md += ["", f"**Overall (primary targets p_l, p_b and N): {overall}**", "",
           "Sensitivity: the paper's table lists two stars twice (Hiltner 301 = HD 14645; OOS 1781 = HD 14321). "
           f"Without the duplicates: p_l = {res2.fit_l.slope:.1f} ± {res2.fit_l.slope_err:.1f}, "
           f"p_b = {res2.fit_b.slope:.1f} ± {res2.fit_b.slope_err:.1f} km/s/kpc, N = {res2.n}.", ""]
    s3, res3 = run(paper_exclusions=True)
    v3, e3, n3 = shell_velocity(s3, res3)[:3]
    md += ["## Diagnostic (not the official result)", "",
           "The paper's Appendix lists the stars it excluded as |V'| > 50 km/s; for Per OB1 that is **HD 12323**. "
           "Measured against the median, mean or fitted group velocity, our code finds HD 12323 at V_b' ≈ −42 to −43 km/s, "
           "under the 50 km/s cut, so the pre-registered rule keeps it. Removing it, as the paper documents:", "",
           f"- p_l = {res3.fit_l.slope:.1f} ± {res3.fit_l.slope_err:.1f} (paper 51 ± 9)",
           f"- p_b = {res3.fit_b.slope:.1f} ± {res3.fit_b.slope_err:.1f} (paper 65 ± 10)",
           f"- ũ_l = {res3.ut_l:.1f}, ũ_b = {res3.ut_b:.1f} km/s (paper 1.8, 2.7)",
           f"- N = {res3.n} (paper 149)",
           f"- shell V_dc at 40 pc = {v3:.1f} ± {e3:.1f} km/s, n = {n3} (paper 5.0 ± 1.7): still not reproduced", "",
           "Open questions: (1) which reference velocity puts HD 12323 above 50 km/s in the paper; "
           "(2) how the paper defined the shell velocity V_dc. Our reading of Section 3.5 gives about 1.4 km/s, not 5.0.", "",
           "Status of these numbers: `reproduced` (a published result recomputed from the same data). Nothing here is new."]
    (ROOT / "results/per_ob1_reproduction_dr2.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))

    x_l, x_b = sky_offsets(s.l.values, s.b.values, L0, B0, R)
    v_l, v_b = velocities(s["mul"].values, s["mub"].values, R, k=4.74)
    k = res.keep
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), constrained_layout=True)
    for a_, x, v, fit, lab in ((ax[0], x_l, v_l, res.fit_l, "l"), (ax[1], x_b, v_b, res.fit_b, "b")):
        a_.scatter(x[k] * 1000, v[k], s=12, c="C0", label=f"members (N={k.sum()})")
        if (~k).any():
            a_.scatter(x[~k] * 1000, v[~k], s=20, marker="x", c="C3", label="excluded (|V'|>50 km/s)")
        xx = np.linspace(x[k].min(), x[k].max(), 2)
        a_.plot(xx * 1000, fit.intercept + fit.slope * xx, "k-",
                label=f"fit: p_{lab} = {fit.slope:.0f} ± {fit.slope_err:.0f} km/s/kpc")
        a_.set(xlabel=f"r·sin({lab} − {lab}0) (pc)", ylabel=f"v_{lab} (km/s)",
               title=f"Velocity vs position along {lab}  (paper: p_{lab} = {T['p_' + lab][0]} ± {T['p_' + lab][1]})")
        a_.legend(fontsize=8)
    a_ = ax[2]
    a_.scatter(d_all[k], vd_all[k], s=10, c="0.6", label="stars")
    bins = np.arange(0, 160, 10)
    idx = np.digitize(d_all[k], bins)
    mids = [(bins[i - 1] + 5) for i in range(1, len(bins)) if (idx == i).sum() >= 3]
    means = [vd_all[k][idx == i].mean() for i in range(1, len(bins)) if (idx == i).sum() >= 3]
    a_.plot(mids, means, "C0o-", label="mean in 10 pc rings")
    a_.axvline(40, color="C3", ls="--", lw=1, label="shell radius 40 pc (paper)")
    a_.axhline(5.0, color="C3", ls=":", lw=1, label="paper V_dc = 5.0 km/s")
    a_.set(ylim=(-25, 25), xlabel="distance from centre d (pc)", ylabel="outward velocity V_dc (km/s)",
           title="Outward velocity vs distance (secondary target)")
    a_.legend(fontsize=8)
    fig.suptitle("Step 3a: Per OB1 on Gaia DR2, reproducing Melnik & Dambis 2020", fontsize=13)
    fig.savefig(ROOT / "results/per_ob1_reproduction_dr2.png", dpi=130)


if __name__ == "__main__":
    main()
