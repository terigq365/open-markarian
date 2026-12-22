"""Final validation of the FROZEN Phase 0 group finder (src/phase0_groups.py find_groups_v3, S_min = 6.0).

Pre-registered in DECISIONS.md (frozen 2026-12-21, commit 25774f4): fresh seeds 500000-599999, grid of member count x
distance, null fields, and a p = 0 false-expansion control. Runs once. Synthetic sky model: src/phase0_simulate.py.

Outputs: data/derived/phase0_validation_trials.csv, results/phase0_method_validation.md, results/phase0_method_validation.png
"""
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parent))
from expansion import fit_association  # noqa: E402
import phase0_simulate as S  # noqa: E402
from phase0_groups import SIG_POS_MAX, SIG_V_MAX, find_groups_v3  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FROZEN_SHA = "2d13321891210d7bcb08d8c22fe2f464b9f6a8b713864e542fbde2396e326dfa"
S_MIN = 6.0
SEED0 = 500000
NS, DS = (25, 40, 60, 100, 150), (1000, 1600, 2300, 3000, 3500)


def cells():
    out = []
    for n in NS:
        for d in DS:
            out.append((f"N={n}, d={d / 1000:.1f} kpc", n, d, 30, 100, 20))
    out += [("null, 100/deg2", 0, 0, 0, 100, 50), ("null, 200/deg2", 0, 0, 0, 200, 50),
            ("N=100, d=2.3 kpc, p=0", 100, 2300, 0, 100, 20)]
    return out


def trial(cell, seed, plx_sample):
    name, n_grp, dist, p, dens, _ = cell
    rng = np.random.default_rng(seed)
    df = S.make_field(n_grp, dist, p, dens, rng, plx_sample)
    kept = find_groups_v3(df.l.values, df.b.values, df.plx.values, df.plx_e.values, df["mul"].values,
                          df["mub"].values, s_min=S_MIN)
    n_pl = int(df.grp.sum())
    o = dict(cell=name, N=n_grp, d_true=dist, p_true=p, dens=dens, seed=seed, n_stars=len(df), recovered=False,
             false_groups=0)
    for c in kept:
        if not c["accepted"]:
            continue
        m = c["members"]
        pur, comp = df.grp[m].mean(), (df.grp & m).sum() / max(n_pl, 1)
        if n_pl and pur >= 0.5 and comp >= 0.5 and not o["recovered"]:
            s = df[m]
            r = 1 / np.average(s.plx, weights=1 / s.plx_e ** 2)
            l0, b0 = c["centre"][0], c["centre"][1]
            a = np.sqrt(np.mean(np.radians((s.l - l0 + 180) % 360 - 180) ** 2 + np.radians(s.b - b0) ** 2)) * r
            res = fit_association(s.l.values, s.b.values, s["mul"].values, s["mub"].values, l0, b0, r, a, 0.0)
            sig = max(res.ut_l / res.u_l_err, res.ut_b / res.u_b_err)
            o.update(recovered=True, S=c["S"], n_mem=int(m.sum()), purity=pur, completeness=comp, d_rec=1000 * r,
                     p_l=res.fit_l.slope, p_l_e=res.fit_l.slope_err, p_b=res.fit_b.slope, p_b_e=res.fit_b.slope_err,
                     exp_sig=sig, expanding=bool(sig >= 3))
        else:
            o["false_groups"] += 1
    return o


def main():
    sha = hashlib.sha256((ROOT / "src/phase0_groups.py").read_bytes()).hexdigest()
    assert sha == FROZEN_SHA, f"group finder changed since freeze: {sha}"
    plx_sample = np.load(ROOT / "data/derived/phase0_sim_plx_sample.npy")
    jobs, seed = [], SEED0
    for c in cells():
        for _ in range(c[5]):
            jobs.append((c, seed))
            seed += 1
    assert seed < 600000
    rows = Parallel(n_jobs=10)(delayed(trial)(c, s, plx_sample) for c, s in jobs)
    r = pd.DataFrame(rows)
    r.to_csv(ROOT / "data/derived/phase0_validation_trials.csv", index=False)
    report(r)


def report(r):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    grid = r[r.N.isin(NS) & (r.p_true == 30)]
    rec = grid.pivot_table(index="N", columns="d_true", values="recovered", aggfunc="mean")
    fp = r.groupby("cell").false_groups.apply(lambda x: (x > 0).mean())
    L = ["# Phase 0 group finder: final validation on synthetic skies", "",
         "Frozen code `src/phase0_groups.py` (SHA-256 " + FROZEN_SHA[:16] + "…), S_min = 6.0, fresh seeds from 500000, "
         "pre-registered in DECISIONS.md before this ran. Synthetic sky: `src/phase0_simulate.py` (calibrated on the "
         "already-seen Per OB1 field; planted groups 25 pc per axis, 2.5 km/s internal dispersion, bulk velocity equal "
         "to the field median at their distance). Script: `src/phase0_validate.py`.", "",
         "## Fields with any false group (pass mark ≤ 5%)", "", "| fields | false-group rate | pass |", "|---|---|---|"]
    for name in fp.index:
        L.append(f"| {name} ({(r.cell == name).sum()}) | {fp[name]:.0%} | {'yes' if fp[name] <= 0.05 else 'NO'} |")
    allfp = (r.false_groups > 0).mean()
    L += ["", f"All {len(r)} fields: {allfp:.1%} have at least one false group.", "",
          "## Recovery of planted expanding groups (p = 30 km/s/kpc), 20 fields per cell", "",
          "| hot members \\ distance | " + " | ".join(f"{d / 1000:.1f} kpc" for d in DS) + " |",
          "|---|" + "---|" * len(DS)]
    for n in NS:
        L.append(f"| {n} | " + " | ".join(f"{rec.loc[n, d]:.0%}" for d in DS) + " |")
    L += ["", "Pass mark: ≥ 90% for N ≥ 40 at ≤ 2.5 kpc (cells 40–150 × 1.0–2.3 kpc):", ""]
    sub = rec.loc[[n for n in NS if n >= 40], [d for d in DS if d <= 2500]]
    fails = [(n, d) for n in sub.index for d in sub.columns if sub.loc[n, d] < 0.9]
    L.append("**PASS**" if not fails else "**FAIL** in " + ", ".join(f"N={n} at {d / 1000:.1f} kpc ({sub.loc[n, d]:.0%})"
                                                                     for n, d in fails))
    ok = grid[grid.recovered]
    L += ["", "## Quality of recovered groups (medians)", "",
          "| hot members | purity | completeness | distance error | expansion detected (≥ 3σ) | median p_l, p_b (true 30) |",
          "|---|---|---|---|---|---|"]
    for n in NS:
        g = ok[ok.N == n]
        if len(g):
            derr = np.median(np.abs(g.d_rec / g.d_true - 1))
            L.append(f"| {n} | {g.purity.median():.2f} | {g.completeness.median():.2f} | {derr:.1%} | "
                     f"{g['expanding'].mean():.0%} of {len(g)} | {g.p_l.median():.1f}, {g.p_b.median():.1f} |")
    z = r[(r.cell == "N=100, d=2.3 kpc, p=0") & r.recovered]
    L += ["", "## False-expansion control (N = 100, 2.3 kpc, p = 0)", "",
          f"Recovered {len(z)}/20; graded expanding (≥ 3σ): {int(z['expanding'].sum())}/{len(z)}; "
          f"median p_l, p_b = {z.p_l.median():.1f}, {z.p_b.median():.1f} km/s/kpc.", "",
          "## Detection limit (for the rules amendment)", "",
          "Cells with recovery ≥ 90%: " + ", ".join(f"N={n} at {d / 1000:.1f} kpc" for n in NS for d in DS
                                                     if rec.loc[n, d] >= 0.9) + ".",
          "Outside these cells, a missing group is reported as **below detection limit**, never as evidence that the "
          "association isn't real.", "",
          "## Limits of this test", "",
          "- The synthetic field is a model calibrated on one region (Per OB1). Real fields differ in density, extinction "
          "and kinematic structure, so these rates are guides, not guarantees.",
          "- Planted groups are round Gaussians. Real associations are clumpy and elongated.",
          "- The bulk velocity equals the field median, the hardest case for kinematic detection."]
    (ROOT / "results/phase0_method_validation.md").write_text("\n".join(L) + "\n")
    fig, ax = plt.subplots(figsize=(6, 4.2))
    im = ax.imshow(rec.values, origin="lower", cmap="viridis", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(DS)), [f"{d / 1000:.1f}" for d in DS])
    ax.set_yticks(range(len(NS)), [str(n) for n in NS])
    for i in range(len(NS)):
        for j in range(len(DS)):
            v = rec.values[i, j]
            ax.text(j, i, f"{v:.0%}", ha="center", va="center", color="white" if v < 0.6 else "black", fontsize=9)
    ax.set_xlabel("distance (kpc)")
    ax.set_ylabel("hot members (G < 13)")
    ax.set_title(f"Planted groups recovered (false-group fields: {allfp:.1%})")
    fig.colorbar(im, ax=ax, label="recovery rate")
    fig.tight_layout()
    fig.savefig(ROOT / "results/phase0_method_validation.png", dpi=130)
    print("\n".join(L))


if __name__ == "__main__":
    main()
