"""Do the FROZEN Phase 0 methods still work when stars with an empty RUWE (mostly binaries) are let in?

Pre-registered in prereg/phase0_rules.md section 14.4 (Amendment 2, 2026-12-23): 20% of stars get a parallax error x 1.3
and an extra 3 km/s of random velocity per sky axis. Fresh seeds from 800000. Runs once. The same skies without the extra
errors are run for comparison only. Synthetic sky model: src/phase0_simulate.py.

Usage: .venv/bin/python src/phase0_validate_ruwe.py [--report]   (--report: rebuild the table from the saved trials)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0_simulate as S  # noqa: E402
from phase0_expansion_mix import expansion_verdict, fit_mixture_boot  # noqa: E402
from phase0_grade import check_frozen  # noqa: E402
from phase0_groups import K, find_groups_v3  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FRAC, ERR_X, V_EXTRA = 0.20, 1.3, 3.0
SEED0, N_TRIALS = 800000, 100
CELLS = [("null, 100/deg2", 0, 0, 0, 100), ("null, 200/deg2", 0, 0, 0, 200),
         ("N=100, 1.0 kpc", 100, 1000, 30, 100), ("N=60, 1.6 kpc", 60, 1600, 30, 100),
         ("N=60, 2.3 kpc", 60, 2300, 30, 100), ("N=60, 3.5 kpc", 60, 3500, 30, 100),
         ("N=100, 2.3 kpc, not expanding", 100, 2300, 0, 100)]


def worsen(df, seed):
    """Give a random FRAC of stars (group members included) larger parallax errors and extra velocity scatter."""
    rng = np.random.default_rng([seed, 1])  # separate stream, so the underlying sky is the same as the comparison
    d, m = df.copy(), rng.random(len(df)) < FRAC
    true_scale = d.plx.values.copy()
    d.loc[m, "plx"] += rng.normal(0, d.plx_e[m] * np.sqrt(ERR_X ** 2 - 1))
    d.loc[m, "plx_e"] *= ERR_X
    for c in ("mul", "mub"):
        d.loc[m, c] += rng.normal(0, V_EXTRA, m.sum()) * true_scale[m] / K
    return d[d.plx / d.plx_e > 10].reset_index(drop=True)


def run(df, n_grp, p, seed):
    a = [df[c].values for c in ("l", "b", "plx", "plx_e", "mul", "mub")]
    g = df.grp.values
    o = dict(recovered=False, false_groups=0, expanding=False)
    for c in find_groups_v3(*a, s_min=6.0):
        if not c["accepted"]:
            continue
        m = c["members"]
        if n_grp and not o["recovered"] and g[m].mean() >= 0.5 and (g & m).sum() >= 0.5 * g.sum():
            o["recovered"] = True
            if p == 0:
                sig, _, _ = expansion_verdict(fit_mixture_boot(*a, c["centre"], c["scale"][0], seed=seed))
                o["expanding"] = bool(sig >= 3)
        else:
            o["false_groups"] += 1
    return o


def trial(cell, seed, plx_sample):
    name, n, d, p, dens = cell
    df = S.make_field(n, d, p, dens, np.random.default_rng(seed), plx_sample)
    return [dict(cell=name, N=n, p=p, seed=seed, sky=k, **run(x, n, p, seed))
            for k, x in (("worsened", worsen(df, seed)), ("comparison", df))]


TRIALS = ROOT / "data/derived/phase0_validation_ruwe_trials.csv"


def main():
    check_frozen()
    ps = np.load(ROOT / "data/derived/phase0_sim_plx_sample.npy")
    jobs = [(c, SEED0 + i * N_TRIALS + j) for i, c in enumerate(CELLS) for j in range(N_TRIALS)]
    r = pd.DataFrame(sum(Parallel(n_jobs=10)(delayed(trial)(c, s, ps) for c, s in jobs), []))
    r.to_csv(TRIALS, index=False)
    report(r)


def report(r):
    L = ["# Letting in stars with an empty RUWE: check on synthetic skies", "",
         "Rule and pass marks: `prereg/phase0_rules.md` section 14.4, pushed before this ran. Script: "
         "`src/phase0_validate_ruwe.py`. The frozen methods are unchanged. In the worsened skies, 20% of stars have a "
         f"parallax error × 1.3 and an extra 3 km/s per axis. {N_TRIALS} fields per row, seeds from {SEED0}.", "",
         "| fields | measure | pass mark | worsened skies | same skies, not worsened | verdict |", "|---|---|---|---|---|---|"]
    ok = True
    for name, n, _, p, _ in CELLS:
        def val(k):
            x = r[(r.cell == name) & (r.sky == k)]
            if n == 0:
                return (x.false_groups > 0).mean()
            return x.loc[x.recovered, "expanding"].mean() if p == 0 else x.recovered.mean()
        what, mark = (("fields with a false group", "≤ 5%") if n == 0 else
                      ("called expanding, of recovered groups", "≤ 5%") if p == 0 else ("group recovered", "≥ 90%"))
        v = val("worsened")
        good = v >= 0.90 if mark[0] == "≥" else v <= 0.05
        ok &= bool(good)
        L.append(f"| {name} | {what} | {mark} | {v:.1%} | {val('comparison'):.1%} | {'pass' if good else 'FAIL'} |")
    ex = r[(r.N > 0)].assign(f=lambda x: x.false_groups > 0).groupby(["cell", "sky"], sort=False).f.mean().unstack()
    L += ["", "**Overall: " + ("every mark passed, so the new rule is the main one.**" if ok else
          "at least one mark failed, so the old cut (RUWE < 1.4 only) stays the main result.**"), "",
          "Extra false groups in fields that also hold a planted group (reported, no pass mark; see section 13.3 item 5): "
          + "; ".join(f"{c} {x.worsened:.0%} (not worsened {x.comparison:.0%})" for c, x in ex.iterrows()) + "."]
    (ROOT / "results/phase0_validation_ruwe.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    report(pd.read_csv(TRIALS)) if "--report" in sys.argv else main()
