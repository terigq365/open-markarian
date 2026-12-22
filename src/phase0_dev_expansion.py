"""Development check (seeds 200-229, never used for validation): why is expansion biased low on finder members?
Compares p from (A) the true planted members, (B) the frozen finder's velocity-window members, (C) the finder's
sky+distance window with no velocity cut (plain least squares), (D) the mixture model on the same window as C."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from joblib import Parallel, delayed
sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0_simulate as S
from phase0_groups import find_groups_v3, features
from phase0_expansion_mix import fit_mixture, window
from expansion import ols
ROOT = Path(__file__).resolve().parents[1]

def p_ols(xl, xb, vl, vb):
    fl, fb = ols(xl, vl), ols(xb, vb)
    return fl.slope, fb.slope, fl.slope_err, fb.slope_err

def one(n, dist, p, seed, plx_sample):
    rng = np.random.default_rng(seed)
    df = S.make_field(n, dist, p, 100, rng, plx_sample)
    l, b, plx, pe = df.l.values, df.b.values, df.plx.values, df.plx_e.values
    kept = find_groups_v3(l, b, plx, pe, df["mul"].values, df["mub"].values, s_min=6.0)
    g = df.grp.values
    best = [c for c in kept if c["accepted"] and g[c["members"]].mean() >= 0.5]
    if not best:
        return None
    c = best[0]; cen = c["centre"]
    _, vl, vb, d = features(l, b, plx, df["mul"].values, df["mub"].values)
    xl = cen[2] * np.radians((l - cen[0] + 180) % 360 - 180) / 1000
    xb = cen[2] * np.radians(b - cen[1]) / 1000
    out = dict(seed=seed, N=n, d=dist, p_true=p)
    for tag, m in (("A_true", g), ("B_window", c["members"])):
        out[tag + "_pl"], out[tag + "_pb"], *_ = p_ols(xl[m], xb[m], vl[m], vb[m])
    sp = c["scale"][0]
    win, *_ = window(l, b, d, plx, pe, cen, sp)
    out["C_nocut_pl"], out["C_nocut_pb"], *_ = p_ols(xl[win], xb[win], vl[win], vb[win])
    fit = fit_mixture(l, b, plx, pe, df["mul"].values, df["mub"].values, cen, sp)
    out.update(D_mix_pl=fit["p_l"], D_mix_pb=fit["p_b"], D_mix_pl_e=fit["p_l_e"], D_mix_pb_e=fit["p_b_e"],
               n_win=fit["n_win"], n_eff=fit["n_eff"], planted_in_win=int((g & win).sum()), f=fit["f"], s=fit["s"])
    return out

if __name__ == "__main__":
    ps = np.load(ROOT / "data/derived/phase0_sim_plx_sample.npy")
    jobs = [(100, 2300, 30, 200 + k) for k in range(15)] + [(100, 2300, 0, 215 + k) for k in range(15)]
    rows = [r for r in Parallel(n_jobs=10)(delayed(one)(*j, ps) for j in jobs) if r]
    r = pd.DataFrame(rows)
    r.to_csv(ROOT / "data/derived/phase0_dev_expansion.csv", index=False)
    pd.set_option("display.width", 200)
    print(r.groupby("p_true")[[c for c in r.columns if c.endswith(("_pl", "_pb"))] + ["n_win", "n_eff", "planted_in_win", "s"]].median().round(1).T.to_string())
