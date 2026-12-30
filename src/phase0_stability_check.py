"""How often does the M2 'unstable' flag (rules section 13.5) go up in rich made-up groups that truly expand?

Description only: no pass mark, and it changes no rule or grade. Made-up stars, frozen finder and frozen mixture fit.
Field stars come from src/phase0_simulate.py; the planted group is the same as there (25 pc per axis) except that its
size and internal velocity dispersion can be set. Expansion p = 60 km/s/kpc, close to the Per I fit. Seeds from 910000.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0_grade as pg  # noqa: E402
import phase0_simulate as S  # noqa: E402

DIST, P, TRIALS = 2258.0, 60.0, 12
PS = np.load(pg.ROOT / "data/derived/phase0_sim_plx_sample.npy")


def field(n, disp, rng):
    f = S.make_field(0, DIST, 0, 100, rng, PS)
    x, y, z = rng.normal(0, 25, (3, n))
    d = DIST + z
    bc = (S.BOX["b0"] + S.BOX["b1"]) / 2 + 1.0
    ml, mb = S.bulk_for(1000 / DIST)
    vl, vb = ml + P * x / 1000 + rng.normal(0, disp, n), mb + P * y / 1000 + rng.normal(0, disp, n)
    pt, pe = 1000 / d, 0.008 * np.exp(rng.normal(0, 0.35, n))
    g = pd.DataFrame(dict(l=(S.BOX["lc"] + np.degrees(x / DIST)) % 360, b=bc + np.degrees(y / DIST),
                          plx=pt + rng.normal(0, pe), plx_e=pe, mul=vl * pt / S.K + rng.normal(0, 0.003, n),
                          mub=vb * pt / S.K + rng.normal(0, 0.003, n), mul_e=0.003, mub_e=0.003, grp=True))
    return pd.concat([f, g], ignore_index=True)


def trial(a):
    n, disp, seed = a
    df = field(n, disp, np.random.default_rng(seed))
    o = dict(N=n, disp=disp, seed=seed, found=False)
    s = df.rename(columns=dict(plx="plx_c", plx_e="parallax_error"))
    rec = [c for c in pg.accepted_groups(s) if s.grp.values[c["members"]].mean() >= 0.5
           and (s.grp.values & c["members"]).sum() >= 0.5 * n]
    if not rec:
        return o
    fit = pg.m2_fit(s, rec[0], seed=seed)
    pl, pb = pg.plain_member_slopes(s, rec[0])
    o.update(found=True, p_l=fit["p_l"], p_b=fit["p_b"], p_l_e=fit["p_l_e"], p_b_e=fit["p_b_e"], plain_l=pl, plain_b=pb,
             unstable=bool(abs(pl - fit["p_l"]) > 3 * fit["p_l_e"] or abs(pb - fit["p_b"]) > 3 * fit["p_b_e"]))
    return o


if __name__ == "__main__":
    pg.check_frozen()
    jobs = [(n, s, 910000 + 1000 * i + k) for i, (n, s) in enumerate((n, s) for n in (100, 300, 500) for s in (1.2, 2.5))
            for k in range(TRIALS)]
    with ProcessPoolExecutor(5) as ex:
        r = pd.DataFrame(ex.map(trial, jobs))
    r.to_csv(pg.ROOT / "data/derived/phase0_stability_check.csv", index=False)
    for k, g in r.groupby(["N", "disp"]):
        h = g[g.found]
        if len(h):
            print(k, f"found {len(h)}/{len(g)}  unstable {int(h.unstable.astype(bool).sum())}/{len(h)}  mixture p "
                  f"{np.median(np.r_[h.p_l, h.p_b]):.1f} ± {np.median(np.r_[h.p_l_e, h.p_b_e]):.1f}  plain "
                  f"{np.median(np.r_[h.plain_l, h.plain_b]):.1f}")
        else:
            print(k, "found 0")
