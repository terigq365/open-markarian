"""PRIVATE PROTOTYPE: made-up skies for the Phase 0B finder, with old v3 finder run on the same skies for comparison.
Skies are smooth in motion (solar motion, Oort rotation A = 15.3, B = -11.9 km/s/kpc [Bovy 2017, arXiv:1610.07610],
two-part velocity spread) but PATCHY on the sky (dust-like holes and clumps with no shared motion).
Usage: phase0b_sim.py SEED0 N_FIELDS [scenario substring]"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent)); sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from phase0b_finder import Field, accepted  # noqa: E402
from phase0_groups import K, U_SUN, V_SUN, W_SUN, find_groups_v3  # noqa: E402

N_SHUF = 99
# name, field stars, planted groups [(N, dist pc, size pc, sigma_v)], box half-width deg
SC = {
 "null smooth": (1200, [], 6, 0), "null patchy": (1200, [], 6, 1), "null patchy sparse": (400, [], 6, 1),
 "null patchy dense": (2400, [], 6, 1),
 "Orion-like 80 at 0.4 kpc": (700, [(80, 400, 25, 2.0)], 12, 1), "40 at 0.4 kpc": (700, [(40, 400, 15, 2.0)], 10, 1),
 "20 at 0.3 kpc": (200, [(20, 300, 12, 2.0)], 6, 1), "40 at 0.7 kpc": (1200, [(40, 700, 20, 2.0)], 7, 1),
 "25 at 1.5 kpc": (1200, [(25, 1500, 20, 2.0)], 6, 1), "40 at 1.5 kpc": (1200, [(40, 1500, 20, 2.0)], 6, 1),
 "40 at 2.5 kpc": (1200, [(40, 2500, 25, 2.5)], 6, 1), "60 at 2.5 kpc": (1200, [(60, 2500, 25, 2.5)], 6, 1),
 "crowded: 5 groups": (1200, [(60, 1500, 20, 2.), (40, 1100, 20, 2.), (50, 1900, 20, 2.), (40, 900, 15, 2.), (60, 2400, 25, 2.5)], 7, 1),
}


def bulk(l, b, d):
    lr, br = np.radians(l), np.radians(b); dk = d / 1000
    vl = dk * (15.3 * np.cos(2 * lr) - 11.9) * np.cos(br) - (-np.sin(lr) * U_SUN + np.cos(lr) * V_SUN)
    vb = -dk * 15.3 * np.sin(2 * lr) * np.sin(br) * np.cos(br) - (-np.sin(br) * np.cos(lr) * U_SUN - np.sin(br) * np.sin(lr) * V_SUN + np.cos(br) * W_SUN)
    return vl, vb


def sky(sc, rng, plx_s):
    n, grps, hw, patchy = SC[sc]
    lc, bc = rng.uniform(0, 360), rng.uniform(-3, 3)
    m = n * 6
    x, y = rng.uniform(-hw, hw, m), rng.uniform(-hw, hw, m)
    d = 1000 / (rng.choice(plx_s, m) * np.exp(rng.normal(0, .15, m)))
    w = np.ones(m)
    if patchy:
        for _ in range(12):   # dust-like: multiply the density by 0.2-3 in blobs, beyond a random distance
            cx, cy, r = rng.uniform(-hw, hw), rng.uniform(-hw, hw), rng.uniform(.4, 2.5)
            w *= np.where((np.hypot(x - cx, y - cy) < r) & (d > rng.uniform(200, 2500)), rng.choice([.2, .4, 2., 3.]), 1)
    k = rng.choice(m, n, replace=False, p=w / w.sum())
    l, b, d = lc + x[k], bc + y[k], d[k]
    vl, vb = bulk(l, b, d)
    s = np.where(rng.random(n) < .25, 20., 8.)
    vl, vb = vl + rng.normal(0, s), vb + rng.normal(0, s * .7)
    g = np.zeros(n, int)
    for i, (N, D, size, sv) in enumerate(grps, 1):
        gx, gy = rng.uniform(-hw * .6, hw * .6, 2)
        X = rng.normal(0, size, (3, N)); pec = rng.normal(0, 5, 2); p = rng.choice([0, 30., 60.]) / 1000
        gd = D + X[2]; gl, gb = lc + gx + np.degrees(X[0] / D), bc + gy + np.degrees(X[1] / D)
        bl, bb = bulk(gl, gb, gd)
        l, b, d = np.r_[l, gl], np.r_[b, gb], np.r_[d, gd]
        vl, vb = np.r_[vl, bl + pec[0] + p * X[0] + rng.normal(0, sv, N)], np.r_[vb, bb + pec[1] + p * X[1] + rng.normal(0, sv, N)]
        g = np.r_[g, np.full(N, i)]
    pe = np.maximum(.008 * np.exp(rng.normal(0, .35, len(l))), .004)
    plx = 1000 / d + rng.normal(0, pe)
    mul, mub = vl / (K * d / 1000) + rng.normal(0, .004, len(l)), vb / (K * d / 1000) + rng.normal(0, .004, len(l))
    ok = plx / pe > 10
    return (l[ok] % 360, b[ok], plx[ok], pe[ok], mul[ok], mub[ok]), g[ok]


def tally(groups, g, ng):
    found, false = set(), 0
    for m in groups:
        c = np.bincount(g[m], minlength=ng + 1)
        t = c[1:].argmax() + 1 if ng else 0
        if ng and c[t] >= .5 * m.sum():
            found.add(int(t))
        elif not ng or c[1:].sum() < .3 * m.sum():
            false += 1
    return found, false


def one(a):
    sc, seed, plx_s = a
    rng = np.random.default_rng(seed)
    arr, g = sky(sc, rng, plx_s); ng = len(SC[sc][1])
    fo, fa = tally([x["members"] for x in accepted(Field(*arr), rng)], g, ng)
    old = [c["members"] for c in find_groups_v3(*arr, s_min=6.0) if c["accepted"]]
    oo, oa = tally(old, g, ng)
    return dict(sc=sc, seed=seed, n=len(g), new_target=1 in fo, new_n=len(fo), new_false=fa,
                old_target=1 in oo, old_n=len(oo), old_false=oa)


if __name__ == "__main__":
    s0, nf = int(sys.argv[1]), int(sys.argv[2]); sub = sys.argv[3] if len(sys.argv) > 3 else ""
    plx_s = np.load(Path(__file__).resolve().parents[1] / "data/derived/phase0_sim_plx_sample.npy")
    jobs = [(sc, s0 + 1000 * i + k, plx_s) for i, sc in enumerate(SC) if sub in sc for k in range(nf)]
    with ProcessPoolExecutor(5) as ex:
        r = pd.DataFrame(ex.map(one, jobs, chunksize=1))
    r.to_csv(Path(__file__).with_name(f"phase0b_sim_{s0}.csv"), index=False)
    for sc, q in r.groupby("sc", sort=False):
        print(f"{sc:26s} n={len(q):3d} stars={q.n.median():.0f} | target found new {q.new_target.mean():4.0%} old {q.old_target.mean():4.0%}"
              f" | groups/field new {q.new_n.mean():.1f} old {q.old_n.mean():.1f} | fields with false group new {(q.new_false>0).mean():4.0%} old {(q.old_false>0).mean():4.0%}", flush=True)
