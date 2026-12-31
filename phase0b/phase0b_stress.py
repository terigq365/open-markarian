"""PRIVATE PROTOTYPE: skies made to break the Phase 0B finder. No planted compact group in the "stream" skies, so anything
found there is false. Streaming: smooth random velocity waves (wavelength 200-800 pc, amplitude AMP km/s) followed by all
stars, with a cold (4 km/s) spread for 75% of them and patchy sky density. Usage: phase0b_stress.py SEED0 N_FIELDS PART(0/1)"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0b_sim as S  # noqa: E402
from phase0b_finder import Field, accepted  # noqa: E402
from phase0_groups import K, find_groups_v3  # noqa: E402
CASES = {"stream 3 km/s": (3, 0, 0), "stream 6 km/s": (6, 0, 0), "stream 10 km/s": (10, 0, 0),
         "loose 60 stars, 50 pc, 1.5 kpc": (3, 60, 50), "clumpy 60 stars, 3 clumps, 1.5 kpc": (3, 60, -30)}


def sky(case, rng, plx_s):
    amp, N, size = CASES[case]
    S.SC["_"] = (1200, [], 6, 1)
    (l, b, plx, pe, mul, mub), g = S.sky("_", rng, plx_s)
    l0 = l[0]; x = (l - l0 + 180) % 360 - 180; d = 1000 / plx
    vl, vb = S.bulk(l, b, d); s = np.where(rng.random(len(l)) < .25, 15., 4.)
    vl, vb = vl + rng.normal(0, s), vb + rng.normal(0, s)
    if N:
        D = 1500; X = rng.normal(0, abs(size), (3, N)); pec = rng.normal(0, 5, 2)
        if size < 0:
            X = rng.normal(0, 30, (3, 3))[:, rng.integers(0, 3, N)] + rng.normal(0, 8, (3, N))
        gl, gb, gd = np.median(x) + np.degrees(X[0] / D), np.median(b) + np.degrees(X[1] / D), D + X[2]
        bl, bb = S.bulk(l0 + gl, gb, gd)
        x, b, d = np.r_[x, gl], np.r_[b, gb], np.r_[d, gd]
        vl, vb = np.r_[vl, bl + pec[0] + .03 * X[0] + rng.normal(0, 2, N)], np.r_[vb, bb + pec[1] + .03 * X[1] + rng.normal(0, 2, N)]
        g = np.r_[g, np.ones(N, int)]
        pe = np.r_[pe, np.maximum(.008 * np.exp(rng.normal(0, .35, N)), .004)]
    P = np.c_[d * np.radians(x), d * np.radians(b), d]
    for v in (vl, vb):
        for _ in range(4):
            k = rng.normal(size=3); k *= 2 * np.pi / rng.uniform(200, 800) / np.linalg.norm(k)
            v += amp / np.sqrt(2) * np.sin(P @ k + rng.uniform(0, 6.283))    # 4 waves: rms = amp on each axis
    plx = 1000 / d + rng.normal(0, pe * .3)
    ok = plx / pe > 10
    f = K * d / 1000
    return ((l0 + x)[ok] % 360, b[ok], plx[ok], pe[ok], (vl / f)[ok], (vb / f)[ok]), g[ok]


def one(a):
    case, seed, plx_s = a
    rng = np.random.default_rng(seed); arr, g = sky(case, rng, plx_s); ng = int(CASES[case][1] > 0)
    G = accepted(Field(*arr), rng)
    fo, fa = S.tally([x["members"] for x in G], g, ng)
    oo, oa = S.tally([c["members"] for c in find_groups_v3(*arr, s_min=6.0) if c["accepted"]], g, ng)
    return dict(sc=case, seed=seed, n=len(g), top=G[0]["score"] if G else 0, new_target=1 in fo, new_false=fa,
                old_target=1 in oo, old_false=oa)


if __name__ == "__main__":
    s0, nf, part = map(int, sys.argv[1:4])
    plx_s = np.load(Path(__file__).resolve().parents[1] / "data/derived/phase0_sim_plx_sample.npy")
    jobs = [(c, s0 + 1000 * i + k, plx_s) for i, c in enumerate(CASES) if i % 2 == part for k in range(nf)]
    with ProcessPoolExecutor(5) as ex:
        r = pd.DataFrame(ex.map(one, jobs))
    r.to_csv(Path(__file__).with_name(f"phase0b_stress_{s0}_{part}.csv"), index=False)
    for c, q in r.groupby("sc", sort=False):
        print(f"{c:36s} n={len(q)} | target new {q.new_target.mean():4.0%} old {q.old_target.mean():4.0%} | false: fields new {(q.new_false>0).mean():4.0%} old {(q.old_false>0).mean():4.0%}, groups/field new {q.new_false.mean():.2f} old {q.old_false.mean():.2f} | top score {q.top.median():.1f}")
