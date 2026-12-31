"""PRIVATE, DEVELOPMENT: compare search settings on the same skies. Every variant sees identical stars and identical shuffles.
Usage: phase0b_dev_loose.py SEED0 N_FIELDS PROCS"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import betainc
sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0b_finder as P, phase0b_sim as S, phase0b_stress as T  # noqa: E402,E401
SVS = (1.5, 2.25, 3.0)
# variant: {(sp index, sv index): (minimum stars, minimum local score)}
base = {(i, j): (20, 4) for i in range(3) for j in (0, 2) if (i, j) != (2, 2)}
VAR = {"B now": base, "C +40pc/2.25,n20": {**base, (2, 1): (20, 4)}, "D +40pc/2.25,n25": {**base, (2, 1): (25, 4)},
       "E +40pc/2.25,n25,L6": {**base, (2, 1): (25, 6)}, "F +40pc/3,n30,L6": {**base, (2, 2): (30, 6)},
       "G small n15,L5 +D": {**{k: ((15, 5) if k[0] < 2 else v) for k, v in base.items()}, (2, 1): (25, 5)},
       "H small n12,L6 +E": {**{k: ((12, 6) if k[0] < 2 else (20, 6)) for k, v in base.items()}, (2, 1): (25, 6)}}
CASES = [("T", c) for c in T.CASES] + [("S", c) for c in ("20 at 0.3 kpc", "25 at 1.5 kpc", "40 at 1.5 kpc", "40 at 2.5 kpc", "60 at 2.5 kpc", "Orion-like 80 at 0.4 kpc")]


def table(F, v):
    """score and count for every scale and star"""
    s, n = np.zeros((3, 3, F.n)), np.zeros((3, 3, F.n), int)
    r2 = ((v[F.pi] - v[F.pj]) ** 2).sum(1)
    for j, sv in enumerate(SVS):
        near = np.flatnonzero(r2 <= (2 * sv) ** 2); pi = F.pi[near]; k = np.bincount(pi, minlength=F.n) - 1
        for i in range(3):
            m = np.bincount(pi[F.pr[i][near]], minlength=F.n) - 1; ok = (m + 1 >= 12) & (F.q[i] < .9); p = np.ones(F.n)
            p[ok] = betainc(m[ok], k[ok] - m[ok] + 1, F.q[i][ok]); s[i, j] = -np.log10(np.maximum(p, 1e-300)); n[i, j] = m + 1
    return s, n


def best(s, n, var):
    b, a = np.zeros(s.shape[2]), np.zeros((s.shape[2], 2), int)
    for (i, j), (nm, _) in var.items():
        x = np.where(n[i, j] >= nm, s[i, j], 0); m = x > b; b[m] = x[m]; a[m] = i, j
    return b, a


def one(a):
    k, c, seed, plx = a
    rng = np.random.default_rng(seed); arr, g = (T.sky if k == "T" else S.sky)(c, rng, plx)
    F = P.Field(*arr); order = np.argsort(F.d); thr = dict.fromkeys(VAR, 0.)
    for _ in range(99):
        off = rng.integers(0, P.BLOCK); perm = np.arange(F.n)
        for q in range(-off, F.n, P.BLOCK):
            ix = order[max(q, 0):q + P.BLOCK]; perm[ix] = rng.permutation(ix)
        t = table(F, F.v[perm])
        for nm, var in VAR.items():
            thr[nm] = max(thr[nm], best(*t, var)[0].max())
    t = table(F, F.v); out = []
    P.SV = SVS                                                  # local_score and scales use the same list
    for nm, var in VAR.items():
        s, arg = best(*t, var); used = np.zeros(F.n, bool); ms = []
        for x in np.argsort(-s):
            if s[x] <= thr[nm]: break
            i, j = arg[x]; mem = F.reg[i][x] & (((F.v - F.v[x]) ** 2).sum(1) <= (2 * SVS[j]) ** 2)
            if used[x] or (mem & used).sum() > .2 * mem.sum(): continue
            used |= mem
            if P.local_score(F, dict(centre=int(x), scale=(P.SP[i], SVS[j])), 3) >= var[(int(i), int(j))][1]: ms.append(mem)
        fo, fa = S.tally(ms, g, int(g.max())); out.append(dict(case=c, seed=seed, var=nm, target=1 in fo, false=fa > 0))
    return out


if __name__ == "__main__":
    s0, nf, pr = map(int, sys.argv[1:4]); plx = np.load(Path(__file__).resolve().parents[1] / "data/derived/phase0_sim_plx_sample.npy")
    with ProcessPoolExecutor(pr) as ex:
        r = pd.DataFrame([y for x in ex.map(one, [(k, c, s0 + 1000 * i + f, plx) for f in range(nf) for i, (k, c) in enumerate(CASES)]) for y in x])
    r.to_csv(Path(__file__).with_name(f"phase0b_dev_loose_{s0}.csv"), index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    r["case"] = r.case.str[:14]
    print("target found %\n", (100 * r.pivot_table(index="var", columns="case", values="target", sort=False)).round().iloc[:, 3:].to_string())
    print("skies with a false group %\n", (100 * r.pivot_table(index="var", columns="case", values="false", sort=False)).round().to_string())
