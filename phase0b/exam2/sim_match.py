"""Old and new matching rule on made-up skies where the truth is known. New seeds 30,000,000+."""
import sys, os
from concurrent.futures import ProcessPoolExecutor
sys.path[:0] = ["phase0b", "src", "phase0b/exam2"]
import numpy as np, pandas as pd
import phase0b_sim as S, phase0b_realsky as P
from match2 import credit, K
h = None
def one(a):
    seed, plx_s = a; rng = np.random.default_rng(seed)
    (l, b, plx, pe, mul, mub), g = S.sky("crowded: 5 groups", rng, plx_s)
    s = pd.DataFrame(dict(l=l, b=b, plx_c=plx, parallax_error=pe, mul=mul, mub=mub)); F = P.Field(*(s[c].to_numpy(float) for c in ("l", "b", "plx_c", "parallax_error", "mul", "mub")))
    acc = P.accepted(F, rng); gs = [P.group_values(s, x) for x in acc]; tr = [np.bincount(g[x["members"]], minlength=6) for x in acc]; own = [int(t[1:].argmax() + 1) if t[1:].max() >= .5 * t.sum() else 0 for t in tr]
    l0 = np.median((l - l[0] + 180) % 360 - 180) + l[0]; T = []
    for i in range(1, 6):
        m = g == i; D = 1000 / np.average(plx[m], weights=1 / pe[m] ** 2) * (1 + rng.normal(0, .015)); T.append((i, l[0] + np.median((l[m] - l[0] + 180) % 360 - 180), np.median(b[m]), D, np.median(mul[m]), np.median(mub[m])))
    n = 40; D = rng.uniform(600, 3000, n); L = l0 + rng.uniform(-7, 7, n); B = np.median(b) + rng.uniform(-7, 7, n); vl, vb = S.bulk(L, B, D)   # decoys: listed clusters with no hot stars in the sky
    T += [(0, L[i], B[i], D[i], (vl[i] + rng.normal(0, 5)) / (K * D[i] / 1000), (vb[i] + rng.normal(0, 5)) / (K * D[i] / 1000)) for i in range(n)]
    c = pd.DataFrame(T, columns=["t", "l", "b", "dist50", "mul", "mub"]); r = dict(seed=seed, groups=len(gs))
    oldm = np.array([np.asarray(P.matches(v, c)) for v in gs]) if gs else np.zeros((0, len(c)), bool)
    found = {o for o in own if o}; r["findable"] = len(found)
    r["old_true"] = sum(any(oldm[k, i - 1] and own[k] == i for k in range(len(gs))) for i in found); r["old_false"] = int(sum(oldm[:, j].any() and not any(oldm[k, j] and own[k] == c.t[j] and c.t[j] for k in range(len(gs))) for j in range(len(c))))
    for nm, kw in (("A 10%,3", {}), ("B 10%,5", dict(vmax=5.)), ("C 5%,3", dict(dfrac=.05))):
        cr = credit(gs, c, **kw); r[nm + " true"] = sum(own[k] == c.t[j] and c.t[j] > 0 for j, k in cr.items()); r[nm + " false"] = len(cr) - r[nm + " true"]
    c0 = c[c.t == 0].reset_index(drop=True)      # hard case: none of the true clusters is in the list, so every credit is false
    r["old_absent"] = int(np.array([np.asarray(P.matches(v, c0)) for v in gs]).any(0).sum()) if gs else 0
    for nm, kw in (("A 10%,3", {}), ("B 10%,5", dict(vmax=5.)), ("C 5%,3", dict(dfrac=.05)), ("D 5%,2", dict(dfrac=.05, vmax=2.))): r[nm + " absent"] = len(credit(gs, c0, **kw))
    r["D 5%,2 true"] = sum(own[k] == c.t[j] and c.t[j] > 0 for j, k in credit(gs, c, dfrac=.05, vmax=2.).items())
    return r
if __name__ == "__main__":
    s0, n = int(sys.argv[1]), int(sys.argv[2]); plx_s = np.load("data/derived/phase0_sim_plx_sample.npy")
    with ProcessPoolExecutor(6) as ex: t = pd.DataFrame(ex.map(one, [(s0 + i, plx_s) for i in range(n)]))
    t.to_csv(f"phase0b/exam2/sim_match_{s0}.csv", index=False); print(t.drop(columns="seed").sum().to_string())
