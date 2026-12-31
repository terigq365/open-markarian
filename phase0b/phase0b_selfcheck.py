"""PRIVATE: accuracy checks of the Phase 0B code. 1) score formula = exact binomial tail; 2) fast pair counting = slow direct
counting; 3) the comparison script's version E = the finder; 4) shuffling keeps every star's speed and stays near its distance."""
import sys
from pathlib import Path
import numpy as np
from scipy.special import betainc
from scipy.stats import binom
sys.path.insert(0, str(Path(__file__).resolve().parent))
import phase0b_finder as P, phase0b_sim as S, phase0b_dev_loose as D  # noqa: E402,E401
for k, n, q in ((30, 12, .1), (200, 25, .03), (9, 9, .5)):
    assert np.isclose(betainc(n, k - n + 1, q), binom.sf(n - 1, k, q), rtol=1e-9)
print("1 formula ok")
plx = np.load(Path(__file__).resolve().parents[1] / "data/derived/phase0_sim_plx_sample.npy")
for seed in (1, 2, 3):
    rng = np.random.default_rng(seed); arr, g = S.sky("40 at 1.5 kpc", rng, plx); F = P.Field(*arr)
    s, n = D.table(F, F.v); b, a = D.best(s, n, D.VAR["E +40pc/2.25,n25,L6"]); s2, a2 = F.score(F.v)
    assert np.allclose(b, s2), "E differs"
    for c in np.argsort(-b)[:5]:
        i, j = a[c]; near = ((F.v - F.v[c]) ** 2).sum(1) <= (2 * D.SVS[j]) ** 2
        lo = sum(near & F.reg[i][c]); k = sum(near & F.shell[c]) - 1; q = (F.reg[i][c].sum() - 1) / (F.shell[c].sum() - 1)
        assert lo == n[i, j, c] and np.isclose(-np.log10(binom.sf(lo - 2, k, q)), b[c], rtol=1e-6)
    order = np.argsort(F.d); perm = np.arange(F.n)
    for x in range(0, F.n, P.BLOCK):
        ix = order[x:x + P.BLOCK]; perm[ix] = rng.permutation(ix)
    assert sorted(perm) == list(range(F.n))
    ch = np.abs(F.d[perm] / F.d - 1); print(f"2-4 seed {seed} ok; distance change in shuffle: median {np.median(ch):.1%}, 95% {np.quantile(ch,.95):.1%}")

import pandas as pd
r = pd.read_csv(Path(__file__).with_name("phase0b_dev_choice_9500000.csv")); r = r[r["var"].str.startswith("E")].set_index("seed"); bad = 0
for seed in list(range(9501000, 9501012)) + list(range(9502000, 9502012)):
    rng = np.random.default_rng(seed); arr, g = D.T.sky(r.case[seed], rng, plx)
    fo, fa = S.tally([x["members"] for x in P.accepted(P.Field(*arr), rng)], g, int(g.max())); bad += (1 in fo, fa > 0) != (r.target[seed], r.false[seed])
print("5 finder repeats the comparison run on 24 skies, differences:", bad); assert bad == 0
