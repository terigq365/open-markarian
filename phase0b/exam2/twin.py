"""Development on the 13 fields already used. Recall of the new rule when listed clusters that can't be told apart count as one target."""
import sys
sys.path[:0] = ["phase0b", "phase0b/exam2"]
import numpy as np, pandas as pd
import phase0b_realsky as P
from match2 import credit, K
h = P.clusters_gal(P.read_hr()); h = h[h.Type != "g"].reset_index(drop=True)
g = pd.read_csv("phase0b/phase0b_realsky_groups.csv"); cal = pd.read_csv("phase0b/exam2/calib.csv").set_index("name")
got = set()
for f, x in g.groupby("field"):
    got |= set(h.Name[list(credit(x.to_dict("records"), h))])


def twins(n):
    c = h[h.Name == n].iloc[0]; d = c.dist50
    sep = d * np.radians(np.hypot(((h.l - c.l + 180) % 360 - 180) * np.cos(np.radians(c.b)), h.b - c.b))
    dv = K * d / 1000 * np.hypot(h["mul"] - c["mul"], h["mub"] - c["mub"])
    return set(h.Name[(sep <= 40) & ((h.dist50 - d).abs() <= .1 * d) & (dv <= 3)])


for dmin in (300, 500):
    for lo in (25, 30, 40):
        seen, n, f, miss = set(), 0, 0, []
        for r in cal[(cal.hot >= lo) & cal.d.between(dmin, 3000)].sort_values("hot", ascending=False).itertuples():
            if r.Index in seen:
                continue
            t = twins(r.Index); seen |= t; n += 1; ok = bool(t & got); f += ok
            if not ok:
                miss.append(r.Index)
        print(f"{dmin}+ pc, at least {lo} hot stars, twins merged: {f} of {n} credited; missed {miss}")
print("credits", len(got), "| to clusters with 3 or fewer hot stars:", sum(cal.hot.get(x, 99) <= 3 for x in got), "| not measured (edge, hidden, far):", sum(x not in cal.index for x in got))
m = (cal.N >= 200) & (cal.age < 8.3) & cal.d.between(500, 3000)
print("big young clusters:", m.sum(), "| with 25+ hot:", (m & (cal.hot >= 25)).sum(), "| 30+:", (m & (cal.hot >= 30)).sum())
