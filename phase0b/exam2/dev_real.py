"""Development on the 13 fields ALREADY USED by exam 1. Old against new rule; clusters with almost no hot stars must not be credited."""
import sys; sys.path[:0] = ["phase0b", "phase0b/exam2"]
import numpy as np, pandas as pd, phase0b_realsky as P
from match2 import credit
h = P.clusters_gal(P.read_hr()); g = pd.read_csv("phase0b/phase0b_realsky_groups.csv"); q = pd.read_csv("phase0b/phase0b_q25_positions.csv").set_index("id"); cal = pd.read_csv("phase0b/exam2/calib.csv").set_index("name")
near = h[h.Type != "g"].reset_index(drop=True); F = P.fields()
for nm, kw in (("old", None), ("A 10%,3", {}), ("B 10%,5", dict(vmax=5.)), ("C 5%,3", dict(dfrac=.05)), ("D 5%,2", dict(dfrac=.05, vmax=2.))):
    got = set(); exam = []
    for r in F.itertuples():
        gs = g[g.field == r.name].to_dict("records")
        names = set(near.Name[np.any([np.asarray(P.matches(v, near)) for v in gs], axis=0)]) if kw is None else set(near.Name[list(credit(gs, near, **kw))])
        got |= names; exam.append((r.set, r.name, bool(names & set(q.ocs[r.id].split(";")))))
    c = cal[cal.index.isin(near.Name)]; cr = c.index.isin(got)
    print(f"{nm:8s} exam-1 main {sum(x[2] for x in exam if x[0]=='main')}/5 all {sum(x[2] for x in exam)}/13 {[x[1] for x in exam if x[2]]}\n   credited: >=40 hot {cr[c.hot>=40].sum()}/{(c.hot>=40).sum()}  25-40 {cr[(c.hot>=25)&(c.hot<40)].sum()}/{((c.hot>=25)&(c.hot<40)).sum()}  15-25 {cr[(c.hot>=15)&(c.hot<25)].sum()}/{((c.hot>=15)&(c.hot<25)).sum()}  <=3 hot {cr[c.hot<=3].sum()}/{(c.hot<=3).sum()}  total {len(got)}")
    if nm.startswith("A"): print("   big ones not credited:", c[(c.hot>=25)&~cr][["field","hot","d"]].round(1).to_string().replace("\n","\n   ")); print("   nearly empty ones credited:", c[(c.hot<=3)&cr][["field","N","hot","d"]].round(1).to_string().replace("\n","\n   "))
