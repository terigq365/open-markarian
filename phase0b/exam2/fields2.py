"""Exam 2 fields by rule. Reads the cluster table and ESA's cached file listing only: no star is opened.
Fresh set: open clusters (type o, 200 or more listed members, log age < 8.3, 500-3000 pc) outside every Phase 0 box and every exam-1 field.
Taken from most to fewest members; a cluster already at least 1.5 deg inside a chosen field gets no field of its own.
Half-width: 5 deg or 100 pc, whichever is larger. Old-sky set: the 50 Phase 0 control boxes, already on disk."""
import sys
sys.path.insert(0, "phase0b")
from pathlib import Path
import numpy as np, pandas as pd
import phase0b_realsky as P, gaia_bulk as B
G = P.G
h = pd.read_pickle("data/raw/hunt2023/clusters_sky.pkl")
al = {k: s for v in B.listing().values() for k, s in v}
disk = {k for k in al if (B.STORE / Path(k).name).exists()}
fr = (5.26 + 75.70 + 31.56) / (sum(al[k] for k in disk) / 1e9)


def inside(c, f):
    e = 1.5
    return bool(G.in_box(np.array([c.l]), np.array([c.b]), dict(lc=f["lc"], half_w=f["half_w"] - e / np.cos(np.radians(f["bc"])), b0=f["b0"] + e, b1=f["b1"] - e))[0])


def run(nmin, dmin, floor=5.):
    k = h[(h.logAge50 < 8.3) & (h.N >= nmin) & h.dist50.between(dmin, 3000) & (h.Type == "o") & ~h.pad & ~h.ctl & ~h.ex1].sort_values("N", ascending=False)
    F, new = [], {}
    for c in k.itertuples():
        if any(inside(c, f) for f in F):
            continue
        hw = max(floor, np.degrees(100 / c.dist50))
        F.append(dict(name=c.Name, bc=c.b, lc=c.l, half_w=hw / np.cos(np.radians(c.b)), b0=c.b - hw, b1=c.b + hw, d=c.dist50))
    for f in F:
        x = {a[0]: a[1] for a in B.files_galactic(f) if a[0] not in disk}
        f["GB"] = sum(x.values()) * fr / 1e9
        new.update(x)
    return k, pd.DataFrame(F), new


for nmin, dmin in ((200, 300), (300, 300), (200, 500), (300, 500)):
    k, F, new = run(nmin, dmin)
    print(f"N>={nmin} d>={dmin}: {len(k)} clusters, {len(F)} fields, new files {len(new)}, read {sum(new.values()) * fr / 1e9:.1f} GB, kept about {len(new) * .26:.0f} MB, beyond 1 kpc {(k.dist50 > 1000).sum()}")
    if (nmin, dmin) == (200, 500):
        F.to_csv("phase0b/exam2/fields_fresh.csv", index=False); keep = F
print(keep.round(2).to_string())
