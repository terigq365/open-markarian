"""Which clusters lie outside all sky used so far? Table positions only."""
import sys; sys.path.insert(0, "phase0b")
import numpy as np, pandas as pd, phase0b_realsky as P
G = P.G; h = P.clusters_gal(P.read_hr()); t = G.load_list(); reg = [G.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, 0) for r in t.itertuples()]
pad = [G.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, G.PAD) for r in t.itertuples()]; ctl = [b for r in t.itertuples() for b in G.control_boxes(r, reg)]
ex1 = [dict(lc=r.lc, half_w=r.half_w, b0=r.b0, b1=r.b1) for r in P.fields().itertuples()]
inn = lambda bs, x: np.any([np.asarray(G.in_box(x.l, x.b, b)) for b in bs], axis=0)
h["pad"], h["ctl"], h["ex1"] = inn(pad, h), inn(ctl, h), inn(ex1, h)
h.to_pickle("data/raw/hunt2023/clusters_sky.pkl"); print("controls", len(ctl))
for a, n in ((7.8, 200), (7.8, 300), (8.3, 200), (8.3, 300), (8.3, 500)):
    k = h[(h.logAge50 < a) & (h.N >= n) & h.dist50.between(300, 3000) & (h.Type != "g")]
    fresh = k[~k.pad & ~k.ctl & ~k.ex1]; c = k[~k.pad & k.ctl & ~k.ex1]
    print(a, n, "all", len(k), "Markarian sky", k.pad.sum(), "fresh", len(fresh), "of which >1kpc", (fresh.dist50 > 1000).sum(), "| control sky", len(c), "of which >1kpc", (c.dist50 > 1000).sum())
k = h[(h.logAge50 < 8.3) & (h.N >= 300) & h.dist50.between(300, 3000) & (h.Type != "g") & ~h.pad & ~h.ctl & ~h.ex1]
print(k[["Name", "Type", "N", "l", "b", "dist50", "logAge50", "r50pc"]].round(2).sort_values("l").to_string())
