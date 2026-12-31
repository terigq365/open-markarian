"""How many of our hot stars does a Hunt & Reffert cluster hold? Measured only in the 13 fields already used by exam 1."""
import sys; sys.path.insert(0, "phase0b")
import numpy as np, pandas as pd, phase0b_realsky as P
G = P.G; h = P.clusters_gal(P.read_hr()); rows = []
for r in P.fields().itertuples():
    bx = dict(lc=r.lc, half_w=r.half_w, b0=r.b0, b1=r.b1)
    s = G.add_pm_gal(G.hot_stars(bx, "realsky_%d" % r.id)); s["plx_c"] = G.corrected_parallax(s); s = P.hide_targets(G.input_stars(s)); d = 1000 / s.plx_c.values
    vis = P.hide_targets(h[np.asarray(G.in_box(h.l, h.b, dict(lc=r.lc, half_w=r.half_w - 1, b0=r.b0 + 1, b1=r.b1 - 1)))])
    for c in vis[(vis.dist50 < 3500) & (vis.Type != "g")].itertuples():
        sep = c.dist50 * np.radians(np.hypot(((s.l - c.l + 180) % 360 - 180) * np.cos(np.radians(c.b)), s.b - c.b))
        dv = P.K * c.dist50 / 1000 * np.hypot(s["mul"] - c.mul, s["mub"] - c.mub)
        near = (np.abs(d - c.dist50) < np.maximum(.1 * c.dist50, 30)) & (dv < 4)
        n = (near & (sep < 20)).sum() - (near & (sep > 40) & (sep < 80)).sum() * 400 / 4800
        rows.append(dict(field=r.name, name=c.Name, type=c.Type, N=c.N, d=c.dist50, age=c.logAge50, cst=c.CST, hot=n))
t = pd.DataFrame(rows).sort_values("hot", ascending=False).drop_duplicates("name"); t.to_csv("phase0b/exam2/calib.csv", index=False)
t["Nb"] = pd.cut(t.N, [0, 100, 200, 300, 500, 800, 1500, 1e6]); t["ab"] = pd.cut(t.age, [0, 7.3, 7.8, 8.3, 8.8, 11])
print(len(t)); print(t.pivot_table(index="Nb", columns="ab", values="hot", aggfunc=["median", "count"], observed=False).round(0).to_string())
print(t.head(25).round(2).to_string())
for a, b in ((8.3, 300), (8.3, 400), (8.3, 500), (8.5, 500)):
    k = t[(t.age < a) & (t.N >= b)]; print(a, b, len(k), "hot>=20: %.2f  hot>=30: %.2f" % ((k.hot >= 20).mean(), (k.hot >= 30).mean()), k.d.round(0).tolist())
