"""Made AFTER the real-sky result was seen: description only, it can't change the pass or fail.
1. Were the related clusters of each field visible, or behind Markarian's hidden regions?
2. How often would matches happen by luck? (a) same number of clusters drawn at random from the same field and distance range;
   (b) the 63 groups moved in longitude, or given another group's sky motion, then compared with all clusters."""
import numpy as np, pandas as pd
import phase0b_realsky as P
G = P.G
h = P.clusters_gal(P.read_hr()); q = pd.read_csv(P.R / "phase0b/phase0b_q25_positions.csv").set_index("id")
g = pd.read_csv(P.R / "phase0b/phase0b_realsky_groups.csv"); res = pd.read_csv(P.R / "phase0b/phase0b_realsky_result.csv").set_index("field")
rng = np.random.default_rng(1)
hid = np.zeros(len(h), bool)
for r in G.load_list().itertuples():
    hid |= np.asarray(G.in_box(h.l, h.b, G.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, G.PAD)))
h["hidden"] = hid
p_main = []; rows = []
for r in P.fields().itertuples():
    gs = g[g.field == r.name].to_dict("records"); names = q.ocs[r.id].split(";"); rel = h[h.Name.isin(names)]
    inbox = np.asarray(G.in_box(h.l, h.b, dict(lc=r.lc, half_w=r.half_w, b0=r.b0, b1=r.b1)))
    pool = h[inbox & ~h.hidden & h.dist50.between(rel.dist50.min() * .9, rel.dist50.max() * 1.1)]
    hit = np.zeros(len(pool), bool); relhit = np.zeros(len(rel), bool)
    for v in gs:
        hit |= np.asarray(P.matches(v, pool)); relhit |= np.asarray(P.matches(v, rel))
    k = min(int((~rel.hidden).sum()), len(pool))
    luck = np.mean([hit[rng.choice(len(pool), k, False)].any() for _ in range(4000)]) if k else 0.
    if r.set == "main": p_main.append(luck)
    rows.append(dict(field=r.name, set=r.set, found=bool(res.found[r.name]), related=len(rel), hidden=int(rel.hidden.sum()), related_matched=int(relhit.sum()),
                     pool=len(pool), pool_matched=int(hit.sum()), chance_by_luck=luck, related_dist=";".join(f"{x:.0f}" for x in rel.dist50), related_names=";".join(rel.Name)))
t = pd.DataFrame(rows); t.to_csv(P.R / "phase0b/phase0b_realsky_after.csv", index=False); print(t.round(2).to_string())
def tail(p, n):
    d = np.array([1.])
    for x in p: d = np.convolve(d, [1 - x, x])
    return d[n:].sum()
print("main set: expected by luck %.2f of 5; chance of 3 or more by luck %.3f" % (sum(p_main), tail(p_main, 3)))
a = t.chance_by_luck.values; print("all 13: found %d; expected by luck %.2f; chance of that many or more %.3f" % (t.found.sum(), a.sum(), tail(a, int(t.found.sum()))))
rate = lambda gg: np.mean([np.asarray(P.matches(v, h)).any() for v in gg.to_dict("records")])
print("groups near any catalogued cluster: %d of %d" % (round(rate(g) * len(g)), len(g)))
print("moved in longitude:", {s: round(rate(g.assign(l=(g.l + s) % 360)), 2) for s in (-8, -5, 5, 8)})
print("another group's motion:", round(np.mean([rate(g.assign(**dict(zip(("mul", "mub"), g[["mul", "mub"]].values[rng.permutation(len(g))].T)))) for _ in range(30)]), 2))
print("\nhow close each match is (limits: separation <= radius; distance within max(100 pc, 10%); motion <= 5 km/s)")
for r in P.fields().itertuples():
    rel = h[h.Name.isin(q.ocs[r.id].split(";"))]
    for v in g[g.field == r.name].to_dict("records"):
        for c in h[np.asarray(P.matches(v, h))].itertuples():
            if v["related"] == v["related"] and c.Name in v["related"].split(";") or (v["related"] == v["related"] and c.Name in str(v["any_cluster"]).split(";")):
                sep = c.dist50 * np.radians(np.hypot(((c.l - v["l"] + 180) % 360 - 180) * np.cos(np.radians(v["b"])), c.b - v["b"]))
                dv = P.K * c.dist50 / 1000 * np.hypot(c.mul - v["mul"], c.mub - v["mub"])
                print(f"{r.set:6s} {r.name:9s} group {v['d']:5.0f} pc n={v['n']:3d} r={v['radius']:.0f} | {c.Name:14s} {c.dist50:5.0f} pc sep {sep:4.1f} pc dv {dv:3.1f} km/s {'RELATED' if c.Name in rel.Name.values else 'other'}")
