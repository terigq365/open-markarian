"""Second real-sky exam of the frozen Phase 0B finder, with the stricter matching rule (match2.py).
Usage: exam2.py rehearse            the 13 fields of exam 1, already seen: a check of this script, not a result
       exam2.py fetch               reads the fresh fields from ESA's bulk store (finished files are skipped)
       exam2.py targets             counts hot stars at each LISTED cluster (finder not run); list to be published before the next step
       exam2.py grade               runs the finder once, against the published target list"""
import hashlib, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "src").is_dir())
sys.path[:0] = [str(ROOT / "phase0b"), str(HERE)]
import numpy as np, pandas as pd
import phase0b_realsky as P
from match2 import credit, K
G = P.G
SEED = 20270101
HOT_MIN, EMPTY_MAX = 25, 3


def table():
    h = P.clusters_gal(P.read_hr())
    return h[h.Type != "g"].reset_index(drop=True)


def fields(which):
    if which == "rehearse":
        return [dict(name=r.name, set="old", tag="realsky_%d" % r.id, lc=r.lc, half_w=r.half_w, b0=r.b0, b1=r.b1) for r in P.fields().itertuples()]
    f = pd.read_csv(HERE / "fields_fresh.csv")
    out = [dict(name=r.name, set="fresh", tag="exam2_f%d" % r.Index, lc=r.lc, half_w=r.half_w, b0=r.b0, b1=r.b1) for r in f.itertuples()]
    t = G.load_list(); reg = [G.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, 0) for r in t.itertuples()]
    for r in t.itertuples():
        for i, b in enumerate(G.control_boxes(r, reg)):
            out.append(dict(name=f"{r.name} control {i + 1}", set="old sky", tag="exam2_" + f"{r.name}_c{i + 1}".replace(" ", "_").replace("?", "q"), **{k: b[k] for k in ("lc", "half_w", "b0", "b1")}))
    return out


def stars(f):
    s = G.add_pm_gal(G.hot_stars({k: f[k] for k in ("lc", "half_w", "b0", "b1")}, f["tag"])); s["plx_c"] = G.corrected_parallax(s)
    return P.hide_targets(G.input_stars(s))


def inner(h, f):
    """Listed clusters at least 1 deg inside the field and outside Markarian's hidden regions."""
    b = dict(lc=f["lc"], half_w=f["half_w"] - 1, b0=f["b0"] + 1, b1=f["b1"] - 1)
    k = P.hide_targets(h[np.asarray(G.in_box(h.l, h.b, b)) & h.dist50.between(300, 3000)])
    if f["set"] != "old":      # change 1 of the plan: clusters inside a field of exam 1 were already seen by this finder, so they don't count
        for r in P.fields().itertuples():
            k = k[~np.asarray(G.in_box(k.l, k.b, dict(lc=r.lc, half_w=r.half_w, b0=r.b0, b1=r.b1)))]
    return k


def offsets(s, c):
    d = c.dist50
    return d * np.radians(np.hypot(((s.l - c.l + 180) % 360 - 180) * np.cos(np.radians(c.b)), s.b - c.b)), K * d / 1000 * np.hypot(s["mul"] - c.mul, s["mub"] - c.mub)


def hot_count(s, c):
    """Hot stars within 20 pc, 4 km/s and 10% in distance of the LISTED position, minus the local level (ring 40-80 pc)."""
    sep, dv = offsets(s, c); near = (np.abs(1000 / s.plx_c - c.dist50) < np.maximum(.1 * c.dist50, 30)) & (dv < 4)
    return (near & (sep < 20)).sum() - (near & (sep > 40) & (sep < 80)).sum() * 400 / 4800


def count_field(f):
    s, h = stars(f), table()
    return [dict(field=f["name"], set=f["set"], name=c.Name, d=c.dist50, N=c.N, hot=hot_count(s, c)) for c in inner(h, f).itertuples()]


def find_field(f):
    s, h = stars(f), table(); gs = P.run_field(s, np.random.default_rng(SEED)); cr = credit(gs, h)
    return [dict(field=f["name"], set=f["set"], stars=len(s), **{k: v[k] for k in ("l", "b", "d", "n", "radius", "score")}, credited=";".join(h.Name[j] for j, g in cr.items() if g == i)) for i, v in enumerate(gs)]


def pool(fn, F):
    with ProcessPoolExecutor(5) as ex:
        return pd.DataFrame([r for x in ex.map(fn, F, chunksize=1) for r in x])


def targets(F):
    c = pool(count_field, F).sort_values(["hot", "name"], ascending=False).drop_duplicates("name").reset_index(drop=True); h = table(); c["target"] = 0; seen, k = set(), 0
    for r in c[c.hot >= HOT_MIN].itertuples():
        if r.name in seen:
            continue
        k += 1; m = next(h[h.Name == r.name].itertuples()); sep, dv = offsets(h, m)
        tw = set(h.Name[(sep <= 40) & ((h.dist50 - m.dist50).abs() <= .1 * m.dist50) & (dv <= 3)]); seen |= tw
        c.loc[c.name.isin(tw) & (c.target == 0), "target"] = k
    return c


def fetch(F):
    from concurrent.futures import ThreadPoolExecutor
    import gaia_bulk as B
    fs = sorted({x for f in F for x in B.files_galactic(f)}); left = lambda: sum(not (B.STORE / Path(k).name).exists() for k, _ in fs)
    print(len(fs), "files needed; not yet on disk:", left(), flush=True)
    with ThreadPoolExecutor(4) as ex:
        print(f"downloaded {sum(ex.map(B.fetch_file, fs)) / 1e9:.2f} GB; missing now:", left())


def report(c, g):
    got = {x for v in g.credited for x in v.split(";") if x}; t = c[c.target > 0].groupby("target").agg(name=("name", "first"), set=("set", "first"), d=("d", "first"), hot=("hot", "first"), found=("name", lambda n: bool(set(n) & got)))
    m = c[c.name.isin(got)]; e = (m.hot <= EMPTY_MAX).sum(); fr = t[t.set == "fresh"]
    print(t.round(1).to_string()); print(f"targets found {t.found.sum()} of {len(t)}; fresh sky {fr.found.sum()} of {len(fr)}; credits measured {len(m)}, to nearly empty clusters {e}; groups {len(g)}, uncredited {(g.credited == '').sum()}")
    if len(t) < 12 or len(fr) < 5:
        print("INCONCLUSIVE: too few targets"); return t
    print("EXAM 2:", "PASS" if t.found.mean() >= .8 and fr.found.mean() >= 2 / 3 and e <= .1 * len(m) else "FAIL"); return t


if __name__ == "__main__":
    a = sys.argv[1]; assert hashlib.sha256((ROOT / "phase0b/phase0b_finder.py").read_bytes()).hexdigest() == P.FROZEN, "finder changed"
    F = fields(a)
    if a == "rehearse":
        c = targets(F); g = pool(find_field, F); g.to_csv(HERE / "rehearsal_groups.csv", index=False); report(c, g)
    elif a == "fetch":
        fetch(F)
    elif a == "targets":
        c = targets(F); c.to_csv(HERE / "exam2_targets.csv", index=False); print(c[c.target > 0].round(1).to_string()); print("listed clusters measured", len(c))
    elif a == "grade":
        c = pd.read_csv(HERE / "exam2_targets.csv"); g = pool(find_field, F); g.to_csv(HERE / "exam2_groups.csv", index=False); report(c, g).to_csv(HERE / "exam2_result.csv")
