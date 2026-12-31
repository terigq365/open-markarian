"""Real-sky test of the frozen Phase 0B finder (prereg/phase0b_realsky_plan.md). Runs once.
Usage: GAIA_SOURCE=bulk phase0b_realsky.py selftest | fetch | grade"""
import hashlib, os, sys
from pathlib import Path
os.environ["GAIA_SOURCE"] = "bulk"
R = Path(__file__).resolve().parents[1]; sys.path[:0] = [str(R / "src"), str(R / "phase0b")]
import numpy as np, pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord
import phase0_grade as G
from phase0_groups import K, lsr_tangential
from phase0b_finder import Field, accepted
from phase0b_named_clusters import read_hr
FROZEN = "ae090d57f1a1dabb5d1f3cfadbba404983e44525143d3c0ecc79d0bf4c5c780b"
SEED = 20261231


def clusters_gal(h):
    c = SkyCoord(h.RA_ICRS.values * u.deg, h.DE_ICRS.values * u.deg, pm_ra_cosdec=h.pmRA.values * u.mas / u.yr, pm_dec=h.pmDE.values * u.mas / u.yr).galactic
    return h.assign(l=c.l.deg, b=c.b.deg, mul=c.pm_l_cosb.to_value(u.mas / u.yr), mub=c.pm_b.to_value(u.mas / u.yr))


def group_values(s, g):
    m = g["members"]; x = s[m]; l0 = x.l.iloc[0]
    return dict(l=(l0 + np.median((x.l - l0 + 180) % 360 - 180)) % 360, b=np.median(x.b), d=1000 / np.average(x.plx_c, weights=1 / x.parallax_error ** 2),
                mul=np.median(x["mul"]), mub=np.median(x["mub"]), n=int(m.sum()), radius=2 * g["scale"][0], score=g["score"])


def matches(v, c):
    """Three conditions of phase0b_identity_rule.md, section 3, for one group v and a table of clusters c."""
    d = c.dist50.values; dl = (c.l.values - v["l"] + 180) % 360 - 180
    sep = d * np.radians(np.hypot(dl * np.cos(np.radians(v["b"])), c.b.values - v["b"]))
    dv = K * d / 1000 * np.hypot(c["mul"].values - v["mul"], c["mub"].values - v["mub"])
    return (sep <= v["radius"]) & (np.abs(d - v["d"]) <= np.maximum(100, .1 * d)) & (dv <= 5)


def run_field(s, rng):
    F = Field(*(s[c].to_numpy(float) for c in ("l", "b", "plx_c", "parallax_error", "mul", "mub")))
    return [group_values(s, g) for g in accepted(F, rng)]


def hide_targets(s):
    """Drop stars inside any of the 25 padded Markarian regions, so that this test can't show a result for his list."""
    bad = np.zeros(len(s), bool)
    for r in G.load_list().itertuples():
        bad |= G.in_box(s.l, s.b, G.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, G.PAD))
    return s[~bad].reset_index(drop=True)


def fields():
    f = pd.read_csv(R / "phase0b/phase0b_realsky_fields.csv"); return f[f.rejected.isna()]


def selftest():
    import phase0b_sim as S
    plx = np.load(R / "data/derived/phase0_sim_plx_sample.npy"); ok = 0
    for seed in range(8):
        rng = np.random.default_rng(9950000 + seed); a, g = S.sky("40 at 0.7 kpc", rng, plx)
        s = pd.DataFrame(dict(zip(("l", "b", "plx_c", "parallax_error", "mul", "mub"), a))); x = s[g == 1]; gs = run_field(s, rng)
        l0 = x.l.iloc[0]; c = pd.DataFrame(dict(l=[(l0 + np.median((x.l - l0 + 180) % 360 - 180)) % 360], b=[x.b.median()], dist50=[1000 / x.plx_c.median()], mul=[x["mul"].median()], mub=[x["mub"].median()]))
        far = c.assign(dist50=c.dist50 * 1.3); side = c.assign(b=c.b + 10); fast = c.assign(mul=c["mul"] + 3)
        r = [any(matches(v, q).any() for v in gs) for q in (c, far, side, fast)]; ok += r[0]; assert not any(r[1:]), r
    print("selftest: right cluster matched in", ok, "of 8 skies; wrong distance, place or motion never matched")
    h = clusters_gal(read_hr()); el = np.abs((h.l - h.GLON + 180) % 360 - 180).max(); eb = np.abs(h.b - h.GLAT); rnd = np.where(h.GLAT.abs() >= 10, .0051, .00051)
    print("longitude agrees to %.1e deg; latitude within the table's 4-figure rounding for %d of %d" % (el, (eb <= rnd).sum(), len(h))); assert el < 1e-6 and (eb <= rnd).all()
    s = pd.DataFrame(dict(l=[205., 90.], b=[-17., -40.])); k = hide_targets(s); assert len(k) == 1 and k.l.iloc[0] == 90; print("stars in Markarian's regions are hidden: ok")


def fetch():
    """ESA bulk files for the 13 fields (src/gaia_bulk.py: hot-star columns only, G < 13 kept, row counts checked against each header)."""
    from concurrent.futures import ThreadPoolExecutor
    import gaia_bulk as B
    fs = sorted({f for r in fields().itertuples() for f in B.files_galactic(dict(lc=r.lc, half_w=r.half_w, b0=r.b0, b1=r.b1))})
    print(len(fs), "files; not yet on disk:", sum(not (B.STORE / Path(k).name).exists() for k, _ in fs), flush=True)
    with ThreadPoolExecutor(4) as ex:
        print(f"downloaded {sum(ex.map(B.fetch_file, fs)) / 1e9:.2f} GB; missing now:", sum(not (B.STORE / Path(k).name).exists() for k, _ in fs))


def grade():
    assert hashlib.sha256((R / "phase0b/phase0b_finder.py").read_bytes()).hexdigest() == FROZEN, "finder changed"
    h = clusters_gal(read_hr()); q = pd.read_csv(R / "phase0b/phase0b_q25_positions.csv").set_index("id"); rows, gr = [], []
    for r in fields().itertuples():
        bx = dict(lc=r.lc, half_w=r.half_w, b0=r.b0, b1=r.b1); s = G.add_pm_gal(G.hot_stars(bx, "realsky_%d" % r.id)); s["plx_c"] = G.corrected_parallax(s); s = hide_targets(G.input_stars(s))
        rel = h[h.Name.isin(q.ocs[r.id].split(";"))]; gs = run_field(s, np.random.default_rng(SEED)); hit = 0; un = 0
        for v in gs:
            a, b = matches(v, rel), matches(v, h); hit += a.any(); un += not b.any()
            gr.append(dict(field=r.name, set=r.set, **v, related=";".join(rel.Name[a]), any_cluster=";".join(h.Name[b][:6])))
        rows.append(dict(field=r.name, set=r.set, N_published=r.N, stars=len(s), groups=len(gs), match_related=hit, no_cluster=un, found=hit > 0, overlap=r.overlap))
    a, b = pd.DataFrame(rows), pd.DataFrame(gr); a.to_csv(R / "phase0b/phase0b_realsky_result.csv", index=False); b.to_csv(R / "phase0b/phase0b_realsky_groups.csv", index=False)
    print(a.round(2).to_string()); print(b.round(2).to_string()); m = a[a.set == "main"]; print("MAIN:", m.found.sum(), "of", len(m), "->", "PASS" if m.found.mean() >= .5 else "FAIL")


if __name__ == "__main__":
    {"selftest": selftest, "grade": grade, "fetch": fetch}[sys.argv[1]]()
