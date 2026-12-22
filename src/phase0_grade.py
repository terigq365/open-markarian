"""Phase 0: grade Markarian's 1952 O-associations with Gaia DR4.

Rules: prereg/phase0_rules.md (pushed before any Gaia look), implementation details in DECISIONS.md (2026-12-21),
comparison rules prereg/phase0_ambartsumian_comparison.md. Method: Melnik & Dambis 2020 (arXiv:2002.05044) via
src/expansion.py, reproduced on Per OB1. Parallax: corrected = parallax - tentative_parallax_bias (arXiv:2612.03167).

Usage:
  .venv/bin/python src/phase0_grade.py fetch [NAME ...]   # download/cache hot stars for target + control boxes
  .venv/bin/python src/phase0_grade.py grade [--raw]      # grade all 25 (or --raw: bias = 0 bounds run)
"""
import sys
import time
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import FK4, Galactic, SkyCoord
from astropy.table import Table
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from expansion import fit_association, kinematic_age_myr  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data/raw/phase0"
OFFSET = 32.31  # l_II = l_I + 32.31 deg (as in the table checks)
PAD = 2.0
GLIM = 13.0
SYS_UAS = 5.0
HOT_RE = r"^(O|B\d)"
COLS = ("source_id, ra, dec, l, b, parallax, parallax_error, parallax_over_error, tentative_parallax_bias, "
        "pmra, pmdec, pmra_error, pmdec_error, ruwe, phot_g_mean_mag, radial_velocity, radial_velocity_error, teff")


# ----------------------------------------------------------------- table and boxes
def load_list():
    t = pd.read_csv(ROOT / "data/derived/markarian1952_associations.csv")
    t["key"] = t.name.str.replace("?", "", regex=False).str.replace(" ", "_").str.replace("-", "_")
    t["l_min"] = t.l_old_min + OFFSET
    t["l_max"] = t.l_old_max + OFFSET
    t["lc"] = ((t.l_min + t.l_max) / 2) % 360
    t["half_w"] = (t.l_max - t.l_min) / 2
    t["dm_sig"] = t.dm0_sigma.fillna(0.5)
    t["d_M"] = 10 ** (t.dm0 / 5 + 1)
    t["R_M"] = t.size_pc.astype(str).str.replace("(", "", regex=False).str.replace(")", "", regex=False) \
        .str.split("x").map(lambda p: np.mean([float(v) for v in p]) / 2)
    return t


def dl(l, lc):
    return (np.asarray(l) - lc + 180) % 360 - 180


def box(lc, half_w, b0, b1, pad):
    return dict(lc=lc, half_w=half_w + pad, b0=b0 - pad, b1=b1 + pad)


def in_box(l, b, bx):
    return (np.abs(dl(l, bx["lc"])) <= bx["half_w"]) & (b >= bx["b0"]) & (b <= bx["b1"])


def overlaps(bx, other):
    return (abs(dl(bx["lc"], other["lc"])) < bx["half_w"] + other["half_w"]) and not (
        bx["b1"] < other["b0"] or bx["b0"] > other["b1"])


def control_boxes(row, all_regions):
    sb = box(row.lc, row.half_w, row.b_old_min, row.b_old_max, PAD)
    out = []
    for sgn in (+1, -1):
        shift = 2 * sb["half_w"] + 5.0
        while True:
            cb = dict(sb, lc=(row.lc + sgn * shift) % 360)
            if not any(overlaps(cb, r) for r in all_regions):
                break
            shift += 1.0
        out.append(cb)
    return out


def polygon_icrs(bx, n=12):
    ls = np.linspace(-bx["half_w"], bx["half_w"], n) + bx["lc"]
    bs = np.linspace(bx["b0"], bx["b1"], n)
    L = np.r_[ls, np.full(n, ls[-1]), ls[::-1], np.full(n, ls[0])]
    B = np.r_[np.full(n, bs[0]), bs, np.full(n, bs[-1]), bs[::-1]]
    c = SkyCoord(L * u.deg, B * u.deg, frame="galactic").icrs
    return ", ".join(f"{a:.5f},{d:.5f}" for a, d in zip(c.ra.deg, c.dec.deg))


# ----------------------------------------------------------------- downloads (cached)
def esa_sync(q, tries=8):
    from astroquery.gaia import Gaia
    for k in range(tries):
        try:
            return Gaia.launch_job_async(q).get_results()  # async: sync queue overloaded 2026-12-21; 50,000-row cap checked by callers
        except Exception as exc:
            print(f"   ESA attempt {k + 1} failed: {str(exc).strip()[:70]}", flush=True)
            time.sleep(min(30 * (k + 1), 300))
    raise RuntimeError("ESA archive unavailable")


def fetch_teff_hot(bx, tag):
    f = CACHE / f"{tag}_teffhot.ecsv"
    if f.exists():
        return Table.read(f).to_pandas()
    parts, todo = [], [bx]
    while todo:
        b = todo.pop(0)
        q = (f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec), POLYGON('ICRS', "
             f"{polygon_icrs(b)})) AND phot_g_mean_mag < {GLIM} AND teff >= 10000")
        t = esa_sync(q)
        if len(t) >= 50000:
            h = b["half_w"] / 2
            todo[:0] = [dict(b, lc=b["lc"] - h, half_w=h), dict(b, lc=b["lc"] + h, half_w=h)]
            continue
        parts.append(t.to_pandas())
        time.sleep(1)
    df = pd.concat(parts).drop_duplicates("source_id")
    df = df[in_box(df.l, df.b, bx)]
    Table.from_pandas(df).write(f, format="ascii.ecsv", overwrite=True)
    return df


def catalogue_hot(bx):
    """O/B0-B9 stars from Skiff B/mk (Harvard mirror) and Blanco II/4 inside the box: (ra, dec, radius_arcsec)."""
    import urllib.request
    pts = []
    c = SkyCoord((np.r_[-1, 1, 1, -1] * bx["half_w"] + bx["lc"]) * u.deg,
                 np.r_[bx["b0"], bx["b0"], bx["b1"], bx["b1"]] * u.deg, frame="galactic")
    cc = SkyCoord(bx["lc"] * u.deg, ((bx["b0"] + bx["b1"]) / 2) * u.deg, frame="galactic").icrs
    rad = float(cc.separation(c.icrs).deg.max()) + 0.5
    url = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/mk/mktypes&-out.max=unlimited"
           f"&-out=SpType,Mag,RAJ2000,DEJ2000&-c={cc.ra.deg:.4f}{cc.dec.deg:+.4f}&-c.rd={rad:.3f}&Mag=<{GLIM}")
    for k in range(5):
        try:
            txt = urllib.request.urlopen(url, timeout=300).read().decode("latin-1")
            break
        except Exception:
            time.sleep(30 * (k + 1))
    else:
        raise RuntimeError("VizieR mirror unavailable")
    rows = [ln.split("\t") for ln in txt.splitlines() if ln and not ln.startswith("#")][3:]
    sk = pd.DataFrame([r for r in rows if len(r) >= 4], columns=["sp", "mag", "ra", "de"])
    sk = sk[sk.sp.str.strip().str.match(HOT_RE) & (sk.ra.str.strip() != "")]
    if len(sk):
        s = SkyCoord(sk.ra.str.strip().values, sk.de.str.strip().values, unit=(u.hourangle, u.deg))
        pts.append(pd.DataFrame(dict(ra=s.ra.deg, dec=s.dec.deg, rad=3.0)))
    from blanco1968 import per_star, read_blanco
    bl = per_star(read_blanco())
    bl = bl[bl.sptypes.str.match(HOT_RE) & bl.ra1950.notna() & (bl.V < GLIM)]
    c50 = SkyCoord(bl.ra1950.values * u.deg, bl.dec1950.values * u.deg,
                   frame=FK4(equinox=Time("B1950"), obstime=Time("B1950"))).icrs
    pts.append(pd.DataFrame(dict(ra=c50.ra.deg, dec=c50.dec.deg, rad=6.0)))
    p = pd.concat(pts, ignore_index=True)
    g = SkyCoord(p.ra.values * u.deg, p.dec.values * u.deg).galactic
    return p[in_box(g.l.deg, g.b.deg, bx)].reset_index(drop=True)


def fetch_cat_hot(bx, tag):
    f = CACHE / f"{tag}_cathot.ecsv"
    if f.exists():
        return Table.read(f).to_pandas()
    import pyvo
    pts = catalogue_hot(bx)
    ids = []
    if len(pts):
        pts["cid"] = np.arange(len(pts))
        up = Table.from_pandas(pts[["cid", "ra", "dec", "rad"]])
        q = ("SELECT u.cid, g.source_id, DISTANCE(POINT('ICRS',g.ra,g.dec), POINT('ICRS',u.ra,u.dec))*3600 AS sep "
             "FROM gaia.dr4lite AS g JOIN TAP_UPLOAD.cat AS u ON 1=CONTAINS(POINT('ICRS',g.ra,g.dec), "
             f"CIRCLE('ICRS',u.ra,u.dec,u.rad/3600.)) WHERE g.phot_g_mean_mag < {GLIM}")
        s = pyvo.dal.TAPService("https://dc.g-vo.org/tap")
        for k in range(5):
            try:
                m = s.run_sync(q, uploads={"cat": up}, maxrec=500000).to_table().to_pandas()
                break
            except Exception as exc:
                print(f"   GAVO attempt {k + 1} failed: {str(exc)[:70]}", flush=True)
                time.sleep(30 * (k + 1))
        else:
            raise RuntimeError("GAVO unavailable")
        ids = m.sort_values("sep").drop_duplicates("cid").source_id.astype("int64").unique().tolist()
    parts = []
    for i in range(0, len(ids), 2000):
        chunk = ",".join(str(x) for x in ids[i:i + 2000])
        parts.append(esa_sync(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({chunk})").to_pandas())
        time.sleep(1)
    df = pd.concat(parts) if parts else pd.DataFrame(columns=[c.strip() for c in COLS.split(",")])
    df["cat_hot"] = True
    Table.from_pandas(df).write(f, format="ascii.ecsv", overwrite=True)
    return df


def hot_stars(bx, tag):
    a = fetch_teff_hot(bx, tag)
    c = fetch_cat_hot(bx, tag)
    a = a.assign(cat_hot=a.source_id.isin(c.source_id))
    df = pd.concat([a, c[~c.source_id.isin(a.source_id)]], ignore_index=True)
    return df[in_box(df.l, df.b, bx)].reset_index(drop=True)


# ----------------------------------------------------------------- analysis
def add_pm_gal(df):
    c = SkyCoord(ra=df.ra.values * u.deg, dec=df.dec.values * u.deg, pm_ra_cosdec=df.pmra.values * u.mas / u.yr,
                 pm_dec=df.pmdec.values * u.mas / u.yr, frame="icrs").galactic
    return df.assign(mul=c.pm_l_cosb.to_value(u.mas / u.yr), mub=c.pm_b.to_value(u.mas / u.yr))


def clusters(df, lc, mcs=10):
    from sklearn.cluster import HDBSCAN
    s = df[(df.parallax_over_error > 5) & (df.ruwe < 1.4)].copy()
    if len(s) < mcs:
        return s.assign(lab=-1)
    X = np.c_[dl(s.l, lc), s.b, s.plx_c, s["mul"], s["mub"]]
    sc = 1.4826 * np.median(np.abs(X - np.median(X, 0)), 0)
    sc[sc == 0] = 1
    s["lab"] = HDBSCAN(min_cluster_size=mcs, min_samples=5).fit_predict(X / sc)
    return s


def group_parallax(plx, err, clip=3.0):
    keep = np.isfinite(plx) & np.isfinite(err)
    for _ in range(10):
        med = np.median(plx[keep])
        mad = 1.4826 * np.median(np.abs(plx[keep] - med))
        new = keep & (np.abs(plx - med) <= clip * max(mad, 1e-6))
        if (new == keep).all():
            break
        keep = new
    w = 1 / err[keep] ** 2
    mean = np.sum(w * plx[keep]) / np.sum(w)
    e = max(1 / np.sqrt(w.sum()), np.std(plx[keep], ddof=1) / np.sqrt(keep.sum()) if keep.sum() > 1 else 0)
    return mean, np.hypot(e, SYS_UAS / 1000), keep


def expansion(m, r_kpc, l0, b0):
    a = np.sqrt(np.mean(np.radians(dl(m.l, l0)) ** 2 + np.radians(m.b - b0) ** 2)) * r_kpc
    rv = m.radial_velocity.dropna()
    vr = float(np.median(rv)) if len(rv) >= 5 else 0.0
    res = fit_association(m.l.values, m.b.values, m["mul"].values, m["mub"].values, l0, b0, r_kpc, a, vr)
    sig = max(res.ut_l / res.u_l_err, res.ut_b / res.u_b_err)
    return res, a, vr, len(rv), sig


def grade_one(row, regions, raw):
    tag = row.key
    sb = box(row.lc, row.half_w, row.b_old_min, row.b_old_max, PAD)
    ab = box(row.lc, row.half_w, row.b_old_min, row.b_old_max, 0.0)
    prep = lambda d: add_pm_gal(d.assign(plx_c=d.parallax - (0 if raw else d.tentative_parallax_bias.fillna(0))))
    hot = prep(hot_stars(sb, tag))
    s = clusters(hot, row.lc)
    s20 = clusters(hot, row.lc, mcs=20)
    ctrl_best = []
    for i, cb in enumerate(control_boxes(row, regions)):
        cs = clusters(prep(hot_stars(cb, f"{tag}_ctrl{i}")), cb["lc"])
        sizes = cs[cs.lab >= 0].lab.value_counts()
        ctrl_best.append(int(sizes.max()) if len(sizes) else 0)
    cands = []
    for lab, g in s[s.lab >= 0].groupby("lab"):
        if len(g) >= 15 and in_box([np.median(g.l)], [np.median(g.b)], ab)[0]:
            p, e, _ = group_parallax(g.plx_c.values, g.parallax_error.values)
            cands.append(dict(lab=lab, n=len(g), plx=p, plx_e=e))
    out = dict(name=row["name"], part=row.part, no=row.no, n_hot=len(hot), n_search=len(s),
               ctrl_best=max(ctrl_best), n_cands=len(cands),
               n_cl20=int((s20[s20.lab >= 0].lab.value_counts() >= 15).sum()), dm_M=row.dm0, d_M=row.d_M)
    if not cands:
        out.update(G1="not recovered")
        return out, None
    richest = max(c["n"] for c in cands)
    out["G1"] = "real group" if richest > max(ctrl_best) else "ambiguous"
    best = min(cands, key=lambda c: abs(1 / c["plx"] - row.d_M / 1000) if c["plx"] > 0 else 1e9)
    M2 = s[s.lab == best["lab"]].copy()
    p, pe = best["plx"], best["plx_e"]
    dG = 1 / p
    dmG = 5 * np.log10(dG * 1000) - 5
    out.update(n_M2=len(M2), plx=p, plx_e=pe, d_G=dG * 1000, dm_G=dmG, d_ratio=dG * 1000 / row.d_M,
               G2=("consistent" if abs(dmG - row.dm0) <= 2 * row.dm_sig else ("nearer" if dmG < row.dm0 else "farther")),
               all_cand_d=";".join(f"{1000 / c['plx']:.0f}pc(n={c['n']})" for c in cands))
    # M1: published O-B2 in the association region within 3 sigma (+0.05 mas) of the group parallax
    pub = hot[hot.cat_hot & in_box(hot.l, hot.b, ab) & (hot.ruwe < 1.4)]
    M1 = pub[np.abs(pub.plx_c - p) <= 3 * pub.parallax_error + 0.05]
    l0, b0 = float(np.median(M2.l)), float(np.median(M2.b))
    res = {}
    for nm, m in (("M1", M1), ("M2", M2)):
        if len(m) < 3:
            out[f"{nm}_n"] = len(m)
            continue
        r, a, vr, nrv, sig = expansion(m, dG, l0, b0)
        res[nm] = r
        out.update({f"{nm}_n": r.n, f"{nm}_pl": r.fit_l.slope, f"{nm}_pl_e": r.fit_l.slope_err,
                    f"{nm}_pb": r.fit_b.slope, f"{nm}_pb_e": r.fit_b.slope_err, f"{nm}_utl": r.ut_l,
                    f"{nm}_utb": r.ut_b, f"{nm}_ue": np.hypot(r.u_l_err, r.u_b_err) / 2, f"{nm}_sig": sig,
                    f"{nm}_a_pc": a * 1000, f"{nm}_vr": vr, f"{nm}_nrv": nrv})
    ok = lambda nm: out.get(f"{nm}_n", 0) >= 10 and out.get(f"{nm}_sig", 0) >= 3
    if out["G1"] != "real group":
        out["G3"] = "not graded"
    else:
        out["G3"] = "expanding" if ok("M1") and ok("M2") else ("mixed" if ok("M1") or ok("M2") else "not detected")
    if "M2" in res:
        r = res["M2"]
        R = row.R_M / 1000 * (dG * 1000 / row.d_M)  # kpc, Markarian's radius rescaled to Gaia distance
        out.update(vR_l=r.fit_l.slope * R, vR_b=r.fit_b.slope * R, R_pc=R * 1000)
        p_mean = (r.fit_l.slope + r.fit_b.slope) / 2
        out["tau_Myr"] = kinematic_age_myr(p_mean) if out["G3"] == "expanding" and p_mean > 0 else np.nan
    # confirmation (rules section 10): RV peak; RV gradient along line of sight
    rv = M2.dropna(subset=["radial_velocity"])
    out["rv_peak"] = int((np.abs(rv.radial_velocity - rv.radial_velocity.median()) <= 10).sum()) if len(rv) else 0
    g = rv[rv.parallax_over_error > 10]
    if len(g) >= 15:
        x = 1000 / g.plx_c - dG * 1000
        A = np.c_[np.ones(len(g)), x]
        coef, *_ = np.linalg.lstsq(A, g.radial_velocity.values, rcond=None)
        resid = g.radial_velocity.values - A @ coef
        cov = np.linalg.inv(A.T @ A) * resid.var(ddof=2)
        out.update(rv_slope=coef[1] * 1000, rv_slope_sig=coef[1] / np.sqrt(cov[1, 1]), rv_n=len(g))
    out["status_G1G2"] = "confirmed" if out["G1"] == "real group" and out["rv_peak"] >= 5 else "new-unconfirmed"
    out["status_G3"] = ("confirmed" if out["G3"] == "expanding" and out.get("rv_slope_sig", 0) >= 2 and out.get("rv_slope", 0) > 0
                        else "new-unconfirmed")
    return out, M2.assign(association=row["name"])


def main():
    t = load_list()
    regions = [box(r.lc, r.half_w, r.b_old_min, r.b_old_max, 0.0) for r in t.itertuples()]
    CACHE.mkdir(parents=True, exist_ok=True)
    cmd = sys.argv[1] if len(sys.argv) > 1 else "grade"
    if cmd == "fetch":
        names = sys.argv[2:] or list(t.key)
        for r in t[t.key.isin(names)].itertuples():
            print(f"{r.name}: fetching", flush=True)
            hot_stars(box(r.lc, r.half_w, r.b_old_min, r.b_old_max, PAD), r.key)
            for i, cb in enumerate(control_boxes(r, regions)):
                hot_stars(cb, f"{r.key}_ctrl{i}")
        return
    raw = "--raw" in sys.argv
    only = [a for a in sys.argv[2:] if not a.startswith("--")]
    rows, members = [], []
    for _, r in t.iterrows():
        if only and r.key not in only:
            continue
        o, m = grade_one(r, regions, raw)
        o["seen_before_rules"] = r.key == "Per_I"
        rows.append(o)
        if m is not None:
            members.append(m)
        print(f"{r['name']:8s} G1={o['G1']:14s} G2={o.get('G2', '-'):10s} G3={o.get('G3', '-')}", flush=True)
    res = pd.DataFrame(rows)
    # shared groups (> 50% common members)
    if members:
        sets = {m.association.iloc[0]: set(m.source_id) for m in members}
        for a in sets:
            for b in sets:
                if a < b and len(sets[a] & sets[b]) > 0.5 * min(len(sets[a]), len(sets[b])):
                    for nm in (a, b):
                        res.loc[res.name == nm, "shared_with"] = b if nm == a else a
    suf = "_rawplx" if raw else ""
    if not only:
        res.to_csv(ROOT / f"data/derived/phase0_grades{suf}.csv", index=False)
        if members:
            pd.concat(members).to_csv(ROOT / f"data/derived/phase0_members{suf}.csv", index=False,
                                      columns=["association", "source_id", "l", "b", "plx_c", "parallax_error",
                                               "mul", "mub", "radial_velocity", "teff", "phot_g_mean_mag", "ruwe"])
    print(res.to_string())


if __name__ == "__main__":
    main()
