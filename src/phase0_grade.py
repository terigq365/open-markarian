"""Phase 0: grade Markarian's 1952 O-associations with Gaia DR4.

Rules: prereg/phase0_rules.md (pushed before any Gaia look), implementation details in DECISIONS.md (2026-12-21),
comparison rules prereg/phase0_ambartsumian_comparison.md. Stars with no RUWE: rules section 14 (Amendment 2). Methods (rules section 13, Amendment 1): frozen group finder
src/phase0_groups.py find_groups_v3 (G1) and frozen mixture expansion fit src/phase0_expansion_mix.py (M2); M1 uses
Melnik & Dambis 2020 (arXiv:2002.05044) via src/expansion.py, reproduced on Per OB1. Parallax: corrected = parallax - tentative_parallax_bias (arXiv:2612.03167).

Usage:
  .venv/bin/python src/phase0_grade.py fetch [NAME ...]   # download/cache hot stars for target + control boxes
  .venv/bin/python src/phase0_grade.py grade [--raw]      # grade all 25 (or --raw: bias = 0 bounds run)
  GAIA_SOURCE=bulk ... grade [NAME ...]                   # Gaia rows from ESA's bulk files (src/gaia_bulk.py, section 15)
"""
import os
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
BULK = os.environ.get("GAIA_SOURCE") == "bulk"  # rules section 15 (Amendment 3): ESA's bulk files, not the query service
CACHE = ROOT / ("data/raw/phase0_bulk" if BULK else "data/raw/phase0")
VIZIER = os.environ.get("VIZIER_HOST", "vizier.idia.ac.za")  # official VizieR mirror (DECISIONS.md, 2026-12-30)
OFFSET = 32.31  # l_II = l_I + 32.31 deg (as in the table checks)
PAD = 2.0
GLIM = 13.0
SYS_UAS = 5.0
HOT_RE = r"^(O|B\d)"
OB2_RE = r"^(O|B[01](?!\d)|B2(?![\d.]))"  # M1: O-B2 only (rules section 5); B0.5, B1.5 in; B2.5, B3 out
COLS = ("source_id, ra, dec, l, b, parallax, parallax_error, parallax_over_error, tentative_parallax_bias, "
        "pmra, pmdec, pmra_error, pmdec_error, ruwe, astrometric_params, astrometry_origin, "
        "phot_g_mean_mag, radial_velocity, radial_velocity_error, teff")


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
    b = np.asarray(b)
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
    if BULK:
        import gaia_bulk
        d = gaia_bulk.load(gaia_bulk.files_galactic(bx))
        d = d[in_box(d.l, d.b, bx) & (d.phot_g_mean_mag < GLIM) & (d.teff >= 10000)].reset_index(drop=True)
        Table.from_pandas(d).write(f, format="ascii.ecsv", overwrite=True)
        return d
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
    """O/B0-B9 stars from Skiff B/mk (official VizieR mirror) and Blanco II/4 inside the box: (ra, dec, radius_arcsec)."""
    import urllib.request
    pts = []
    c = SkyCoord((np.r_[-1, 1, 1, -1] * bx["half_w"] + bx["lc"]) * u.deg,
                 np.r_[bx["b0"], bx["b0"], bx["b1"], bx["b1"]] * u.deg, frame="galactic")
    cc = SkyCoord(bx["lc"] * u.deg, ((bx["b0"] + bx["b1"]) / 2) * u.deg, frame="galactic").icrs
    rad = float(cc.separation(c.icrs).deg.max()) + 0.5
    url = (f"https://{VIZIER}/viz-bin/asu-tsv?-source=B/mk/mktypes&-out.max=unlimited"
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
        pts.append(pd.DataFrame(dict(ra=s.ra.deg, dec=s.dec.deg, rad=3.0, sp=sk.sp.str.strip().values)))
    from blanco1968 import per_star, read_blanco
    bl = per_star(read_blanco())
    bl = bl[bl.sptypes.str.match(HOT_RE) & bl.ra1950.notna() & (bl.V < GLIM)]
    c50 = SkyCoord(bl.ra1950.values * u.deg, bl.dec1950.values * u.deg,
                   frame=FK4(equinox=Time("B1950"), obstime=Time("B1950"))).icrs
    pts.append(pd.DataFrame(dict(ra=c50.ra.deg, dec=c50.dec.deg, rad=6.0, sp=bl.sptypes.values)))
    p = pd.concat(pts, ignore_index=True)
    g = SkyCoord(p.ra.values * u.deg, p.dec.values * u.deg).galactic
    return p[in_box(g.l.deg, g.b.deg, bx)].reset_index(drop=True)


def match_positions(pts, g):
    """All Gaia stars (G < GLIM) within each catalogue star's own radius: the same match as the GAVO query below, made on
    ESA's bulk rows (rules section 15.4)."""
    g = g[g.phot_g_mean_mag < GLIM]
    a = SkyCoord(pts.ra.values * u.deg, pts.dec.values * u.deg)
    b = SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg)
    ib, ia, sep, _ = a.search_around_sky(b, pts.rad.max() * u.arcsec)
    m = pd.DataFrame(dict(cid=pts.cid.values[ia], source_id=g.source_id.values[ib], sep=sep.arcsec))
    return m[m.sep <= pts.rad.values[ia]].reset_index(drop=True)


def fetch_cat_hot(bx, tag):
    f = CACHE / f"{tag}_cathot.ecsv"
    if f.exists():
        return Table.read(f).to_pandas()
    pts = catalogue_hot(bx)
    ids = []
    if len(pts):
        pts["cid"] = np.arange(len(pts))
        if BULK:
            import gaia_bulk
            m = match_positions(pts, gaia_bulk.load(gaia_bulk.files_galactic(bx)))
        else:
            import pyvo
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
        best = m.sort_values("sep").drop_duplicates("cid").merge(pts[["cid", "sp"]], on="cid")
        best["ob2"] = best.sp.str.match(OB2_RE)
        ob2 = best.groupby("source_id").ob2.any()
        ids = ob2.index.astype("int64").tolist()
    parts = []
    if BULK and ids:
        import gaia_bulk
        d = gaia_bulk.load(gaia_bulk.files_galactic(bx))
        d = d[d.source_id.isin(ids)].reset_index(drop=True)
        if len(d) != len(ids):
            raise RuntimeError(f"{len(ids) - len(d)} catalogue stars are not in the bulk files")
        parts, ids_todo = [d], []
    else:
        ids_todo = ids
    for i in range(0, len(ids_todo), 2000):
        chunk = ",".join(str(x) for x in ids_todo[i:i + 2000])
        parts.append(esa_sync(f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({chunk})").to_pandas())
        time.sleep(1)
    df = pd.concat(parts) if parts else pd.DataFrame(columns=[c.strip() for c in COLS.split(",")])
    df["cat_hot"] = True
    df["cat_ob2"] = df.source_id.map(ob2).fillna(False).astype(bool) if len(ids) else False
    Table.from_pandas(df).write(f, format="ascii.ecsv", overwrite=True)
    return df


def hot_stars(bx, tag):
    a = fetch_teff_hot(bx, tag)
    c = fetch_cat_hot(bx, tag)
    ob2 = set(c.source_id[c.cat_ob2]) if "cat_ob2" in c else set()
    a = a.assign(cat_hot=a.source_id.isin(c.source_id), cat_ob2=a.source_id.isin(ob2))
    df = pd.concat([a, c[~c.source_id.isin(a.source_id)]], ignore_index=True)
    return df[in_box(df.l, df.b, bx)].reset_index(drop=True)


# ----------------------------------------------------------------- analysis
def add_pm_gal(df):
    c = SkyCoord(ra=df.ra.values * u.deg, dec=df.dec.values * u.deg, pm_ra_cosdec=df.pmra.values * u.mas / u.yr,
                 pm_dec=df.pmdec.values * u.mas / u.yr, frame="icrs").galactic
    return df.assign(mul=c.pm_l_cosb.to_value(u.mas / u.yr), mub=c.pm_b.to_value(u.mas / u.yr))


# ----------------------------------------------------------------- analysis: prereg/phase0_rules.md section 13
# Amendment 1 (pushed 2026-12-22, before any real grading). The HDBSCAN set-up of section 6 is retired (it failed the
# synthetic tests, DECISIONS.md 2026-12-21) and removed from this file. Only the frozen, validated functions are used.
FROZEN = {"src/phase0_groups.py": "2d13321891210d7bcb08d8c22fe2f464b9f6a8b713864e542fbde2396e326dfa",
          "src/phase0_expansion_mix.py": "3dac2617e0a784ec88da1d30aab37e556cde5a822f5136148f76afd73118d612",
          "src/phase0_simulate.py": "d19a336076ed1dffaab22c229f2b990d1ce854b3c03cad03aa6e00a89c068b38"}
S_MIN = 6.0           # section 13.1
BOOT_SEED = 20261222  # section 13.1
POE_MIN = 10.0        # section 13.2 (the validation's cut)
DENS_MAX = 200.0      # section 13.3: highest tested field density, stars per deg2


def check_frozen():
    import hashlib
    for f, h in FROZEN.items():
        got = hashlib.sha256((ROOT / f).read_bytes()).hexdigest()
        if got != h:
            raise RuntimeError(f"{f} changed since the freeze (SHA {got[:12]}..., expected {h[:12]}...): not grading")


def n_lim(d_pc):
    """Section 13.4 detection limit: hot input stars a compact group needs; None outside the tested range."""
    if 1000 <= d_pc < 1600:
        return 100
    if 1600 <= d_pc <= 3500:
        return 60
    return None


def area_deg2(bx):
    return 2 * bx["half_w"] * (np.sin(np.radians(bx["b1"])) - np.sin(np.radians(bx["b0"]))) * 180 / np.pi


def corrected_parallax(d, raw=False):
    """parallax - tentative_parallax_bias. A star with no bias gets NaN and is not used, in the raw repeat too (rules
    section 14.2); it never gets a correction of zero by default."""
    return (d.parallax - (0 if raw else d.tentative_parallax_bias)).where(d.tentative_parallax_bias.notna())


def ruwe_ok(df, allow_empty=False):
    """Main result: RUWE < 1.4 (section 14.5). allow_empty: also stars with no RUWE, mostly binary-star solutions (the
    section 14.2 rule, which failed its check and is reported beside the main result only)."""
    return (df.ruwe < 1.4) | (df.ruwe.isna() & allow_empty)


def input_stars(df, allow_empty=False):
    """Section 13.2 with 14.2 and 14.5: parallax_over_error > 10, usable astrometry."""
    ok = ((df.parallax_over_error > POE_MIN) & ruwe_ok(df, allow_empty) & np.isfinite(df.plx_c) & (df.plx_c > 0)
          & np.isfinite(df["mul"]) & np.isfinite(df["mub"]))
    return df[ok].reset_index(drop=True)


def accepted_groups(s):
    """Frozen finder (phase0_groups.find_groups_v3, S_min = 6), accepted groups only."""
    from phase0_groups import find_groups_v3
    if len(s) == 0:
        return []
    kept = find_groups_v3(s.l.values, s.b.values, s.plx_c.values, s.parallax_error.values, s["mul"].values,
                          s["mub"].values, s_min=S_MIN)
    return [c for c in kept if c["accepted"]]


def m2_fit(s, c, seed=BOOT_SEED):
    """Frozen mixture expansion fit with bootstrap errors (phase0_expansion_mix.fit_mixture_boot), on ALL input stars,
    centred on the finder's centre with its best-scale sigma_pos (section 13.5)."""
    from phase0_expansion_mix import fit_mixture_boot
    return fit_mixture_boot(s.l.values, s.b.values, s.plx_c.values, s.parallax_error.values, s["mul"].values,
                            s["mub"].values, c["centre"], c["scale"][0], seed=seed)


def plain_member_slopes(s, c):
    """Stability check (section 13.5): plain least-squares slopes (src/expansion.py ols) of the members' LSR
    tangential velocities against offset, in the same frame and centre as the mixture fit (as in the validation)."""
    from expansion import ols
    from phase0_groups import features
    m = c["members"]
    _, vl, vb, _ = features(s.l.values, s.b.values, s.plx_c.values, s["mul"].values, s["mub"].values)
    l0, b0, d0 = c["centre"][:3]
    xl = d0 * np.radians((s.l.values - l0 + 180) % 360 - 180) / 1000
    xb = d0 * np.radians(s.b.values - b0) / 1000
    return ols(xl[m], vl[m]).slope, ols(xb[m], vb[m]).slope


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
    """M1 fit: Melnik & Dambis 2020 linear method, src/expansion.py (reproduced on Per OB1)."""
    a = np.sqrt(np.mean(np.radians(dl(m.l, l0)) ** 2 + np.radians(m.b - b0) ** 2)) * r_kpc
    rv = m.radial_velocity.dropna()
    vr = float(np.median(rv)) if len(rv) >= 5 else 0.0
    res = fit_association(m.l.values, m.b.values, m["mul"].values, m["mub"].values, l0, b0, r_kpc, a, vr)
    sig = max(res.ut_l / res.u_l_err, res.ut_b / res.u_b_err)
    return res, a, vr, len(rv), sig


def rv_peak(m):
    rv = m.radial_velocity.dropna()
    return int((np.abs(rv - rv.median()) <= 10).sum()) if len(rv) else 0


def grade_one(row, regions, raw, seed=BOOT_SEED, allow_empty=False):
    tag = row.key
    sb = box(row.lc, row.half_w, row.b_old_min, row.b_old_max, PAD)
    ab = box(row.lc, row.half_w, row.b_old_min, row.b_old_max, 0.0)
    prep = lambda d: add_pm_gal(d.assign(plx_c=corrected_parallax(d, raw)))
    hot = prep(hot_stars(sb, tag))
    s = input_stars(hot, allow_empty)
    dens = len(s) / area_deg2(sb)
    ctrl_n = []
    for i, cb in enumerate(control_boxes(row, regions)):
        ctrl_n.append(len(accepted_groups(input_stars(prep(hot_stars(cb, f"{tag}_ctrl{i}")), allow_empty))))
    groups = accepted_groups(s)
    cands = [c for c in groups if in_box([c["centre"][0]], [c["centre"][1]], ab)[0]]
    nl = n_lim(row.d_M)
    out = dict(name=row["name"], part=row.part, no=row.no, n_hot=len(hot), n_input=len(s), dens_deg2=dens,
               n_hot_no_ruwe=int(hot.ruwe.isna().sum()), n_hot_no_astrometry=int((hot.parallax.isna() | hot.pmra.isna()).sum()),
               ctrl_groups=";".join(map(str, ctrl_n)), n_groups_box=len(groups), n_cands=len(cands),
               dm_M=row.dm0, d_M=row.d_M, N_lim_at_dM=nl if nl else np.nan)
    if not cands:
        tested = dens <= DENS_MAX and nl is not None
        out.update(G1="no group above detection limit" if tested else "below detection limit / outside tested")
        return out, None
    out["G1"] = "ambiguous" if len(ctrl_n) == 2 and min(ctrl_n) > 0 else "real group"
    for c in cands:
        mm = s[c["members"]]
        c["plx"], c["plx_e"], _ = group_parallax(mm.plx_c.values, mm.parallax_error.values)
    best = min(cands, key=lambda c: abs(1 / c["plx"] - row.d_M / 1000) if c["plx"] > 0 else 1e9)
    extras = [c for c in cands if c is not best]
    out["extra_groups"] = ";".join(f"{1000 / c['plx']:.0f}pc(n={int(c['members'].sum())},S={c['S']:.1f},"
                                   f"rv_peak={rv_peak(s[c['members']])})" for c in extras)
    M2 = s[best["members"]].copy()
    p, pe = best["plx"], best["plx_e"]
    dG = 1 / p
    dmG = 5 * np.log10(dG * 1000) - 5
    out.update(S=best["S"], n_M2=len(M2), plx=p, plx_e=pe, d_G=dG * 1000, dm_G=dmG, d_ratio=dG * 1000 / row.d_M,
               sig_pos_pc=best["sig_pos"], sig_v_kms=best["sig_v"], scale=str(best["scale"]),
               G2=("consistent" if abs(dmG - row.dm0) <= 2 * row.dm_sig else ("nearer" if dmG < row.dm0 else "farther")))
    # M1 (section 5, unchanged): published O-B2 stars in the association region within 3 sigma (+0.05 mas)
    pub = hot[hot.cat_ob2 & in_box(hot.l, hot.b, ab) & ruwe_ok(hot, allow_empty) & np.isfinite(hot["mul"])]
    M1 = pub[np.abs(pub.plx_c - p) <= 3 * pub.parallax_error + 0.05]
    l0, b0 = float(np.median(M2.l)), float(np.median(M2.b))  # section 8: M2 median centre for M1
    out["M1_n"] = len(M1)
    if len(M1) >= 3:
        r, a, vr, nrv, sig = expansion(M1, dG, l0, b0)
        out.update(M1_pl=r.fit_l.slope, M1_pl_e=r.fit_l.slope_err, M1_pb=r.fit_b.slope, M1_pb_e=r.fit_b.slope_err,
                   M1_utl=r.ut_l, M1_utb=r.ut_b, M1_ue=np.hypot(r.u_l_err, r.u_b_err) / 2, M1_sig=sig,
                   M1_a_pc=a * 1000, M1_vr=vr, M1_nrv=nrv)
    # M2 (section 13.5): mixture fit, bootstrap errors; e1 from DR4 RVs if >= 5; v_r = 0 always reported
    from phase0_expansion_mix import expansion_verdict
    fit = m2_fit(s, best, seed=seed)
    rv = M2.radial_velocity.dropna()
    vr = float(np.median(rv)) if len(rv) >= 5 else 0.0
    sig0, utl0, utb0 = expansion_verdict(fit)
    sig, utl, utb = expansion_verdict(fit, v_r=vr, r_kpc=dG) if vr else (sig0, utl0, utb0)
    ppl, ppb = plain_member_slopes(s, best)
    unstable = abs(ppl - fit["p_l"]) > 3 * fit["p_l_e"] or abs(ppb - fit["p_b"]) > 3 * fit["p_b_e"]
    out.update(M2_pl=fit["p_l"], M2_pl_e=fit["p_l_e"], M2_pb=fit["p_b"], M2_pb_e=fit["p_b_e"], M2_n_eff=fit["n_eff"],
               M2_a_pc=fit["a"] * 1000, M2_s_kms=fit["s"], M2_utl=utl, M2_utb=utb,
               M2_ue=np.hypot(fit["p_l_e"], fit["p_b_e"]) * fit["a"] / 2, M2_sig=sig, M2_sig_vr0=sig0,
               M2_vr=vr, M2_nrv=len(rv), M2_plain_pl=ppl, M2_plain_pb=ppb, M2_unstable=unstable)
    m1_ok = out["M1_n"] >= 10 and out.get("M1_sig", 0) >= 3
    m2_ok = fit["n_eff"] >= 10 and sig >= 3 and not unstable
    if out["G1"] != "real group":
        out["G3"] = "not graded"
    else:
        out["G3"] = "expanding" if m1_ok and m2_ok else ("mixed" if m1_ok or m2_ok else "not detected")
    # section 16 (Amendment 4): reported beside G3, never replacing it: the same verdict if the unstable flag is ignored
    m2_nf = fit["n_eff"] >= 10 and sig >= 3
    out["G3_without_flag"] = out["G3"] if out["G3"] == "not graded" else (
        "expanding" if m1_ok and m2_nf else ("mixed" if m1_ok or m2_nf else "not detected"))
    R = row.R_M / 1000 * (dG * 1000 / row.d_M)  # kpc, Markarian's radius rescaled to the Gaia distance
    out.update(vR_l=fit["p_l"] * R, vR_b=fit["p_b"] * R, R_pc=R * 1000)
    p_mean = (fit["p_l"] + fit["p_b"]) / 2
    out["tau_Myr"] = kinematic_age_myr(p_mean) if out["G3"] == "expanding" and p_mean > 0 else np.nan
    # confirmation (section 10): RV peak; RV gradient along the line of sight
    out["rv_peak"] = rv_peak(M2)
    g = M2.dropna(subset=["radial_velocity"])
    g = g[g.parallax_over_error > 10]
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
    check_frozen()
    raw = "--raw" in sys.argv
    only = [a for a in sys.argv[2:] if not a.startswith("--")]
    rows, members = [], []
    for _, r in t.iterrows():
        if only and r.key not in only:
            continue
        o, m = grade_one(r, regions, raw)
        alt, _ = grade_one(r, regions, raw, allow_empty=True)  # section 14.3: always reported beside the result
        o.update(G1_empty_ok=alt["G1"], G3_empty_ok=alt.get("G3"), G3_without_flag_empty_ok=alt.get("G3_without_flag"),
                 d_G_empty_ok=alt.get("d_G"), n_M2_empty_ok=alt.get("n_M2"),
                 n_input_empty_ok=alt["n_input"],
                 depends_on_binary_rule=alt["G1"] != o["G1"] or alt.get("G3") != o.get("G3"))
        o["seen_before_rules"] = r.key == "Per_I"
        rows.append(o)
        if m is not None:
            members.append(m)
        print(f"{r['name']:8s} G1={o['G1']:30s} G2={o.get('G2', '-'):10s} G3={o.get('G3', '-')}", flush=True)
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
