"""Do the 14 closer hot stars in the Mirzoyan et al. 1991 field belong to Cam OB1?

Rules: prereg/phase0_cam_ob1_test.md, pushed before the target stars were run.
Usage: .venv/bin/python src/cam_ob1_test.py --reference   (published Cam OB1 members only; no target stars)
       .venv/bin/python src/cam_ob1_test.py               (full test; writes results/ and data/derived/)
"""
import os
import sys

os.environ["SOURCE"] = "gavo"  # provisional data, as in the 1991 test
os.environ.pop("RAWPLX", None)

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.stats import fisher_exact

import mirzoyan_two_assoc as m

ROOT = m.ROOT
K = 4.740470446
PLX = (0.70, 1.10)
DR2_ZP = -0.029           # mas, Gaia DR2 global zero point (Lindegren et al. 2018, arXiv:1804.09366)
R0, SUN = 8.122, (12.9, 245.6, 7.78)   # kpc, km/s: astropy Galactocentric "v4.0" values and references
VC = 233.4                # km/s, flat curve; varied by +-10 as a check
CHI2 = 5.99               # 95% for two axes
CENTRE, RADIUS = (140.0, 1.5), 5.0     # Cam OB1 subgroup 1A, ~10x10 deg (arXiv:1308.6162 Table 1)
NEED_REF, NEED_VEL, NEED_POS, MAX_CONTROL, MAX_P = 10, 8, 7, 0.50, 0.05
N_EXPECT = 14


def expected_v(l, b, d, vc=VC):
    """(v_l, v_b) in km/s that a star on a circular orbit shows us, from solar motion and a flat rotation curve."""
    l, b = np.radians(l), np.radians(b)
    x, y = R0 - d * np.cos(b) * np.cos(l), d * np.cos(b) * np.sin(l)   # x from the centre toward the Sun
    r = np.hypot(x, y)
    du = vc * y / r - SUN[0]          # U toward the Galactic centre
    dv = vc * x / r - SUN[1]          # V along rotation
    dw = -SUN[2]
    vl = -du * np.sin(l) + dv * np.cos(l)
    vb = -du * np.cos(l) * np.sin(b) - dv * np.sin(l) * np.sin(b) + dw * np.cos(b)
    return vl, vb


def residual(df, vc=VC):
    d = 1 / df.plx.values
    el, eb = expected_v(df.l.values, df.b.values, d, vc)
    return np.c_[K * df.pml.values * d - el, K * df.pmb.values * d - eb]


def reference():
    rows = []
    for ln in open(ROOT / "data/raw/melnik_dambis2020_table1.dat"):
        if "CAM OB1" not in ln:
            continue
        rows.append((ln.split("CAM OB1")[0].strip(), ln))
    out = []
    for name, ln in rows:
        tail = ln.split()
        i = [k for k, s in enumerate(tail) if s == "0.80"][0]     # r column, then alpha delta G l b par e mul e mub e
        v = tail[i + 1:]
        if len(v) < 13:
            continue                                               # no Gaia DR2 match
        a = list(map(float, v[:11]))
        out.append(dict(name=" ".join(name.split()), l=a[3], b=a[4], par=a[5], e_par=a[6], pml=a[7], pmb=a[9],
                        n_vis=int(v[-2]), ruwe=float(v[-1])))
    d = pd.DataFrame(out)
    d["plx"] = d.par - DR2_ZP
    return d, d[(d.ruwe < 1.4) & (d.n_vis > 8) & d.plx.between(*PLX)].reset_index(drop=True)


def centre(v):
    c = np.median(v, 0)
    return c, 1.4826 * np.median(np.abs(v - c), 0)


def passes(v, c, s):
    return (((v - c) / s) ** 2).sum(1) <= CHI2


def targets():
    j = pd.read_csv(ROOT / f"data/derived/mirzoyan1991_dr4_crossmatch{m.SUFFIX}.csv")
    A = j[(j.match_status == "ok") & (j.ruwe < 1.4) & j.plx_c.notna()]
    f = m.fit_mix(A.plx_c.values, A.parallax_error.values, 2)
    N = A[f["post"][:, int(np.argmax(f["mu"]))] > 0.5]
    pm0 = (np.median(N.pmra), np.median(N.pmdec))
    g = m.fetch_field()
    g = g[g.phot_g_mean_mag < m.GLIM].reset_index(drop=True)
    g["plx"] = g.parallax - g.tentative_parallax_bias
    G = g[m.in_field_b1900(g.ra.values, g.dec.values) & (g.ruwe < 1.4) & (g.parallax_over_error > 5)].copy()
    gc = SkyCoord(G.ra.values * u.deg, G.dec.values * u.deg)
    bl = m.per_star(m.read_blanco())
    bl = bl[bl.sptypes.str.match(r"^(O|B0|B1|B2)(?![0-9])") & bl.ra1950.notna()]
    hot = np.zeros(len(G), bool)
    for (r, d), lim in ((m.to_icrs(bl.ra1950.values, bl.dec1950.values, "B1950"), 6), (m.fetch_skiff(), 3)):
        hot |= gc.match_to_catalog_sky(SkyCoord(np.asarray(r) * u.deg, np.asarray(d) * u.deg))[1].arcsec <= lim
    B = G[hot & G.plx.between(*PLX)].copy()
    c = SkyCoord(B.ra.values * u.deg, B.dec.values * u.deg, pm_ra_cosdec=B.pmra.values * u.mas / u.yr,
                 pm_dec=B.pmdec.values * u.mas / u.yr).galactic
    B["l"], B["b"] = c.l.deg, c.b.deg
    B["pml"], B["pmb"] = c.pm_l_cosb.value, c.pm_b.value
    B["target"] = np.hypot(B.pmra - pm0[0], B.pmdec - pm0[1]) <= 1.82
    B["in_1991_list"] = B.source_id.astype("int64").isin(j.source_id.dropna().astype("int64"))
    return B.reset_index(drop=True)


def main():
    allref, ref = reference()
    v = residual(ref)
    c, s = centre(v)
    print(f"Cam OB1 rows with DR2 data {len(allref)}; usable reference {len(ref)}")
    print(f"centre {c.round(1)} km/s, scatter {s.round(1)} km/s; reference stars passing their own test {passes(v, c, s).sum()}")
    if "--reference" in sys.argv:
        print(ref.assign(vl=v[:, 0].round(1), vb=v[:, 1].round(1))[["name", "l", "b", "plx", "vl", "vb"]].to_string())
        return
    B = targets()
    vB = residual(B)
    B["v_l"], B["v_b"] = vB.T
    B["vel_ok"] = passes(vB, c, s)
    sep = SkyCoord(B.l.values * u.deg, B.b.values * u.deg).separation(SkyCoord(CENTRE[0] * u.deg, CENTRE[1] * u.deg)).deg
    B["pos_ok"] = sep <= RADIUS
    T, C = B[B.target], B[~B.target]
    if len(T) != N_EXPECT:
        raise SystemExit(f"expected {N_EXPECT} targets, got {len(T)}: stop and report")
    nv, npos, nboth, ctrl = T.vel_ok.sum(), T.pos_ok.sum(), (T.vel_ok & T.pos_ok).sum(), C.vel_ok.mean()
    pval = fisher_exact([[nv, len(T) - nv], [C.vel_ok.sum(), (~C.vel_ok).sum()]], alternative="greater")[1]
    if len(ref) < NEED_REF:
        verdict = "can't tell"
    elif nv < NEED_VEL or npos < NEED_POS:
        verdict = "not consistent with Cam OB1 as a group"
    elif ctrl <= MAX_CONTROL and pval < MAX_P:
        verdict = "consistent with Cam OB1"
    else:
        verdict = "can't tell"
    rng = np.random.default_rng(20261224)
    boot = []
    for _ in range(2000):
        cb, sb = centre(v[rng.integers(0, len(v), len(v))])
        boot.append(passes(vB[B.target.values], cb, np.maximum(sb, 0.5)).sum())
    lo, hi = np.percentile(boot, [16, 84])
    vary = []
    for vc in (VC - 10, VC + 10):
        cc, ss = centre(residual(ref, vc))
        p = passes(residual(B, vc), cc, ss)
        vary.append(f"{vc:.0f} km/s: {p[B.target.values].sum()} targets, {p[~B.target.values].mean():.0%} of control")
    L = ["# Do the 14 closer hot stars belong to Cam OB1?", "",
         "> **PROVISIONAL**: GAVO mirror with a constant parallax correction. Rules: `prereg/phase0_cam_ob1_test.md`.", "",
         f"## Verdict: **{verdict}**", "", "| check | value | needed |", "|---|---|---|",
         f"| usable Cam OB1 reference stars | {len(ref)} | ≥ {NEED_REF} |",
         f"| control stars that match Cam OB1's motion | {C.vel_ok.sum()} of {len(C)} ({ctrl:.0%}) | ≤ {MAX_CONTROL:.0%}, or the test can't tell |",
         f"| target stars that match Cam OB1's motion | {nv} of {len(T)} (68% range {lo:.0f}–{hi:.0f}) | ≥ {NEED_VEL} |",
         f"| targets match more often than control (Fisher, one-sided) | p = {pval:.3f} | < {MAX_P} |",
         f"| target stars within {RADIUS:.0f}° of subgroup 1A's centre | {npos} of {len(T)} (control: {C.pos_ok.sum()} of {len(C)}) | ≥ {NEED_POS} |", "",
         f"- Target stars passing both checks: {nboth}. Targets that are also in the 1991 list: {T.in_1991_list.sum()}.",
         f"- Cam OB1 reference: centre {c[0]:.1f} / {c[1]:.1f} km/s, scatter {s[0]:.1f} / {s[1]:.1f} km/s (l / b, after solar motion and rotation).",
         f"- Rotation speed varied: {'; '.join(vary)}."]
    (ROOT / "results/cam_ob1_test_provisional_gavo.md").write_text("\n".join(L) + "\n")
    B[["source_id", "l", "b", "plx", "parallax_error", "pml", "pmb", "v_l", "v_b", "vel_ok", "pos_ok", "target",
       "in_1991_list"]].round(4).to_csv(ROOT / "data/derived/cam_ob1_test_provisional_gavo.csv", index=False)
    print("\n".join(L))


if __name__ == "__main__":
    main()
