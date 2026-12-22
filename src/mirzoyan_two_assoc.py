"""Blind Gaia DR4 test of Mirzoyan, Ambaryan & Garibdzhanyan 1991 (Astrofizika 34, 357):
is the Per OB1 field two associations, a near one at ~1160 pc and a far one at ~2340 pc?

Rules: prereg/phase0_mirzoyan1991_two_associations.md; operational details and matching rules in
DECISIONS.md (2026-12-21), all pushed before this script was first run.
Parallax: corrected = parallax - tentative_parallax_bias (arXiv:2612.03167; usage arXiv:2612.10109 eq. 2).

Usage: .venv/bin/python src/mirzoyan_two_assoc.py   (writes results/mirzoyan1991_two_associations.md and .png)
"""
import gzip
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import FK4, ICRS, SkyCoord
from astropy.time import Time

from blanco1968 import PATH as BLANCO_PATH
from blanco1968 import per_star, read_blanco

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/mirzoyan1991_field_dr4.ecsv"
SKIFF_RAW = ROOT / "data/raw/skiff_mk_field.tsv"
K = 4.74047
GLIM = 12.5


# ---------------------------------------------------------------- positions
def b1900_positions():
    """Seq -> (ra, dec) in FK4 B1900 from bytes 46-55 (coarse: 0.1 min RA, 1' Dec)."""
    out = {}
    with gzip.open(BLANCO_PATH, "rt", encoding="latin-1") as fh:
        for ln in fh:
            ln = ln.rstrip("\n").ljust(162)
            s = ln[5:10].strip()
            if not s or int(s) in out:
                continue
            h, dm, sg, dd, dmn = ln[45:47].strip(), ln[47:50].strip(), ln[50], ln[51:53].strip(), ln[53:55].strip()
            if h and dm and dd:
                ra = 15 * (int(h) + int(dm) / 600)
                dec = (-1 if sg == "-" else 1) * (int(dd) + int(dmn or 0) / 60)
                out[int(s)] = (ra, dec)
    return out


def to_icrs(ra, dec, equinox):
    c = SkyCoord(np.asarray(ra, float) * u.deg, np.asarray(dec, float) * u.deg,
                 frame=FK4(equinox=Time(equinox, format="byear_str"), obstime=Time(equinox, format="byear_str")))
    c = c.transform_to(ICRS())
    return c.ra.deg, c.dec.deg


def field_box_icrs():
    """Corners of the paper's field (RA 1h25m-3h00m, Dec 45-70 deg, B1900) in ICRS, +0.5 deg margin."""
    ra = np.r_[np.linspace(21.25, 45.0, 20), np.linspace(21.25, 45.0, 20), np.full(20, 21.25), np.full(20, 45.0)]
    de = np.r_[np.full(20, 45.0), np.full(20, 70.0), np.linspace(45, 70, 20), np.linspace(45, 70, 20)]
    r, d = to_icrs(ra, de, "B1900")
    return r.min() - 0.5 / np.cos(np.radians(70)), r.max() + 0.5 / np.cos(np.radians(70)), d.min() - 0.5, d.max() + 0.5


def in_field_b1900(ra, dec):
    c = SkyCoord(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg).transform_to(
        FK4(equinox=Time("B1900"), obstime=Time("B1900")))
    rh = c.ra.hour
    return (rh >= 1 + 25 / 60) & (rh <= 3.0) & (c.dec.deg >= 45) & (c.dec.deg <= 70)


# ---------------------------------------------------------------- data
PROVISIONAL = __import__("os").environ.get("SOURCE") == "gavo"
BIAS_CONST = -0.0587
SUFFIX = ("_provisional_gavo" + ("_rawplx" if __import__("os").environ.get("RAWPLX") == "1" else "")) if __import__("os").environ.get("SOURCE") == "gavo" else ""  # median ESA tentative_parallax_bias, Per OB1 field (DECISIONS.md 2026-12-21)


def fetch_field():
    from astropy.table import Table
    if PROVISIONAL:  # GAVO gaia.dr4lite fallback: no bias or teff columns
        t = Table.read(ROOT / "data/raw/mirzoyan1991_field_gavo_dr4lite.ecsv").to_pandas()
        t["tentative_parallax_bias"] = BIAS_CONST if __import__("os").environ.get("RAWPLX") != "1" else 0.0
        t["teff"] = np.nan
        t["parallax_over_error"] = t.parallax / t.parallax_error
        return t
    if RAW.exists():
        return Table.read(RAW).to_pandas()
    import time

    from astropy.table import unique, vstack
    from astroquery.gaia import Gaia
    r0, r1, d0, d1 = field_box_icrs()
    sql = "\n".join(ln for ln in (ROOT / "queries/mirzoyan1991_field.sql").read_text().splitlines()
                    if not ln.lstrip().startswith("--"))  # comments confuse the archive parser under load
    # The archive silently caps results (async 50,000 rows; sync 2,000). Fetch Dec strips with async queries;
    # any strip that reaches CAP (kept at the lower, sync value) is split in half and refetched, so no row can be dropped silently.
    CAP = 2000
    parts, todo = [], list(zip(np.linspace(d0, d1, 121)[:-1], np.linspace(d0, d1, 121)[1:]))
    cache = ROOT / "data/raw/mirzoyan1991_strips"  # one file per finished strip, so a failed run resumes
    cache.mkdir(parents=True, exist_ok=True)
    from astropy.table import Table
    while todo:
        a, b = todo.pop(0)
        f = cache / f"strip_{a:.4f}_{b:.4f}.ecsv"
        if f.exists():
            parts.append(Table.read(f))
            continue
        q = sql.format(ra0=r0, ra1=r1, de0=a, de1=b, glim=GLIM)
        for attempt in range(3):
            try:
                t = Gaia.launch_job_async(q).get_results()  # sync queue times out (DECISIONS.md 2026-12-22)
                break
            except Exception as exc:  # archive under load: wait and retry gently (3 attempts), then stop
                print(f"strip {a:.3f}-{b:.3f}: attempt {attempt + 1} failed ({str(exc).strip()[:80]}); waiting", flush=True)
                time.sleep(min(60 * (attempt + 1), 600))
        else:
            raise RuntimeError("Gaia archive unavailable")
        if len(t) >= CAP:
            m = (a + b) / 2
            todo[:0] = [(a, m), (m, b)]
            continue
        t.write(f, format="ascii.ecsv", overwrite=True)
        parts.append(t)
        print(f"strip {a:.3f}-{b:.3f}: {len(t)} rows ({len(todo)} strips left)", flush=True)
        time.sleep(1)
    t = unique(vstack(parts), keys="source_id")  # strips share their edges (BETWEEN is inclusive)
    t.write(RAW, format="ascii.ecsv", overwrite=True)
    return t.to_pandas()


def fetch_skiff():
    """O-B2 entries of Skiff's MK catalogue (VizieR B/mk, Harvard mirror) for the Sample B 'published type' leg."""
    if not SKIFF_RAW.exists():
        import urllib.request
        url = ("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/mk/mktypes&-out.max=unlimited"
               "&-out=Name,Mag,n_Mag,SpType,RAJ2000,DEJ2000&-c=033.5+57.5&-c.eq=J2000&-c.bd=36x30&Mag=<12.5")
        SKIFF_RAW.write_bytes(urllib.request.urlopen(url, timeout=300).read())
    df = pd.read_csv(SKIFF_RAW, sep="\t", comment="#", skiprows=[1, 2], dtype=str)
    df = df[df.RAJ2000.fillna("").str.strip().str.len() > 0]
    df = df[df.SpType.str.strip().str.match(r"^(O|B0|B1|B2)(?![0-9])")]
    c = SkyCoord(df.RAJ2000.str.strip(), df.DEJ2000.str.strip(), unit=(u.hourangle, u.deg))
    return c.ra.deg, c.dec.deg


# ---------------------------------------------------------------- matching
def identify(members, blanco):
    j = members.join(blanco, on="blanco_no", rsuffix="_b")
    j["dV"] = j["V"] - j["V_b"]
    first = j.sptypes.fillna("").str.strip().str[:1]
    j["id_status"] = "ok"
    j.loc[~j.blanco_no.isin(blanco.index), "id_status"] = "absent from catalogue"
    # Rule (DECISIONS.md): wrong object if the catalogue HAS a type that is not O/B, or |dV| > 0.5. A blank type is not evidence.
    bad = j.blanco_no.isin(blanco.index) & (((first != "") & ~first.isin(["O", "B"])) | (j.dV.abs() > 0.5))
    j.loc[bad, "id_status"] = "wrong object (type/V mismatch)"
    j["dV_flag"] = j.dV.abs().between(0.1, 0.5)
    return j


def crossmatch(j, g):
    gc = SkyCoord(g.ra.values * u.deg, g.dec.values * u.deg)
    b19 = b1900_positions()
    res = []
    for _, r in j.iterrows():
        rec = dict(blanco_no=r.blanco_no, source_id=None, sep_arcsec=np.nan, match_status=r.id_status, pos_source="")
        if r.id_status != "ok":
            res.append(rec)
            continue
        if np.isfinite(r.ra1950):
            ra, de = to_icrs([r.ra1950], [r.dec1950], "B1950")
            rad, rec["pos_source"] = 6.0, "B1950"
        elif r.blanco_no in b19:
            ra, de = to_icrs([b19[r.blanco_no][0]], [b19[r.blanco_no][1]], "B1900")
            rad, rec["pos_source"] = 90.0, "B1900 (coarse)"
        else:
            rec["match_status"] = "no position"
            res.append(rec)
            continue
        c = SkyCoord(ra[0] * u.deg, de[0] * u.deg)
        sep = c.separation(gc).arcsec
        cand = np.where(sep <= rad)[0]
        if len(cand) == 0:
            rec["match_status"] = "no DR4 source"
        elif rad == 6.0:
            o = cand[np.argsort(sep[cand])]
            rec.update(source_id=int(g.source_id.iloc[o[0]]), sep_arcsec=sep[o[0]],
                       match_status="ok" if len(o) == 1 else "ambiguous (2 sources within 6\")")
        else:
            dg = np.abs(g.phot_g_mean_mag.values[cand] - r.V)
            o = np.argsort(dg)
            ok = dg[o[0]] < 0.5 and (len(o) == 1 or dg[o[1]] - dg[o[0]] > 0.3)
            rec.update(source_id=int(g.source_id.iloc[cand[o[0]]]), sep_arcsec=sep[cand[o[0]]],
                       match_status="ok" if ok else "ambiguous (photometry)")
        res.append(rec)
    out = pd.DataFrame(res)
    out["source_id"] = out.source_id.astype("Int64")
    return out


# ---------------------------------------------------------------- mixture (deconvolved, EM)
def fit_mix(x, e, k, n_iter=2000, seed=0):
    rng = np.random.default_rng(seed)
    best = None
    for start in range(30):
        if k == 1:
            mu, sd, w = np.array([np.mean(x)]), np.array([np.std(x)]), np.array([1.0])
        else:
            mu = np.sort(rng.choice(x, 2, replace=False)) if start else np.percentile(x, [20, 80])
            sd, w = np.full(2, np.std(x) / 2), np.full(2, 0.5)
        for _ in range(n_iter):
            var = sd[None, :] ** 2 + e[:, None] ** 2
            lp = np.log(w)[None, :] - 0.5 * np.log(2 * np.pi * var) - 0.5 * (x[:, None] - mu[None, :]) ** 2 / var
            mx = lp.max(1, keepdims=True)
            ll = (mx[:, 0] + np.log(np.exp(lp - mx).sum(1))).sum()
            r = np.exp(lp - mx)
            r /= r.sum(1, keepdims=True)
            w = r.mean(0)
            # Extreme deconvolution M-step (Bovy, Hogg & Roweis 2011, arXiv:0905.2979)
            s2 = sd[None, :] ** 2
            bij = mu[None, :] + s2 / var * (x[:, None] - mu[None, :])
            Bij = s2 - s2 ** 2 / var
            rs = r.sum(0)
            mu_new = (r * bij).sum(0) / rs
            sd_new = np.sqrt(np.maximum((r * ((bij - mu_new[None, :]) ** 2 + Bij)).sum(0) / rs, 1e-10))
            if np.allclose(mu_new, mu, atol=1e-9) and np.allclose(sd_new, sd, atol=1e-9):
                mu, sd = mu_new, sd_new
                break
            mu, sd = mu_new, sd_new
            if np.any(w < 1e-6):
                break
        var = sd[None, :] ** 2 + e[:, None] ** 2
        lp = np.log(w)[None, :] - 0.5 * np.log(2 * np.pi * var) - 0.5 * (x[:, None] - mu[None, :]) ** 2 / var
        mx = lp.max(1, keepdims=True)
        ll = (mx[:, 0] + np.log(np.exp(lp - mx).sum(1))).sum()
        post = np.exp(lp - mx)
        post /= post.sum(1, keepdims=True)
        if best is None or ll > best[0]:
            best = (ll, mu, sd, w, post)
        if k == 1:
            break
    ll, mu, sd, w, post = best
    p = 2 if k == 1 else 5
    return dict(ll=ll, mu=mu, sd=sd, w=w, post=post, bic=p * np.log(len(x)) - 2 * ll)


def intrinsic_disp(v, err):
    return np.sqrt(max(np.var(v, ddof=1) - np.mean(err ** 2), 0.0))


# ---------------------------------------------------------------- main
def main():
    members = pd.read_csv(ROOT / "data/derived/mirzoyan1991_members.csv")
    blanco = per_star(read_blanco())
    j = identify(members, blanco)
    g = fetch_field()
    g = g[g.phot_g_mean_mag < GLIM].reset_index(drop=True)
    g["plx_c"] = g.parallax - g.tentative_parallax_bias
    g["source_id"] = g.source_id.astype("int64").astype("Int64")
    xm = crossmatch(j, g)
    j = j.merge(xm, on="blanco_no")
    j = j.merge(g, on="source_id", how="left", suffixes=("", "_g"))
    j.to_csv(ROOT / f"data/derived/mirzoyan1991_dr4_crossmatch{SUFFIX}.csv", index=False,
             columns=["blanco_no", "table", "association", "sptype", "V", "V_b", "dV", "dV_flag", "id_status",
                      "pos_source", "match_status", "source_id", "sep_arcsec", "phot_g_mean_mag", "parallax",
                      "tentative_parallax_bias", "plx_c", "parallax_error", "pmra", "pmdec", "pmra_error",
                      "pmdec_error", "ruwe", "teff"])

    A = j[(j.match_status == "ok") & (j.ruwe < 1.4) & j.plx_c.notna()].copy()
    # Duplicate DR4 sources (two paper numbers -> one star) are reported and both dropped
    dup = A.source_id[A.source_id.duplicated(keep=False)]
    A = A[~A.source_id.isin(dup)]
    x, e = A.plx_c.values, A.parallax_error.values
    m1, m2 = fit_mix(x, e, 1), fit_mix(x, e, 2)
    dbic = m1["bic"] - m2["bic"]
    near = int(np.argmax(m2["mu"]))
    far = 1 - near
    A["p_near"] = m2["post"][:, near]
    N = A[A.p_near > 0.5]
    mu_n, sd_n = m2["mu"][near], m2["sd"][near]
    d_n = 1.0 / mu_n
    disp_ra = K * d_n * intrinsic_disp(N.pmra.values, N.pmra_error.values)
    disp_de = K * d_n * intrinsic_disp(N.pmdec.values, N.pmdec_error.values)

    # Sample B
    inf = in_field_b1900(g.ra.values, g.dec.values)
    G = g[inf & (g.ruwe < 1.4) & (g.parallax_over_error > 5)].copy()
    gc = SkyCoord(G.ra.values * u.deg, G.dec.values * u.deg)
    bl = blanco[blanco.sptypes.str.match(r"^(O|B0|B1|B2)(?![0-9])") & blanco.ra1950.notna()]
    bra, bde = to_icrs(bl.ra1950.values, bl.dec1950.values, "B1950")
    _, sep_b, _ = gc.match_to_catalog_sky(SkyCoord(bra * u.deg, bde * u.deg))
    sra, sde = fetch_skiff()
    _, sep_s, _ = gc.match_to_catalog_sky(SkyCoord(sra * u.deg, sde * u.deg))
    G["hot"] = (G.teff >= 15000) | (sep_b.arcsec <= 6) | (sep_s.arcsec <= 3)
    B = G[G.hot]
    in_A = B.source_id.isin(j.source_id.dropna())
    win = (B.plx_c >= mu_n - 2 * sd_n) & (B.plx_c <= mu_n + 2 * sd_n)
    field = B[win & ~in_A]
    f_ra = K * d_n * intrinsic_disp(field.pmra.values, field.pmra_error.values) if len(field) > 2 else np.nan
    f_de = K * d_n * intrinsic_disp(field.pmdec.values, field.pmdec_error.values) if len(field) > 2 else np.nan
    pm0 = np.array([np.median(N.pmra), np.median(N.pmdec)]) if len(N) else np.array([np.nan, np.nan])
    BW = B[(B.plx_c >= 0.70) & (B.plx_c <= 1.10)]
    dpm = np.hypot(BW.pmra - pm0[0], BW.pmdec - pm0[1])
    n_in, n_ring = int((dpm <= 1.82).sum()), int(((dpm > 1.82) & (dpm <= 3.64)).sum())
    dens_ratio = (n_in / (np.pi * 1.82 ** 2)) / max(n_ring / (np.pi * (3.64 ** 2 - 1.82 ** 2)), 1e-9)

    # Verdict (prereg section "What counts as a result", with DECISIONS.md operational definitions)
    c_bic = dbic > 10
    c_pos = 0.70 <= mu_n <= 1.10
    c_n = len(N) >= 15
    c_cm = disp_ra < 10 and disp_de < 10
    like_field = (disp_ra >= 0.8 * f_ra) and (disp_de >= 0.8 * f_de)
    c_B = n_in >= 10 and dens_ratio >= 2
    if c_bic and c_pos and c_n and c_cm and not like_field:
        verdict = "confirmed" if c_B else "new-unconfirmed (Sample A passes; Sample B does not)"
    elif c_bic and c_pos and c_n and not c_cm:
        verdict = "partly (a distance group exists but is not co-moving)"
    else:
        verdict = "not confirmed"

    # Descriptive: the paper's own split
    T2 = A[A.table == "T2"]
    T34 = A[A.table != "T2"]

    def wmean(d):
        w = 1 / d.parallax_error ** 2
        return np.sum(w * d.plx_c) / np.sum(w), np.median(d.plx_c), len(d)

    status_counts = j.match_status.value_counts()
    L = ["# Blind Gaia DR4 test: is Per OB1 two associations? (Mirzoyan, Ambaryan & Garibdzhanyan 1991)", "",
         "Rules: `prereg/phase0_mirzoyan1991_two_associations.md` + `DECISIONS.md` (2026-12-21), pushed before this ran.",
         "Parallax corrected as parallax − tentative_parallax_bias (arXiv:2612.03167). Script: `src/mirzoyan_two_assoc.py`.", "",
         f"## Verdict: **{verdict}**", "",
         "| criterion | value | needed | pass |", "|---|---|---|---|",
         f"| BIC prefers two components | ΔBIC = {dbic:.1f} | > 10 | {c_bic} |",
         f"| near component mean parallax | {mu_n:.3f} mas (σ = {sd_n:.3f}; d ≈ {1000 / mu_n:.0f} pc) | 0.70–1.10 mas | {c_pos} |",
         f"| stars in near component (p > 0.5) | {len(N)} | ≥ 15 | {c_n} |",
         f"| near group intrinsic PM dispersion | {disp_ra:.1f} / {disp_de:.1f} km/s (RA/Dec) | both < 10 | {c_cm} |",
         f"| field hot stars, same parallax window (n = {len(field)}) | {f_ra:.1f} / {f_de:.1f} km/s | near ≥ 0.8× field on both = 'like field' | like field: {like_field} |",
         f"| Sample B: hot stars at 0.70–1.10 mas within 1.82 mas/yr of near PM | {n_in} (density ratio vs ring {dens_ratio:.2f}) | ≥ 10 and ≥ 2 | {c_B} |", "",
         "## Mixture fit (Sample A)", "",
         f"Sample A: {len(A)} stars (matched, RUWE < 1.4, duplicates removed: {dup.nunique()}).", "",
         f"- one component: mean {m1['mu'][0]:.3f} mas, σ {m1['sd'][0]:.3f}, BIC {m1['bic']:.1f}",
         f"- two components: means {m2['mu'][near]:.3f} / {m2['mu'][far]:.3f} mas, σ {m2['sd'][near]:.3f} / {m2['sd'][far]:.3f}, "
         f"weights {m2['w'][near]:.2f} / {m2['w'][far]:.2f}, BIC {m2['bic']:.1f}", "",
         "## The paper's own split, seen by DR4 (descriptive, not part of the verdict)", "",
         "| paper group | paper distance | N in Sample A | DR4 weighted mean parallax | median | implied distance |",
         "|---|---|---|---|---|---|"]
    for lab, d, dist in (("Per OB1* (near, Table 2)", T2, "1160 ± 250 pc"), ("Per OB1** (far, Tables 3–4)", T34, "2340 ± 730 pc")):
        wm, md, n = wmean(d)
        L.append(f"| {lab} | {dist} | {n} | {wm:.3f} mas | {md:.3f} mas | {1000 / wm:.0f} pc |")
    nearT2 = (T2.plx_c > 0.70).sum()
    L += ["", f"Table 2 stars with corrected parallax > 0.70 mas (closer than ~1.4 kpc): {nearT2} of {len(T2)}.", "",
          "## Identification and matching (168 stars)", "", "| status | n |", "|---|---|"]
    L += [f"| {k} | {v} |" for k, v in status_counts.items()]
    L += ["", "Per-star table: `data/derived/mirzoyan1991_dr4_crossmatch.csv`.", ""]
    (ROOT / f"results/mirzoyan1991_two_associations{SUFFIX}.md").write_text("\n".join(L) + "\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    bins = np.arange(-0.1, 1.6, 0.05)
    ax[0].hist(T34.plx_c, bins, alpha=.6, label="paper: far (Per OB1**)")
    ax[0].hist(T2.plx_c, bins, alpha=.6, label="paper: near (Per OB1*)")
    ax[0].axvline(1 / 1.16, ls="--", c="k", lw=1)
    ax[0].axvline(1 / 2.34, ls=":", c="k", lw=1)
    ax[0].set(xlabel="Gaia DR4 corrected parallax (mas)", ylabel="stars", title="Paper's groups in DR4 (dashed: 1160 pc, dotted: 2340 pc)")
    ax[0].legend(fontsize=8)
    ax[1].scatter(A.pmra, A.pmdec, c=A.p_near, cmap="coolwarm", s=14)
    ax[1].set(xlabel="pmra (mas/yr)", ylabel="pmdec (mas/yr)", title="Sample A proper motions (colour: P(near))")
    fig.tight_layout()
    fig.savefig(ROOT / f"results/mirzoyan1991_two_associations{SUFFIX}.png", dpi=130)
    print("\n".join(L))


if __name__ == "__main__":
    main()
