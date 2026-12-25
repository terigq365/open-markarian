"""Would the 1991 two-association test have found a real near group? Planted-group (injection) check.

Rules: prereg/phase0_mirzoyan_injection.md, pushed before any planted sample was run.
Usage: .venv/bin/python src/mirzoyan_injection.py --real   (only checks that this code reproduces the real result)
       .venv/bin/python src/mirzoyan_injection.py          (full check)
"""
import os
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[k] = "1"
os.environ["SOURCE"] = "gavo"
os.environ.pop("RAWPLX", None)
from multiprocessing import Pool

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

import mirzoyan_two_assoc as m

ROOT, K = m.ROOT, m.K
N_TRIALS, SEED0 = 200, 910000
D_NEAR = 1160.0  # pc, Mirzoyan et al. 1991
# name: (true near stars out of 22, depth sigma in pc, velocity dispersion per axis in km/s)
SCEN = {"main: 22 of 22 near, depth 50 pc, 4 km/s": (22, 50, 4.0),
        "published spread: 22 near, depth 250 pc, 4 km/s": (22, 250, 4.0),
        "colder group: 22 near, 50 pc, 2 km/s": (22, 50, 2.0),
        "hotter group: 22 near, 50 pc, 6 km/s": (22, 50, 6.0),
        "18 of 22 near, 50 pc, 4 km/s": (18, 50, 4.0),
        "15 of 22 near, 50 pc, 4 km/s": (15, 50, 4.0),
        "11 of 22 near, 50 pc, 4 km/s": (11, 50, 4.0),
        "no near group": (0, 50, 4.0)}
COLS = ["plx", "e", "pmra", "pmdec", "e_ra", "e_de"]


def load():
    j = pd.read_csv(ROOT / f"data/derived/mirzoyan1991_dr4_crossmatch{m.SUFFIX}.csv")
    ren = {"plx_c": "plx", "parallax_error": "e", "pmra_error": "e_ra", "pmdec_error": "e_de"}
    A = j[(j.match_status == "ok") & (j.ruwe < 1.4) & j.plx_c.notna()].rename(columns=ren)
    g = m.fetch_field()
    g = g[g.phot_g_mean_mag < m.GLIM].reset_index(drop=True)
    g["plx_c"] = g.parallax - g.tentative_parallax_bias
    G = g[m.in_field_b1900(g.ra.values, g.dec.values) & (g.ruwe < 1.4) & (g.parallax_over_error > 5)]
    gc = SkyCoord(G.ra.values * u.deg, G.dec.values * u.deg)
    bl = m.per_star(m.read_blanco())
    bl = bl[bl.sptypes.str.match(r"^(O|B0|B1|B2)(?![0-9])") & bl.ra1950.notna()]
    hot = np.zeros(len(G), bool)
    for (r, d), lim in ((m.to_icrs(bl.ra1950.values, bl.dec1950.values, "B1950"), 6), (m.fetch_skiff(), 3)):
        hot |= gc.match_to_catalog_sky(SkyCoord(np.asarray(r) * u.deg, np.asarray(d) * u.deg))[1].arcsec <= lim
    B = G[hot].rename(columns=ren)
    B = B[~B.source_id.astype("int64").isin(j.source_id.dropna().astype("int64"))]
    near = (A.table == "T2").values
    return A[COLS].values.astype(float), near, B[COLS].values.astype(float)


def decide(X, B):
    """The Sample A part of the published verdict (src/mirzoyan_two_assoc.py, main), unchanged."""
    m1, m2 = m.fit_mix(X[:, 0], X[:, 1], 1), m.fit_mix(X[:, 0], X[:, 1], 2)
    n = int(np.argmax(m2["mu"]))
    mu, sd = m2["mu"][n], m2["sd"][n]
    N = X[m2["post"][:, n] > 0.5]
    disp = [K / mu * m.intrinsic_disp(N[:, a], N[:, a + 2]) if len(N) > 1 else np.nan for a in (2, 3)]
    F = B[np.abs(B[:, 0] - mu) <= 2 * sd]
    fd = [K / mu * m.intrinsic_disp(F[:, a], F[:, a + 2]) if len(F) > 2 else np.nan for a in (2, 3)]
    out = dict(dbic=m1["bic"] - m2["bic"], mu=mu, sd=sd, n=len(N), d_ra=disp[0], d_de=disp[1], f_ra=fd[0], f_de=fd[1], n_field=len(F))
    out["ok_bic"], out["ok_plx"], out["ok_n"] = out["dbic"] > 10, 0.70 <= mu <= 1.10, len(N) >= 15
    out["ok_comoving"] = disp[0] < 10 and disp[1] < 10
    out["ok_not_field"] = not (disp[0] >= 0.8 * fd[0] and disp[1] >= 0.8 * fd[1])
    out["found"] = all(out[k] for k in ("ok_bic", "ok_plx", "ok_n", "ok_comoving", "ok_not_field"))
    return out


def plant(rng, A, near, B, n_true, depth, disp):
    """77 far + (22 - n_true) misplaced stars resampled from the real far group; n_true planted near stars."""
    far, nr = A[~near], A[near]
    X = far[rng.integers(0, len(far), len(far) + len(nr) - n_true)]
    if n_true:
        d = np.clip(rng.normal(D_NEAR, depth, n_true), 300, None)
        err = nr[rng.integers(0, len(nr), n_true)]
        W = B[np.abs(B[:, 0] - 1000 / D_NEAR) < 0.1]
        P = np.empty((n_true, 6))
        P[:, [1, 4, 5]] = err[:, [1, 4, 5]]
        P[:, 0] = 1000 / d + rng.normal(0, P[:, 1])
        for a in (2, 3):
            P[:, a] = np.median(W[:, a]) + rng.normal(0, disp, n_true) / (K * d / 1000) + rng.normal(0, P[:, a + 2])
        X = np.vstack([X, P])
        X = np.c_[X, np.r_[np.zeros(len(X) - len(nr)), np.ones(len(nr))]]
    else:
        X = np.c_[X, np.r_[np.zeros(len(far)), np.ones(len(nr))]]
    return X


def job(a):
    name, i, seed = a
    X = plant(np.random.default_rng(seed), *DATA, *SCEN[name])
    r = decide(X[:, :6], DATA[2])
    r.update(scenario=name, trial=i, seed=seed, listed_near_above_070=int((X[X[:, 6] == 1, 0] > 0.70).sum()))
    return r


def init(d):
    global DATA
    DATA = d


def main():
    data = load()
    r = decide(data[0], data[2])
    obs = int((data[0][data[1], 0] > 0.70).sum())
    print("real data:", {k: (round(float(v), 3) if not isinstance(v, bool) else v) for k, v in r.items()}, "| listed near > 0.70:", obs)
    want = dict(dbic=206.9, mu=1.025, sd=0.493, n=4, d_ra=8.9, d_de=3.4, f_ra=4.7, f_de=3.6, n_field=808)
    for k, v in want.items():
        if abs(r[k] - v) > 0.0501 * (1 if k not in ("mu", "sd") else 0.02):
            raise SystemExit(f"does not reproduce the published result: {k} = {r[k]} vs {v}")
    print("reproduces results/mirzoyan1991_two_associations_provisional_gavo.md")
    if "--real" in sys.argv:
        return
    jobs = [(s, i, SEED0 + 1000 * a + i) for a, s in enumerate(SCEN) for i in range(N_TRIALS)]
    with Pool(max(1, os.cpu_count() // 2), init, (data,)) as p:
        T = pd.DataFrame(p.map(job, jobs, chunksize=10))
    T.round(4).to_csv(ROOT / "data/derived/mirzoyan_injection_trials.csv", index=False)
    L = ["# Would the 1991 test have found a real near group?", "",
         "> **PROVISIONAL** (GAVO data). Rules: `prereg/phase0_mirzoyan_injection.md`. "
         f"{N_TRIALS} simulated samples per row. Script: `src/mirzoyan_injection.py`.", "",
         "| planted | found | ΔBIC | parallax | ≥ 15 stars | co-moving | not like field | listed near stars > 0.70 mas (median, 5–95%) |",
         "|---|---|---|---|---|---|---|---|"]
    for s in SCEN:
        t = T[T.scenario == s]
        q = np.percentile(t.listed_near_above_070, [50, 5, 95])
        L.append(f"| {s} | **{t.found.mean():.1%}** | " + " | ".join(f"{t[c].mean():.0%}" for c in
                 ("ok_bic", "ok_plx", "ok_n", "ok_comoving", "ok_not_field")) + f" | {q[0]:.0f} ({q[1]:.0f}–{q[2]:.0f}) |")
    main_ok = T[T.scenario == list(SCEN)[0]].found.mean() >= 0.90
    null_ok = T[T.scenario == "no near group"].found.mean() <= 0.05
    w = T[T.scenario == list(SCEN)[1]].listed_near_above_070
    L += ["", f"- Mark 1, main case found in ≥ 90%: **{'pass' if main_ok else 'FAIL'}**.",
          f"- Mark 2, false alarms ≤ 5%: **{'pass' if null_ok else 'FAIL'}**.",
          f"- Direct count: {obs} of 22 listed near stars are above 0.70 mas in the real data. With the published spread (250 pc), "
          f"{int((w <= obs).sum())} of {len(w)} simulated samples had that few; the smallest count was {w.min()}."]
    (ROOT / "results/mirzoyan_injection_provisional_gavo.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
