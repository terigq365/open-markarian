"""Group finder v2 for Phase 0, following Quintana et al. 2025 (arXiv:2512.05854 v3, Sec. 2.1-2.2, App. A-B).

What is taken from Quintana et al. (cited by section):
  * HDBSCAN (McInnes et al. 2017) on Galactic Cartesian X, Y, Z [pc] and c*V_l, c*V_b with c = 6 pc/(km/s),
    velocities corrected to the LSR with Schoenrich, Binney & Dehnen 2010 (Sec. 2.1, footnote 1).
  * min_cluster_size = 15, min_samples = 10, cluster_selection_method = 'leaf', cluster_selection_epsilon = 30 (App. A).
  * Group probability = fraction of bootstrap re-runs (astrometry resampled within its errors) in which a group whose
    median lies within 1 sigma of the original is found; groups with probability > 0.5 are kept (App. B.1).
  * Association = 1-D position dispersion < 100 pc and 1-D velocity dispersion < 4 km/s (Sec. 2.2).

Choices that are ours (each tested on synthetic fields in src/phase0_simulate.py, see results/phase0_method_validation.md):
  * Distance = 1 / corrected parallax with parallax_over_error > 10 (Quintana et al. take distances from their Q25
    catalogue, which we don't have for DR4).
  * Number of bootstrap re-runs N_BOOT (Quintana: 1000) - reduced for cost; value fixed in the rules amendment.
  * The position-dispersion cut is applied to the two sky-plane axes only (at 1-4 kpc, parallax errors stretch groups
    along the line of sight, which Quintana et al. at < 1 kpc do not face).
"""
import numpy as np
import astropy.units as u
from astropy.coordinates import Galactic, SkyCoord, LSR, Galactocentric  # noqa: F401
from sklearn.cluster import HDBSCAN

K = 4.740470446
C_SCALE = 6.0  # pc per km/s (Quintana et al. 2025, Sec. 2.1)
# Schoenrich, Binney & Dehnen 2010 solar motion (U, V, W) km/s
U_SUN, V_SUN, W_SUN = 11.1, 12.24, 7.25
HDB = dict(min_cluster_size=15, min_samples=10, cluster_selection_method="leaf", cluster_selection_epsilon=30.0)
SIG_POS_MAX, SIG_V_MAX, P_MIN = 100.0, 4.0, 0.5


def lsr_tangential(l_deg, b_deg, v_l, v_b):
    """Add back the reflex of the solar motion: V_LSR = V_helio + projection of (U,V,W)_sun on the l and b
    unit vectors. e_l = (-sin l, cos l, 0); e_b = (-sin b cos l, -sin b sin l, cos b)."""
    l, b = np.radians(l_deg), np.radians(b_deg)
    vl = v_l + (-np.sin(l) * U_SUN + np.cos(l) * V_SUN)
    vb = v_b + (-np.sin(b) * np.cos(l) * U_SUN - np.sin(b) * np.sin(l) * V_SUN + np.cos(b) * W_SUN)
    return vl, vb


def features(l, b, plx_mas, mul, mub):
    d = 1000.0 / plx_mas  # pc
    lr, br = np.radians(l), np.radians(b)
    X, Y, Z = d * np.cos(br) * np.cos(lr), d * np.cos(br) * np.sin(lr), d * np.sin(br)
    vl, vb = lsr_tangential(l, b, K * mul * d / 1000, K * mub * d / 1000)
    return np.c_[X, Y, Z, C_SCALE * vl, C_SCALE * vb], vl, vb, d


def _run(F):
    if len(F) < HDB["min_cluster_size"]:
        return np.full(len(F), -1)
    return HDBSCAN(**HDB).fit_predict(F)


def sky_dispersions(F, l, b, d):
    """1-D dispersions in the two sky-plane axes [pc] and the two velocity axes [km/s] (robust: 1.4826*MAD)."""
    l0 = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(l)))))
    dm = np.median(d)
    xl = dm * np.radians((l - l0 + 180) % 360 - 180)
    xb = dm * np.radians(b - np.median(b))
    rs = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))
    return max(rs(xl), rs(xb)), max(rs(F[:, 3]), rs(F[:, 4])) / C_SCALE


def find_groups(l, b, plx, plx_e, mul, mub, mul_e, mub_e, n_boot=100, seed=0):
    """Returns (labels, groups) where groups is a list of dicts for every HDBSCAN group with its probability,
    dispersions, and whether it passes the association cuts."""
    rng = np.random.default_rng(seed)
    F, vl, vb, d = features(l, b, plx, mul, mub)
    lab = _run(F)
    groups = []
    for g in sorted(set(lab) - {-1}):
        m = lab == g
        med, sd = np.median(F[m], 0), F[m].std(0)
        sp, sv = sky_dispersions(F[m], l[m], b[m], d[m])
        groups.append(dict(label=g, n=int(m.sum()), med=med, sd=sd, sig_pos=sp, sig_v=sv, hits=0))
    for _ in range(n_boot):
        pb = plx + rng.normal(0, plx_e)
        ok = pb > 0
        Fb = np.full_like(F, np.nan)
        Fb[ok], *_ = features(l[ok], b[ok], pb[ok], mul[ok] + rng.normal(0, mul_e[ok]), mub[ok] + rng.normal(0, mub_e[ok]))
        lb = np.full(len(Fb), -1)
        lb[ok] = _run(Fb[ok])
        meds = [np.median(Fb[lb == h], 0) for h in sorted(set(lb) - {-1})]
        for gr in groups:
            if any(np.all(np.abs(mb - gr["med"]) <= gr["sd"]) for mb in meds):
                gr["hits"] += 1
    for gr in groups:
        gr["prob"] = gr["hits"] / n_boot if n_boot else 1.0
        gr["accepted"] = gr["prob"] > P_MIN and gr["sig_pos"] < SIG_POS_MAX and gr["sig_v"] < SIG_V_MAX
    return lab, groups


# ----------------------------------------------------------------------------------------------------------------
# v3: co-moving excess test and member cleaning (ours; in the spirit of the Hunt & Reffert 2021 CST, arXiv:2012.04267).
# The bootstrap probability above is kept for reporting, but synthetic tests (DECISIONS.md, 2026-12-21) showed it can't
# reject false groups when Gaia DR4 errors are this small, so acceptance uses the excess test below.
R_SKY_K = 2.0      # sky-plane radius = R_SKY_K * sigma_pos
V_WIN_K = 2.0      # velocity window radius = V_WIN_K * max(sigma_v, V_WIN_MIN)
V_WIN_MIN = 1.5    # km/s
N_MIN = 15         # minimum members, = HDBSCAN min_cluster_size (Quintana et al. 2025)
D_WIN_K = 2.0      # distance window = D_WIN_K * sqrt(sigma_pos^2 + (d * plx_err/plx)^2)


def comoving_excess(l, b, d, plx, plx_e, vl, vb, centre, sig_pos, sig_v):
    """centre = (l0, b0, d0, vl0, vb0). Returns (S, N_obs, E, member_mask).
    Spatial region: within R_SKY_K*sig_pos of the centre on the sky plane and within the distance window.
    N_obs = stars in the region whose (V_l, V_b) lie within r_v of the centre velocity.
    E = N_region * f, where f = fraction of ALL stars in the field at a similar distance (|d - d0| < 20%) whose
    velocity lies within r_v of the centre velocity, i.e. the count expected if the region's stars moved like the
    field at that distance. S = (N_obs - E) / sqrt(E) (exact Poisson tail probability, as a one-sided Gaussian sigma)."""
    l0, b0, d0, vl0, vb0 = centre
    xl = d0 * np.radians((l - l0 + 180) % 360 - 180)
    xb = d0 * np.radians(b - b0)
    r_sky = R_SKY_K * sig_pos
    d_win = D_WIN_K * np.sqrt(sig_pos ** 2 + (d * plx_e / plx) ** 2)
    region = (np.hypot(xl, xb) <= r_sky) & (np.abs(d - d0) <= d_win)
    r_v = V_WIN_K * max(sig_v, V_WIN_MIN)
    in_v = np.hypot(vl - vl0, vb - vb0) <= r_v
    shell = np.abs(d - d0) <= 0.2 * d0
    f = (in_v & shell).sum() / max(shell.sum(), 1)
    n_reg = int(region.sum())
    n_obs = int((region & in_v).sum())
    E = max(n_reg * f, 1e-3)
    # exact Poisson tail P(N >= n_obs | E), expressed as a one-sided Gaussian significance; groups need >= N_MIN members
    from scipy.stats import norm, poisson
    if n_obs < N_MIN:
        return 0.0, n_obs, n_reg * f, region & in_v
    pval = poisson.sf(n_obs - 1, E)
    return float(min(norm.isf(max(pval, 1e-300)), 37.5)), n_obs, n_reg * f, region & in_v


def _run_prob(F):
    if len(F) < HDB["min_cluster_size"]:
        return np.full(len(F), -1), np.zeros(len(F))
    h = HDBSCAN(**HDB).fit(F)
    return h.labels_, h.probabilities_


# Matched-filter scales (ours). Sky-plane 1-D dispersion [pc] and 1-D velocity dispersion [km/s] tried for every
# candidate; the scale with the largest excess S is kept. The look-elsewhere effect of trying several scales is
# absorbed by calibrating S_MIN on null fields run through the same search (src/phase0_simulate.py).
SCALES_POS = (15.0, 25.0, 40.0, 60.0)
SCALES_V = (1.5, 2.5, 4.0)


def find_groups_v3(l, b, plx, plx_e, mul, mub, s_min, n_iter=2):
    """HDBSCAN candidates (Quintana et al. 2025 recipe) give starting centres. For each candidate and each scale pair
    (sig_pos, sig_v) in SCALES_POS x SCALES_V: re-centre n_iter times on the window members, then compute the co-moving
    excess S. Keep the best scale. Accept if S >= s_min and the measured dispersions of the members pass the Quintana
    et al. cuts (100 pc, 4 km/s). Candidates sharing > 50% of members are merged into the one with larger S."""
    F, vl, vb, d = features(l, b, plx, mul, mub)
    lab, _ = _run_prob(F)
    rs = lambda x: 1.4826 * np.median(np.abs(x - np.median(x)))
    cands = []
    for g in sorted(set(lab) - {-1}):
        m0 = lab == g
        l0 = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(l[m0])))))
        c0 = (l0, np.median(b[m0]), np.median(d[m0]), np.median(vl[m0]), np.median(vb[m0]))
        best = None
        for sp in SCALES_POS:
            for sv in SCALES_V:
                c = c0
                for _ in range(n_iter + 1):
                    S, n_obs, E, mem = comoving_excess(l, b, d, plx, plx_e, vl, vb, c, sp, sv)
                    if mem.sum() < 5:
                        break
                    lc = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(l[mem])))))
                    c = (lc, np.median(b[mem]), np.median(d[mem]), np.median(vl[mem]), np.median(vb[mem]))
                if mem.sum() >= 5 and (best is None or S > best["S"]):
                    best = dict(S=S, n_obs=n_obs, E=E, members=mem, centre=c, scale=(sp, sv))
        if best is None:
            continue
        m = best["members"]
        msp, _ = sky_dispersions(F[m], l[m], b[m], d[m])
        msv = max(rs(vl[m]), rs(vb[m]))
        best.update(hdb_label=g, n_hdb=int(m0.sum()), sig_pos=msp, sig_v=msv,
                    accepted=bool(best["S"] >= s_min and msp < SIG_POS_MAX and msv < SIG_V_MAX))
        cands.append(best)
    cands.sort(key=lambda c: -c["S"])
    kept = []
    for c in cands:
        if any((c["members"] & k["members"]).sum() > 0.5 * min(c["members"].sum(), k["members"].sum()) for k in kept):
            continue
        kept.append(c)
    return kept
