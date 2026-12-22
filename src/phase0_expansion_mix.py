"""Expansion of a Gaia-found group with a mixture model, so that members are not trimmed in velocity.

Why: the final validation of the frozen group finder (DECISIONS.md, 2026-12-21) showed that fitting expansion to its
velocity-window members biases the expansion rate p low (~15-20 vs 30 km/s/kpc), because the window removes the edge
stars that carry the signal.

Model (mixture of a linear-regression "group" and a broad "field" component; Hogg, Bovy & Lang 2010,
arXiv:1008.4686, Sec. 3), fitted by EM to every star in the group's sky + distance window, with NO velocity cut:
  group:  V_l ~ N(a_l + p_l * x_l, s^2),  V_b ~ N(a_b + p_b * x_b, s^2)      (x = sky-plane offset from centre, kpc)
  field:  (V_l, V_b) ~ bivariate normal, mean and covariance fixed from field stars at the same distance (+-20%)
          outside the window
  weight: f = group fraction
p_l, p_b in km/s/kpc, as in the Melnik & Dambis 2020 linear method (arXiv:2002.05044) used by src/expansion.py.
sigma(p) from the responsibility-weighted least-squares covariance. Expanding = u~/sigma(u) >= 3 on at least one axis
(prereg/phase0_rules.md section 8), with u~ = p*a - e1.
"""
import numpy as np

from phase0_groups import D_WIN_K, features

R_WIN_K = 3.0  # sky window radius = R_WIN_K * sigma_pos (wider than the finder's 2 sigma; no velocity cut)


def window(l, b, d, plx, plx_e, centre, sig_pos):
    l0, b0, d0 = centre[:3]
    xl = d0 * np.radians((l - l0 + 180) % 360 - 180)
    xb = d0 * np.radians(b - b0)
    d_win = D_WIN_K * np.sqrt(sig_pos ** 2 + (d * plx_e / plx) ** 2)
    win = (np.hypot(xl, xb) <= R_WIN_K * sig_pos) & (np.abs(d - d0) <= d_win)
    shell = (np.abs(d - d0) <= 0.2 * d0) & ~win
    return win, shell, xl / 1000, xb / 1000


def _wls(x, y, w):
    W = w.sum()
    A = np.c_[np.ones_like(x), x]
    AtW = A.T * w
    cov_unscaled = np.linalg.inv(AtW @ A)
    coef = cov_unscaled @ (AtW @ y)
    res = y - A @ coef
    s2 = np.sum(w * res ** 2) / max(W - 2, 1)
    return coef, cov_unscaled, s2


def fit_mixture(l, b, plx, plx_e, mul, mub, centre, sig_pos, n_iter=200, tol=1e-8):
    """Returns dict with p_l, p_l_e, p_b, p_b_e, a (specific radius, kpc), s (km/s), f, n_win, n_eff, resp, win."""
    _, vl, vb, d = features(l, b, plx, mul, mub)
    win, shell, xl, xb = window(l, b, d, plx, plx_e, centre, sig_pos)
    X, Y, VL, VB = xl[win], xb[win], vl[win], vb[win]
    FV = np.c_[vl[shell], vb[shell]]
    mu_f = np.median(FV, 0)
    cov_f = np.cov(FV.T)
    icov = np.linalg.inv(cov_f)
    norm_f = 1 / (2 * np.pi * np.sqrt(np.linalg.det(cov_f)))
    dv = np.c_[VL, VB] - mu_f
    like_f = norm_f * np.exp(-0.5 * np.einsum("ij,jk,ik->i", dv, icov, dv))
    # start: group = stars near the median velocity of the window
    a_l, a_b = np.median(VL), np.median(VB)
    cl, cb, s2, f = np.array([a_l, 0.0]), np.array([a_b, 0.0]), 4.0, 0.5
    ll_old = -np.inf
    for _ in range(n_iter):
        rl, rb = VL - (cl[0] + cl[1] * X), VB - (cb[0] + cb[1] * Y)
        like_g = np.exp(-0.5 * (rl ** 2 + rb ** 2) / s2) / (2 * np.pi * s2)
        num = f * like_g
        den = num + (1 - f) * like_f
        r = num / np.maximum(den, 1e-300)
        ll = np.sum(np.log(np.maximum(den, 1e-300)))
        cl, covl, s2l = _wls(X, VL, r)
        cb, covb, s2b = _wls(Y, VB, r)
        s2 = max((s2l + s2b) / 2, 0.25)
        f = float(np.clip(r.mean(), 1e-3, 1 - 1e-3))
        if abs(ll - ll_old) < tol * max(abs(ll), 1):
            break
        ll_old = ll
    sp_l = np.sqrt(covl[1, 1] * s2)
    sp_b = np.sqrt(covb[1, 1] * s2)
    a = np.sqrt(np.sum(r * (X ** 2 + Y ** 2)) / r.sum())
    return dict(p_l=cl[1], p_l_e=sp_l, p_b=cb[1], p_b_e=sp_b, a=a, s=np.sqrt(s2), f=f, n_win=int(win.sum()),
                n_eff=float(r.sum()), v0=(cl[0], cb[0]), resp=r, win=win)


def expansion_verdict(fit, v_r=0.0, r_kpc=None):
    """u~ = p*a - e1 per axis (e1 = -V_r a / r, Melnik & Dambis 2020); sigma(u) = sigma(p)*a. Returns (sig, ut_l, ut_b)."""
    a = fit["a"]
    e1 = -v_r * a / r_kpc if r_kpc else 0.0
    ut_l, ut_b = fit["p_l"] * a - e1, fit["p_b"] * a - e1
    sig = max(ut_l / (fit["p_l_e"] * a), ut_b / (fit["p_b_e"] * a))
    return sig, ut_l, ut_b


# ----------------------------------------------------------------------------------------------------------------
# v2 (DECISIONS.md, 2026-12-21): bootstrap error bars. v1's least-squares sigma(p) treated the EM membership weights,
# s and the field model as known; validation showed pulls with robust scatter 1.58 (coverage 50%). Here every star in
# the window AND every field-shell star is resampled with replacement and the whole mixture (incl. the field model) is
# refitted; sigma(p) = 1.4826 * MAD of the bootstrap p. The point estimate is still the fit to the original data.
N_BOOT = 200


def _em(X, Y, VL, VB, FV, n_iter=200, tol=1e-8):
    mu_f = np.median(FV, 0)
    cov_f = np.cov(FV.T)
    icov = np.linalg.inv(cov_f)
    norm_f = 1 / (2 * np.pi * np.sqrt(np.linalg.det(cov_f)))
    dv = np.c_[VL, VB] - mu_f
    like_f = norm_f * np.exp(-0.5 * np.einsum("ij,jk,ik->i", dv, icov, dv))
    cl, cb, s2, f = np.array([np.median(VL), 0.0]), np.array([np.median(VB), 0.0]), 4.0, 0.5
    ll_old = -np.inf
    for _ in range(n_iter):
        rl, rb = VL - (cl[0] + cl[1] * X), VB - (cb[0] + cb[1] * Y)
        num = f * np.exp(-0.5 * (rl ** 2 + rb ** 2) / s2) / (2 * np.pi * s2)
        den = num + (1 - f) * like_f
        r = num / np.maximum(den, 1e-300)
        ll = np.sum(np.log(np.maximum(den, 1e-300)))
        cl, _, s2l = _wls(X, VL, r)
        cb, _, s2b = _wls(Y, VB, r)
        s2 = max((s2l + s2b) / 2, 0.25)
        f = float(np.clip(r.mean(), 1e-3, 1 - 1e-3))
        if abs(ll - ll_old) < tol * max(abs(ll), 1):
            break
        ll_old = ll
    return cl[1], cb[1], r


def fit_mixture_boot(l, b, plx, plx_e, mul, mub, centre, sig_pos, n_boot=N_BOOT, seed=0):
    """As fit_mixture, but p_l_e and p_b_e come from the bootstrap (see block comment)."""
    fit = fit_mixture(l, b, plx, plx_e, mul, mub, centre, sig_pos)
    _, vl, vb, d = features(l, b, plx, mul, mub)
    win, shell, xl, xb = window(l, b, d, plx, plx_e, centre, sig_pos)
    X, Y, VL, VB = xl[win], xb[win], vl[win], vb[win]
    FV = np.c_[vl[shell], vb[shell]]
    rng = np.random.default_rng(seed)
    bl, bb = [], []
    for _ in range(n_boot):
        i = rng.integers(0, len(X), len(X))
        j = rng.integers(0, len(FV), len(FV))
        pl, pb, _ = _em(X[i], Y[i], VL[i], VB[i], FV[j])
        bl.append(pl)
        bb.append(pb)
    rs = lambda x: 1.4826 * np.median(np.abs(np.asarray(x) - np.median(x)))
    fit.update(p_l_e_ls=fit["p_l_e"], p_b_e_ls=fit["p_b_e"], p_l_e=rs(bl), p_b_e=rs(bb), n_boot=n_boot)
    return fit
