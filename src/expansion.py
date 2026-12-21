"""Linear expansion fit for OB associations, following Melnik & Dambis 2020 (arXiv:2002.05044).

Their method (Sections 3.1 and 3.3):
  v_l = 4.74 * mu_l * r,  v_b = 4.74 * mu_b * r          (mu in mas/yr, r in kpc -> km/s)
  v_l = v_l0 + p_l * r * sin(l - l0)                      (least squares; p in km/s/kpc)
  v_b = v_b0 + p_b * r * sin(b - b0)
  u = p * a                                               (a = specific radius, kpc)
  e1 = -V_r * a / r                                       (spurious expansion from motion along the line of sight)
  u_tilde = u - e1
Sample (Section 2): n_vis > 8 and RUWE < 1.4; stars with |V_l'| or |V_b'| > 50 km/s are excluded (Section 3.3).
One distance r is used for every member star.
"""
from dataclasses import dataclass

import numpy as np

K = 4.740470446  # km/s per (mas/yr * kpc); the paper rounds this to 4.74
OUTLIER_KMS = 50.0  # Melnik & Dambis 2020, Section 3.3


@dataclass
class LineFit:
    slope: float
    slope_err: float
    intercept: float
    intercept_err: float
    n: int


def ols(x, y):
    """Unweighted least squares y = c + p*x, with standard errors from the residual scatter."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    if n < 3:
        raise ValueError("need at least 3 points")
    A = np.vstack([np.ones(n), x]).T
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ coef
    s2 = resid @ resid / (n - 2)
    cov = s2 * np.linalg.inv(A.T @ A)
    return LineFit(slope=coef[1], slope_err=np.sqrt(cov[1, 1]),
                   intercept=coef[0], intercept_err=np.sqrt(cov[0, 0]), n=n)


def velocities(mu_l, mu_b, r_kpc, k=K):
    return k * np.asarray(mu_l) * r_kpc, k * np.asarray(mu_b) * r_kpc


def sky_offsets(l_deg, b_deg, l0_deg, b0_deg, r_kpc):
    """Projected offsets r*sin(l-l0), r*sin(b-b0) in kpc (the paper's regressors)."""
    dl = np.radians((np.asarray(l_deg) - l0_deg + 180.0) % 360.0 - 180.0)
    db = np.radians(np.asarray(b_deg) - b0_deg)
    return r_kpc * np.sin(dl), r_kpc * np.sin(db)


def e1(v_r, a_kpc, r_kpc):
    return -v_r * a_kpc / r_kpc


@dataclass
class ExpansionResult:
    fit_l: LineFit
    fit_b: LineFit
    u_l: float
    u_l_err: float
    u_b: float
    u_b_err: float
    e1: float
    ut_l: float
    ut_b: float
    n: int
    n_outliers: int
    keep: np.ndarray


def fit_association(l, b, mu_l, mu_b, l0, b0, r_kpc, a_kpc, v_r, k=K, outlier_kms=OUTLIER_KMS):
    """Fit p_l and p_b for one association. Inputs are member arrays that have already passed
    the quality cuts. Outliers are judged relative to the median velocity, then the fit is redone."""
    v_l, v_b = velocities(mu_l, mu_b, r_kpc, k)
    x_l, x_b = sky_offsets(l, b, l0, b0, r_kpc)
    keep = (np.abs(v_l - np.median(v_l)) <= outlier_kms) & (np.abs(v_b - np.median(v_b)) <= outlier_kms)
    fl, fb = ols(x_l[keep], v_l[keep]), ols(x_b[keep], v_b[keep])
    e = e1(v_r, a_kpc, r_kpc)
    return ExpansionResult(
        fit_l=fl, fit_b=fb,
        u_l=fl.slope * a_kpc, u_l_err=fl.slope_err * a_kpc,
        u_b=fb.slope * a_kpc, u_b_err=fb.slope_err * a_kpc,
        e1=e, ut_l=fl.slope * a_kpc - e, ut_b=fb.slope * a_kpc - e,
        n=int(keep.sum()), n_outliers=int((~keep).sum()), keep=keep,
    )


def kinematic_age_myr(slope_kms_per_kpc):
    """tau [Myr] = 0.978 / slope [km/s/pc] = 978 / slope [km/s/kpc] (1 pc / (1 km/s) = 0.9778 Myr)."""
    return 977.8 / slope_kms_per_kpc
