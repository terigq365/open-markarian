import numpy as np
import pytest
from astropy.coordinates import SkyCoord
import astropy.units as u

from src.expansion import K, e1, fit_association, kinematic_age_myr, ols, sky_offsets, velocities


def test_ols_recovers_exact_line():
    x = np.linspace(-0.1, 0.1, 50)
    f = ols(x, 3.0 + 60.0 * x)
    assert f.slope == pytest.approx(60.0)
    assert f.intercept == pytest.approx(3.0)
    assert f.slope_err == pytest.approx(0.0, abs=1e-9)


def test_ols_error_is_honest():
    """Over many noisy realisations, the scatter of fitted slopes matches the quoted error."""
    rng = np.random.default_rng(1)
    x = rng.uniform(-0.1, 0.1, 150)
    slopes, errs = [], []
    for _ in range(2000):
        f = ols(x, 60.0 * x + rng.normal(0, 5.0, x.size))
        slopes.append(f.slope); errs.append(f.slope_err)
    assert np.mean(slopes) == pytest.approx(60.0, abs=0.5)
    assert np.std(slopes) == pytest.approx(np.mean(errs), rel=0.05)


def test_velocity_conversion():
    v_l, v_b = velocities([1.0], [-2.0], 1.0)
    assert v_l[0] == pytest.approx(4.7405, abs=1e-3)
    assert v_b[0] == pytest.approx(-9.481, abs=1e-3)


def test_sky_offsets_wrap_and_sign():
    xl, xb = sky_offsets([359.0, 1.0], [0.0, 0.0], 0.0, 0.0, 1.0)
    assert xl[0] == pytest.approx(-np.sin(np.radians(1)))
    assert xl[1] == pytest.approx(np.sin(np.radians(1)))


def test_e1_matches_paper_per_ob1():
    # Melnik & Dambis 2020 Table 2/3: V_r = -43.2, a = 0.064, r = 1.83 -> e1 = 1.52
    assert e1(-43.2, 0.064, 1.83) == pytest.approx(1.51, abs=0.01)


def test_fit_association_recovers_injected_expansion_and_rejects_runaway():
    rng = np.random.default_rng(2)
    n, r, l0, b0 = 150, 1.83, 134.7, -3.14
    l = l0 + rng.normal(0, 1.5, n)
    b = b0 + rng.normal(0, 1.0, n)
    xl, xb = sky_offsets(l, b, l0, b0, r)
    p_true = 55.0
    v_l = -2.0 + p_true * xl + rng.normal(0, 3, n)
    v_b = -10.0 + p_true * xb + rng.normal(0, 3, n)
    v_l[0] += 120.0  # a runaway star
    mu_l, mu_b = v_l / (K * r), v_b / (K * r)
    res = fit_association(l, b, mu_l, mu_b, l0, b0, r, 0.064, -43.2)
    assert res.n_outliers == 1 and res.n == n - 1
    assert abs(res.fit_l.slope - p_true) < 3 * res.fit_l.slope_err
    assert abs(res.fit_b.slope - p_true) < 3 * res.fit_b.slope_err


def test_kinematic_age():
    assert kinematic_age_myr(1000.0) == pytest.approx(0.978, abs=1e-3)  # 1 km/s/pc


def test_galactic_proper_motion_transform_preserves_total():
    """Coordinate transform check: ICRS -> Galactic rotates the proper-motion vector without changing its length."""
    c = SkyCoord(ra=35.2431 * u.deg, dec=57.6716 * u.deg, pm_ra_cosdec=-0.5 * u.mas / u.yr,
                 pm_dec=-1.2 * u.mas / u.yr, frame="icrs")
    g = c.galactic
    tot_icrs = np.hypot(-0.5, -1.2)
    tot_gal = np.hypot(g.pm_l_cosb.to_value(u.mas / u.yr), g.pm_b.to_value(u.mas / u.yr))
    assert tot_gal == pytest.approx(tot_icrs, rel=1e-6)
    assert g.l.deg == pytest.approx(134.70, abs=0.01) and g.b.deg == pytest.approx(-3.14, abs=0.01)
