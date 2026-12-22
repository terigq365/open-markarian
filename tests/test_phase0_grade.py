"""Tests of src/phase0_grade.py on synthetic stars only (no real Gaia data is read, so the blind
associations stay unseen). A planted expanding group must be recovered, placed at the right distance and
graded 'expanding'; a field with no group must never be graded 'expanding'."""
import sys
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
import pytest
from astropy.coordinates import SkyCoord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import phase0_grade as pg  # noqa: E402

K = 4.740470446


def _field(bx, n, rng):
    l = bx["lc"] + rng.uniform(-bx["half_w"], bx["half_w"], n)
    b = rng.uniform(bx["b0"], bx["b1"], n)
    plx = rng.uniform(0.15, 1.5, n)
    mul, mub = rng.normal(-1.0, 2.5, n), rng.normal(-0.3, 1.5, n)
    return l % 360, b, plx, mul, mub


def _group(lc, bc, plx0, p_kms_kpc, n, rng):
    r = 1 / plx0
    l = lc + rng.normal(0, 0.8, n)
    b = bc + rng.normal(0, 0.6, n)
    xl, xb = r * np.sin(np.radians(l - lc)), r * np.sin(np.radians(b - bc))
    vl = -20 + p_kms_kpc * xl + rng.normal(0, 2, n)
    vb = -3 + p_kms_kpc * xb + rng.normal(0, 2, n)
    plx = plx0 + rng.normal(0, 0.02, n)
    return l % 360, b, plx, vl / (K * r), vb / (K * r)


def _to_df(l, b, plx, mul, mub, cat_hot):
    """Build a gaia-like frame. Proper motions are given in Galactic; convert to ICRS so the code's own
    conversion is exercised in the round trip."""
    c = SkyCoord(l=l * u.deg, b=b * u.deg, pm_l_cosb=mul * u.mas / u.yr, pm_b=mub * u.mas / u.yr,
                 frame="galactic").icrs
    n = len(l)
    return pd.DataFrame(dict(source_id=np.arange(n) + 10**15 * np.random.default_rng().integers(1, 9),
                             ra=c.ra.deg, dec=c.dec.deg, l=l, b=b, parallax=plx, parallax_error=np.full(n, 0.015),
                             parallax_over_error=plx / 0.015, tentative_parallax_bias=np.zeros(n),
                             pmra=c.pm_ra_cosdec.value, pmdec=c.pm_dec.value, ruwe=np.ones(n),
                             radial_velocity=np.full(n, np.nan), teff=np.full(n, 20000.0), cat_hot=cat_hot))


@pytest.fixture
def per_i():
    t = pg.load_list()
    regions = [pg.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, 0.0) for r in t.itertuples()]
    return t[t.key == "Per_I"].iloc[0], regions


def _patch(monkeypatch, row, regions, with_group, seed):
    rng = np.random.default_rng(seed)
    sb = pg.box(row.lc, row.half_w, row.b_old_min, row.b_old_max, pg.PAD)
    frames = {}
    f = _field(sb, 400, rng)
    df = _to_df(*f, cat_hot=rng.random(400) < 0.3)
    if with_group:
        bc = (row.b_old_min + row.b_old_max) / 2
        g = _group(row.lc, bc, 0.44, 40.0, 70, rng)  # ~2.27 kpc, 40 km/s/kpc expansion
        df = pd.concat([df, _to_df(*g, cat_hot=np.ones(70, bool))], ignore_index=True)
    df["source_id"] = np.arange(len(df)) + 1
    frames[row.key] = df
    for i, cb in enumerate(pg.control_boxes(row, regions)):
        frames[f"{row.key}_ctrl{i}"] = _to_df(*_field(cb, 400, rng), cat_hot=np.zeros(400, bool))
    monkeypatch.setattr(pg, "hot_stars", lambda bx, tag: frames[tag])


@pytest.mark.xfail(strict=True, reason="Known failure, 2026-12-21: the pre-registered HDBSCAN step recovers a planted 70-star group in only 4 of 10 synthetic fields and pulls in field stars; see DECISIONS.md. Must pass before any real grading.")
def test_planted_expanding_group_is_recovered(monkeypatch, per_i):
    row, regions = per_i
    _patch(monkeypatch, row, regions, with_group=True, seed=3)
    out, members = pg.grade_one(row, regions, raw=False)
    assert out["G1"] == "real group"
    assert out["d_G"] == pytest.approx(1000 / 0.44, rel=0.03)
    # Markarian Per I: dm 10.9 +/- 0.49, window 9.92-11.88; 2.27 kpc is dm 11.78, so inside (rules section 7)
    assert out["G2"] == "consistent"
    assert out["d_ratio"] == pytest.approx(2273 / 1513, rel=0.03)
    assert out["G3"] == "expanding"
    p = (out["M2_pl"] + out["M2_pb"]) / 2
    assert p == pytest.approx(40.0, abs=8.0)
    assert out["tau_Myr"] == pytest.approx(977.8 / p, rel=1e-6)


@pytest.mark.parametrize("seed", [1, 2, 5])
def test_empty_field_is_never_expanding(monkeypatch, per_i, seed):
    row, regions = per_i
    _patch(monkeypatch, row, regions, with_group=False, seed=seed)
    out, _ = pg.grade_one(row, regions, raw=False)
    assert out.get("G3", "not graded") != "expanding"
    assert out["G1"] in ("not recovered", "ambiguous", "real group")
    if out["G1"] == "real group":  # a chance clump may pass G1, but it must not fake expansion
        assert out["G3"] in ("not detected", "mixed")


def test_boxes_and_controls():
    t = pg.load_list()
    regions = [pg.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, 0.0) for r in t.itertuples()]
    assert len(t) == 25
    for r in t.itertuples():
        assert 0 <= r.lc < 360 and r.half_w > 0
        for cb in pg.control_boxes(r, regions):
            assert not any(pg.overlaps(cb, reg) for reg in regions), r.name
    per = t[t.key == "Per_I"].iloc[0]
    assert per.lc == pytest.approx(134.91, abs=0.01)  # (99.6+105.6)/2 + 32.31; Per OB1 is at l ~ 134.7
    assert per.d_M == pytest.approx(1513, abs=2)
