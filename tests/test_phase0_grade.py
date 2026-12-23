"""Tests of src/phase0_grade.py on synthetic stars only (no real Gaia data is read, so the blind associations stay
unseen).

The regression tests are the gate in prereg/phase0_rules.md section 13.7 step 2. The rewired pipeline must give the
same answers as the frozen validation runs on the same synthetic fields (results/phase0_method_validation.md,
results/phase0_expansion_validation_v2.md; trials saved in data/derived/). Expected values are read from those saved
files and never typed in by hand.
"""
import re
import sys
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
import pytest
from astropy.coordinates import SkyCoord

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import phase0_grade as pg  # noqa: E402
import phase0_simulate as S  # noqa: E402

PLX = np.load(ROOT / "data/derived/phase0_sim_plx_sample.npy")
FINDER = pd.read_csv(ROOT / "data/derived/phase0_validation_trials.csv")
EXPAN = pd.read_csv(ROOT / "data/derived/phase0_validation_expansion_v2_trials.csv")


def _pipeline_frame(df):
    """Simulator output -> the columns grade_one's input step uses (bias 0, so plx_c = parallax)."""
    return pd.DataFrame(dict(l=df.l, b=df.b, plx_c=df.plx, parallax_error=df.plx_e,
                             parallax_over_error=df.plx / df.plx_e, ruwe=1.0, mul=df["mul"], mub=df["mub"]))


def _gaia_frame(df, rng, ob2_frac=0.05):
    """Simulator output -> a Gaia-like frame (ICRS positions and proper motions) for the end-to-end test, so the
    pipeline's own Galactic conversion is exercised."""
    c = SkyCoord(l=df.l.values * u.deg, b=df.b.values * u.deg, pm_l_cosb=df["mul"].values * u.mas / u.yr,
                 pm_b=df["mub"].values * u.mas / u.yr, frame="galactic").icrs
    n = len(df)
    ob2 = df.grp.values | (rng.random(n) < ob2_frac)
    return pd.DataFrame(dict(source_id=np.arange(n) + 1, ra=c.ra.deg, dec=c.dec.deg, l=df.l.values, b=df.b.values,
                             parallax=df.plx.values, parallax_error=df.plx_e.values,
                             parallax_over_error=(df.plx / df.plx_e).values, tentative_parallax_bias=np.zeros(n),
                             pmra=c.pm_ra_cosdec.value, pmdec=c.pm_dec.value, ruwe=np.ones(n),
                             radial_velocity=np.full(n, np.nan), teff=np.full(n, 20000.0),
                             phot_g_mean_mag=np.full(n, 10.0), cat_hot=ob2, cat_ob2=ob2))


# ----------------------------------------------------------------- gate: exact reproduction of the validation
def test_frozen_files_unchanged():
    pg.check_frozen()


@pytest.mark.parametrize("seed", [500340, 500202, 500500])  # recovered N=100 @2.3 kpc; false group N=60 @1 kpc; null
def test_finder_reproduces_validation(seed):
    t = FINDER[FINDER.seed == seed].iloc[0]
    df = S.make_field(int(t.N), int(t.d_true), int(t.p_true), int(t.dens), np.random.default_rng(seed), PLX)
    s = pg.input_stars(_pipeline_frame(df))
    assert len(s) == len(df) == t.n_stars
    g, n_pl = df.grp.values, int(df.grp.sum())
    recovered, false_groups, S_rec, n_mem = False, 0, np.nan, np.nan
    for c in pg.accepted_groups(s):
        m = c["members"]
        if n_pl and g[m].mean() >= 0.5 and (g & m).sum() / n_pl >= 0.5 and not recovered:
            recovered, S_rec, n_mem = True, c["S"], int(m.sum())
        else:
            false_groups += 1
    assert recovered == t.recovered
    assert false_groups == t.false_groups
    if recovered:
        assert S_rec == pytest.approx(t.S, rel=1e-12)
        assert n_mem == t.n_mem


@pytest.mark.parametrize("seed", [700140, 700200, 700040])  # N=150 p=30 @2.3; N=100 p=0 @2.3; N=60 p=30 @3.5
def test_expansion_reproduces_validation(seed):
    from phase0_expansion_mix import expansion_verdict
    t = EXPAN[EXPAN.seed == seed].iloc[0]
    assert t.found
    df = S.make_field(int(t.N), int(t.d), int(t.p_true), 100, np.random.default_rng(seed), PLX)
    s = pg.input_stars(_pipeline_frame(df))
    g = df.grp.values
    rec = [c for c in pg.accepted_groups(s) if g[c["members"]].mean() >= 0.5
           and (g & c["members"]).sum() >= 0.5 * g.sum()]
    fit = pg.m2_fit(s, rec[0], seed=seed)
    for k in ("p_l", "p_b", "p_l_e", "p_b_e", "n_eff", "s"):
        assert fit[k] == pytest.approx(t[k], rel=1e-12), k
    assert expansion_verdict(fit)[0] == pytest.approx(t.sig, rel=1e-12)


# ----------------------------------------------------------------- end to end through grade_one
@pytest.fixture
def per_i():
    t = pg.load_list()
    regions = [pg.box(r.lc, r.half_w, r.b_old_min, r.b_old_max, 0.0) for r in t.itertuples()]
    return t[t.key == "Per_I"].iloc[0], regions


def _patch(monkeypatch, row, regions, n_grp, dist, p, seed):
    """Target field = the validation simulator (whose box is the Per I search box); controls = null fields moved to
    the control boxes."""
    sb = pg.box(row.lc, row.half_w, row.b_old_min, row.b_old_max, pg.PAD)
    assert (sb["lc"], sb["half_w"], sb["b0"], sb["b1"]) == pytest.approx(
        (S.BOX["lc"], S.BOX["half_w"], S.BOX["b0"], S.BOX["b1"]), abs=0.02)
    rng = np.random.default_rng(seed)
    frames = {row.key: _gaia_frame(S.make_field(n_grp, dist, p, 100, rng, PLX), rng)}
    for i, cb in enumerate(pg.control_boxes(row, regions)):
        f = S.make_field(0, 0, 0, 100, np.random.default_rng(seed + 10 + i), PLX)
        f["l"] = (f.l - S.BOX["lc"] + cb["lc"]) % 360
        frames[f"{row.key}_ctrl{i}"] = _gaia_frame(f, rng, ob2_frac=0.0)
    monkeypatch.setattr(pg, "hot_stars", lambda bx, tag: frames[tag])


def test_planted_group_end_to_end(monkeypatch, per_i):
    row, regions = per_i
    t = EXPAN[EXPAN.seed == 700140].iloc[0]  # N=150, 2.3 kpc, p=30: recovered in the validation
    _patch(monkeypatch, row, regions, 150, 2300, 30, 700140)
    out, members = pg.grade_one(row, regions, raw=False, seed=700140)
    assert out["G1"] == "real group"
    assert out["d_G"] == pytest.approx(2300, rel=0.02)
    # Markarian Per I: dm 10.9 +/- 0.49, window 9.92-11.88; 2.3 kpc is dm 11.81, inside (rules section 7)
    assert out["G2"] == "consistent"
    # same field, same seed as the validation; only the ICRS round trip of the proper motions differs
    assert out["M2_pl"] == pytest.approx(t.p_l, rel=1e-6)
    assert out["M2_pb"] == pytest.approx(t.p_b, rel=1e-6)
    assert out["M2_pl_e"] == pytest.approx(t.p_l_e, rel=1e-6)
    assert out["M2_sig_vr0"] == pytest.approx(t.sig, rel=1e-6)
    assert out["M2_vr"] == 0.0  # no RVs in the synthetic stars
    assert out["G3"] in ("expanding", "mixed", "not detected")


@pytest.mark.parametrize("seed", [500500, 500501])
def test_empty_field_never_expanding(monkeypatch, per_i, seed):
    row, regions = per_i
    _patch(monkeypatch, row, regions, 0, 0, 0, seed)
    out, _ = pg.grade_one(row, regions, raw=False)
    # Per I at d_M 1.51 kpc: N_lim = 100 (section 13.4); field density ~100/deg2 is inside the tested range
    assert out["N_lim_at_dM"] == 100
    assert out["G1"] in ("no group above detection limit", "real group", "ambiguous")
    assert out.get("G3", "not graded") != "expanding"


# ----------------------------------------------------------------- small pieces
def test_missing_ruwe_and_bias():
    """Rules sections 14.2 and 14.5: an empty RUWE only with allow_empty; RUWE >= 1.4 and a missing bias never."""
    d = pd.DataFrame(dict(parallax=[0.4] * 5, parallax_over_error=[40.0] * 5, ruwe=[1.0, np.nan, 1.5, np.nan, 1.0],
                          tentative_parallax_bias=[-0.06, -0.06, -0.06, np.nan, np.nan], mul=[0.0] * 5, mub=[0.0] * 5,
                          star=list("abcde")))
    for raw, plx in ((False, 0.46), (True, 0.40)):
        x = d.assign(plx_c=pg.corrected_parallax(d, raw))
        assert list(pg.input_stars(x).star) == ["a"]
        assert list(pg.input_stars(x, allow_empty=True).star) == ["a", "b"]
        assert pg.input_stars(x, allow_empty=True).plx_c.values == pytest.approx([plx, plx])
    x = d.assign(plx_c=pg.corrected_parallax(d), pmra=0.0)
    x.loc[1, "mul"] = np.nan  # known DR4 issue: binary sources with no proper motion in gaia_source
    assert list(pg.input_stars(x, allow_empty=True).star) == ["a"]


def test_detection_limit_table():
    assert [pg.n_lim(d) for d in (900, 1000, 1599, 1600, 2300, 3500, 3600)] == [None, 100, 100, 60, 60, 60, None]


def test_ob2_pattern():
    yes = ["O9.5V", "B0.5III", "B1.5V", "B2V", "B2IV-V", "B1e"]
    no = ["B2.5V", "B3V", "B9V", "A0V", "B10"]
    assert all(re.match(pg.OB2_RE, s) for s in yes)
    assert not any(re.match(pg.OB2_RE, s) for s in no)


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
