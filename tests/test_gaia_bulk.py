"""src/gaia_bulk.py: sky-to-file mapping and the archive comparison (no network)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import gaia_bulk as g  # noqa: E402


@pytest.mark.parametrize("sid, ra, dec", [  # DR4 archive rows; a Gaia source_id carries its level-12 HEALPix pixel
    (453139154478941824, 40.87302580335229, 53.90542355363239),
    (513680665582925952, 36.09327760059985, 62.373979373887735),
    (459262025496766592, 36.85581983057882, 59.360203043603)])
def test_pixel_matches_source_id(sid, ra, dec):
    assert g.ang2pix_nest(ra, dec, 12)[0] == sid >> 35
    assert g.ang2pix_nest(ra, dec, 8)[0] == sid >> 43


def test_every_pixel_once_over_the_sphere():
    rng = np.random.default_rng(1)
    n = 480_000
    p = g.ang2pix_nest(rng.uniform(0, 360, n), np.degrees(np.arcsin(rng.uniform(-1, 1, n))), 3)
    c = np.bincount(p, minlength=768)
    assert len(c) == 768 and abs(c / (n / 768) - 1).max() < 0.2  # equal-area pixels


def test_region_code():
    assert g.region_code(0, 2) == "000"
    assert g.region_code(11 * 16 + 14, 2) == "B32"


def test_compare_sees_missing_rows_and_changed_values():
    a = pd.DataFrame({"source_id": [1, 2, 3], "parallax": [0.5, np.nan, 0.7], "ruwe": np.array([1, np.nan, 2], "f4")})
    assert g.compare(a, a.copy()) == (0, {"parallax": 0, "ruwe": 0})
    b = a.copy()
    b.loc[0, "parallax"] += 1e-9
    b.loc[1, "ruwe"] = 1.0
    assert g.compare(a, b[:2]) == (1, {"parallax": 1, "ruwe": 1})


def test_sparse_reader_joins_neighbours_and_refuses_gaps():
    s = g._Sparse(100)
    s.add(10, b"abc")
    s.add(13, b"def")
    s.seek(11)
    assert s.read(4) == b"bcde" and s.tell() == 15
    with pytest.raises(IOError):
        s.read(2)


def test_match_uses_each_stars_own_radius():
    import phase0_grade as p
    asec = 1 / 3600
    pts = pd.DataFrame({"cid": [0, 1], "ra": [10.0, 20.0], "dec": [0.0, 0.0], "rad": [3.0, 6.0]})
    gaia = pd.DataFrame({"source_id": [1, 2, 3, 4, 5], "ra": [10 + 2 * asec, 10 + 5 * asec, 20 + 5 * asec, 20 + 1 * asec, 20 + 7 * asec],
                         "dec": [0.0] * 5, "phot_g_mean_mag": [10, 10, 12.9, 13.1, 10]})
    m = p.match_positions(pts, gaia).sort_values("source_id")
    assert list(zip(m.cid, m.source_id)) == [(0, 1), (1, 3)]
    assert np.allclose(m.sep, [2, 5], atol=1e-6)


def test_in_box_accepts_plain_lists_and_floats():
    import phase0_grade as p
    bx = dict(lc=1.0, half_w=2.0, b0=-1.0, b1=1.0)
    assert p.in_box([359.5, 3.5], [0.0, 0.0], bx).tolist() == [True, False]
    assert p.in_box([1.0], [1.5], bx).tolist() == [False]
