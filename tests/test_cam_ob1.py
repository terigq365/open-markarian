"""The expected-motion formula must agree with astropy's independent Galactocentric transform."""
import sys
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import CartesianDifferential, Galactic, Galactocentric, SkyCoord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import cam_ob1_test as t


def test_expected_motion_matches_astropy():
    fr = Galactocentric(galcen_distance=t.R0 * u.kpc, z_sun=0 * u.pc, galcen_v_sun=CartesianDifferential(np.array(t.SUN) * u.km / u.s))
    for l, b, d in [(135, -3, 1.0), (150, 4, 0.9), (140, 1.5, 2.3)]:
        p = SkyCoord(l=l * u.deg, b=b * u.deg, distance=d * u.kpc, frame="galactic").transform_to(fr)
        r = np.hypot(p.x, p.y)
        s = SkyCoord(x=p.x, y=p.y, z=p.z, v_x=t.VC * (p.y / r).value * u.km / u.s, v_y=-t.VC * (p.x / r).value * u.km / u.s,
                     v_z=0 * u.km / u.s, frame=fr).transform_to(Galactic())
        got = t.K * d * np.array([s.pm_l_cosb.to_value(u.mas / u.yr), s.pm_b.to_value(u.mas / u.yr)])
        assert np.allclose(got, t.expected_v(l, b, d), atol=0.2)
