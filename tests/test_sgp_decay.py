import math

import numpy as np
import pytest

from debris import decay, sgp
from debris.orbit3d import MU, R_E

REC = {
    "OBJECT_NAME": "IRIDIUM 33", "OBJECT_ID": "1997-051C", "EPOCH": "2026-11-26T21:12:54.620064",
    "MEAN_MOTION": 14.35201568, "ECCENTRICITY": 0.0008943, "INCLINATION": 86.3847, "RA_OF_ASC_NODE": 281.6448,
    "ARG_OF_PERICENTER": 141.6849, "MEAN_ANOMALY": 218.4984, "EPHEMERIS_TYPE": 0, "CLASSIFICATION_TYPE": "U",
    "NORAD_CAT_ID": 24946, "ELEMENT_SET_NO": 999, "REV_AT_EPOCH": 52842, "BSTAR": 3.7671e-05,
    "MEAN_MOTION_DOT": 1.28e-06, "MEAN_MOTION_DDOT": 0,
}


def test_sgp4_radius_matches_mean_motion():
    jd, fr = sgp.epoch_jd(REC)
    err, r, v = sgp.propagate([REC], np.array([jd]), np.array([fr]))
    assert err[0, 0] == 0
    n = REC["MEAN_MOTION"] * 2 * math.pi / 86400
    a_km = (MU / n**2) ** (1 / 3) / 1e3
    assert np.linalg.norm(r[0, 0]) == pytest.approx(a_km, rel=0.005)


class ConstantDensity:
    def __init__(self, rho):
        self.rho = rho

    def __call__(self, t_days, alt_km):
        return np.full_like(np.asarray(alt_km, dtype=float), self.rho)


def test_averaged_decay_rate_matches_circular_formula():
    a, B, rho = R_E + 500e3, 0.02, 1e-12
    da, de = decay.averaged_rates(a, 0.0, math.radians(90), B, ConstantDensity(rho), 0.0)
    v = math.sqrt(MU / a)
    assert da == pytest.approx(-B * rho * a * v, rel=1e-6)
    assert de == pytest.approx(0.0, abs=1e-18)


def test_higher_drag_means_earlier_reentry():
    rec = dict(REC, MEAN_MOTION=15.6, ECCENTRICITY=0.001)
    low = decay.predict_reentry(rec, 0.01, ConstantDensity(2e-11), 0.0, max_days=2000)
    high = decay.predict_reentry(rec, 0.04, ConstantDensity(2e-11), 0.0, max_days=2000)
    assert 0 < high < low
    assert low / high == pytest.approx(4, rel=0.25)
