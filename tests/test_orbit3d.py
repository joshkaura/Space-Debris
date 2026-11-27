import math

import numpy as np
import pytest

from debris.orbit3d import J2, MU, R_E, Orbit3D


def circular(alt=700e3, inc_deg=98.0):
    r = R_E + alt
    v = math.sqrt(MU / r)
    i = math.radians(inc_deg)
    return np.array([r, 0, 0, 0, v * math.cos(i), v * math.sin(i)]), r


def node_angle(V):
    h = np.cross(V[:3], V[3:])
    return math.atan2(h[0], -h[1])


def test_two_body_closes_after_one_period():
    V0, r = circular()
    T = 2 * math.pi * math.sqrt(r**3 / MU)
    o = Orbit3D(V0, 10.0)
    while o.t < T - 1e-6:
        o.dt = min(10.0, T - o.t)
        o.one_step()
    assert np.linalg.norm(o.V[:3] - V0[:3]) < 1.0


def test_two_body_conserves_energy():
    V0, _ = circular(alt=500e3, inc_deg=50)
    o = Orbit3D(V0, 20.0)
    e0 = 0.5 * V0[3:] @ V0[3:] - MU / np.linalg.norm(V0[:3])
    for _ in range(2000):
        o.one_step()
    e1 = 0.5 * o.V[3:] @ o.V[3:] - MU / np.linalg.norm(o.V[:3])
    assert abs(e1 / e0 - 1) < 1e-7


def test_j2_nodal_regression_matches_theory():
    V0, r = circular(alt=700e3, inc_deg=60.0)
    o = Orbit3D(V0, 20.0, j2=True)
    days = 2
    for _ in range(int(days * 86400 / 20)):
        o.one_step()
    n = math.sqrt(MU / r**3)
    expected = -1.5 * J2 * (R_E / r) ** 2 * n * math.cos(math.radians(60.0)) * days * 86400
    measured = node_angle(o.V) - node_angle(V0)
    assert measured == pytest.approx(expected, rel=0.02)


def test_drag_lowers_the_orbit():
    V0, r = circular(alt=400e3, inc_deg=51.6)
    o = Orbit3D(V0, 20.0, drag_B=0.01, density=lambda h: 3e-12 * math.exp(-(h - 400e3) / 60e3))
    for _ in range(int(86400 / 20)):
        o.one_step()
    a = 1 / (2 / np.linalg.norm(o.V[:3]) - o.V[3:] @ o.V[3:] / MU)
    assert a < r - 100.0
