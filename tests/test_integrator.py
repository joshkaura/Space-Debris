import math

import numpy as np
import pytest

from debris.gravity import Gravity

BOOST = 100.0


def kepler_position(eq, t):
    GM, r0, w0 = eq.G * eq.M_E, eq.r_0, eq.omega_0
    vp = r0 * w0 + BOOST
    a = 1 / (2 / r0 - vp**2 / GM)
    e = r0 * vp**2 / GM - 1
    M = math.sqrt(GM / a**3) * t
    E = M
    for _ in range(50):
        E -= (E - e * math.sin(E) - M) / (1 - e * math.cos(E))
    nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2), math.sqrt(1 - e) * math.cos(E / 2))
    r = a * (1 - e * math.cos(E))
    return np.array([r * math.cos(nu), r * math.sin(nu)]), a * (1 + e) - r0


def run(dt, t_max):
    eq = Gravity([0, 0, 0, BOOST / 5e5 / 1.0], dt, 0, 5e5)
    eq.reset([0.0, 0.0, 0.0, BOOST / eq.r_0], dt, 0)
    eq.iterate(t_max, dt)
    return eq


def end_error(dt):
    eq = run(dt, 12000)
    r = eq.r_0 + eq.V[0]
    th = eq.omega_0 * eq.t + eq.V[2]
    exact, _ = kepler_position(eq, eq.t)
    return float(np.hypot(r * math.cos(th) - exact[0], r * math.sin(th) - exact[1]))


def test_fourth_order_convergence():
    errors = [end_error(dt) for dt in (100, 50, 20)]
    orders = [math.log(a / b) / math.log(x / y) for (a, x), (b, y) in zip(zip(errors, (100, 50)), zip(errors[1:], (50, 20)))]
    assert all(3.8 < o < 4.3 for o in orders), orders


def test_energy_and_angular_momentum_conserved():
    eq = run(10.0, 12000)
    V = np.array(eq.V_list)
    r, w = eq.r_0 + V[:, 0], eq.omega_0 + V[:, 3]
    energy = 0.5 * (V[:, 1] ** 2 + (r * w) ** 2) - eq.G * eq.M_E / r
    momentum = r * r * w
    assert np.abs(energy / energy[0] - 1).max() < 1e-9
    assert np.abs(momentum / momentum[0] - 1).max() < 1e-9


def test_apogee_matches_vis_viva():
    eq = run(10.0, 6000)
    _, apogee = kepler_position(eq, 0)
    assert max(v[0] for v in eq.V_list) == pytest.approx(apogee, abs=1.0)


def test_reference_orbit_stays_put():
    eq = Gravity([0, 0, 0, 0], 10.0, 0, 5e5)
    eq.iterate(6000, 10.0)
    assert abs(eq.V[0]) < 1e-6 and abs(eq.V[2]) < 1e-12


def test_distance_to_reference_known_points():
    eq = Gravity([0, 0, 0, 0], 10.0, 0, 5e5)
    r0 = eq.r_0
    eq.V = np.array([0.0, 0, 0.0, 0])
    assert eq.dist_2_reference() == pytest.approx(0.0, abs=1e-6)
    eq.V = np.array([1000.0, 0, 0.0, 0])
    assert eq.dist_2_reference() == pytest.approx(1000.0)
    eq.V = np.array([1000.0, 0, math.pi, 0])
    assert eq.dist_2_reference() == pytest.approx(2 * r0 + 1000.0)
    eq.V = np.array([0.0, 0, math.pi / 2, 0])
    assert eq.dist_2_reference() == pytest.approx(r0 * math.sqrt(2))


def test_closest_approach_matches_brute_force():
    eq = Gravity([0, 0, 0, 0], 5.0, 0, 5e5)
    eq.reset([-1e5, 0.0, -0.1, 0.0], 5.0, 0)
    eq.iterate(6000, 5.0)
    V = np.array(eq.V_list)
    r = eq.r_0 + V[:, 0]
    brute = np.hypot(r * np.cos(V[:, 2]) - eq.r_0, r * np.sin(V[:, 2])).min()
    t, d = eq.min_min()
    assert d == pytest.approx(brute, rel=1e-3)
    assert d < 6e5 and 0 < t < 6000
