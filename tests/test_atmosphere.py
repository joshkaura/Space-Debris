import numpy as np
import pytest

from debris import atmosphere


def synthetic(noise=0.0, seed=0):
    rng = np.random.default_rng(seed)
    h = np.linspace(150, 900, 31)
    H = np.where(h < 400, 40.0, 70.0)
    ln_rho = np.log(1e-10) - np.where(h < 400, (h - 150) / 40.0, 250 / 40.0 + (h - 400) / 70.0)
    return h, np.exp(ln_rho + noise * rng.standard_normal(h.size)), H


def test_piecewise_fit_recovers_scale_heights():
    h, rho, _ = synthetic()
    fit = atmosphere.PiecewiseExponential(h, rho, edges_km=(150, 400, 900))
    assert fit.scale_heights_km == pytest.approx([40.0, 70.0], rel=1e-6)


def test_piecewise_fit_survives_noise():
    h, rho, _ = synthetic(noise=0.05)
    fit = atmosphere.PiecewiseExponential(h, rho, edges_km=(150, 400, 900))
    assert atmosphere.max_log10_error(fit, h, rho) < 0.1
    assert fit.scale_heights_km == pytest.approx([40.0, 70.0], rel=0.1)


def test_single_exponential_recovers_one_scale_height():
    h = np.linspace(200, 800, 20)
    fit = atmosphere.fit_exponential(h, 3e-9 * np.exp(-h / 55.0), 150, 1000)
    assert fit.H == pytest.approx(55.0)


def test_fit_to_coursework_table_beats_the_2022_fit():
    h, rho = atmosphere.load_table()
    pw = atmosphere.PiecewiseExponential(h, rho)
    legacy, _ = atmosphere.legacy_fit(h, rho)
    assert atmosphere.max_log10_error(pw, h, rho, 150) < 0.1
    assert atmosphere.max_log10_error(legacy, h, rho) > 2.0
