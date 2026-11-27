from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

TABLE = Path(__file__).resolve().parent.parent / "data" / "AthmDensity.csv"
EDGES_KM = (20, 100, 150, 200, 300, 400, 500, 600, 800, 1000)


def load_table(path=TABLE):
    h, rho = np.genfromtxt(path, delimiter=",", skip_header=1).T
    return h, rho


def fit_exponential(h_km, rho, h_min=150.0, h_max=1000.0):
    keep = (h_km >= h_min) & (h_km <= h_max)
    slope, intercept = np.polyfit(h_km[keep], np.log(rho[keep]), 1)
    return Exponential(np.exp(intercept), -1.0 / slope)


class Exponential:
    def __init__(self, rho0, scale_height_km):
        self.rho0, self.H = rho0, scale_height_km

    def __call__(self, h_km):
        return self.rho0 * np.exp(-np.asarray(h_km, dtype=float) / self.H)


class PiecewiseExponential:
    """rho(h) = rho_i * exp(-(h - h_i) / H_i) on each altitude band, fitted to ln(rho) by least squares."""

    def __init__(self, h_km, rho, edges_km=EDGES_KM):
        self.edges = np.asarray(edges_km, dtype=float)
        self.lnrho0, self.invH = [], []
        for lo, hi in zip(self.edges[:-1], self.edges[1:]):
            keep = (h_km >= lo) & (h_km <= hi)
            slope, intercept = np.polyfit(h_km[keep], np.log(rho[keep]), 1)
            self.lnrho0.append(intercept)
            self.invH.append(-slope)
        self.lnrho0, self.invH = np.array(self.lnrho0), np.array(self.invH)

    @property
    def scale_heights_km(self):
        return 1.0 / self.invH

    def __call__(self, h_km):
        h = np.asarray(h_km, dtype=float)
        i = np.clip(np.searchsorted(self.edges, h, side="right") - 1, 0, len(self.invH) - 1)
        return np.exp(self.lnrho0[i] - self.invH[i] * h)


def legacy_fit(h_km, rho):
    """The 2022 script's model, rho = a*exp(-l*h) + B*h^-s, fitted in linear space with no starting values."""

    def model(h, a, lam, s):
        return a * np.exp(-h * lam) + 8.82e7 * h ** (-s)

    params, _ = curve_fit(model, h_km, rho)
    return (lambda h: model(np.asarray(h, dtype=float), *params)), params


def max_log10_error(model, h_km, rho, h_min=0.0, h_max=np.inf):
    keep = (h_km >= h_min) & (h_km <= h_max)
    return float(np.max(np.abs(np.log10(model(h_km[keep])) - np.log10(rho[keep]))))


def msis_density(time, alt_km, lat=0.0, lon=0.0, **kwargs):
    import pymsis

    out = pymsis.calculate(np.datetime64(time), lon, lat, np.atleast_1d(alt_km), **kwargs)
    return out[0, 0, 0, :, pymsis.Variable.MASS_DENSITY]


def msis_mean_density(times, alts_km, n_lat=8, n_lon=8):
    """Density averaged over longitude and over latitude (uniform in sin(lat)), shape (len(times), len(alts_km))."""
    import pymsis

    lats = np.degrees(np.arcsin(np.linspace(-1, 1, n_lat + 2)[1:-1]))
    lons = np.linspace(-180, 180, n_lon, endpoint=False)
    out = pymsis.calculate(np.asarray(times, dtype="datetime64[s]"), lons, lats, np.asarray(alts_km, dtype=float))
    return out[..., pymsis.Variable.MASS_DENSITY].mean(axis=(1, 2))
