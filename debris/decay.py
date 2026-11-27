import datetime as dt

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .atmosphere import msis_mean_density
from .celestrak import DATA_DIR
from .ode_rk4 import ODE_RK4
from .orbit3d import FLATTENING, MU, OMEGA_E, R_E

ALTS_KM = np.arange(100.0, 1001.0, 10.0)
REENTRY_PERIGEE_M = 120e3


class SpaceWeatherDensity:
    """MSIS 2.1 density, averaged over longitude and latitude, one profile per day, with observed F10.7 and Ap."""

    def __init__(self, start, end, cache=DATA_DIR / "msis_mean_density.npz"):
        self.start = np.datetime64(start, "D")
        days = np.arange(self.start, np.datetime64(end, "D") + 1)
        self.last_day = len(days) - 1
        if cache.exists():
            z = np.load(cache)
            ok = z["start"] == self.start and len(z["rho"]) >= len(days)
        else:
            ok = False
        if ok:
            rho = z["rho"][: len(days)]
        else:
            times = days.astype("datetime64[s]") + np.timedelta64(12, "h")
            rho = np.concatenate([msis_mean_density(times[i : i + 200], ALTS_KM) for i in range(0, len(times), 200)])
            cache.parent.mkdir(exist_ok=True)
            np.savez(cache, start=self.start, rho=rho)
        self.interp = RegularGridInterpolator((np.arange(len(days)), ALTS_KM), np.log(rho), bounds_error=True)

    def __call__(self, t_days, alt_km):
        alt = np.clip(alt_km, ALTS_KM[0], ALTS_KM[-1])
        pts = np.column_stack([np.full_like(alt, np.clip(t_days, 0, self.last_day)), alt])
        return np.exp(self.interp(pts))


def averaged_rates(a, e, inc, B, density, t_days, n=64):
    """Orbit-averaged da/dt (m/s) and de/dt (1/s) for drag along the velocity, from the Gauss equations."""
    E = 2 * np.pi * (np.arange(n) + 0.5) / n
    r = a * (1 - e * np.cos(E))
    v = np.sqrt(MU * (2 / r - 1 / a))
    nu_cos = (np.cos(E) - e) / (1 - e * np.cos(E))
    r_surface = R_E * (1 - FLATTENING * np.sin(inc) ** 2 / 2)
    rho = density(t_days, (r - r_surface) / 1e3)
    corot = (1 - OMEGA_E * r * np.cos(inc) / v) ** 2
    f = -0.5 * B * rho * corot * v**2
    w = (1 - e * np.cos(E)) / n
    return np.sum(2 * a**2 * v * f / MU * w), np.sum(2 * (e + nu_cos) * f / v * w)


class DecayODE(ODE_RK4):
    """State (a, e) in metres, with t in seconds from the first epoch."""

    def __init__(self, a0, e0, inc, B, density, dt=3600.0, day0=0.0):
        super().__init__([a0, e0], dt, 0.0)
        self.inc, self.B, self.density, self.day0 = inc, B, density, day0

    def F(self, t, V):
        da, de = averaged_rates(V[0], V[1], self.inc, self.B, self.density, self.day0 + t / 86400)
        return np.array([da, de])

    def perigee_alt(self):
        return self.V[0] * (1 - self.V[1]) - R_E

    def step_size(self):
        da, de = self.F(self.t, self.V)
        dhp = abs(da * (1 - self.V[1]) - self.V[0] * de)
        return float(np.clip(0.05 * max(self.perigee_alt() - REENTRY_PERIGEE_M, 1e3) / max(dhp, 1e-12), 600.0, 86400.0))


def predict_reentry(rec, B, density, epoch_day, max_days=3650.0):
    """Days after the element epoch until the perigee altitude reaches 120 km, or None if it has not by max_days."""
    n = rec["MEAN_MOTION"] * 2 * np.pi / 86400
    a0 = (MU / n**2) ** (1 / 3)
    ode = DecayODE(a0, rec["ECCENTRICITY"], np.radians(rec["INCLINATION"]), B, density, day0=epoch_day)
    while ode.perigee_alt() > REENTRY_PERIGEE_M and ode.t < max_days * 86400:
        ode.dt = ode.step_size()
        ode.one_step()
    return ode.t / 86400 if ode.perigee_alt() <= REENTRY_PERIGEE_M else None


def b_from_mean_motion_dot(rec, density, epoch_day):
    """Ballistic coefficient that makes the averaged da/dt match the element set's MEAN_MOTION_DOT."""
    n_rev = rec["MEAN_MOTION"]
    a = (MU / (n_rev * 2 * np.pi / 86400) ** 2) ** (1 / 3)
    target = -(2 / 3) * a * (2 * rec["MEAN_MOTION_DOT"] / n_rev) / 86400
    unit, _ = averaged_rates(a, rec["ECCENTRICITY"], np.radians(rec["INCLINATION"]), 1.0, density, epoch_day)
    return target / unit


def day_index(epoch_iso, start):
    return (np.datetime64(epoch_iso) - np.datetime64(start, "s")) / np.timedelta64(1, "D")


def iso_date(base_iso, days):
    return (dt.datetime.fromisoformat(base_iso) + dt.timedelta(days=days)).date().isoformat()
