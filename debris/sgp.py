import numpy as np
from sgp4 import omm
from sgp4.api import Satrec, SatrecArray


def satrec(fields):
    s = Satrec()
    omm.initialize(s, fields)
    return s


def propagate(records, jd, fr):
    """TEME positions (km) and velocities (km/s) for each record at each (jd, fr) time."""
    sats = [satrec(r) for r in records]
    err, r, v = SatrecArray(sats).sgp4(np.atleast_1d(jd), np.atleast_1d(fr))
    return err, r, v


def epoch_jd(fields):
    s = satrec(fields)
    return s.jdsatepoch, s.jdsatepochF


def altitude_km(fields):
    n = fields["MEAN_MOTION"] * 2 * np.pi / 86400
    a = (3.986008e5 / n**2) ** (1 / 3)
    e = fields["ECCENTRICITY"]
    return a * (1 - e) - 6378.135, a * (1 + e) - 6378.135
