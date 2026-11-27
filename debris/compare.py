import numpy as np

from . import atmosphere, sgp
from .celestrak import GROUPS, fetch_gp, fetch_satcat
from .orbit3d import BSTAR_TO_B, Orbit3D

ALTS = np.arange(100.0, 1001.0, 10.0)


def pick_objects():
    """Lowest perigee, median perigee and highest perigee (with a positive B*) among near-circular debris."""
    recs = [r for g in GROUPS.values() for r in fetch_gp(group=g) if r["ECCENTRICITY"] < 0.02]
    for r in recs:
        r["_perigee"] = sgp.altitude_km(r)[0]
    recs.sort(key=lambda r: r["_perigee"])
    return [recs[0], recs[len(recs) // 2], [r for r in recs if r["BSTAR"] > 0][-1]]


def msis_profile(rec):
    t = np.datetime64(rec["EPOCH"], "s")
    ln_rho = np.log(atmosphere.msis_mean_density([t], ALTS)[0])
    return lambda h_m: np.exp(np.interp(np.asarray(h_m) / 1e3, ALTS, ln_rho))


def compare(rec, days=3.0, dt=10.0, sample=600.0):
    jd, fr = sgp.epoch_jd(rec)
    ts = np.arange(0.0, days * 86400 + 1, sample)
    _, r, v = sgp.propagate([rec], jd + 0 * ts, fr + ts / 86400)
    r, v = r[0] * 1e3, v[0] * 1e3
    table_h, table_rho = atmosphere.load_table()
    fitted = atmosphere.PiecewiseExponential(table_h, table_rho)
    B = BSTAR_TO_B * max(rec["BSTAR"], 0.0)
    variants = {
        "two-body": {},
        "J2": {"j2": True},
        "J2 + drag (fitted table)": {"j2": True, "drag_B": B, "density": lambda h: fitted(h / 1e3)},
        "J2 + drag (MSIS)": {"j2": True, "drag_B": B, "density": msis_profile(rec)},
    }
    out = {}
    for name, kw in variants.items():
        o = Orbit3D(np.concatenate([r[0], v[0]]), dt, 0.0, **kw)
        pos = [r[0]]
        for t in ts[1:]:
            while o.t < t - 1e-6:
                o.one_step()
            pos.append(o.V[:3].copy())
        pos = np.array(pos)
        err = pos - r
        T = np.cross(np.cross(r, v), r)
        T /= np.linalg.norm(T, axis=1, keepdims=True)
        out[name] = {"total": np.linalg.norm(err, axis=1), "along": np.einsum("ij,ij->i", err, T)}
    return ts, out, B


def fit_period(rec, days=3.0, fit_days=1.0, dt=10.0, sample=600.0):
    """J2 + MSIS drag, with the initial speed scaled by one factor chosen to match SGP4 over the first day only."""
    from scipy.optimize import minimize_scalar

    jd, fr = sgp.epoch_jd(rec)
    ts = np.arange(0.0, days * 86400 + 1, sample)
    _, r, v = sgp.propagate([rec], jd + 0 * ts, fr + ts / 86400)
    r, v = r[0] * 1e3, v[0] * 1e3
    kw = {"j2": True, "drag_B": BSTAR_TO_B * max(rec["BSTAR"], 0.0), "density": msis_profile(rec)}

    def track(scale, t_end):
        o = Orbit3D(np.concatenate([r[0], v[0] * scale]), dt, 0.0, **kw)
        pos = [r[0]]
        for t in ts[1 : int(t_end / sample) + 1]:
            while o.t < t - 1e-6:
                o.one_step()
            pos.append(o.V[:3].copy())
        return np.linalg.norm(np.array(pos) - r[: len(pos)], axis=1)

    n_fit = int(fit_days * 86400 / sample)
    res = minimize_scalar(lambda s: np.sqrt(np.mean(track(s, fit_days * 86400) ** 2)), bracket=(0.9999, 1.0), tol=1e-10)
    return ts, track(res.x, days * 86400), res.x, n_fit


def reentry_candidates(max_apogee_km=400, min_life=40, max_life=500, since="2025-06-01"):
    """Rocket bodies launched since `since` that decayed 40-500 days after launch and ended in a low orbit."""
    import datetime as dt

    rows = []
    for x in fetch_satcat(name="R/B"):
        if x.get("LAUNCH_DATE", "") < since or not x.get("DECAY_DATE") or x.get("APOGEE") is None:
            continue
        life = (dt.date.fromisoformat(x["DECAY_DATE"]) - dt.date.fromisoformat(x["LAUNCH_DATE"])).days
        if min_life <= life <= max_life and x["APOGEE"] <= max_apogee_km:
            rows.append(x)
    return sorted(rows, key=lambda x: x["NORAD_CAT_ID"])


def decay_check(pause=3.0):
    import time

    from . import decay

    cands = reentry_candidates()
    recs = []
    for x in cands:
        cached = _cache_has(x["NORAD_CAT_ID"])
        found = fetch_gp(catnr=x["NORAD_CAT_ID"], first=True)
        if found:
            recs.append((x, found[0]))
        if not cached:
            time.sleep(pause)
    start = min(r["EPOCH"][:10] for _, r in recs)
    sw = decay.SpaceWeatherDensity(start, "2027-01-09")
    rows = []
    for x, rec in recs:
        day = decay.day_index(rec["EPOCH"], start)
        actual = (np.datetime64(x["DECAY_DATE"]) - np.datetime64(rec["EPOCH"][:10])) / np.timedelta64(1, "D")
        row = {"id": x["NORAD_CAT_ID"], "name": x["OBJECT_NAME"], "epoch": rec["EPOCH"][:10], "decay": x["DECAY_DATE"], "actual_days": actual,
               "e": rec["ECCENTRICITY"], "perigee_km": sgp.altitude_km(rec)[0], "bstar": rec["BSTAR"]}
        for label, B in (("bstar", BSTAR_TO_B * rec["BSTAR"]), ("ndot", decay.b_from_mean_motion_dot(rec, sw, day))):
            row[label + "_B"] = B
            row[label + "_pred"] = decay.predict_reentry(rec, B, sw, day, max_days=1000) if B > 0 else None
        rows.append(row)
    return rows


def _cache_has(catnr):
    from .celestrak import GP_FIRST_URL, _cache_path

    return _cache_path(GP_FIRST_URL, {"FORMAT": "json", "CATNR": str(catnr)}).exists()
