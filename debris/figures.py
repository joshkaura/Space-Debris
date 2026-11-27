import json

import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from . import atmosphere, compare

BLUE, ORANGE, AQUA, PINK = "#2a78d6", "#eb6834", "#1baf7a", "#c0399a"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "savefig.dpi": 150, "savefig.bbox": "tight",
})


def density_figure(path="assets/density.png"):
    h, rho = atmosphere.load_table()
    exp = atmosphere.fit_exponential(h, rho)
    pw = atmosphere.PiecewiseExponential(h, rho)
    legacy, _ = atmosphere.legacy_fit(h, rho)
    grid = np.linspace(150, 1000, 200)
    rows = [
        ("2022 fit (a*exp + B*h^-s, linear space)", legacy),
        ("single exponential above 150 km", exp),
        ("piecewise exponential", pw),
    ]
    print(f"{'model':45s} max |log10 error| all / above 150 km")
    for name, f in rows:
        print(f"{name:45s} {atmosphere.max_log10_error(f, h, rho):5.2f} / {atmosphere.max_log10_error(f, h, rho, 150):5.2f}")
    print(f"scale height of the single exponential: {exp.H:.1f} km; piecewise bands (km): {np.round(pw.scale_heights_km, 1)}")
    quiet = atmosphere.msis_mean_density([np.datetime64("2020-12-15T12:00")], grid)[0]
    active = atmosphere.msis_mean_density([np.datetime64("2024-10-15T12:00")], grid)[0]
    for alt in (300, 400, 500, 600):
        i = int(np.argmin(abs(grid - alt)))
        print(f"MSIS at {alt} km: Dec 2020 {quiet[i]:.2e}, Oct 2024 {active[i]:.2e}; table {float(pw(alt)):.2e}; ratio to quiet / active "
              f"{float(pw(alt)) / quiet[i]:.2f} / {float(pw(alt)) / active[i]:.2f}")
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    ax.semilogy(grid, quiet, color=MUTED, ls="--", lw=1.4, label="MSIS 2.1, December 2020 (solar minimum)")
    ax.semilogy(grid, active, color=MUTED, ls="-.", lw=1.4, label="MSIS 2.1, October 2024 (solar maximum)")
    ax.semilogy(grid, legacy(grid), color=ORANGE, lw=1.6, label="2022 fit (fails)")
    ax.semilogy(grid, exp(grid), color=AQUA, lw=1.6, label=f"single exponential, H = {exp.H:.0f} km")
    ax.semilogy(grid, pw(grid), color=BLUE, lw=2, label="piecewise exponential")
    ax.semilogy(h[h >= 150], rho[h >= 150], "ko", ms=4, label="coursework table")
    ax.set_xlabel("Altitude (km)")
    ax.set_ylabel("Density (kg/m$^3$)")
    ax.set_ylim(1e-15, 1e-8)
    ax.legend(fontsize=7.5, frameon=False, loc="upper right")
    fig.savefig(path)
    plt.close(fig)


def compare_figure(path="assets/rk4_vs_sgp4.png"):
    objs = compare.pick_objects()
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    colours = {"two-body": ORANGE, "J2": BLUE, "J2 + drag (MSIS)": AQUA}
    print("object, perigee, B | error vs SGP4 at 1 day / 3 days (km), share of the 3-day error along track")
    for ax, rec in zip(axes, objs):
        ts, out, B = compare.compare(rec)
        fit_ts, fit_err, scale, _ = compare.fit_period(rec)
        out["J2 + drag, speed matched on day 1"] = {"total": fit_err, "along": np.full_like(fit_err, np.nan)}
        print(f"{rec['OBJECT_NAME']} {rec['NORAD_CAT_ID']}, {rec['_perigee']:.0f} km, B = {B:.4f} m2/kg, epoch {rec['EPOCH'][:16]}")
        for name, v in out.items():
            i1 = int(86400 / (ts[1] - ts[0]))
            along = v["along"][-1] / v["total"][-1]
            print(f"   {name:36s} {v['total'][i1] / 1e3:9.2f} / {v['total'][-1] / 1e3:9.2f} km   along-track share {along:+.3f}")
            if name in colours or "matched" in name:
                ax.semilogy(ts[1:] / 86400, v["total"][1:] / 1e3, color=colours.get(name, PINK), lw=1.8, label=name)
        print(f"   speed scale from the day-1 fit: {scale:.8f}")
        ax.set_title(f"{rec['OBJECT_NAME'].title()} ({rec['NORAD_CAT_ID']}), perigee {rec['_perigee']:.0f} km", fontsize=9, color=INK)
        ax.set_xlabel("Days after the element epoch")
    axes[0].set_ylabel("Distance from SGP4 position (km)")
    axes[0].legend(fontsize=7.5, frameon=False, loc="lower right")
    fig.savefig(path)
    plt.close(fig)


def decay_figure(rows_path="data/decay_rows.json", path="assets/decay_check.png"):
    rows = json.load(open(rows_path))
    fig, ax = plt.subplots(figsize=(5.6, 5.0))
    lim = [30, 1200]
    ax.plot(lim, lim, color=MUTED, lw=1, ls="--")
    ax.axhline(1000, color=MUTED, lw=0.6, ls=":")
    for label, colour, marker in (("bstar", BLUE, "o"), ("ndot", ORANGE, "s")):
        pts = [(r["actual_days"], r[label + "_pred"]) for r in rows if r.get(label + "_pred")]
        miss = [r["actual_days"] for r in rows if not r.get(label + "_pred")]
        ax.loglog(*zip(*pts), marker, color=colour, ms=5, label={"bstar": "B from the element set's B*", "ndot": "B from its MEAN_MOTION_DOT"}[label])
        ax.loglog(miss, [1000] * len(miss), marker, mfc="none", color=colour, ms=5)
    ax.set_xlim(30, 600)
    ax.set_ylim(10, 1200)
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("Actual days from first element set to decay (SATCAT)")
    ax.set_ylabel("Predicted days")
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    fig.savefig(path)
    plt.close(fig)
