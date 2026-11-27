import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from debris import cyclotron, gravity

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "savefig.dpi": 150, "savefig.bbox": "tight",
})
os.makedirs("assets", exist_ok=True)

eq = gravity.Gravity([0, 0, 0, 0], 0.1, 0, 5e5)
GM, r0, w0 = eq.G * eq.M_E, eq.r_0, eq.omega_0
T0 = 2 * math.pi / w0
boost = 100.0
V0 = [0.0, 0.0, 0.0, boost / r0]


def run(dt, t_max):
    eq.reset(V0, dt, 0)
    eq.iterate(t_max, dt)
    t = np.array([0.0] + eq.t_list)
    V = np.array([V0] + eq.V_list)
    return t, V


def invariants(V):
    z, vz, _, vphi = V.T
    r, w = r0 + z, w0 + vphi
    return 0.5 * (vz**2 + (r * w) ** 2) - GM / r, r * r * w


def kepler(t):
    vp = r0 * w0 + boost
    a = 1 / (2 / r0 - vp**2 / GM)
    e = r0 * vp**2 / GM - 1
    M = math.sqrt(GM / a**3) * t
    E = M
    for _ in range(50):
        E -= (E - e * math.sin(E) - M) / (1 - e * math.cos(E))
    nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2), math.sqrt(1 - e) * math.cos(E / 2))
    r = a * (1 - e * math.cos(E))
    return r * math.cos(nu), r * math.sin(nu), a * (1 + e) - r0


# Orbit after a 100 m/s prograde boost at 500 km, as in run_gravity.py scenario c
t, V = run(0.1, 12000)
r, theta = r0 + V[:, 0], w0 * t + V[:, 2]
_, _, apogee_theory = kepler(0)
print(f"Reference period T0 = {T0:.1f} s")
print(f"Max height above reference orbit: RK4 {V[:, 0].max():.1f} m, vis-viva {apogee_theory:.1f} m, "
      f"difference {V[:, 0].max() - apogee_theory:.1e} m")
E, h = invariants(V)
print(f"12,000 s at dt = 0.1 s: max |dE/E| = {np.abs(E / E[0] - 1).max():.1e}, "
      f"max |dh/h| = {np.abs(h / h[0] - 1).max():.1e}")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.4), gridspec_kw={"width_ratios": [1, 1.4]})
s = np.linspace(0, 2 * np.pi, 400)
km = 1e-3
ax1.fill(eq.R_E * km * np.cos(s), eq.R_E * km * np.sin(s), color="#d9e6f5", lw=0)
ax1.plot(r0 * km * np.cos(s), r0 * km * np.sin(s), color=MUTED, lw=1, ls="--", label="Reference orbit (500 km)")
ax1.plot(r * km * np.cos(theta), r * km * np.sin(theta), color=BLUE, lw=2, label="Debris after +100 m/s")
ax1.plot(r0 * km, 0, "o", color=INK, ms=4)
ax1.set_aspect("equal")
ax1.set_xlim(-8000, 8000)
ax1.set_ylim(-8000, 8000)
ax1.set_xticks([-5000, 0, 5000])
ax1.set_yticks([-5000, 0, 5000])
ax1.set_xlabel("x (km)")
ax1.set_ylabel("y (km)")
ax1.grid(False)
ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), fontsize=8, frameon=False)
ax1.set_title("Inertial frame", color=INK, fontsize=10)

ax2.plot(t / T0, V[:, 0] * km, color=BLUE, lw=2, label="RK4 (dt = 0.1 s)")
ax2.axhline(apogee_theory * km, color=ORANGE, lw=1.2, ls="--", label=f"Vis-viva apogee, {apogee_theory * km:.1f} km")
ax2.set_xlabel("Time (reference orbits)")
ax2.set_ylabel("Height above reference orbit, z (km)")
ax2.set_ylim(-15, 480)
ax2.legend(loc="upper center", fontsize=8, frameon=False, ncol=2)
ax2.set_title("Co-rotating frame", color=INK, fontsize=10)
fig.savefig("assets/orbit.png")
plt.close(fig)

# Energy drift over 10 orbits for three step sizes
fig, ax = plt.subplots(figsize=(8, 4))
for dt, color in [(0.1, BLUE), (10, ORANGE), (100, AQUA)]:
    t, V = run(dt, 10 * T0)
    E, h = invariants(V)
    dE = np.abs(E / E[0] - 1)
    print(f"10 orbits at dt = {dt:g} s: max |dE/E| = {dE.max():.1e}, max |dh/h| = {np.abs(h / h[0] - 1).max():.1e}")
    ax.semilogy(t[1:] / T0, np.where(dE[1:] > 0, dE[1:], np.nan), color=color, lw=1.2, label=f"dt = {dt:g} s")
ax.axhline(np.finfo(float).eps, color=MUTED, lw=1, ls=":", label="Machine epsilon")
ax.set_ylim(1e-17, 1e-6)
ax.set_xlabel("Time (reference orbits)")
ax.set_ylabel("Relative energy error |E(t)/E(0) - 1|")
ax.legend(loc="upper left", fontsize=8, frameon=False, ncol=4)
fig.savefig("assets/energy_drift.png")
plt.close(fig)

# Convergence against the exact Kepler solution at t = 12,000 s
errors = []
for dt in [100, 50, 20, 10]:
    t, V = run(dt, 12000)
    x, y = (r0 + V[-1, 0]) * np.cos(w0 * t[-1] + V[-1, 2]), (r0 + V[-1, 0]) * np.sin(w0 * t[-1] + V[-1, 2])
    xk, yk, _ = kepler(t[-1])
    errors.append((dt, math.hypot(x - xk, y - yk)))
for (dt1, e1), (dt2, e2) in zip(errors, errors[1:]):
    print(f"Position error at 12,000 s: dt = {dt1:g} s -> {e1:.2e} m, dt = {dt2:g} s -> {e2:.2e} m, "
          f"observed order {math.log(e1 / e2) / math.log(dt1 / dt2):.2f}")

# Cyclotron: same set-up as run_cyclotron.py
ode = cyclotron.CyclotronRK4([-0.0457 - 0.02, 0.0, 0.0, 4.38e6], 1e-11, 0, 1, 2e6)
ode.iterate(5e-7)
P = np.array(ode.V_list)
mev = lambda v: 0.5 * ode.m * v / (ode.q * 1e6)
ke = mev(P[:, 2] ** 2 + P[:, 3] ** 2)
print(f"Cyclotron: KE {mev(4.38e6**2):.3f} MeV -> {ke[-1]:.1f} MeV, max radius {np.hypot(P[:, 0], P[:, 1]).max():.3f} m, "
      f"final v/c {math.sqrt(P[-1, 2] ** 2 + P[-1, 3] ** 2) / 2.998e8:.3f}")

fig, ax = plt.subplots(figsize=(5.2, 5.2))
ax.plot(P[:, 0], P[:, 1], color=BLUE, lw=0.8)
for sign in (1, -1):
    a = np.linspace(0, np.pi, 200)
    x, y = ode.r_D * np.cos(a), sign * ode.r_D * np.sin(a)
    keep = np.abs(y) > ode.l / 2
    ax.plot(np.append(x[keep], x[keep][0]), np.append(y[keep], y[keep][0]), color=MUTED, lw=1.2)
ax.set_aspect("equal")
ax.set_xlabel("x (m)")
ax.set_ylabel("y (m)")
ax.grid(False)
fig.savefig("assets/cyclotron.png")
plt.close(fig)
