import numpy as np

from .ode_rk4 import ODE_RK4

MU = 3.986008e14
R_E = 6378135.0
J2 = 1.082616e-3
OMEGA_E = 7.2921159e-5
FLATTENING = 1 / 298.257
BSTAR_TO_B = 12.741621


class Orbit3D(ODE_RK4):
    """Point-mass Earth in an inertial frame, state (x, y, z, vx, vy, vz) in metres and m/s.

    J2 adds the equatorial bulge. Drag uses B = Cd*A/m (m^2/kg) and a density function of
    altitude in metres, with the atmosphere rotating with the Earth.
    """

    def __init__(self, V0, dt=10.0, t0=0.0, j2=False, drag_B=0.0, density=None):
        super().__init__(V0, dt, t0)
        self.j2 = j2
        self.B = drag_B
        self.density = density

    def altitude(self, r):
        rn = np.linalg.norm(r)
        return rn - R_E * (1 - FLATTENING * (r[2] / rn) ** 2)

    def F(self, t, V):
        r, v = V[:3], V[3:]
        rn = np.linalg.norm(r)
        a = -MU * r / rn**3
        if self.j2:
            k = 1.5 * J2 * MU * R_E**2 / rn**5
            zz = 5 * (r[2] / rn) ** 2
            a += -k * np.array([r[0] * (1 - zz), r[1] * (1 - zz), r[2] * (3 - zz)])
        if self.B and self.density is not None:
            v_rel = v - OMEGA_E * np.array([-r[1], r[0], 0.0])
            a += -0.5 * self.B * self.density(self.altitude(r)) * np.linalg.norm(v_rel) * v_rel
        return np.concatenate([v, a])
