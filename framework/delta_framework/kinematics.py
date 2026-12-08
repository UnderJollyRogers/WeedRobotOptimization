"""Kinematics, transmission indices and static joint torques of the Delta robot.

Equation numbers refer to the MMT manuscript:
  Eq. (1)-(2)  inverse kinematics (two-argument form, elbow-outward branch)
  Eq. (3)      inverse velocity relation  theta_dot = J p_dot
  Eq. (4)      reachability (outer and inner torus sheets)
  Eq. (8)-(9)  input/output/local transmission indices
  Eq. (10)     static joint torques with a lumped-mass model
All functions are vectorized over N points (arrays of shape (N, 3)).
"""
import numpy as np
from . import params as prm

K = np.array([0.0, 0.0, 1.0])


def leg_vectors(alpha_deg=prm.LEG_ANGLES_DEG):
    a = np.deg2rad(np.asarray(alpha_deg, float))
    return np.stack([np.cos(a), np.sin(a), np.zeros(3)], 1)        # rows u_i


class Delta:
    """Delta robot.  Delta = Rb - Rp (only the offset enters the kinematics).

    Masses: m1, m2 default to the prototype values scaled with L1 and L2 (Table 1);
    mp0 is the payload (platform, gripper, electronics).
    """

    def __init__(self, L1, L2, Delta=prm.DELTA_PROTOTYPE, mp0=prm.MP0, m1=None, m2=None,
                 alpha_deg=prm.LEG_ANGLES_DEG):
        self.L1, self.L2, self.D = float(L1), float(L2), float(Delta)
        self.U = leg_vectors(alpha_deg)
        self.m1 = prm.M1_REF * L1 / prm.PROTOTYPE['L1'] if m1 is None else m1
        self.m2 = prm.M2_REF * L2 / prm.PROTOTYPE['L2'] if m2 is None else m2
        self.mp0 = mp0
        self.me = self.m2 / 2                     # parallelogram mass lumped at the elbow
        self.mpeq = mp0 + 1.5 * self.m2           # Eq. (10)

    # ---------------------------------------------------------------- Eq. (1)
    def _def(self, P, i):
        u = self.U[i]; q = P - self.D * u
        d = -2 * self.L1 * (q @ u)
        e = 2 * self.L1 * P[:, 2]
        f = (q * q).sum(1) + self.L1 ** 2 - self.L2 ** 2
        return d, e, f

    def reachable(self, P):
        """Eq. (4): True where every leg has a real solution (f^2 <= d^2 + e^2)."""
        P = np.atleast_2d(P); ok = np.ones(len(P), bool)
        for i in range(3):
            d, e, f = self._def(P, i); ok &= f * f <= d * d + e * e
        return ok

    def failing_leg(self, P):
        """Index of the first leg whose reachability fails (-1 if reachable)."""
        P = np.atleast_2d(P); out = np.full(len(P), -1)
        for i in range(3):
            d, e, f = self._def(P, i)
            out = np.where((out < 0) & (f * f > d * d + e * e), i, out)
        return out

    # ---------------------------------------------------------------- Eq. (2)
    def ik(self, P):
        """Joint angles theta (rad, measured downward), unit rods s_i, elbow directions w_i, ok mask."""
        P = np.atleast_2d(np.asarray(P, float)); N = len(P)
        th = np.zeros((N, 3)); S = np.zeros((N, 3, 3)); W = np.zeros((N, 3, 3)); ok = np.ones(N, bool)
        for i in range(3):
            u = self.U[i]
            d, e, f = self._def(P, i)
            c = -f / np.hypot(d, e); ok &= np.abs(c) <= 1
            c = np.clip(c, -1, 1); phi = np.arctan2(e, d); a = np.arccos(c)
            t1, t2 = phi + a, phi - a
            t = np.where(np.cos(t1) >= np.cos(t2), t1, t2)           # elbow outward (larger cos)
            t = np.arctan2(np.sin(t), np.cos(t)); th[:, i] = t
            C = self.D * u + self.L1 * (np.cos(t)[:, None] * u - np.sin(t)[:, None] * K)
            S[:, i] = (P - C) / self.L2                                # B_i - C_i with B_i = p + Rp u_i
            W[:, i] = -np.sin(t)[:, None] * u - np.cos(t)[:, None] * K
        return th, S, W, ok

    # ---------------------------------------------------------------- FK
    def fk(self, theta):
        """Forward kinematics by three-sphere intersection (lower solution). theta: (N,3) rad."""
        theta = np.atleast_2d(theta); out = np.full((len(theta), 3), np.nan)
        for n, t in enumerate(theta):
            c = np.array([self.D * u + self.L1 * (np.cos(ti) * u - np.sin(ti) * K) for u, ti in zip(self.U, t)])
            ex = (c[1] - c[0]) / np.linalg.norm(c[1] - c[0]); i_ = ex @ (c[2] - c[0])
            ey = c[2] - c[0] - i_ * ex; ey /= np.linalg.norm(ey); ez = np.cross(ex, ey)
            dd = np.linalg.norm(c[1] - c[0]); j_ = ey @ (c[2] - c[0])
            x = dd / 2; y = (i_ ** 2 + j_ ** 2) / (2 * j_) - i_ * x / j_
            zz = self.L2 ** 2 - x ** 2 - y ** 2
            if zz < 0: continue
            p1 = c[0] + x * ex + y * ey + np.sqrt(zz) * ez; p2 = c[0] + x * ex + y * ey - np.sqrt(zz) * ez
            out[n] = p1 if p1[2] < p2[2] else p2
        return out

    # ------------------------------------------------------- Eqs. (3), (8)-(10)
    def evaluate(self, P, forces=(0.0,), want_torque=True):
        """Return dict with theta_deg, ok, LTI, ITI, OTI and torques {F: (N,3)}.

        F is the downward weed reaction on the platform (N). Torques are those required
        from the actuators (Eq. (10)); singular points get very large torques.
        """
        th, S, W, ok = self.ik(P)
        sw = np.einsum('nij,nij->ni', S, W)
        iti = np.abs(sw)
        oti = np.zeros_like(iti)
        for i, (j, k) in enumerate([(1, 2), (2, 0), (0, 1)]):
            cr = np.cross(S[:, j], S[:, k]); nrm = np.linalg.norm(cr, axis=1)
            oti[:, i] = np.abs(np.einsum('nj,nj->n', S[:, i], cr)) / np.where(nrm > 0, nrm, 1)
        lti = np.minimum(iti, oti).min(1); lti[~ok] = 0.0
        out = dict(theta_deg=np.degrees(th), ok=ok, LTI=lti, ITI=iti, OTI=oti)
        if want_torque:
            J = S / (self.L1 * np.where(np.abs(sw) > 1e-12, sw, 1e-12))[:, :, None]
            a, b, c = J[:, 0], J[:, 1], J[:, 2]
            bc, ca, ab = np.cross(b, c), np.cross(c, a), np.cross(a, b)
            det = np.einsum('nj,nj->n', a, bc)
            with np.errstate(all='ignore'):
                dz = np.stack([bc[:, 2], ca[:, 2], ab[:, 2]], 1) / det[:, None]   # (3,i) entry of J^-1
            dz[~np.isfinite(dz)] = 1e6
            arm = (self.m1 * self.L1 / 2 + self.me * self.L1) * prm.G * np.cos(th)
            out['torque'] = {F: np.where(ok[:, None], (F + self.mpeq * prm.G) * dz - arm, np.nan) for F in forces}
        return out
