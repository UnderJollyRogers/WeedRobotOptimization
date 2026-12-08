"""Load-model identification against the CAD motion study and pull-force analysis (Section 3.4).

Motion study: the CAD study of Ref. [22] applied, besides the gravity of all bodies, a constant
vertical 13-N load at the gripper (the conservative extraction load of the preliminary design), so
Eq. (10) is evaluated with F = F_CAD.  The payload m_p,eq is identified on the vertical-axis segment
(waypoints 11-20) by matching the mean CAD torque of the three motors along that segment, and the
off-axis loop (waypoints 1-10) is then predicted without further fitting.
"""
import numpy as np
from .kinematics import Delta
from . import params as prm


def joint_path(theta_wp_deg, t_wp, t):
    """Joint-space path linearly interpolated between waypoints (deg)."""
    return np.stack([np.interp(t, t_wp, theta_wp_deg[:, i]) for i in range(3)], 1)


def model_torque(robot, theta_deg, joint, F):
    """|tau_joint| along a joint-space path (theta in deg) with the platform position from FK."""
    P = robot.fk(np.deg2rad(theta_deg))
    ev = robot.evaluate(P, (F,))
    return np.abs(ev['torque'][F][:, joint])


def identify_mpeq(L1, L2, D, theta_axis_deg, target, joint=2, F=prm.F_CAD, m1=None, m2=None):
    """m_p,eq such that the mean model torque on the axis waypoints equals `target` (N*m).

    The torque is affine in m_p,eq, so two evaluations give the exact solution."""
    def mean_tau(mpeq):
        r = Delta(L1, L2, D, m1=m1, m2=m2); r.mpeq = mpeq
        return model_torque(r, theta_axis_deg, joint, F).mean()
    a, b = mean_tau(1.0), mean_tau(2.0)
    return 1.0 + (target - a) / (b - a)


def identify_mpeq_path(L1, L2, D, theta_path_deg, target, joints=(0, 1, 2), F=prm.F_CAD, m1=None, m2=None):
    """m_p,eq such that the mean model torque of `joints` along a joint-space path equals `target`."""
    def mean_tau(mpeq):
        r = Delta(L1, L2, D, m1=m1, m2=m2); r.mpeq = mpeq
        return np.mean([model_torque(r, theta_path_deg, j, F).mean() for j in joints])
    a, b = mean_tau(1.0), mean_tau(2.0)
    return 1.0 + (target - a) / (b - a)


def static_value(t_cad, tau_cad, t, eps=0.03):
    """CAD torque at a waypoint without the inertial step: mean of the left and right limits."""
    return 0.5 * (np.interp(t - eps, t_cad, tau_cad) + np.interp(np.minimum(t + eps, t_cad[-1]), t_cad, tau_cad))


def predict(L1, L2, D, mpeq, theta_deg, joint=2, F=prm.F_CAD, m1=None, m2=None):
    r = Delta(L1, L2, D, m1=m1, m2=m2); r.mpeq = mpeq
    return model_torque(r, theta_deg, joint, F)


def pull_force_analysis(robot, poses, mean_forces, tau_sat=5.4):
    """Eq. (10) at each pose with its mean measured force; capacity at tau_rated; prediction with tau_sat.

    poses: (n,3) m; mean_forces: (n,) N. Returns dict of arrays."""
    poses = np.atleast_2d(poses); n = len(poses)
    tau_mean = np.zeros(n); cap = np.zeros(n); pred = np.zeros(n); th = np.zeros((n, 3))
    for k in range(n):
        p = poses[k:k + 1]
        ev = robot.evaluate(p, (mean_forces[k],)); tau_mean[k] = np.nanmax(np.abs(ev['torque'][mean_forces[k]]))
        th[k] = ev['theta_deg'][0]
        def F_at(lim):
            lo, hi = -50.0, 100.0
            for _ in range(60):
                m = (lo + hi) / 2
                t = np.nanmax(np.abs(robot.evaluate(p, (m,))['torque'][m]))
                lo, hi = (lo, m) if t > lim else (m, hi)
            return lo
        cap[k] = F_at(prm.TAU_RATED); pred[k] = F_at(tau_sat)
    cv = tau_mean.std(ddof=1) / tau_mean.mean()
    return dict(theta_deg=th, tau_at_mean=tau_mean, cv_tau=cv, capacity_rated=cap, prediction_sat=pred)
