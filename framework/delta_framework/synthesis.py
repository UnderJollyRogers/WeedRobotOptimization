"""Containment-based synthesis (Sections 2.4-2.5): load cases, cylinder placement, containment boundary,
design maps.  Eq. (11) load cases, Eq. (13) synthesis problem.

A disc at height z is usable if every point of a polar grid of the 60-deg symmetry sector satisfies
LTI >= Lambda and, if given, the actuated-joint range.  The cylinder placement minimizes
max(tau_H / tau_rated, tau_E / (k tau_peak)) among feasible placements with bottom at or below -d_min.
"""
import numpy as np
from .kinematics import Delta
from . import params as prm


def sector_disc(R, nr=25, na=9):
    rr = np.linspace(0, R, nr); aa = np.linspace(-np.pi / 2, -np.pi / 6, na)
    Rg, Ag = np.meshgrid(rr, aa, indexing='ij')
    return np.c_[(Rg * np.cos(Ag)).ravel(), (Rg * np.sin(Ag)).ravel()]


def disc_profile(robot, R, zs, Lam=prm.LAMBDA_LTI, joint_range=prm.JOINT_RANGE_DEG, F=prm.F_REQ, nr=25, na=9):
    """Per height: disc fully usable?, max holding torque (F=0), max extraction torque (F)."""
    xy = sector_disc(R, nr, na); m = len(xy)
    P = np.vstack([np.c_[xy, np.full(m, z)] for z in zs])
    ev = robot.evaluate(P, (0.0, F))
    good = ev['ok'] & (ev['LTI'] >= Lam)
    if joint_range is not None:
        t = ev['theta_deg']; good &= (t >= joint_range[0]).all(1) & (t <= joint_range[1]).all(1)
    okz = good.reshape(len(zs), m).all(1)
    with np.errstate(all='ignore'):
        tH = np.nanmax(np.abs(ev['torque'][0.0]).reshape(len(zs), -1), 1)
        tE = np.nanmax(np.abs(ev['torque'][F]).reshape(len(zs), -1), 1)
    return okz, tH, tE


def place(zs, okz, tH, tE, H, dmin, dz, slab=0.05):
    """Best placement -> (contained_any, clearance_ok, ratio, tauH, tauE, z_top, z_bottom)."""
    nH = int(round(H / dz)); nb = int(round(slab / dz))
    run = 0; anywin = False; best = None
    for k in range(len(zs)):
        run = run + 1 if okz[k] else 0
        if run >= nH + 1:
            anywin = True
            if zs[k] <= -dmin + 1e-9:
                h = tH[k - nH:k + 1].max(); e = tE[k - nb:k + 1].max()
                r = max(h / prm.TAU_RATED, e / (prm.K_PEAK * prm.TAU_PEAK))
                if best is None or r < best[0]:
                    best = (r, h, e, zs[k - nH], zs[k])
    if best is None:
        return (anywin, False, np.inf, np.nan, np.nan, np.nan, np.nan)
    return (True, True) + tuple(float(v) for v in best)


def evaluate_design(L1, lam, R_req, H_req, d_min, Delta_=prm.DELTA_PROTOTYPE, Lam=prm.LAMBDA_LTI,
                    joint_range=prm.JOINT_RANGE_DEG, mp0=prm.MP0, F=prm.F_REQ, dz=0.0025, nr=25, na=9):
    robot = Delta(L1, lam * L1, Delta_, mp0=mp0)
    zs = np.round(np.arange(-0.05, -(robot.L1 + robot.L2) * 0.995, -dz), 6)
    okz, tH, tE = disc_profile(robot, R_req, zs, Lam, joint_range, F, nr, na)
    return place(zs, okz, tH, tE, H_req, d_min, dz)


def classify(res):
    cont, clr, r, h, e, zt, zb = res
    if not cont: return 'containment'
    if not clr: return 'clearance'
    if h > prm.TAU_RATED: return 'holding'
    if e > prm.K_PEAK * prm.TAU_PEAK: return 'extraction'
    return 'feasible'


def smallest_L1(lam, R_req, H_req, d_min, start, step=0.004, tol=0.0005, L1min=0.10, L1max=0.95, **kw):
    """Smallest L1 meeting containment and clearance for a given lambda (warm-started scan + bisection)."""
    L1 = max(start, L1min); res = evaluate_design(L1, lam, R_req, H_req, d_min, **kw)
    if res[1]:
        hi, rhi = L1, res
        while True:
            L1 -= step
            if L1 < L1min: lo = L1; break
            r = evaluate_design(L1, lam, R_req, H_req, d_min, **kw)
            if r[1]: hi, rhi = L1, r
            else: lo = L1; break
    else:
        lo = L1
        while True:
            L1 += step
            if L1 > L1max: return None, None
            r = evaluate_design(L1, lam, R_req, H_req, d_min, **kw)
            if r[1]: hi, rhi = L1, r; break
            lo = L1
    while hi - lo > tol:
        mid = (lo + hi) / 2; rm = evaluate_design(mid, lam, R_req, H_req, d_min, **kw)
        if rm[1]: hi, rhi = mid, rm
        else: lo = mid
    return hi, rhi


COLS = ['lambda', 'L1', 'S', 'ratio', 'tauH', 'tauE', 'z_top', 'z_bottom']


def containment_boundary(R_req, H_req, d_min, lam_grid, start=0.25, **kw):
    """Rows (lambda, L1, S, ratio, tauH, tauE, z_top, z_bottom) along the containment boundary."""
    rows = []; s = start
    for lam in lam_grid:
        L1, res = smallest_L1(lam, R_req, H_req, d_min, s - 0.012, **kw)
        if L1 is None: continue
        s = L1
        rows.append([lam, L1, L1 * (1 + lam)] + list(res[2:]))
    return np.array(rows)


def retorque(rows, R_req, H_req, d_min, **kw):
    out = []
    for lam, L1 in rows[:, :2]:
        r = evaluate_design(L1, lam, R_req, H_req, d_min, **kw)
        out.append([lam, L1, L1 * (1 + lam)] + list(r[2:]))
    return np.array(out)


def optimum(rows):
    """(torque-feasible optimum or None, geometric minimum) from boundary rows."""
    geo = rows[np.argmin(rows[:, 2])]
    feas = rows[rows[:, 3] <= 1 + 1e-9]
    return (feas[np.argmin(feas[:, 2])] if len(feas) else None), geo


def design_map(R_req, H_req, d_min, lam_grid, L1_grid, **kw):
    return [[classify(evaluate_design(L1, lam, R_req, H_req, d_min, **kw)) for L1 in L1_grid] for lam in lam_grid]


def required_rated_torque(rows):
    """max(tau_H, tau_E / (k tau_peak / tau_rated)) for each boundary design."""
    return np.maximum(rows[:, 4], rows[:, 5] / (prm.K_PEAK * prm.TAU_PEAK / prm.TAU_RATED))


def cylinder_torques(robot, R, z_top, z_bottom, F=prm.F_REQ, dz=0.0025, nr=30, na=13, slab=0.05):
    zs = np.round(np.arange(z_top, z_bottom - 1e-9, -dz), 6)
    okz, tH, tE = disc_profile(robot, R, zs, Lam=0.0, joint_range=None, F=F, nr=nr, na=na)
    return float(tH.max()), float(tE[zs <= z_bottom + slab + 1e-9].max())
