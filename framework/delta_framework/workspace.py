"""Closed-form workspace slicing (Section 2.2) and usable workspace (Section 2.3).

  levels()            Eqs. (5)-(6) and z1 = -|L2 - L1|
  topology_type()     types A, B, C of Section 2.2.3
  radius_eq7()        exact inscribed radius r(z) by 1-D minimization along the generator, Eq. (7)
  radius_rays()       reference r(z) by bisection along rays (used for verification)
  trace_topology()    numerical topology/levels from active-leg switches (Appendix A)
  usable_radius()     whole-disc inscribed radius with LTI >= Lambda (and optional joint range)
  max_volume_cylinder()  maximum-volume cylinder in the reachable workspace (Proposition 2)
"""
import numpy as np
from .kinematics import Delta


# ------------------------------------------------------------------ Eqs. (5)-(6)
def levels(L1, L2, D):
    z1 = -abs(L2 - L1)
    y12 = 4 * L1 * L2 * D / (L1 ** 2 + 3 * D ** 2)
    a = (L1 + L2) ** 2 - (y12 + D) ** 2
    z12 = -np.sqrt(a) if a >= 0 else np.nan
    z23 = -np.sqrt(L1 ** 2 - D ** 2) * (1 + L2 / np.sqrt(L1 ** 2 + 3 * D ** 2)) if L1 > D else np.nan
    zf = -np.sqrt((L1 + L2) ** 2 - D ** 2)
    return dict(z1=z1, z12=z12, y12=y12, z23=z23, zf=zf)


def topology_type(L1, L2, D):
    lv = levels(L1, L2, D)
    if not np.isnan(lv['z23']) and lv['z23'] >= lv['z1']:
        return 'C'
    if np.isnan(lv['z12']) or lv['z12'] >= lv['z1']:     # no real triple point: region 1 absent
        return 'B'
    return 'A'


# ------------------------------------------------------------------ Eq. (7)
def radius_eq7(z, L1, L2, D, n_scan=720, iters=60):
    """Inscribed radius of the reachable section at height z < z1 (Eq. (7))."""
    def g(psi, sig):
        rho = L1 + L2 * np.cos(psi)
        val = rho ** 2 - z ** 2
        a = np.sqrt(np.where(val >= 0, val, np.nan))
        return np.sqrt((D + sig * a) ** 2 + (L2 * np.sin(psi)) ** 2)
    best = np.inf
    psi = np.linspace(-np.pi, np.pi, n_scan, endpoint=False); dpsi = psi[1] - psi[0]
    for sig in (1.0, -1.0):
        v = g(psi, sig)
        if np.all(np.isnan(v)):
            continue
        k = int(np.nanargmin(v))
        lo, hi = psi[k] - dpsi, psi[k] + dpsi                    # golden-section refinement
        gr = (np.sqrt(5) - 1) / 2
        c = hi - gr * (hi - lo); d = lo + gr * (hi - lo)
        gc, gd = g(c, sig), g(d, sig)
        for _ in range(iters):
            if np.nan_to_num(gc, nan=np.inf) < np.nan_to_num(gd, nan=np.inf):
                hi, d, gd = d, c, gc; c = hi - gr * (hi - lo); gc = g(c, sig)
            else:
                lo, c, gc = c, d, gd; d = lo + gr * (hi - lo); gd = g(d, sig)
        best = min(best, np.nanmin([v[k], gc, gd]))
    return float(best)


def radius_rays(robot, z, n_rays=1201, rmax=None, iters=50, sector=False):
    """Reference inscribed radius: bisection along rays of the reachability test (Eq. (4))."""
    rmax = 1.05 * (robot.L1 + robot.L2 + robot.D) if rmax is None else rmax
    span = np.pi / 3 if sector else 2 * np.pi
    a = np.linspace(-np.pi / 2, -np.pi / 2 + span, n_rays, endpoint=bool(sector))
    lo = np.zeros(n_rays); hi = np.full(n_rays, rmax)
    for _ in range(iters):
        m = (lo + hi) / 2
        P = np.c_[m * np.cos(a), m * np.sin(a), np.full(n_rays, z)]
        ok = robot.reachable(P)
        lo = np.where(ok, m, lo); hi = np.where(ok, hi, m)
    return float(lo.min())


def radius_scan(robot, z, n_rays=241, dr=0.0005, rmax=None):
    """Inscribed radius by dense radial sampling (first unreachable point); valid also above z1,
    where the folded-leg lenses make the section non-star-shaped."""
    rmax = 1.05 * (robot.L1 + robot.L2 + robot.D) if rmax is None else rmax
    a = np.linspace(-np.pi / 2, -np.pi / 6, n_rays)
    rr = np.arange(0, rmax, dr)
    R, A = np.meshgrid(rr, a, indexing='ij')
    ok = robot.reachable(np.c_[(R * np.cos(A)).ravel(), (R * np.sin(A)).ravel(), np.full(R.size, z)]).reshape(R.shape)
    bad = (~ok).any(1)
    return float(rr[np.argmax(bad)]) if bad.any() else float(rr[-1])


def active_leg_switches(robot, z, n_rays=720, rmax=None, iters=40):
    """Number of active-leg switches along the section boundary (6, 9, 3 for regions 1, 2, 3)."""
    rmax = 1.05 * (robot.L1 + robot.L2 + robot.D) if rmax is None else rmax
    a = np.linspace(0, 2 * np.pi, n_rays, endpoint=False)
    if not robot.reachable(np.array([[0.0, 0.0, z]]))[0]:
        return -1
    lo = np.zeros(n_rays); hi = np.full(n_rays, rmax)
    for _ in range(iters):
        m = (lo + hi) / 2
        ok = robot.reachable(np.c_[m * np.cos(a), m * np.sin(a), np.full(n_rays, z)])
        lo = np.where(ok, m, lo); hi = np.where(ok, hi, m)
    leg = robot.failing_leg(np.c_[hi * np.cos(a), hi * np.sin(a), np.full(n_rays, z)])
    return int((leg != np.roll(leg, 1)).sum())


def trace_topology(L1, L2, D, n_rays=720, n_z=160, tol=1e-6):
    """Numerical verification (Appendix A): observed region sequence below z1 and level locations.

    Returns (type, levels) where levels holds the z values at which the switch count changes
    from 6 to 9 (z12) and from 9 to 3 (z23), located by bisection.
    """
    r = Delta(L1, L2, D)
    lv = levels(L1, L2, D)
    zs = np.linspace(lv['z1'] - 1e-6 * L1, lv['zf'] + 1e-4 * L1, n_z)
    cnt = np.array([active_leg_switches(r, z, n_rays) for z in zs])
    def bisect(z_hi, z_lo, c_hi):
        for _ in range(60):
            zm = (z_hi + z_lo) / 2
            if active_leg_switches(r, zm, n_rays) == c_hi: z_hi = zm
            else: z_lo = zm
            if abs(z_hi - z_lo) < tol * L1: break
        return (z_hi + z_lo) / 2
    obs = {}
    for k in range(len(zs) - 1):
        a, b = cnt[k], cnt[k + 1]
        if a == 6 and b == 9 and 'z12' not in obs: obs['z12'] = bisect(zs[k], zs[k + 1], 6)
        if a == 9 and b == 3 and 'z23' not in obs: obs['z23'] = bisect(zs[k], zs[k + 1], 9)
        if a == 6 and b == 3 and 'z23' not in obs: obs['z23'] = bisect(zs[k], zs[k + 1], 6)
    seq = [c for i, c in enumerate(cnt) if c > 0 and (i == 0 or c != cnt[i - 1])]
    has1, has2 = 6 in seq, 9 in seq
    typ = 'A' if (has1 and has2) else ('B' if has2 else 'C')
    return typ, obs, seq


# ------------------------------------------------------------------ usable workspace
def sector_grid(rmax, dr=0.001, n_ang=61):
    rr = np.arange(0, rmax, dr); aa = np.linspace(-np.pi / 2, -np.pi / 6, n_ang)   # 60-deg sector
    Rg, Ag = np.meshgrid(rr, aa, indexing='ij')
    return rr, np.c_[(Rg * np.cos(Ag)).ravel(), (Rg * np.sin(Ag)).ravel()], Rg.shape


def usable_masks(robot, P, Lam=None, joint_range=None):
    ev = robot.evaluate(P, want_torque=False)
    m = ev['ok'].copy()
    if Lam is not None:
        m &= ev['LTI'] >= Lam
    if joint_range is not None:
        t = ev['theta_deg']; m &= (t >= joint_range[0]).all(1) & (t <= joint_range[1]).all(1)
    return m


def usable_radius(robot, z, Lam=None, joint_range=None, rmax=0.6, dr=0.001, n_ang=61):
    """Largest axis-centred disc at height z whose every point satisfies the criteria (whole-disc check)."""
    rr, xy, shape = sector_grid(rmax, dr, n_ang)
    m = usable_masks(robot, np.c_[xy, np.full(len(xy), z)], Lam, joint_range)
    bad = (~m).reshape(shape).any(1)
    return float(rr[np.argmax(bad)]) if bad.any() else float(rr[-1])


def meridian_profiles(robot, zs, criteria, rmax=0.6, dr=0.001, n_ang=61):
    """r(z) for several criteria: dict name -> (Lam, joint_range). Single IK pass per height."""
    rr, xy, shape = sector_grid(rmax, dr, n_ang)
    out = {k: [] for k in criteria}
    for z in zs:
        ev = robot.evaluate(np.c_[xy, np.full(len(xy), z)], want_torque=False)
        for name, (Lam, jr) in criteria.items():
            m = ev['ok'].copy()
            if Lam is not None: m &= ev['LTI'] >= Lam
            if jr is not None:
                t = ev['theta_deg']; m &= (t >= jr[0]).all(1) & (t <= jr[1]).all(1)
            bad = (~m).reshape(shape).any(1)
            out[name].append(float(rr[np.argmax(bad)]) if bad.any() else float(rr[-1]))
    return {k: np.array(v) for k, v in out.items()}


def best_cylinder(zs, r, H, dmin):
    """Largest radius over windows of height H with bottom at or below -dmin (zs descending)."""
    dz = abs(zs[1] - zs[0]); n = int(round(H / dz)); best = (0.0, None)
    for j in range(len(zs) - n):
        k = j + n
        if zs[k] > -dmin + 1e-12: continue
        R = r[j:k + 1].min()
        if R > best[0] + 1e-12: best = (float(R), (float(zs[j]), float(zs[k])))
    return best


def max_volume_cylinder(L1, L2, D, n_z=400):
    """Maximum-volume axis-centred cylinder in the reachable workspace (profile from Eq. (7) below z1,
    rays above z1). Returns (top, bottom, R)."""
    lv = levels(L1, L2, D); r = Delta(L1, L2, D)
    n_up = max(int(n_z * abs(lv['z1']) / abs(lv['zf'])), 8)            # z1 is a grid node
    zs = np.r_[np.linspace(-1e-3 * L1, lv['z1'], n_up), np.linspace(lv['z1'] - 1e-9 * L1, lv['zf'] + 1e-6 * L1, n_z)]
    rad = np.array([radius_eq7(z, L1, L2, D) if z < lv['z1'] else radius_scan(r, z, 61, 0.002 * L1) for z in zs])
    best = (0, None)
    for j in range(len(zs)):
        rmin = np.minimum.accumulate(rad[j:])
        V = rmin ** 2 * (zs[j] - zs[j:])
        k = int(np.argmax(V))
        if V[k] > best[0]: best = (V[k], (zs[j], zs[j + k], rmin[k]))
    return best[1]
