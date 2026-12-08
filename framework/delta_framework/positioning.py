"""Positioning statistics (Section 3.7, Table 4) from the raw readings of Ref. [22].

Input CSV columns: point_id, x_mm, y_mm, z_mm (commanded), dx_mm, dy_mm, dz_mm (measured minus commanded;
leave dx/dy empty where only dz was read).
"""
import numpy as np
from scipy.stats import spearmanr


def load(path):
    d = np.genfromtxt(path, delimiter=',', names=True, dtype=float, encoding='utf-8')   # empty cells -> NaN
    return d


def statistics(d, plane_z=-310.0, theta_min_cmd=None):
    """Table 4 statistics. theta_min_cmd: smallest commanded joint angle of each point (deg), optional."""
    dx, dy, dz = (np.asarray(d[k], float) for k in ('dx_mm', 'dy_mm', 'dz_mm'))
    full = ~np.isnan(dx) & ~np.isnan(dy) & ~np.isnan(dz)
    E = np.sqrt(dx ** 2 + dy ** 2 + dz ** 2)[full]
    out = dict(n_points=int(len(dz)), n_3d=int(full.sum()),
               mean_signed=[float(np.mean(v[full])) for v in (dx, dy, dz)],
               mean_abs=[float(np.mean(np.abs(v[full]))) for v in (dx, dy, dz)],
               sd=[float(np.std(v[full], ddof=1)) for v in (dx, dy, dz)],
               euclid_mean=float(E.mean()), euclid_median=float(np.median(E)),
               euclid_rms=float(np.sqrt(np.mean(E ** 2))), euclid_max=float(E.max()),
               dz_mean_all=float(np.nanmean(dz)))
    z = np.asarray(d['z_mm'], float); r = np.hypot(np.asarray(d['x_mm'], float), np.asarray(d['y_mm'], float))
    pl = full & np.isclose(z, plane_z)
    if pl.sum() > 3:
        rho, p = spearmanr(r[pl], np.sqrt(dx ** 2 + dy ** 2 + dz ** 2)[pl])
        out.update(spearman_rho=float(rho), spearman_p=float(p), n_plane=int(pl.sum()))
    if theta_min_cmd is not None:
        lat = full & np.isclose(z, plane_z) & (r > 0)
        E3 = np.sqrt(dx ** 2 + dy ** 2 + dz ** 2)
        rho, p = spearmanr(np.asarray(theta_min_cmd)[lat], E3[lat])
        out.update(spearman_rho_theta_min=float(rho), spearman_p_theta_min=float(p), n_lateral=int(lat.sum()))
    return out
