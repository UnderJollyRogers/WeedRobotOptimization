"""Fig. 10 and Table 4: positioning statistics against the transmission field and the commanded joint
angles (data/positioning_tests.csv, Tables S2 and S4 of Ref. [22]). Positions are plotted in the frame of
the commanded positions (--test-frame) and rotated into the manuscript frame for the model."""
import os, sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from _common import setup, dump, load, DATA, prm
from delta_framework import positioning as pos
from delta_framework.kinematics import Delta
from delta_framework.plotting import C, style, grid, save

a = setup(__doc__)
f = os.path.join(DATA, 'positioning_tests.csv')
d = pos.load(f)
if np.size(d) < 2:
    print('data/positioning_tests.csv not filled: Fig. 10 and Table 4 skipped (see data/README.md)'); sys.exit(0)
STOP = prm.TESTED_JOINT_RANGE_DEG[0]   # upward stop of the upper arms in the tested configuration (Ref. [22], Section 8.1)
P = prm.PROTOTYPE; robot = Delta(P['L1'], P['L2'], prm.DELTA_PROTOTYPE)
x, y, z = (np.asarray(d[k], float) for k in ('x_mm', 'y_mm', 'z_mm'))
dx, dy, dz = (np.asarray(d[k], float) for k in ('dx_mm', 'dy_mm', 'dz_mm'))
Pm = (np.c_[x, y, z] / 1000) @ a.test_rot.T                       # commanded positions in the model frame
evc = robot.evaluate(Pm, want_torque=False); thmin = evc['theta_deg'].min(1)
meas = (np.c_[x + np.nan_to_num(dx), y + np.nan_to_num(dy), z + dz] / 1000) @ a.test_rot.T
thmin_meas = robot.evaluate(meas, want_torque=False)['theta_deg'].min(1)
st = pos.statistics(d, theta_min_cmd=thmin)
st['test_frame'] = a.test_frame
lat = np.isclose(z, -310) & (np.hypot(x, y) > 0)
st['LTI_lateral_points'] = [float(evc['LTI'][lat].min()), float(evc['LTI'][lat].max())]
st['theta_range_tested_deg'] = [float(np.nanmin(evc['theta_deg'])), float(np.nanmax(evc['theta_deg']))]
st['points_theta_min_below_0'] = [dict(point=int(d['point_id'][i]), theta_min_cmd=float(thmin[i]), theta_min_measured=float(thmin_meas[i]),
                                       error=float(np.sqrt(np.nansum(np.r_[dx[i], dy[i], dz[i]] ** 2)))) for i in np.where(thmin < 0)[0]]
dump(st, a.results + '/table4_positioning' + a.test_tag + '.json'); print(st)

style(); fig = plt.figure(figsize=(7.2, 4.2)); ax = fig.add_subplot(1, 2, 1)
g = np.arange(-0.45, 0.45 + 1e-9, 0.004); X, Y = np.meshgrid(g, g)
L = robot.evaluate(np.c_[X.ravel(), Y.ravel(), np.full(X.size, -0.31)] @ a.test_rot.T, want_torque=False)['LTI'].reshape(X.shape)
ax.pcolormesh(X * 1000, Y * 1000, L, cmap='Greys', vmin=0, vmax=1.4, shading='nearest', rasterized=True)
ax.contour(X * 1000, Y * 1000, L, levels=[0.5], colors=[C['blue']], linewidths=1); ax.contour(X * 1000, Y * 1000, L, levels=[0.7], colors=[C['violet']], linewidths=1, linestyles='--')
cc = np.linspace(0, 2 * np.pi, 300); R1 = prm.SCENARIOS['S1'][0] * 1000
ax.plot(R1 * np.cos(cc), R1 * np.sin(cc), ':', color=C['green'], lw=1)
TH = robot.evaluate(np.c_[X.ravel(), Y.ravel(), np.full(X.size, -0.31)] @ a.test_rot.T, want_torque=False)['theta_deg'].min(1).reshape(X.shape)
ax.contour(X * 1000, Y * 1000, np.nan_to_num(TH, nan=-90), levels=[STOP], colors=[C['magenta']], linewidths=1.1, linestyles='-.')
cf = a.results + '/prototype_usable_cylinder.json'
if os.path.exists(cf):
    c = load(cf)['usable']['l05j' if a.joint_range else 'l05']; ax.plot(c['D'] * 500 * np.cos(cc), c['D'] * 500 * np.sin(cc), ':', color=C['blue'], lw=1)
full = ~np.isnan(dx) & ~np.isnan(dy)
m = lat & full
ax.plot(x[m], y[m], 'k.', ms=4); ax.quiver(x[m], y[m], dx[m] * 5, dy[m] * 5, angles='xy', scale_units='xy', scale=1, color=C['red'], width=0.004)
ax.set_aspect('equal'); ax.set_xlabel('$x$ (mm), %s frame' % a.test_frame); ax.set_ylabel('$y$ (mm)'); ax.set_title('(a) $z$ = −310 mm (errors ×5)', fontsize=9, loc='left')
hd = [Line2D([], [], color=C['blue'], lw=1, label='LTI = 0.5'), Line2D([], [], color=C['violet'], lw=1, ls='--', label='LTI = 0.7'),
      Line2D([], [], color=C['magenta'], lw=1.1, ls='-.', label='commanded $\\theta_{min}$ = %.0f° (support stop, original config.)' % STOP),
      Line2D([], [], color=C['green'], lw=1, ls=':', label='S1 disc'), Line2D([], [], color=C['blue'], lw=1, ls=':', label='usable cylinder (%.0f mm)' % (c['D'] * 1000))]
ax.legend(handles=hd, fontsize=5.8, loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=2)
ax = fig.add_subplot(2, 2, 2); grid(ax)
E = np.sqrt(dx ** 2 + dy ** 2 + dz ** 2); r = np.hypot(x, y)
stop = thmin < 0
ax.plot(r[full & ~stop], E[full & ~stop], 'o', mfc='none', mec=C['red'], ms=4, label='3-D error')
ax.plot(r[full & stop], E[full & stop], 'o', mfc=C['red'], mec=C['red'], ms=4, label='3-D error, commanded $\\theta_{min}$ < 0°')
ax.plot(r, np.abs(dz), 's', color='#7a7a7a', ms=3, label='|$d_z$|'); ax.set_ylim(0, 31); ax.legend(fontsize=5.8, loc='upper left', ncol=2)
ax.set_xlabel('radial distance (mm)', fontsize=8); ax.set_ylabel('error (mm)', fontsize=8); ax.set_title('(b)', fontsize=9, loc='left')
ax = fig.add_subplot(2, 2, 4); grid(ax)
axp = np.isclose(r, 0); o = np.argsort(z[axp])
ax.plot(z[axp][o], dz[axp][o], 'o', color=C['blue'], ms=3.5, label='$d_z$'); ax.plot(z[axp & full], dx[axp & full], '^', color=C['yellow'], ms=4, label='$d_x$')
ax.legend(fontsize=6, loc='upper right')
ax.set_xlabel('commanded $z$ (mm)', fontsize=8); ax.set_ylabel('deviation (mm)', fontsize=8); ax.set_title('(c)', fontsize=9, loc='left')
fig.subplots_adjust(wspace=0.3, hspace=0.6, left=0.10, right=0.98, bottom=0.25, top=0.92)
save(fig, a.figures + '/fig10_positioning' + a.test_tag); plt.close(fig)
