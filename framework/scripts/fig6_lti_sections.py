"""Fig. 6: sections of the prototype workspace at four heights: LTI shading, active leg on the boundary,
reachable and usable inscribed circles, LTI = 0.5 and 0.7 contours, and the joint-range boundary."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from _common import setup, prm
from delta_framework import workspace as ws
from delta_framework.kinematics import Delta
from delta_framework.plotting import C, style, save

a = setup(__doc__)
P = prm.PROTOTYPE; robot = Delta(P['L1'], P['L2'], prm.DELTA_PROTOTYPE)
h = 0.004 if a.quick else 0.002
g = np.arange(-0.6, 0.6 + 1e-9, h); X, Y = np.meshgrid(g, g)
legcol = [C['red'], C['green'], C['orange']]
style(); fig = plt.figure(figsize=(7.0, 7.6))
gs = GridSpec(2, 3, figure=fig, width_ratios=[1, 1, 0.045], left=0.09, right=0.90, top=0.93, bottom=0.16, wspace=0.10, hspace=0.30)
axs = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2)]
for ax, zmm, lab in zip(axs, (-200, -300, -450, -600), 'abcd'):
    z = zmm / 1000; Pg = np.c_[X.ravel(), Y.ravel(), np.full(X.size, z)]
    ev = robot.evaluate(Pg, want_torque=False)
    L = np.where(ev['ok'], ev['LTI'], np.nan).reshape(X.shape)
    jm = ((ev['theta_deg'] >= prm.JOINT_RANGE_DEG[0]).all(1) & (ev['theta_deg'] <= prm.JOINT_RANGE_DEG[1]).all(1) & ev['ok']).reshape(X.shape)
    im = ax.pcolormesh(X * 1000, Y * 1000, L, cmap='Blues', vmin=0, vmax=1, shading='nearest', rasterized=True)
    ax.contour(X * 1000, Y * 1000, np.nan_to_num(L), levels=[0.5], colors=[C['blue']], linewidths=0.9)
    ax.contour(X * 1000, Y * 1000, np.nan_to_num(L), levels=[0.7], colors=[C['violet']], linewidths=0.9, linestyles='--')
    if a.joint_range is not None:
        ax.contour(X * 1000, Y * 1000, jm.astype(float), levels=[0.5], colors=[C['magenta']], linewidths=1.1, linestyles='-.')
    t = np.linspace(0, 2 * np.pi, 720, endpoint=False); lo = np.zeros_like(t); hi = np.full_like(t, 1.2)
    for _ in range(40):
        m = (lo + hi) / 2; ok = robot.reachable(np.c_[m * np.cos(t), m * np.sin(t), np.full_like(t, z)])
        lo = np.where(ok, m, lo); hi = np.where(ok, hi, m)
    leg = robot.failing_leg(np.c_[hi * np.cos(t), hi * np.sin(t), np.full_like(t, z)])
    for i in range(3):
        bx = np.where(leg == i, lo * np.cos(t) * 1000, np.nan); by = np.where(leg == i, lo * np.sin(t) * 1000, np.nan)
        ax.plot(bx, by, color=legcol[i], lw=1.6)
    r = ws.radius_rays(robot, z, 721); ru = ws.usable_radius(robot, z, prm.LAMBDA_LTI, a.joint_range, rmax=0.5, dr=0.002 if a.quick else 0.001)
    cc = np.linspace(0, 2 * np.pi, 300)
    ax.plot(r * 1000 * np.cos(cc), r * 1000 * np.sin(cc), 'k--', lw=0.8)
    if ru > 0: ax.plot(ru * 1000 * np.cos(cc), ru * 1000 * np.sin(cc), ':', color=C['ink'], lw=1.0)
    for i, ang in enumerate(prm.LEG_ANGLES_DEG):
        ca, sa = np.cos(np.radians(ang)), np.sin(np.radians(ang))
        ax.plot(505 * ca, 505 * sa, marker=(3, 0, ang + 90), color=legcol[i], ms=5, ls='')
        ax.text(575 * ca + 25 * np.sign(ca) * (abs(ca) > 0.1), 575 * sa, 'leg %d' % (i + 1), color=legcol[i], fontsize=6.5, ha='center', va='center')
    ru_lab = '$r_{0.5%s}$' % (',J' if a.joint_range else '')
    ax.set_title('(%s) $z$ = %d mm\n$r$ = %.0f mm;  %s = %.0f mm' % (lab, zmm, r * 1000, ru_lab, ru * 1000), fontsize=8, loc='left')
    ax.set_aspect('equal'); ax.set_xlim(-620, 620); ax.set_ylim(-620, 620); ax.tick_params(labelsize=7)
    if lab in 'cd': ax.set_xlabel('$x$ (mm)', fontsize=8)
    else: ax.tick_params(labelbottom=False)
    if lab in 'ac': ax.set_ylabel('$y$ (mm)', fontsize=8)
    else: ax.tick_params(labelleft=False)
cax = fig.add_subplot(gs[:, 2]); cb = fig.colorbar(im, cax=cax); cb.set_label('local transmission index, LTI', fontsize=8); cb.ax.tick_params(labelsize=7)
hd = [Line2D([], [], color=c, lw=1.6, label='boundary, active leg %d' % (i + 1)) for i, c in enumerate(legcol)]
hd += [Line2D([], [], color=C['blue'], lw=0.9, label='LTI = 0.5'), Line2D([], [], color=C['violet'], lw=0.9, ls='--', label='LTI = 0.7')]
if a.joint_range is not None:
    hd.append(Line2D([], [], color=C['magenta'], lw=1.1, ls='-.', label='joint-range boundary [%.1f$^\\circ$, %.0f$^\\circ$]' % tuple(prm.JOINT_RANGE_DEG)))
hd += [Line2D([], [], color='k', lw=0.8, ls='--', label='reachable inscribed circle, $r$'),
       Line2D([], [], color=C['ink'], lw=1.0, ls=':', label='usable inscribed circle, %s' % ru_lab)]
fig.legend(handles=hd, loc='lower center', ncol=3, fontsize=6.8, bbox_to_anchor=(0.5, 0.0))
save(fig, a.figures + '/fig6_lti_sections'); plt.close(fig)
