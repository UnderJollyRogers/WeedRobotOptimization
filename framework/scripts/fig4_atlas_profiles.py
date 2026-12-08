"""Fig. 4: (a) topology atlas in the normalized design plane (closed forms, Eqs. (5)-(6)) with the traced
verification samples and the designs; (b) normalized inscribed-radius profiles for delta = 0.42;
(c) horizontal sections of the prototype above z1 and in regions 1-3, boundary colored by the limiting leg."""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from _common import setup, load, prm
from delta_framework import workspace as ws
from delta_framework.kinematics import Delta
from delta_framework.plotting import C, style, grid, save

a = setup(__doc__)
style(); fig = plt.figure(figsize=(7.2, 6.0))
outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.58], hspace=0.72, left=0.08, right=0.98, top=0.95, bottom=0.085)
top = outer[0].subgridspec(1, 2, wspace=0.3); bot = outer[1].subgridspec(1, 4, wspace=0.12)
axs = [fig.add_subplot(top[0]), fig.add_subplot(top[1])]
# (a) atlas
ax = axs[0]
lam = np.linspace(1.1, 3.0, 160 if a.quick else 380); dl = np.linspace(0.05, 0.95, 120 if a.quick else 300)
T = np.array([['ABC'.index(ws.topology_type(1.0, l, d)) for l in lam] for d in dl])
ax.pcolormesh(lam, dl, T, cmap=ListedColormap(['#dce9f8', '#f8e6cf', '#e8e8e8']), vmin=-0.5, vmax=2.5, shading='nearest', rasterized=True)
f = a.results + '/topology_samples.csv'
if not os.path.exists(f): f = os.path.join(os.path.dirname(a.results), 'joint_range', 'topology_samples.csv')
if os.path.exists(f):
    s = np.loadtxt(f, delimiter=',', skiprows=1)
    for t, mk, col in ((0, 'o', C['blue']), (1, '^', C['orange']), (2, 's', '#8a8a8a')):
        m = s[:, 3] == t; ax.plot(s[m, 0], s[m, 1], mk, ms=2.5, color=col, ls='')
P = prm.PROTOTYPE; D = prm.DELTA_PROTOTYPE
ax.plot(P['L2'] / P['L1'], D / P['L1'], '*', ms=11, mfc=C['red'], mec='#7a1f1f', mew=0.6)
summ = load(a.results + '/synthesis_summary.json') if os.path.exists(a.results + '/synthesis_summary.json') else {}
if summ.get('S1_optimum'):
    o = summ['S1_optimum']; ax.plot(o['lambda'], D / o['L1'], 'D', ms=6, mfc=C['green'], mec='#0b3d12', mew=0.6)
o2 = summ.get('S2_optimum') or summ.get('S2_optimum_mp0_1.2')
if o2: ax.plot(o2['lambda'], D / o2['L1'], 'P', ms=8, mfc=C['violet'], mec='#2b1d6b', mew=0.6)
ax.text(2.05, 0.15, 'A: regions 1, 2, 3', fontsize=7.5); ax.text(2.2, 0.62, 'B: regions 2, 3', fontsize=7.5); ax.text(2.3, 0.9, 'C: region 3 only', fontsize=7.5)
ax.set_xlabel('link ratio $\\lambda = L_2/L_1$'); ax.set_ylabel('offset ratio $\\delta = (R_b - R_p)/L_1$'); ax.set_title('(a)', fontsize=9, loc='left')
hd = [Line2D([], [], marker='*', ls='', ms=9, mfc=C['red'], mec='#7a1f1f', label='prototype'),
      Line2D([], [], marker='D', ls='', mfc=C['green'], mec='#0b3d12', label='S1 optimum'),
      Line2D([], [], marker='P', ls='', ms=7, mfc=C['violet'], mec='#2b1d6b', label='S2 optimum' if summ.get('S2_optimum') else 'S2 optimum ($m_{p0}$ = 1.2 kg)'),
      Line2D([], [], marker='o', ls='', ms=3, color=C['blue'], label='traced: type A'), Line2D([], [], marker='^', ls='', ms=3, color=C['orange'], label='traced: type B'),
      Line2D([], [], marker='s', ls='', ms=3, color='#8a8a8a', label='traced: type C')]
ax.legend(handles=hd, fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=3)
# (b) normalized profiles
ax = axs[1]; grid(ax); dlt = 0.42
for lm, col in ((1.25, C['aqua']), (1.5, C['blue']), (2.0, C['violet']), (2.5, C['orange'])):
    lv = ws.levels(1.0, lm, dlt); r = Delta(1.0, lm, dlt)
    zr = np.linspace(lv['z1'] - 1e-6, lv['zf'] + 1e-6, 60 if a.quick else 150)
    ax.plot([ws.radius_eq7(z, 1.0, lm, dlt) for z in zr], zr, '--', color=col, lw=1.0)
    zu = np.linspace(-0.02, lv['zf'], 50 if a.quick else 140)
    pr = ws.meridian_profiles(r, zu, {'u': (prm.LAMBDA_LTI, a.joint_range)}, rmax=2.6, dr=0.004 if a.quick else 0.002, n_ang=21 if a.quick else 41)['u']
    ax.plot(pr, zu, '-', color=col, lw=1.5)
    for k, mk in (('z1', 'o'), ('z12', 's'), ('z23', '^')):
        if not np.isnan(lv[k]) and lv[k] <= lv['z1']:
            ax.plot(ws.radius_eq7(lv[k] - 1e-9, 1.0, lm, dlt), lv[k], mk, mfc='white', mec=col, ms=4)
ax.set_xlabel('normalized radius $r/L_1$'); ax.set_ylabel('normalized height $z/L_1$'); ax.set_title('(b) $\\delta$ = 0.42', fontsize=9, loc='left')
lab_u = 'LTI ≥ %.1f%s' % (prm.LAMBDA_LTI, ' and joint range' if a.joint_range else '')
hd = [Line2D([], [], color=c, lw=1.5, label='$\\lambda$ = %g' % l) for l, c in ((1.25, C['aqua']), (1.5, C['blue']), (2.0, C['violet']), (2.5, C['orange']))]
hd += [Line2D([], [], color=C['ink2'], lw=1.5, label=lab_u), Line2D([], [], color=C['ink2'], lw=1.0, ls='--', label='reachable'),
       Line2D([], [], marker='o', ls='', mfc='white', mec=C['ink2'], label='$z_1$'), Line2D([], [], marker='s', ls='', mfc='white', mec=C['ink2'], label='$z_{12}$'),
       Line2D([], [], marker='^', ls='', mfc='white', mec=C['ink2'], label='$z_{23}$')]
ax.legend(handles=hd, fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=3)
# (c) sections of the prototype
L1p, L2p = P['L1'], P['L2']; lvp = ws.levels(L1p, L2p, D); rp = Delta(L1p, L2p, D)
zc = [lvp['z1'] + 0.04, (lvp['z1'] + lvp['z12']) / 2, (lvp['z12'] + lvp['z23']) / 2, (lvp['z23'] + lvp['zf']) / 2]
tit = ['above $z_1$', 'region 1', 'region 2', 'region 3']
legc = [C['red'], C['green'], C['blue']]
g = np.linspace(-0.62, 0.62, 301 if a.quick else 621); X, Y = np.meshgrid(g, g)
nr = 720 if a.quick else 1440; ang = np.linspace(0, 2 * np.pi, nr, endpoint=False)
for k, (z, tt) in enumerate(zip(zc, tit)):
    ax = fig.add_subplot(bot[k])
    ok = rp.reachable(np.c_[X.ravel(), Y.ravel(), np.full(X.size, z)]).reshape(X.shape)
    ax.contourf(X * 1000, Y * 1000, ok.astype(float), levels=[0.5, 1.5], colors=['#dce9f8'])
    if k == 0:
        ax.contour(X * 1000, Y * 1000, ok.astype(float), levels=[0.5], colors=[C['ink2']], linewidths=0.7)
    lo = np.zeros(nr); hi = np.full(nr, 1.05 * (L1p + L2p + D))
    for _ in range(40):
        m = (lo + hi) / 2; okr = rp.reachable(np.c_[m * np.cos(ang), m * np.sin(ang), np.full(nr, z)])
        lo = np.where(okr, m, lo); hi = np.where(okr, hi, m)
    leg = rp.failing_leg(np.c_[hi * np.cos(ang), hi * np.sin(ang), np.full(nr, z)])
    for i in (range(3) if k > 0 else []):
        mm = np.where(leg == i, hi, np.nan); mm = np.r_[mm, mm[:1]]; aa = np.r_[ang, ang[:1]]
        ax.plot(mm * np.cos(aa) * 1000, mm * np.sin(aa) * 1000, '-', color=legc[i], lw=1.6, solid_capstyle='butt')
    nsw = int((leg != np.roll(leg, 1)).sum())
    ax.set_title('%s\n$z$ = %.0f mm%s' % (tt, z * 1000, '' if k == 0 else ', %d arcs' % nsw), fontsize=7.5)
    ax.set_aspect('equal'); ax.set_xlim(-620, 620); ax.set_ylim(-620, 620)
    ax.set_xticks([-500, 0, 500]); ax.set_yticks([-500, 0, 500]); ax.tick_params(labelsize=6.5)
    if k == 0:
        ax.set_ylabel('$y$ (mm)', fontsize=7.5); fig.text(0.02, ax.get_position().y1 + 0.065, '(c)', fontsize=9)
    else: ax.set_yticklabels([])
    ax.set_xlabel('$x$ (mm)', fontsize=7.5)
hd = [Line2D([], [], color=legc[i], lw=1.6, label='boundary set by leg %d ($\\alpha_%d$ = %g°)' % (i + 1, i + 1, al))
      for i, al in enumerate(prm.LEG_ANGLES_DEG)]
fig.legend(handles=hd, fontsize=6.5, loc='lower center', bbox_to_anchor=(0.53, -0.01), ncol=3)
save(fig, a.figures + '/fig4_atlas_profiles'); plt.close(fig)
