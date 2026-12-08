"""Fig. 5(c) and Section 3.5: meridian map of the prototype and assessment of its task cylinder.

Inscribed radius r(z) of the reachable section and of the usable sections (LTI >= 0.3, 0.5, 0.7, joint
range), the preliminary maximum-volume cylinder, and the largest usable cylinder (H_req, d_min).
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from _common import setup, dump, save_rows, prm
from delta_framework import workspace as ws, synthesis as sy
from delta_framework.kinematics import Delta
from delta_framework.plotting import C, style, grid, save

a = setup(__doc__)
L1, L2, D = prm.PROTOTYPE['L1'], prm.PROTOTYPE['L2'], prm.DELTA_PROTOTYPE
robot = Delta(L1, L2, D); lv = ws.levels(L1, L2, D)
R1, H, dmin = prm.SCENARIOS['S1']
dz = 0.005 if a.quick else 0.0025
zs = np.round(np.arange(-dz, lv['zf'] - dz, -dz), 6)
JR = prm.JOINT_RANGE_DEG
crit = {'reach': (None, None), 'l03': (0.3, None), 'l05': (0.5, None), 'l07': (0.7, None), 'joint': (None, JR),
        'l03j': (0.3, JR), 'l05j': (0.5, JR), 'l07j': (0.7, JR), 'l05t': (0.5, prm.TESTED_JOINT_RANGE_DEG)}
prof = ws.meridian_profiles(robot, zs, crit, dr=0.002 if a.quick else 0.001, n_ang=31 if a.quick else 61)
save_rows(a.results + '/prototype_meridian_profiles.csv', np.c_[zs, np.column_stack([prof[k] for k in crit])],
          ['z_m'] + ['r_' + k for k in crit])

use = 'l05j' if a.joint_range is not None else 'l05'
out = {'levels': lv, 'usable': {}}
for key in (['l03', 'l05', 'l07'] + (['l03j', 'l05j', 'l07j', 'l05t'] if a.joint_range is not None else [])):
    R, w = ws.best_cylinder(zs, prof[key], H, dmin)
    if w is None: out['usable'][key] = None; continue
    tH, tE = sy.cylinder_torques(robot, R, *w)
    out['usable'][key] = dict(D=2 * R, z_top=w[0], z_bottom=w[1], tauH=tH, tauE=tE, base_above_soil=-w[1] + prm.H_MIN,
                                 meets_S1=bool(2 * R >= 2 * R1 - 1e-9), torque_ok=bool(tH <= prm.TAU_RATED and tE <= prm.K_PEAK * prm.TAU_PEAK))
# preliminary maximum-volume cylinder: volume fractions violating the criteria
top, bot, Rmv = ws.max_volume_cylinder(L1, L2, D)
pr = np.arange(0.00125, Rmv, 0.0025); pa = np.linspace(-np.pi / 2, -np.pi / 6, 61); pz = np.arange(top - 1e-6, bot, -0.0025)
Rq, Aq, Zq = np.meshgrid(pr, pa, pz, indexing='ij'); wq = Rq.ravel()
ev = robot.evaluate(np.c_[(Rq * np.cos(Aq)).ravel(), (Rq * np.sin(Aq)).ravel(), Zq.ravel()], want_torque=False)
jout = ~((ev['theta_deg'] >= JR[0]).all(1) & (ev['theta_deg'] <= JR[1]).all(1)) | ~ev['ok']
low = ev['LTI'] < 0.5
out['preliminary_cylinder'] = dict(D=2 * Rmv, z_top=top, z_bottom=bot, frac_LTI_below_05=float((wq * low).sum() / wq.sum()),
                                   frac_outside_joint_range=float((wq * jout).sum() / wq.sum()),
                                   frac_either=float((wq * (low | jout)).sum() / wq.sum()),
                                   theta_min=float(np.nanmin(ev['theta_deg'][ev['ok']])), theta_max=float(np.nanmax(ev['theta_deg'][ev['ok']])))
dump(out, a.results + '/prototype_usable_cylinder.json')
print(out)

# ---------------- figure ----------------
style(); z = zs * 1000; mm = lambda k: prof[k] * 1000
fig, ax = plt.subplots(figsize=(6.0, 5.2)); grid(ax)
ax.add_patch(Rectangle((0, bot * 1000), Rmv * 1000, (top - bot) * 1000, fill=False, hatch='////', ec='#9a9a9a', lw=0.6))
cl = out['usable']['l05']; cj = out['usable'][use]
if a.joint_range is not None:
    ax.add_patch(Rectangle((0, cl['z_bottom'] * 1000), cl['D'] * 500, (cl['z_top'] - cl['z_bottom']) * 1000, fill=False, ec=C['blue'], lw=1.0, ls=(0, (4, 2))))
ax.add_patch(Rectangle((0, cj['z_bottom'] * 1000), cj['D'] * 500, (cj['z_top'] - cj['z_bottom']) * 1000, fc=C['orange'], alpha=0.18, ec=C['orange'], lw=1.2))
ax.plot(mm('reach'), z, color=C['ink'], lw=1.6)
ax.plot(mm('l03'), z, color=C['aqua'], lw=1.2, ls=(0, (5, 2)))
ax.plot(mm('l05'), z, color=C['blue'], lw=1.6)
ax.plot(mm('l07'), z, color=C['violet'], lw=1.2)
if a.joint_range is not None:
    ax.plot(mm('joint'), z, color=C['orange'], lw=1.2, ls=(0, (1.5, 1.5)))
    ax.plot(mm('l05j'), z, color=C['orange'], lw=2.0)
    ct = out['usable'].get('l05t')
    ax.plot(mm('l05t'), z, color=C['magenta'], lw=1.3, ls=(0, (4, 1.5)))
    if ct: ax.add_patch(Rectangle((0, ct['z_bottom'] * 1000), ct['D'] * 500, (ct['z_top'] - ct['z_bottom']) * 1000, fill=False, ec=C['magenta'], lw=1.0))
for lab, k in [('$z_1$', 'z1'), ('$z_{12}$', 'z12'), ('$z_{23}$', 'z23'), ('$z_f$', 'zf')]:
    v = lv[k] * 1000; ax.axhline(v, color='#9a9a9a', lw=0.6, ls=':')
    ax.text(452, v, ' %s = %s' % (lab, ('%.1f' % v).replace('-', '−')), va='center', fontsize=8, color=C['ink2'])
poses = np.array([[-170, -95, -340], [-180, 100, -330], [65, 165, -335], [54, -195, -345]])
ax.plot(np.hypot(poses[:, 0], poses[:, 1]), poses[:, 2], 's', ms=5, mfc='#c9a227', mec='#6b5410', mew=0.6)
ax.plot([0, 0], [-138, -420], color=C['red'], lw=3, solid_capstyle='butt')
ax.set_xlim(0, 450); ax.set_ylim(-730, 0)
ax.set_xlabel('inscribed radius about the vertical axis, $r$ (mm)'); ax.set_ylabel('$z$ (mm)')
hd = [Line2D([], [], color=C['ink'], lw=1.6, label='reachable'), Line2D([], [], color=C['aqua'], lw=1.2, ls=(0, (5, 2)), label='LTI ≥ 0.3'),
      Line2D([], [], color=C['blue'], lw=1.6, label='LTI ≥ 0.5'), Line2D([], [], color=C['violet'], lw=1.2, label='LTI ≥ 0.7')]
if a.joint_range is not None:
    hd += [Line2D([], [], color=C['orange'], lw=1.2, ls=(0, (1.5, 1.5)), label='joint range %g° to %g°' % JR),
           Line2D([], [], color=C['orange'], lw=2.0, label='LTI ≥ 0.5 and joint range'),
           Line2D([], [], color=C['magenta'], lw=1.3, ls=(0, (4, 1.5)), label='LTI ≥ 0.5, original config. (θ ≥ %g°)' % prm.TESTED_JOINT_RANGE_DEG[0])]
hd += [Patch(fill=False, hatch='////', ec='#9a9a9a', label='preliminary max-volume cylinder (%.0f × %.1f mm)' % (2 * Rmv * 1000, (top - bot) * 1000))]
if a.joint_range is not None:
    hd += [Patch(fill=False, ec=C['blue'], ls='--', label='LTI-only cylinder (%.0f × 230 mm)' % (cl['D'] * 1000))]
hd += [Patch(fc=C['orange'], alpha=0.25, ec=C['orange'], label='usable cylinder (%.0f × 230 mm)' % (cj['D'] * 1000))]
if a.joint_range is not None and ct:
    hd += [Patch(fill=False, ec=C['magenta'], label='usable cylinder, original config. (%.0f × 230 mm)' % (ct['D'] * 1000))]
hd += [
       Line2D([], [], marker='s', ls='', mfc='#c9a227', mec='#6b5410', label='force-test poses'),
       Line2D([], [], color=C['red'], lw=3, label='vertical-axis tests')]
ax.legend(handles=hd, loc='upper center', bbox_to_anchor=(0.5, -0.11), ncol=2, fontsize=7.5)
fig.subplots_adjust(right=0.80, bottom=0.30); save(fig, a.figures + '/fig5c_meridian_map'); plt.close(fig)
