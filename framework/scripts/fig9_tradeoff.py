"""Fig. 9: (a) size-torque trade-off along the containment boundary (S1, S2; payloads 1.32 and 0.5 kg);
(b) minimum rated torque that permits a feasible design versus task diameter, payload and Lambda.
Panel (b) uses a coarser grid (13 x 7 sector grid, 5-mm height steps, lambda step 0.05)."""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from _common import setup, dump, load, save_rows, prm
from delta_framework import synthesis as sy
from delta_framework.plotting import C, style, grid, save

a = setup(__doc__)
H, dmin = prm.SCENARIOS['S1'][1:]
Ds = np.arange(0.40, 0.9001, 0.10 if a.quick else 0.05)
lamg = np.round(np.arange(1.10, 3.0001, 0.1 if a.quick else 0.05), 3)
kw = dict(dz=0.005, nr=13, na=7, joint_range=a.joint_range)
payloads = [0.0, 0.5, 1.0, prm.MP0]
f9 = {}
for Lam in (0.5, 0.7):
    for Dq in Ds:
        rows = sy.containment_boundary(Dq / 2, H, dmin, lamg, start=0.20 + 0.25 * Dq, Lam=Lam, **kw)
        key = 'L%02d_D%03d' % (round(Lam * 10), round(Dq * 1000))
        if len(rows) == 0: f9[key] = None; continue
        rec = {}
        for mp in payloads:
            rt = sy.retorque(rows, Dq / 2, H, dmin, Lam=Lam, mp0=mp, **kw); req = sy.required_rated_torque(rt)
            i = int(np.nanargmin(req)); rec['%.2f' % mp] = dict(req=float(req[i]), lam=float(rt[i, 0]), L1=float(rt[i, 1]), S=float(rt[i, 2]))
        f9[key] = rec; print(key, {k: round(v['req'], 2) for k, v in rec.items()})
limits = {}
for Lam in (0.5, 0.7):
    for mp in payloads:
        ys = np.array([f9.get('L%02d_D%03d' % (round(Lam * 10), round(d * 1000)), {}) and f9['L%02d_D%03d' % (round(Lam * 10), round(d * 1000))]['%.2f' % mp]['req'] or np.nan for d in Ds])
        lim = None
        for i in range(len(Ds) - 1):
            if ys[i] <= prm.TAU_RATED < ys[i + 1]: lim = Ds[i] + (prm.TAU_RATED - ys[i]) / (ys[i + 1] - ys[i]) * (Ds[i + 1] - Ds[i])
        limits['Lambda %.1f, mp0 %.2f kg' % (Lam, mp)] = lim if lim is not None else ('> %.0f mm' % (Ds[-1] * 1000) if ys[-1] < prm.TAU_RATED else '< %.0f mm' % (Ds[0] * 1000))
dump(dict(diameters=Ds, data=f9, limit_diameter_m=limits), a.results + '/fig9b_min_rated_torque.json'); print(limits)

style(); fig, axs = plt.subplots(1, 2, figsize=(7.2, 4.0))
ax = axs[0]; grid(ax)
for name, col in (('S1', C['blue']), ('S2', C['orange'])):
    for suff, ls, mp in (('', '-', '%.2f' % prm.MP0), ('_mp05', '--', '0.50')):
        f = a.results + '/boundary_%s%s.csv' % (name, suff)
        if not os.path.exists(f): continue
        r = np.loadtxt(f, delimiter=',', skiprows=1); req = sy.required_rated_torque(r)
        o = np.argsort(r[:, 0]); ax.plot(req[o], r[o, 2] * 1000, ls=ls, color=col, lw=0.8, alpha=0.35)
        ef = []; smin = np.inf
        for i in np.argsort(req):
            if r[i, 2] < smin - 1e-12: ef.append(i); smin = r[i, 2]
        ax.plot(req[ef], r[ef, 2] * 1000, ls=ls, color=col, lw=1.8, label='%s, $m_{p0}$ = %s kg' % (name, mp))
summ = load(a.results + '/synthesis_summary.json') if os.path.exists(a.results + '/synthesis_summary.json') else {}
if summ.get('S1_optimum'):
    o = summ['S1_optimum']; ax.plot(o['ratio'] * prm.TAU_RATED, o['S'] * 1000, 'D', ms=6, mfc=C['green'], mec='#0b3d12', mew=0.6, zorder=5)
ax.axvline(prm.TAU_RATED, color=C['ink2'], lw=0.8, ls=':')
ax.set_xlabel('required rated torque max($\\tau_H$, $\\tau_E$/1.51) (N·m)'); ax.set_ylabel('$S = L_1 + L_2$ (mm)'); ax.set_title('(a)', fontsize=9, loc='left')
ax.legend(fontsize=7, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2)
ax = axs[1]; grid(ax)
for mp, col in zip(payloads, (C['blue'], C['orange'], C['aqua'], C['violet'])):
    for Lam, ls in ((0.5, '-'), (0.7, '--')):
        xs, ys = [], []
        for d in Ds:
            rec = f9.get('L%02d_D%03d' % (round(Lam * 10), round(d * 1000)))
            if rec: xs.append(d * 1000); ys.append(rec['%.2f' % mp]['req'])
        ax.plot(xs, ys, ls=ls, color=col, lw=1.4, marker='o', ms=2.5)
ax.axhline(prm.TAU_RATED, color=C['ink2'], lw=0.8, ls=':'); ax.text(405, prm.TAU_RATED + 0.1, 'installed $\\tau_{rated}$', fontsize=7, color=C['ink2'])
for nm in ('S1', 'S2'):
    d = 2 * prm.SCENARIOS[nm][0] * 1000; ax.axvline(d, color='#9a9a9a', lw=0.6, ls=':'); ax.text(d + 5, 1.05, nm, fontsize=7, color=C['ink2'])
ax.set_xlabel('required task diameter $D_{req}$ (mm)'); ax.set_ylabel('minimum required $\\tau_{rated}$ (N·m)'); ax.set_title('(b)', fontsize=9, loc='left')
hd = [Line2D([], [], color=c, lw=1.4, label='$m_{p0}$ = %.2f kg' % m) for m, c in zip(payloads, (C['blue'], C['orange'], C['aqua'], C['violet']))]
hd += [Line2D([], [], color=C['ink2'], lw=1.4, label='LTI ≥ 0.5'), Line2D([], [], color=C['ink2'], lw=1.4, ls='--', label='LTI ≥ 0.7')]
ax.legend(handles=hd, fontsize=7, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=3)
fig.subplots_adjust(wspace=0.28, left=0.08, right=0.98, bottom=0.30, top=0.92)
save(fig, a.figures + '/fig9_tradeoff'); plt.close(fig)
