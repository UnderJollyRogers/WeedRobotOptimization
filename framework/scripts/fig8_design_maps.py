"""Fig. 8: design maps in the (L1, lambda) plane for S1 and S2 (Delta = 121.2 mm), shaded by the first
violated constraint (containment incl. LTI and joint range, clearance, holding, extraction)."""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from _common import setup, dump, load, prm
from delta_framework import synthesis as sy
from delta_framework.plotting import C, style, save

a = setup(__doc__)
lams = np.round(np.arange(1.10, 2.8001, 0.1 if a.quick else 0.05), 3)
L1s = np.round(np.arange(0.15, 0.5001, 0.02 if a.quick else 0.005), 4)
maps = {}
for name in ('S1', 'S2'):
    maps[name] = sy.design_map(*prm.SCENARIOS[name], lams, L1s, joint_range=a.joint_range); print('map', name)
dump(dict(lam=lams, L1=L1s, **maps), a.results + '/design_maps.json')

cats = ['containment', 'clearance', 'holding', 'extraction', 'feasible']
ccol = {'containment': '#e6e6e6', 'clearance': '#fbe3a6', 'holding': '#f9cdb5', 'extraction': '#f5b8b8', 'feasible': '#c3dcf7'}
summ = load(a.results + '/synthesis_summary.json') if os.path.exists(a.results + '/synthesis_summary.json') else {}
style(); fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6))
present = set()
for ax, name in zip(axs, ('S1', 'S2')):
    idx = np.array([[cats.index(c) for c in row] for row in maps[name]]); present |= set(np.unique(idx))
    ax.pcolormesh(L1s * 1000, lams, idx, cmap=ListedColormap([ccol[c] for c in cats]), vmin=-0.5, vmax=4.5, shading='nearest', rasterized=True)
    LL, GG = np.meshgrid(np.linspace(150, 500, 200), np.linspace(1.1, 2.8, 200))
    cs = ax.contour(LL, GG, LL * (1 + GG), levels=np.arange(500, 1500, 100), colors='#7a7a7a', linewidths=0.5, linestyles='--')
    ax.clabel(cs, fmt='%d', fontsize=6)
    f = a.results + '/boundary_%s.csv' % name
    if os.path.exists(f):
        b = np.loadtxt(f, delimiter=',', skiprows=1); ax.plot(b[:, 1] * 1000, b[:, 0], color=C['blue'], lw=1.5)
    ax.plot(prm.PROTOTYPE['L1'] * 1000, prm.PROTOTYPE['L2'] / prm.PROTOTYPE['L1'], '*', ms=10, mfc=C['red'], mec='#7a1f1f', mew=0.6)
    o = summ.get(name + '_optimum')
    if o: ax.plot(o['L1'] * 1000, o['lambda'], 'D', ms=6, mfc=C['green'], mec='#0b3d12', mew=0.6)
    g = summ.get(name + '_geometric_min')
    if name == 'S2' and g: ax.plot(g['L1'] * 1000, g['lambda'], 'o', ms=6, mfc='white', mec=C['ink'], mew=0.8)
    o12 = summ.get('S2_optimum_mp0_1.2') if name == 'S2' and not o else None
    if o12: ax.plot(o12['L1'] * 1000, o12['lambda'], 'P', ms=7, mfc=C['violet'], mec='#2b1d6b', mew=0.6)
    ax.set_xlim(150, 500); ax.set_ylim(1.1, 2.8); ax.set_xlabel('$L_1$ (mm)')
    D = 2 * prm.SCENARIOS[name][0] * 1000
    ax.set_title('(%s) %s: $D_{req}$ = %.0f mm' % ('a' if name == 'S1' else 'b', name, D), fontsize=9, loc='left')
axs[0].set_ylabel('link ratio $\\lambda = L_2/L_1$')
lab = {'containment': 'containment (LTI ≥ %.1f%s, $H_{req}$)' % (prm.LAMBDA_LTI, ', joint range' if a.joint_range else ''),
       'clearance': 'clearance', 'holding': 'holding torque ($m_{p0}$ = %.2f kg)' % prm.MP0, 'extraction': 'extraction torque', 'feasible': 'feasible'}
hd = [Patch(fc=ccol[c], ec='#bdbdbd', label=lab[c]) for i, c in enumerate(cats) if i in present]
hd += [Line2D([], [], color=C['blue'], lw=1.5, label='minimum $L_1$ for containment'),
       Line2D([], [], marker='*', ls='', ms=9, mfc=C['red'], mec='#7a1f1f', label='prototype'),
       Line2D([], [], marker='D', ls='', mfc=C['green'], mec='#0b3d12', label='optimum'),
       Line2D([], [], marker='o', ls='', mfc='white', mec=C['ink'], label='S2 geometric minimum')]
if summ.get('S2_optimum') is None and summ.get('S2_optimum_mp0_1.2'):
    hd += [Line2D([], [], marker='P', ls='', ms=7, mfc=C['violet'], mec='#2b1d6b', label='S2 optimum with $m_{p0}$ = 1.2 kg')]
fig.legend(handles=hd, loc='lower center', ncol=3, fontsize=7, bbox_to_anchor=(0.5, -0.02))
fig.subplots_adjust(bottom=0.30, wspace=0.18, left=0.08, right=0.98, top=0.92)
save(fig, a.figures + '/fig8_design_maps'); plt.close(fig)
