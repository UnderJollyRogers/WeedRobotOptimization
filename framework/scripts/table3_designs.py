"""Table 3 and Section 3.6: synthesis results for scenarios S1 and S2, sensitivity to the base-platform
offset Delta and to the transmission threshold Lambda, and the payload limit of S2.

Writes boundary_*.csv (containment boundary with best placement and torques), table3_designs.csv and
synthesis_summary.json.
"""
import os
import numpy as np
from _common import setup, dump, save_rows, load, prm
from delta_framework import synthesis as sy
from delta_framework.synthesis import COLS

a = setup(__doc__)
JR = a.joint_range
step = 0.1 if a.quick else 0.02
S1 = prm.SCENARIOS['S1']; S2 = prm.SCENARIOS['S2']
kw = dict(joint_range=JR)
summ = {}
hcols = ['lambda', 'L1_m', 'S_m', 'torque_ratio', 'tauH_Nm', 'tauE_Nm', 'z_top_m', 'z_bottom_m']

def row_dict(r, extra=None):
    if r is None: return None
    d = dict(zip(COLS, map(float, r))); d['L2'] = d['lambda'] * d['L1']; d['base_above_soil'] = -d['z_bottom'] + prm.H_MIN
    if extra: d.update(extra)
    return d

# ---------------- S1 ----------------
lamS1 = np.round(np.arange(1.20, 2.6001, step), 3)
b1 = sy.containment_boundary(*S1, lamS1, start=0.27, **kw); save_rows(a.results + '/boundary_S1.csv', b1, hcols)
o1, g1 = sy.optimum(b1); summ['S1_optimum'] = row_dict(o1); summ['S1_geometric_min'] = row_dict(g1)
save_rows(a.results + '/boundary_S1_mp05.csv', sy.retorque(b1, *S1, mp0=0.5, **kw), hcols)
print('S1', summ['S1_optimum'])
summ['S1_vs_Delta'] = {}
for Dl in [0.06, 0.09, prm.DELTA_PROTOTYPE, 0.15]:
    if abs(Dl - prm.DELTA_PROTOTYPE) < 1e-9: summ['S1_vs_Delta']['%.1f' % (Dl * 1000)] = summ['S1_optimum']; continue
    bb = sy.containment_boundary(*S1, np.round(np.arange(1.20, 2.2001, step), 3), start=0.25, Delta_=Dl, **kw)
    summ['S1_vs_Delta']['%.1f' % (Dl * 1000)] = row_dict(sy.optimum(bb)[0]); print('Delta', Dl, summ['S1_vs_Delta']['%.1f' % (Dl * 1000)])
summ['S1_vs_Lambda'] = {}
for Lam in [0.4, 0.5, 0.6, 0.7]:
    if Lam == prm.LAMBDA_LTI: summ['S1_vs_Lambda']['0.5'] = dict(optimum=summ['S1_optimum'], geometric_min=summ['S1_geometric_min']); continue
    bb = sy.containment_boundary(*S1, lamS1, start=0.25, Lam=Lam, **kw); oo, gg = sy.optimum(bb)
    summ['S1_vs_Lambda'][str(Lam)] = dict(optimum=row_dict(oo), geometric_min=row_dict(gg)); print('Lambda', Lam, row_dict(oo))

# ---------------- S2 ----------------
lamS2 = np.round(np.arange(1.20, 3.0001, step), 3)
b2 = sy.containment_boundary(*S2, lamS2, start=0.33, **kw); save_rows(a.results + '/boundary_S2.csv', b2, hcols)
o2, g2 = sy.optimum(b2)
summ['S2_optimum'] = row_dict(o2); summ['S2_geometric_min'] = row_dict(g2)
summ['S2_best_ratio'] = row_dict(b2[np.argmin(b2[:, 3])])
for mp in (0.5, 1.2):
    bb = sy.retorque(b2, *S2, mp0=mp, **kw); save_rows(a.results + '/boundary_S2_mp%02d.csv' % round(mp * 10), bb, hcols)
    summ['S2_optimum_mp0_%.1f' % mp] = row_dict(sy.optimum(bb)[0])
lo, hi = 0.3, prm.MP0
if summ['S2_optimum'] is None:
    for _ in range(8):
        mid = (lo + hi) / 2
        if (sy.retorque(b2, *S2, mp0=mid, **kw)[:, 3] <= 1).any(): lo = mid
        else: hi = mid
    summ['S2_max_payload_kg'] = lo
print('S2', summ['S2_optimum'], summ['S2_geometric_min'], summ.get('S2_max_payload_kg'))

# ---------------- Table 3 ----------------
proto = a.results + '/prototype_usable_cylinder.json'
rows = []
P = prm.PROTOTYPE; Sp = P['L1'] + P['L2']
if os.path.exists(proto):
    pc = load(proto); c = pc['usable']['l05j' if JR is not None else 'l05']; pm = pc['preliminary_cylinder']
    rows.append(['Prototype, preliminary cylinder', P['L1'], P['L2'], P['L2'] / P['L1'], Sp, pm['D'], pm['z_top'] - pm['z_bottom'], pm['z_top'], pm['z_bottom'], np.nan, np.nan])
    rows.append(['Prototype, usable cylinder', P['L1'], P['L2'], P['L2'] / P['L1'], Sp, c['D'], 0.23, c['z_top'], c['z_bottom'], c['tauH'], c['tauE']])
    ct = pc['usable'].get('l05t') if JR is not None else None
    if ct:
        rows.append(['Prototype, usable cylinder, original configuration (theta >= %g deg)' % prm.TESTED_JOINT_RANGE_DEG[0], P['L1'], P['L2'], P['L2'] / P['L1'], Sp,
                     ct['D'], 0.23, ct['z_top'], ct['z_bottom'], ct['tauH'], ct['tauE']])
def add(name, d, Dreq):
    if d is not None: rows.append([name, d['L1'], d['L2'], d['lambda'], d['S'], Dreq, 0.23, d['z_top'], d['z_bottom'], d['tauH'], d['tauE']])
add('S1 optimum', summ['S1_optimum'], 2 * S1[0]); add('S1 optimum, Delta = 60 mm', summ['S1_vs_Delta'].get('60.0'), 2 * S1[0])
add('S2 geometric minimum', summ['S2_geometric_min'], 2 * S2[0]); add('S2 optimum', summ['S2_optimum'], 2 * S2[0])
if summ['S2_optimum'] is None:
    add('S2 best torque ratio (mp0 = 1.32 kg)', summ['S2_best_ratio'], 2 * S2[0]); add('S2 optimum, mp0 = 1.2 kg', summ['S2_optimum_mp0_1.2'], 2 * S2[0])
with open(a.results + '/table3_designs.csv', 'w') as f:
    f.write('design,L1_mm,L2_mm,lambda,S_mm,D_mm,H_mm,z_top_mm,z_bottom_mm,tauH_Nm,tauE_Nm\n')
    for r in rows:
        f.write('%s,%.1f,%.1f,%.2f,%.1f,%.1f,%.1f,%.1f,%.1f,%.2f,%.2f\n' % (r[0], *(np.array(r[1:9], float) * np.r_[1000, 1000, 1, 1000, 1000, 1000, 1000, 1000]), r[9], r[10]))
summ['prototype_S'] = Sp
dump(summ, a.results + '/synthesis_summary.json')
