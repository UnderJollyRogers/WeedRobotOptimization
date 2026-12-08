"""Table 2 and data for Fig. 4(a): verification of Eqs. (5)-(7) and of Proposition 2.

- topology and levels of N random geometries (closed forms vs traced boundary, 720 rays per section)
- accuracy and cost of the inscribed-radius solvers on 60 sections of the prototype
- position of the maximum-volume cylinder top on random geometries (Proposition 2)
Geometry-only results: unaffected by the joint range.
"""
import time
import numpy as np
from _common import setup, dump, save_rows, prm
from delta_framework import workspace as ws
from delta_framework.kinematics import Delta

a = setup(__doc__)
rng = np.random.default_rng(2026)
N_topo = 40 if a.quick else 300
N_mv = 20 if a.quick else 120
out = {}

# ---- topology on random geometries (L1 = 1, normalized) ----
samples = []; t0 = time.time()
for n in range(N_topo):
    lam = rng.uniform(1.1, 3.0); dl = rng.uniform(0.05, 0.95)
    pred = ws.topology_type(1.0, lam, dl); lv = ws.levels(1.0, lam, dl)
    obs, olv, seq = ws.trace_topology(1.0, lam, dl, n_rays=720, n_z=80 if a.quick else 160)
    e12 = abs(olv['z12'] - lv['z12']) if 'z12' in olv and pred == 'A' else np.nan
    e23 = abs(olv['z23'] - lv['z23']) if 'z23' in olv and pred in 'AB' else np.nan
    samples.append([lam, dl, 'ABC'.index(pred), 'ABC'.index(obs), e12, e23])
samples = np.array(samples, float)
out['topology'] = dict(n=N_topo, correct=int((samples[:, 2] == samples[:, 3]).sum()),
                       counts={t: int((samples[:, 2] == i).sum()) for i, t in enumerate('ABC')},
                       max_err_z12_over_L1=float(np.nanmax(samples[:, 4])),
                       max_err_z23_over_L1=float(np.nanmax(samples[:, 5])), seconds=time.time() - t0)
save_rows(a.results + '/topology_samples.csv', samples, ['lambda', 'delta', 'type_closed_form', 'type_traced', 'err_z12', 'err_z23'])
print('topology', out['topology'])

# ---- radius-profile solvers on 60 sections of the prototype ----
L1, L2, D = prm.PROTOTYPE['L1'], prm.PROTOTYPE['L2'], prm.DELTA_PROTOTYPE
r = Delta(L1, L2, D); lv = ws.levels(L1, L2, D)
zs = np.linspace(lv['z1'] - 0.002, lv['zf'] + 0.005, 20 if a.quick else 60)
ref = np.array([ws.radius_rays(r, z, 1201) for z in zs])
def timed(fn):
    t = time.time(); v = np.array([fn(z) for z in zs]); return v, (time.time() - t) / len(zs) * 1000
eq7, t7 = timed(lambda z: ws.radius_eq7(z, L1, L2, D))
ray61, tr = timed(lambda z: ws.radius_rays(r, z, 61, sector=True))
def cart(h):
    def f(z):
        g = np.arange(-0.6, 0.6 + 1e-12, h); X, Y = np.meshgrid(g, g)
        ok = r.reachable(np.c_[X.ravel(), Y.ravel(), np.full(X.size, z)])
        return np.hypot(X.ravel()[~ok], Y.ravel()[~ok]).min()
    return f
c5, t5 = timed(cart(0.005)); c1, t1 = timed(cart(0.001))
out['radius_solvers'] = {
    'eq7': dict(ms=t7, max_err_mm=float(np.abs(eq7 - ref).max() * 1000)),
    'rays_61': dict(ms=tr, max_err_mm=float(np.abs(ray61 - ref).max() * 1000)),
    'cartesian_5mm': dict(ms=t5, max_err_mm=float(np.abs(c5 - ref).max() * 1000)),
    'cartesian_1mm': dict(ms=t1, max_err_mm=float(np.abs(c1 - ref).max() * 1000))}
print('solvers', out['radius_solvers'])

# ---- Proposition 2 on random geometries ----
res = []
for n in range(N_mv):
    lam = rng.uniform(1.1, 3.0); dl = rng.uniform(0.05, 0.95)
    top, bot, R = ws.max_volume_cylinder(1.0, lam, dl, n_z=200 if a.quick else 400)
    z1 = -(lam - 1.0)
    res.append([lam, dl, top, z1, abs(top - z1) < 1e-3])
res = np.array(res, float)
ok = res[:, 4] > 0
out['proposition2'] = dict(n=N_mv, top_at_z1=int(ok.sum()),
                           min_lambda_all_ok=float(res[~ok, 0].max()) if (~ok).any() else None)
save_rows(a.results + '/proposition2_samples.csv', res, ['lambda', 'delta', 'top_over_L1', 'z1_over_L1', 'top_at_z1'])
print('prop2', out['proposition2'])
dump(out, a.results + '/table2_verification.json')
