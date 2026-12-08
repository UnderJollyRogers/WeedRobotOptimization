"""Fig. 7 and Section 3.4: (a) load-model identification and validation against the CAD motion study
(F = 13 N, the conservative extraction load of the preliminary design), three motors; (b) pull-force analysis
in the frame of the commanded positions (--test-frame)."""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from _common import setup, dump, DATA, prm
from delta_framework import loads
from delta_framework.kinematics import Delta
from delta_framework.plotting import C, style, grid, save

a = setup(__doc__)
P = prm.PROTOTYPE; D = prm.DELTA_PROTOTYPE; out = {}
style(); fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6))

# ---------------- (a) motion study ----------------
wp = np.genfromtxt(os.path.join(DATA, 'motion_study_waypoints.csv'), delimiter=',', names=True, dtype=None, encoding='utf-8')
cad = np.genfromtxt(os.path.join(DATA, 'motion_study_cad_torque.csv'), delimiter=',', names=True)
ax = axs[0]; grid(ax)
mcol = [C['blue'], C['orange'], C['aqua']]
if np.size(wp) > 1 and np.size(cad) > 1:
    th = np.c_[wp['theta1_deg'], wp['theta2_deg'], wp['theta3_deg']].astype(float); t = wp['t_s'].astype(float)
    seg = np.asarray(wp['segment']).astype(str); ax_m = seg == 'axis'; lp = seg == 'loop'
    tc = cad['t_s']; tau = [cad['motor%d_Nm' % (j + 1)] for j in range(3)]
    # identification: mean CAD torque of the three motors along the vertical-axis segment
    ti = np.linspace(t[ax_m].min(), t[ax_m].max(), 400); thi = loads.joint_path(th[ax_m], t[ax_m], ti)
    cad_i = np.array([np.interp(ti, tc, tau[j]) for j in range(3)])
    mpeq = loads.identify_mpeq_path(P['L1'], P['L2'], D, thi, cad_i.mean())
    band = [loads.identify_mpeq_path(P['L1'], P['L2'], D, thi, v) for v in np.percentile(cad_i, (5, 95))]
    dw = (tc > t[ax_m][0] + 0.05) & (tc < t[ax_m][1] - 0.05)          # dwell between waypoints 11 and 12 (static)
    mp_dwell = loads.identify_mpeq_path(P['L1'], P['L2'], D, th[ax_m][:1], np.mean([tau[j][dw].mean() for j in range(3)])) if np.allclose(th[ax_m][0], th[ax_m][1]) else None
    # prediction of the loop (waypoints 1-10), static CAD value at each waypoint without the inertial step
    tl = np.linspace(t[lp].min(), t[lp].max(), 600); thl = loads.joint_path(th[lp], t[lp], tl)
    res = {}
    for j in range(3):
        cw = np.array([loads.static_value(tc, tau[j], tt) for tt in t[lp]])
        mw = loads.predict(P['L1'], P['L2'], D, mpeq, th[lp], joint=j)
        mpth = loads.predict(P['L1'], P['L2'], D, mpeq, thl, joint=j)
        inl = (tc >= t[lp].min()) & (tc <= t[lp].max())
        res['motor%d' % (j + 1)] = dict(rms_waypoints=float(np.sqrt(np.mean((mw - cw) ** 2))), max_abs_error=float(np.abs(mw - cw).max()),
                                        peak_model=float(mpth.max()), peak_cad=float(tau[j][inl].max()))
        ax.plot(tc, tau[j], color=mcol[j], lw=2.2, alpha=0.30)
        ax.plot(tl, mpth, color=mcol[j], lw=1.0)
        ax.plot(t[lp], mw, 'o', mfc='white', mec=mcol[j], ms=3.5)
    # axis segment, model (identical for the three motors)
    ax.plot(ti, loads.predict(P['L1'], P['L2'], D, mpeq, thi, joint=0), color=C['ink'], lw=1.0)
    rms_all = float(np.sqrt(np.mean([v['rms_waypoints'] ** 2 for v in res.values()])))
    out['motion_study'] = dict(F_N=prm.F_CAD, mpeq=mpeq, mpeq_band_p5_p95=band, mpeq_static_dwell=mp_dwell, mp0=mpeq - 1.5 * prm.M2_REF,
                               target_axis_mean=float(cad_i.mean()), loop=res, rms_waypoints_all_motors=rms_all)
    ax.axhline(prm.TAU_RATED, color='#8a8a8a', ls=':', lw=0.8); ax.text(16.7, prm.TAU_RATED + 0.1, '$\\tau_{rated}$', fontsize=6.5, color='#555555', ha='right')
    ax.axvspan(t[ax_m].min(), t[ax_m].max(), color='#f0f0f0', zorder=0)
    ax.text(0.5 * (t[ax_m].min() + t[ax_m].max()), 0.35, 'vertical axis\n(identification)', ha='center', fontsize=6.5, color='#555555')
    ax.text(0.5 * (t[lp].min() + t[lp].max()), 8.05, 'loop (prediction)', ha='center', fontsize=6.5, color='#555555')
    ax.text(0.5 * (t[ax_m].min() + t[ax_m].max()), 6.6, '$m_{p,eq}$ = %.2f kg\nRMS at loop\nwaypoints = %.2f N·m' % (mpeq, rms_all), ha='center', fontsize=6.8)
    ax.set_ylim(0, 8.6); ax.set_xlim(0, 16.8)
    hd = [Line2D([], [], color=mcol[j], lw=1.6, label='motor %d' % (j + 1)) for j in range(3)]
    hd += [Line2D([], [], color='#9a9a9a', lw=2.2, alpha=0.5, label='CAD motion study'), Line2D([], [], color='#444444', lw=1.0, label='static model, Eq. (10)'),
           Line2D([], [], marker='o', ls='', mfc='white', mec='#444444', ms=3.5, label='model at waypoints')]
    ax.legend(handles=hd, fontsize=6.3, loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=3)
else:
    out['motion_study'] = 'data/motion_study_*.csv not filled: panel (a) skipped'
    ax.text(0.5, 0.5, 'motion-study data not provided\n(see data/README.md)', ha='center', va='center', transform=ax.transAxes, fontsize=8, color=C['ink2'])
ax.set_xlabel('time (s)'); ax.set_ylabel('joint torque (N·m)'); ax.set_title('(a) CAD motion study, F = %.0f N' % prm.F_CAD, fontsize=9, loc='left')

# ---------------- (b) pull forces ----------------
pf = np.genfromtxt(os.path.join(DATA, 'pull_force_trials.csv'), delimiter=',', names=True, dtype=None, encoding='utf-8')
poses = sorted(set(np.asarray(pf['pose']).astype(str)))
xyz = np.array([[pf['x_mm'][pf['pose'] == p][0], pf['y_mm'][pf['pose'] == p][0], pf['z_mm'][pf['pose'] == p][0]] for p in poses]) / 1000
xyz = xyz @ a.test_rot.T                     # commanded positions -> manuscript frame
F = {p: np.asarray(pf['force_N'][pf['pose'] == p], float) for p in poses}
means = np.array([F[p].mean() for p in poses])
robot = Delta(P['L1'], P['L2'], D)
res = loads.pull_force_analysis(robot, xyz, means, tau_sat=5.4)
allF = np.concatenate([F[p] for p in poses])
out['pull_force'] = dict(test_frame=a.test_frame, poses=poses, mean_force=means, cv_force=float(means.std(ddof=1) / means.mean()), tau_at_mean=res['tau_at_mean'], cv_tau=res['cv_tau'],
                         capacity_at_rated=res['capacity_rated'], prediction_tau_sat_5_4=res['prediction_sat'], theta_deg=res['theta_deg'],
                         all_trials=dict(n=int(allF.size), mean=float(allF.mean()), median=float(np.median(allF)), sd=float(allF.std(ddof=1)), n_ge_8=int((allF >= prm.F_REQ).sum())),
                         within_tested_joint_range=[bool(((th >= prm.TESTED_JOINT_RANGE_DEG[0]) & (th <= prm.TESTED_JOINT_RANGE_DEG[1])).all()) for th in res['theta_deg']])
ax = axs[1]; grid(ax)
for i, p in enumerate(poses):
    ax.plot(np.full(F[p].size, i) - 0.1, F[p], 'o', mfc='none', mec='#8a8a8a', ms=4)
    ax.plot([i - 0.25, i + 0.05], [means[i]] * 2, color=C['ink'], lw=1.5)
    ax.plot(i + 0.15, res['prediction_sat'][i], 'D', mfc=C['blue'], mec='#123f73', ms=5)
    ax.plot(i + 0.15, res['capacity_rated'][i], 'v', mfc=C['yellow'], mec='#6b4a00', ms=5)
ax.axhline(prm.F_REQ, color=C['red'], ls='--', lw=0.8); ax.text(-0.45, prm.F_REQ + 0.15, '$F_{req}$ = %.0f N' % prm.F_REQ, color=C['red'], fontsize=7, va='bottom')
ax.set_xlim(-0.65, len(poses) - 0.45); ax.set_xticks(range(len(poses))); ax.set_xticklabels(['pose ' + p for p in poses]); ax.set_ylabel('vertical pull force (N)'); ax.set_title('(b) pull-force tests (%s frame)' % a.test_frame, fontsize=9, loc='left')
hd = [Line2D([], [], marker='o', ls='', mfc='none', mec='#8a8a8a', label='trials'), Line2D([], [], color=C['ink'], lw=1.5, label='mean'),
      Line2D([], [], marker='D', ls='', mfc=C['blue'], mec='#123f73', label='model, common $\\tau_{sat}$ = 5.4 N·m'),
      Line2D([], [], marker='v', ls='', mfc=C['yellow'], mec='#6b4a00', label='model capacity at $\\tau_{rated}$')]
ax.legend(handles=hd, fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=2)
fig.subplots_adjust(bottom=0.30, wspace=0.28, left=0.08, right=0.98, top=0.92)
save(fig, a.figures + '/fig7_load_model' + a.test_tag); plt.close(fig)
dump(out, a.results + '/load_model_and_pull_force' + a.test_tag + '.json'); print(out)
