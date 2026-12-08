# Notes on the preliminary-design MATLAB code (Ref. [22])

The MATLAB files in the repository root implement the **preliminary design** of the prototype described in
the M.Sc. thesis of I. P. Sampayo Gómez (Ref. [22] of the MMT manuscript): the maximum-volume cylinder
inscribed in the reachable workspace, a static torque check for the 8-N extraction force, and a
`GlobalSearch` optimization of the link lengths. They are kept unchanged. The framework of the MMT
manuscript (closed-form slicing, LTI containment, gravity-inclusive load model, synthesis maps) is in
[`framework/`](framework/README.md).

This note records how the code works and where it differs from the description of the preliminary
design in the manuscripts, so that the repository can be cited as the data and code source.

## Files

| File | Role |
|---|---|
| `ConvexWorkspaceComputation.m` | Section levels (`SeccionesLite`, `ZdelFinalLite`, `ZperpendicularLite`, `ZdeBuenoaMaloLite`), inscribed radius per height (`MaximunRadiusinZ`, quartic roots of the rotated/vertical torus sections) and the maximum-volume cylinder by interval halving (`VolumeFunction`). Returns `[dZ, Rm]`. |
| `Scatter_Search_Optimization.m` | `GlobalSearch` + `fmincon` (SQP) run; saves `OptimizationResults_<date>.mat`. Contains its own objective and constraint functions. |
| `objectiveFunction.m`, `TestObjectiveFunction.m` | Alternative objective/constraint function and a test call for the final geometry. Not used by `Scatter_Search_Optimization.m`. |
| `torqueValidation.m`, `TorqueComputation.m` | Static torque check `tau = J' \ [0; 0; 8]` on a 10 × 10 grid (50 × 50 for plots) of the cylinder face at `dZ(1)`; limit 4.5 N·m. |
| `InverseKinematic.m`, `JacobianDPR.m`, `DirectKinematic.m`, `directKinematics.m`, `Kinematics Tests/` | Kinematics of the Delta robot (tan-half-angle inverse kinematics, root `u(2)`). |
| `PositionAnalysis.m`, `EfectorPath.m`, `plotDPR.m`, `PlotCylinder.m` | Trajectory animation (`trajectory.gif`) and plots. |
| `Python_files/` | Python versions of the direct/inverse kinematics. |

## Conventions in the MATLAB code

- **Leg angles**: `alpha = [0, 120, 240]` deg (leg 1 along +x). The manuscript uses −90°, 30°, 150°
  (leg 1 along −y). Workspace sizes are unaffected (rotation about z), but **positions are not**:
  coordinates expressed in one frame must be rotated by −90° about z to be used in the other.
  The commanded positions of the positioning and pull-force tests must be stated in the frame used by
  the prototype controller.
- **`dZ = [Zm, dZm]`**: `Zm` is the level of the **bottom** face of the maximum-volume cylinder (the level
  that limits its radius, found by interval halving), and `dZm` is the level of its **top** face
  (`VolumeFunction` returns `Z(1)` or the first level with `R >= Ri`). Both are levels, not heights;
  the cylinder height is `abs(dZ(1) - dZ(2))`, as used in `PositionAnalysis.m`.

## Saved optimization results

| File | x = [Rb, Rp, L1, L2] (mm) | fval | exitflag |
|---|---|---|---|
| `OptimizationResults_2025-02-22_21-58-32.mat` … `2025-02-24_08-12-57.mat` (8 files) | (empty) | | |
| `OptimizationResults_2025-02-24_08-56-23.mat` | 519.97, 189.63, 410.82, 711.00 | 674.1 (mm) | −1 |
| `OptimizationResults_2025-02-24_09-09-49.mat` | 520.00, 189.60, 411.00, 711.00 | 674.1 (mm) | 2 |
| `OptimizationResults_2025-03-05_16-56-51.mat` | 520.00, 189.60, 411.00, 711.00 | 674.1 (mm) | 2 |
| `OptimizationResults_2025-03-05_17-05-15.mat` | 100.00, 282.72, 100.00, 400.00 | 369.8 (mm) | 2 |
| `OptimizationResults_2025-07-30_23-25-46.mat` | 332.51, 100.02, 466.58, 733.86 | 0.7824 | 0 |
| `OptimizationResults_2025-07-31_11-18-54.mat` | 520.00, 399.75, 100.00, 400.00 | 0.3840 | 2 |
| `OptimizationResults_2025-07-31_11-59-39.mat` | 456.31, 102.66, 200.00, 500.00 | 0.4283 | 2 |
| `OptimizationResults_2025-08-07_12-58-55.mat` | 452.54, 100.00, 200.00, 500.00 | 0.4298 | 2 |
| `OptimizationResults_2025-08-07_13-27-52.mat` | 113.35, 463.49, 200.00, 500.00 | 0.4303 | 2 |
| `OptimizationResults_2025-08-07_14-03-25.mat` | **229.42, 108.23**, 200.00, 500.00 | 0.4978 | 2 |
| `OptimizationResults_2025-10-22_09-39-02.mat` | 229.40, 108.20, 276.62, 282.14 | 0.4108 | 2 |
| `OptimizationResults_2025-10-22_15-45-25.mat` | 229.40, 108.20, 215.40, 247.92 | 0.3236 | −2 |
| `OptimizationResults_2025-10-22_16-34-18.mat` | 229.40, 108.20, **261.09, 301.11** | 0.4070 | 2 |

The run of 2025-08-07 14:03 gives the base and platform radii of the prototype (first stage), and the run
of 2025-10-22 16:34 is the first second-stage run quoted in the manuscripts (L1 = 261.09, L2 = 301.11 mm).
**The run that produced the final geometry (L1 = 287.78, L2 = 431.67 mm) is not in the repository**, nor
are its settings (L2 ≥ 1.5 L1 and the minimum diameter used).

## Differences with the description in the manuscripts

1. **Objective.** `Scatter_Search_Optimization.m` minimizes `abs(dZ(1))`, the depth of the **bottom** face
   of the maximum-volume cylinder. For the run with L1 = 261.09 and L2 = 301.11 mm the saved
   `fval = 0.407 m` is the bottom depth; the top face lies at about −0.06 m (z1 = −0.040 m).
   The manuscripts describe the objective as the depth of the **top** face. With Proposition 2 (top face at
   z1 for λ ≥ 1.22), the actual objective is (L2 − L1) + H*, where H* is the height of the maximum-volume
   cylinder; H* varied little between runs (about 330–345 mm), so the search was still driven mainly by
   L2 − L1. The text of Sections 2.2.5 and 3.2 should be updated accordingly.
2. **Diameter constraint.** Both constraint functions require `2*R >= 0.4` (400 mm); the manuscripts state
   750 mm for the final run.
3. **Height/depth constraint.** `Scatter_Search_Optimization.m` requires a cylinder **height** of at least
   0.35 m (`0.35 - abs(dZ(1) - dZ(2))`, comment says 0.3); the manuscripts describe a minimum **depth of
   the bottom face** of 350 mm. The published 750 × 330.9-mm cylinder would violate the height constraint.
4. **`objectiveFunction.m`** (not called by the optimization script): the constraints `L(1) - 0.2` and
   `L(2) - 0.1` impose Rb ≤ 0.2 m and Rp ≤ 0.1 m although the comments say "≥"; the constraint
   `0.3 - abs(dZ(2))` treats `dZ(2)` (a level) as the height.
5. **Torque check.** `torqueValidation.m` evaluates the 8-N extraction force (no gravity) on a 10 × 10 grid
   of the bottom face, consistent with the manuscripts; points of the grid fall at most 0.96 R from the
   axis, so the rim of the cylinder is not checked.

## Archived version

- The archived version (Zenodo, v1.0) includes the change of `Tmax` from 4 to 4.5 N·m in
  `TorqueComputation.m` and `torqueValidation.m` (the rated torque used in the manuscripts); earlier
  commits on GitHub have 4 N·m.
- MATLAB autosave files (`*.asv`) and `Python_files/__pycache__/` are not included (see `.gitignore`).
- Licence and citation: see `LICENSE`, `LICENSE-DATA.md` and `CITATION.cff`.
