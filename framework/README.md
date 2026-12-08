# Task-to-geometry synthesis framework for a Delta weeding robot

Python implementation of the framework in the manuscript *“Task-to-geometry synthesis of Delta
robots: closed-form workspace slicing, transmission-qualified containment and load feasibility for
mechanical weeding in rice”* (J. D. Sanjuan De Caro, I. P. Sampayo Gómez, J. A. Mesa Cogollo; submitted to
*Mechanism and Machine Theory*). It regenerates every computed table and figure of the manuscript from the model
parameters and, where needed, the experimental data of Ref. [22] (M.Sc. thesis of I. P. Sampayo Gómez).

The MATLAB files in the repository root are the **preliminary design** of the prototype (Ref. [22]); they are
documented in [`../PRELIMINARY_DESIGN_NOTES.md`](../PRELIMINARY_DESIGN_NOTES.md) and are not needed here.

## Installation

Python ≥ 3.9 with NumPy, SciPy and Matplotlib:

```bash
cd framework
pip install -r requirements.txt
```

## Running

```bash
python scripts/run_all.py                    # every table and figure, full resolution
python scripts/run_all.py --quick            # coarse grids, a few minutes (for testing only)
python scripts/run_all.py --no-joint-range   # same, without the actuated-joint range
python scripts/table3_designs.py             # any script can also be run on its own
```

Every script accepts `--quick`, `--no-joint-range` and `--test-frame {controller,manuscript}` (frame of the
commanded positions of the experiments; see *Frame of the experiments*). Results are written to
`results/joint_range/` and figures (PNG at 400 dpi and vector PDF) to `figures/joint_range/`, or to the
`no_joint_range/` folders when the flag is given; outputs made with the non-default test frame carry the
suffix `_testframe-<name>`. The `--no-joint-range` option reproduces the results of
the manuscript version that did not yet include the joint range (see *Validation* below).

Full-resolution run times on one core of a 2-core cloud VM: `table2_verification.py` ≈ 4 min,
`table3_designs.py` ≈ 10 min, `fig8_design_maps.py` ≈ 7 min, `fig9_tradeoff.py` ≈ 15 min, the other
scripts < 1 min each.

## Map of the manuscript

Scripts must be run in the order of `run_all.py`, because some read the outputs of others.

| Manuscript item | Script | Outputs (`results/…`, `figures/…`) | Inputs |
|---|---|---|---|
| Table 1 (parameters), Eq. (12) | `delta_framework/params.py` | – | – |
| Table 2; Section 3.1 (incl. Proposition 2 statistics) | `scripts/table2_verification.py` | `table2_verification.json`, `topology_samples.csv`, `proposition2_samples.csv` | – |
| Fig. 4(a–c) | `scripts/fig4_atlas_profiles.py` | `fig4_atlas_profiles` | `topology_samples.csv`, `synthesis_summary.json` (markers) |
| Fig. 5(c); Sections 3.2, 3.3 and 3.5 (levels, preliminary cylinder, usable band, usable cylinder, Λ = 0.3/0.7) | `scripts/fig5_meridian_map.py` | `fig5c_meridian_map`, `prototype_usable_cylinder.json`, `prototype_meridian_profiles.csv` | – |
| Fig. 6 | `scripts/fig6_lti_sections.py` | `fig6_lti_sections` | – |
| Fig. 7 and Section 3.4 (load-model identification on the three motors, pull-force analysis) | `scripts/fig7_load_model.py` | `fig7_load_model`, `load_model_and_pull_force.json` | `data/motion_study_*.csv`, `data/pull_force_trials.csv` |
| Table 3; Section 3.6 (Δ and Λ sensitivity, payload limit of S2) | `scripts/table3_designs.py` | `table3_designs.csv`, `synthesis_summary.json`, `boundary_*.csv` | `prototype_usable_cylinder.json` |
| Fig. 8 | `scripts/fig8_design_maps.py` | `fig8_design_maps`, `design_maps.json` | `boundary_S1.csv`, `boundary_S2.csv`, `synthesis_summary.json` |
| Fig. 9 | `scripts/fig9_tradeoff.py` | `fig9_tradeoff`, `fig9b_min_rated_torque.json` | `boundary_*.csv` |
| Fig. 10, Table 4 (Section 3.7) | `scripts/fig10_positioning.py` | `fig10_positioning`, `table4_positioning.json` | `data/positioning_tests.csv` |
| Digitization of the CAD torque (Fig. 6 of Ref. [22]) | `tools/digitize_motion_study.py` | `data/motion_study_cad_torque.csv` | images of Fig. 6 |
| Figs. 1–3, 5(a), 5(b) | not generated (photographs, CAD renderings and schematics) | – | – |

## Package `delta_framework`

| Module | Content | Manuscript |
|---|---|---|
| `params.py` | Prototype geometry, task parameters, masses, actuator ratings, LTI threshold, joint range, scenarios S1 and S2 | Table 1, Eq. (12), Section 2.6 |
| `kinematics.py` | Class `Delta`: inverse kinematics (elbow-outward branch), inverse Jacobian, forward kinematics, ITI/OTI/LTI, joint torques of the load model, all vectorized over points | Eqs. (1)–(3), (8)–(10) |
| `workspace.py` | Section levels and topology types; exact inscribed radius r(z) by one-dimensional minimization along the torus generator; ray-casting and Cartesian reference solvers; boundary tracing from active-leg switches; usable sections (LTI and joint range); meridian profiles; maximum-volume cylinder | Eqs. (4)–(7), (9), Propositions 1–2, Sections 2.2–2.3, Appendix A |
| `loads.py` | Identification of the equivalent payload from the CAD motion study, prediction of the off-axis segment, pull-force analysis | Eq. (10), Sections 2.4 and 3.4 |
| `synthesis.py` | Disc check over the symmetry sector, cylinder placement that minimizes max(τH/τrated, τE/(k τpeak)), containment boundary, design maps, minimum rated torque | Eqs. (11)–(13), Sections 2.4–2.5 |
| `positioning.py` | Positioning statistics and rank correlation with the LTI field | Section 3.7 |
| `plotting.py` | Common figure style and colour palette | – |

### Conventions

- Fixed frame: z up, origin at the centroid of the actuated joints, legs at α = −90°, 30°, 150° (leg 1 along
  −y). **The preliminary MATLAB code uses α = 0°, 120°, 240°**: positions in one frame must be rotated by
  −90° about z to be used in the other (workspace sizes are unaffected).
- Joint angle θ measured downward from the horizontal; elbow-outward assembly branch.
- Lengths in m inside the code (mm in tables and figures), masses in kg, torques in N·m, angles in degrees.
- The prototype data are in `params.py`: L1 = 287.78 mm, L2 = 431.67 mm, Rb = 229.4 mm, Rp = 108.2 mm
  (Δ = 121.2 mm), joint range θ ∈ [−39.5°, 90°], m1 = 0.10 kg and m2 = 0.12 kg (scaled with L1 and L2 in the
  synthesis), mp0 = 1.32 kg, τrated = 4.5 N·m, τpeak = 8 N·m, k = 0.85, Λ = 0.5, Freq = 8 N.
- Load cases of Eq. (11): holding (F = 0) over the whole task cylinder, τH ≤ τrated; extraction
  (F = Freq = 8 N) over the bottom 50 mm of the cylinder, τE ≤ k τpeak = 6.8 N·m.
- F = 13 N (`F_CAD`) is used **only** to identify the payload from the CAD motion study, which applied that
  conservative extraction load in the preliminary design; the requirement remains Freq = 8 N.

### Numerical settings

| Computation | Setting |
|---|---|
| Usable cylinder of the prototype (Fig. 5(c)) | height step 2.5 mm; polar grid over the symmetry sector, Δr = 1 mm, 61 angles |
| Synthesis (Table 3, boundary curves) | λ step 0.02; smallest L1 by bracketing and bisection to 0.5 mm; disc checked on a 25 × 9 polar grid of the symmetry sector; height step 2.5 mm |
| Design maps (Fig. 8) | λ step 0.05, L1 step 5 mm |
| Minimum rated torque (Fig. 9(b)) | 13 × 7 sector grid, 5-mm height step, λ step 0.05, D from 400 to 900 mm in 50-mm steps |
| Topology verification (Table 2) | 300 random geometries, λ ∈ [1.1, 3.0], δ ∈ [0.05, 0.95], seed 2026; 720 rays and 160 levels per geometry |
| Radius solvers (Table 2) | 60 sections of the prototype; reference: 1201-ray bisection |
| Proposition 2 | 120 random geometries |

## Validation against the manuscript (run with `--no-joint-range`)

Without the joint range, the code reproduces the values of the manuscript version submitted before the
joint-range update (results in `results/no_joint_range/`). Lengths in mm, torques in N·m.

| Quantity | Manuscript | This code |
|---|---|---|
| Section levels z1, z12, z23, zf of the prototype | −143.9, −403.2, −577.3, −709.2 | −143.9, −403.2, −577.3, −709.2 |
| Preliminary maximum-volume cylinder | 750 × 330.9; −143.9 to −474.8 | 750.9 × 330.1; −143.9 to −474.0 |
| Volume of the preliminary cylinder with LTI < 0.5 | 27.5% | 27.7% |
| Usable disc (LTI ≥ 0.5) wider than 300 mm | −235 to −485; max. 352 near −285 | −232.5 to −487.5; max. 353 at −270 |
| Usable cylinder of the prototype (LTI only), Λ = 0.5 | 626 × 230; −234 to −464; 4.25; 6.38 | 628 × 230; −232.5 to −462.5; 4.25; 6.39 |
| Usable cylinder of the prototype (LTI only), Λ = 0.3 | 739; τH = 4.58 | 740; τH = 4.58 |
| S1 optimum: L1, L2, λ, S; τH; τE | 263.0, 365.5, 1.39, 628.5; 3.98; 5.72 | 261.8, 366.5, 1.40, 628.2; 3.81; 5.67 (note 3) |
| S1, S for Δ = 60, 90, 121.2, 150 | 633.2, 629.3, 628.5, 633.9 | 634.0, 629.2, 628.2, 632.4 |
| S1, S for Λ = 0.4, 0.5, 0.6, 0.7 | 584.5, 628.5, 697.4, 835.8 | 584.4, 628.2, 698.0, 833.3 |
| S2 geometric minimum: L1, L2, λ, S; τH; τE | 326.6, 493.2, 1.51, 819.9; 5.04; 7.51 | 323.0, 497.4, 1.54, 820.4; 4.98; 7.43 |
| S2 optimum: L1, L2, λ, S; τH; τE | 275.8, 604.0, 2.19, 879.8; 4.49; 6.62 | 278.7, 590.9, 2.12, 869.7; 4.50; 6.66 |
| Fig. 9(b) limit diameters (1.32 kg / 0.5 kg, Λ = 0.5; 1.32 kg, Λ = 0.7) | 747; > 900; 530 | 747; > 900; 529 |
| Pull-force analysis (`--test-frame manuscript`): CV of mean force; stall torque at the mean force (CV); rated-torque capacity | 14%; 5.06–5.60 (4.6%); 3.8–8.0 N | 14.4%; 5.06–5.60 (4.6%); 3.79–8.00 N |
| Topology check; max. level errors z12, z23 | 300/300; 4×10⁻⁸ L1, 8×10⁻⁵ L1 | 300/300; 4×10⁻⁷ L1, 8×10⁻⁵ L1 |
| Proposition 2 (top of the max.-volume cylinder at z1) | 112/120; all with λ ≥ 1.22 | 114/120; all with λ ≥ 1.255 (note 2) |
| Load-model identification (Section 3.4): mp,eq (band); RMS at the loop waypoints and peak, model vs CAD, motor 3 | 1.50 kg (1.34–1.67); 0.41; 7.01 vs 7.16 | 1.50 kg (1.33–1.64, 5th–95th percentile); 0.41; 7.00 vs 7.16 |
| Positioning, 27 points with 3-D readings: mean signed; mean absolute; SD (dx, dy, dz) | 3.8, 3.8, 2.4; 4.2, 5.6, 3.2; 4.7, 7.1, 2.6 | 3.78, 3.81, 2.37; 4.22, 5.59, 3.19; 4.69, 7.14, 2.62 |
| Euclidean error: mean; median; RMS; max.; Spearman ρ with radius (24 points at z = −310 mm) | 9.05; 8.06; 10.55; 22.6; 0.48 | 9.05; 8.06; 10.55; 22.6; 0.48 (p = 0.018) |

The S2 optimum lies on a flat part of the containment boundary where the holding torque is at its limit,
so its position (λ = 2.12 vs 2.19) depends on the λ and torque grids; S differs by 1%.

## Results with the joint range θ ∈ [−39.5°, 90°] (current configuration, default run)

These are the results to be reported in the revised manuscript (`results/joint_range/`).

| Design | L1 (mm) | L2 (mm) | λ | S (mm) | Task cylinder D × H; z range (mm) | τH; τE (N·m) | Status |
|---|---|---|---|---|---|---|---|
| Prototype, preliminary cylinder | 287.8 | 431.7 | 1.50 | 719.4 | 750.9 × 330.1; −143.9 to −474.0 | – | 27.7% of the volume with LTI < 0.5, 39.6% outside the joint range (46.5% either); θ from −89.8° to 114.4° |
| Prototype, usable cylinder | 287.8 | 431.7 | 1.50 | 719.4 | 538 × 230; −242.5 to −472.5 | 4.11; 6.17 | feasible, meets S1 |
| Prototype, usable cylinder, original configuration (θ ≥ −3°) | 287.8 | 431.7 | 1.50 | 719.4 | 380 × 230; −357.5 to −587.5 | 3.81; 5.34 | does not meet S1 |
| S1 optimum | 293.3 | 410.6 | 1.40 | 703.8 | 520 × 230; −215.0 to −445.0 | 4.20; 6.33 | feasible, containment binds |
| S1 optimum, Δ = 60 mm | 268.0 | 369.8 | 1.38 | 637.8 | 520 × 230; −200.0 to −430.0 | 3.91; 5.94 | feasible |
| S2 geometric minimum | 338.8 | 535.2 | 1.58 | 874.0 | 741 × 230; −320.0 to −550.0 | 5.24; 7.77 | holding and extraction torque violated |
| S2, best torque ratio (mp0 = 1.32 kg) | 292.3 | 654.6 | 2.24 | 946.9 | 741 × 230; −470.0 to −700.0 | 4.75; 6.98 | infeasible: no S2 design with mp0 = 1.32 kg |
| S2 optimum, mp0 = 1.2 kg | 305.0 | 585.6 | 1.92 | 890.6 | 741 × 230; −392.5 to −622.5 | 4.49; 6.80 | feasible, both torques bind |

Other results of Sections 3.3–3.6 with the joint range:

- The joint range, not the LTI, limits the usable workspace of the prototype: the usable disc exceeds a
  radius of 300 mm only between z = −247.5 and −380 mm, with a maximum of 311 mm at z = −270 mm
  (without the joint range: −232.5 to −487.5 mm, maximum 353 mm). With the joint range, Λ = 0.3 and 0.5 give
  the same usable diameter (538 mm); Λ = 0.7 gives 422 mm (S1 not met).
- S1, effect of Δ (60, 90, 121.2, 150 mm): S = 637.8, 661.6, 703.8, 742.8 mm. Unlike the case without joint
  range (S within 1%), a smaller offset now shortens the robot by up to 9%.
- S1, effect of Λ (0.4, 0.5, 0.6, 0.7): S = 703.3, 703.8, 723.9, 833.3 mm.
- S2 is feasible only for a payload of up to about 1.22 kg.
- Fig. 9(b), largest task diameter that the installed actuators (τrated = 4.5 N·m) allow: 702 mm with
  mp0 = 1.32 kg and Λ = 0.5; 822 mm with 1.0 kg; beyond 900 mm with 0.5 kg; 529 mm with 1.32 kg and Λ = 0.7.

## Data from Ref. [22]

All four data files are filled from the thesis article and its Supplementary Material (Tables S1–S4 and
Fig. 6); see [`data/README.md`](data/README.md). The CAD torque of the three motors was digitized from Fig. 6;
the raw SolidWorks export should replace it if it is still available.

Load model with the three motors (default run): mp,eq = 1.50 kg (mp0 = 1.32 kg); RMS error at the ten loop
waypoints 0.27, 0.36 and 0.41 N·m for motors 1, 2 and 3 (0.35 N·m overall); predicted peak 7.00 N·m against
7.01, 7.31 and 7.16 N·m in the CAD curves. Matching the purely static dwell between waypoints 11 and 12
instead of the whole axis segment gives mp,eq = 1.56 kg.

## Configuration and frame of the experiments

The positioning and pull-force tests of Ref. [22] were made with the **original base orientation**: legs at
0°, 120°, 240° (the convention of the MATLAB and Python code of this repository), with the upward rotation of
the upper arms stopped at about θ = −3° by the motor supports (Section 8.1 of the thesis). The base was later
rotated to the **current orientation** (legs at −90°, 30°, 150°, as in the manuscript), which raised the joint
range to [−39.5°, 90°], measured by the authors.

The scripts therefore rotate the commanded positions by −90° about z into the manuscript frame
(`--test-frame controller`, the default) and use θ ≥ −3° (`params.TESTED_JOINT_RANGE_DEG`) when the tests are
analyzed, and [−39.5°, 90°] (`params.JOINT_RANGE_DEG`) for the assessment of the prototype and the synthesis. A rotation by
a multiple of 120° would only renumber the legs, but the two orientations differ by 90°, so the same
commanded (x, y) gives different joint angles.

The data agree with this configuration:

1. The positioning error grows as the smallest commanded joint angle θmin decreases: Spearman ρ = −0.52
   (p = 0.014) over the 22 lateral points, against ρ = −0.25 (p = 0.25) if the positions are read in the
   manuscript frame. Five of the six largest errors (points 13, 21, 5, 4, 15; 12–23 mm) were commanded with
   θmin ≤ 0°, and their measured positions correspond to θmin between −5.5° and −1.3°: the arms stopped at
   the supports. Fig. 10(a) shows the θmin = −3° contour.
2. The pull-force poses need θmin ≥ −3.7°, at the stop; read in the manuscript frame they would need −10.7°.

Consequences for the manuscript (default run):

- Section 3.4: the stall torques at the mean pull forces are 5.08–5.85 N·m (CV 6.4% instead of 4.6%); the
  rated-torque capacity at the four poses is 4.7–7.1 N (instead of 3.8–8.0 N); a common saturation torque of
  5.4 N·m no longer ranks the poses (it predicts pose A, the strongest, as the weakest).
- Section 3.7: the LTI at the lateral points is 0.72–0.75, so transmission does not explain the errors; the
  largest errors occur where the arms reached the support stop. The Table 4 statistics and the correlation
  with radius do not depend on the frame.
- Section 3.5: the base rotation is itself an application of the joint-range layer. In the original
  configuration (θ ≥ −3°) the prototype can host a usable cylinder of only 380 mm, which does not meet S1;
  in the current configuration it hosts 538 mm, which does.

## Notes and limitations

1. **Solver timings are implementation-dependent.** In this NumPy implementation Eq. (7) costs about
   3 ms per section, but the vectorized 61-ray caster costs about the same (2–4 ms) and 5-mm Cartesian
   sampling about 3.5 ms; only 1-mm Cartesian sampling is much slower (≈140 ms). The timings in the
   manuscript (0.45, 147, 6.4 and 343 ms) came from a different implementation, so the “about 750 times
   faster” statement should be qualified or tied to that implementation. The accuracy ranking does not
   depend on the implementation: Eq. (7) is exact to solver tolerance (0.1 µm), rays have errors of
   0.02 mm and Cartesian sampling of 0.1 mm (1 mm grid) to 1 mm (5 mm grid).
2. **Random samples.** The verification draws (seed 2026) give 183 A / 89 B / 28 C topologies and
   114/120 maximum-volume cylinders with the top at z1, all of them for λ ≥ 1.255. The manuscript reports
   177/93/28 and 112/120 (λ ≥ 1.22) from another draw. Quote the numbers of the deposited run.
3. **Torque sensitivity near the containment boundary.** Optimal designs lie on the containment boundary,
   where the maximum torque occurs at the top rim of the cylinder and changes quickly with the geometry.
   With the S1 geometry of the manuscript (L1 = 263.0, L2 = 365.5 mm) this code gives τH = 3.98 and
   τE = 5.71 N·m, as in Table 3, whereas its own optimum (L1 = 261.75 mm, λ = 1.40, S = 628.2 mm) gives
   3.81 and 5.67 N·m. Torques of boundary designs should therefore be reported with two decimals at most.
4. **Frame of the experiments.** `--test-frame manuscript` reproduces the values of the manuscript version
   that assumed the tests were commanded in the current frame.
5. **Masses.** m1 = 0.10 kg and m2 = 0.12 kg were estimated from the component geometry; mp0 = 1.32 kg is
   identified from the motion study (Section 3.4) and is consistent with the end-effector mass of about
   1.2 kg reported by the authors plus the moving platform. Replace them with weighed values if available.
6. **Joint range.** [−39.5°, 90°] for the current configuration and θ ≥ −3° for the original configuration
   (see above). A torque-limited range, if needed, can be set in `params.JOINT_RANGE_DEG`.
7. **Positioning points 28–30.** Only dz was read at these points (confirmed by the authors), so their dx and dy are
   left empty in `data/positioning_tests.csv` and the 3-D statistics use the other 27 points. Table S4 of
   Ref. [22] lists them as 0.

## Licence and citation

Code: MIT License (`../LICENSE`). Data, results and figures: CC BY 4.0 (`../LICENSE-DATA.md`).
Cite the archived version as indicated in `../CITATION.cff` (Zenodo, https://doi.org/10.5281/zenodo.24971425).
