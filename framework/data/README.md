# Experimental and simulation data (Ref. [22])

Source: I. P. Sampayo Gómez, M.Sc. thesis (article format, `WSPOD___MS_PAPER_TESIS_CORRECTIONS_4.pdf`) and its
Supplementary Material (`WSPOD___MS_PAPER_TESIS_CORRECTIONS_5.pdf`).

| File | Content | Source |
|---|---|---|
| `motion_study_waypoints.csv` | The 21 waypoints of the SolidWorks motion study: time (s), segment and joint angles θ1–θ3 (deg, measured downward from the horizontal). Segments: `loop` = waypoints 1–10 (three base positions and their ±120° rotations), `axis` = 11–20 (vertical axis, used to identify the payload), `return` = 21 (fast 350-mm move back down the axis, excluded from identification and prediction). | Table S1 |
| `motion_study_cad_torque.csv` | CAD torque of Motors 1–3 versus time, constant vertical 13-N load at the gripper, digitized from Fig. 6 of the thesis article with `tools/digitize_motion_study.py` (5-ms grid; resolution ≈ 0.01 N·m). Motor *i* drives joint *i* of Table S1 (each motor's torque vanishes when its own θi ≈ 75°). | Fig. 6 |
| `positioning_tests.csv` | The 30 commanded positions (mm) and the measured deviations dx, dy, dz (measured − commanded, mm). Points 1–23: lateral grid at z = −310 mm; 24–30: vertical axis. dx and dy of points 28–30 are left empty: according to the authors, only dz was read at these points (Table S4 lists them as 0). | Tables S2, S4 |
| `pull_force_trials.csv` | Peak pull force of each repetition at poses A–D (commanded positions in mm). | Table S3 |

## Frame of the commanded positions

The positions are stored exactly as commanded. The tests were made with the original base orientation of
the prototype (legs at 0°, 120°, 240°, upper arms stopped at about θ = −3° by the motor supports); the base
was later rotated to the current orientation (legs at −90°, 30°, 150°). The scripts rotate the commanded
positions by −90° about z into the manuscript frame (`--test-frame controller`, default);
`--test-frame manuscript` applies no rotation.
