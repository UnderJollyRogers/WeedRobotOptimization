"""Model parameters (Table 1 of the MMT manuscript) and prototype geometry.

All lengths in metres, masses in kg, torques in N*m, angles in degrees unless stated.
"""

# ---- prototype geometry (Section 2.6) --------------------------------------
PROTOTYPE = dict(L1=0.28778, L2=0.43167, Rb=0.2294, Rp=0.1082)
DELTA_PROTOTYPE = PROTOTYPE['Rb'] - PROTOTYPE['Rp']          # 0.1212 m

# leg angles alpha_i used throughout the manuscript (Fig. 2(c)).
# NOTE: the preliminary MATLAB code (Ref. [22]) uses alpha = 0, 120, 240 deg.
LEG_ANGLES_DEG = (-90.0, 30.0, 150.0)

# ---- configuration of the prototype during the experiments of Ref. [22] ------
# The positioning and pull-force tests were made with the original base orientation: legs at 0, 120,
# 240 deg (the convention of the MATLAB and Python code) and the upward rotation of the upper arms stopped
# at about -3 deg by the motor supports (Ref. [22], Section 8.1). The base was later rotated to the current
# orientation (legs at -90, 30, 150 deg), which raised the range to JOINT_RANGE_DEG below.
# The commanded positions are stored as given in the thesis and rotated into the manuscript frame:
# 'controller': legs at 0, 120, 240 deg, rotation of -90 deg about z (default, confirmed by the authors);
# 'manuscript': legs at -90, 30, 150 deg (no rotation).
TEST_FRAME = 'controller'
TEST_FRAME_ROTATION_DEG = {'controller': -90.0, 'manuscript': 0.0}
TESTED_JOINT_RANGE_DEG = (-3.0, 90.0)

# ---- actuated-joint range (Layer 4 point-wise constraint) -------------------
# theta is measured downward from the horizontal (elbow-outward branch).
# Range of the prototype in its current configuration (rotated base), measured by the authors:
# upper arm from 39.5 deg above the horizontal to vertical. Set to None to reproduce results without joint limits.
JOINT_RANGE_DEG = (-39.5, 90.0)

# ---- task translation (Eq. (12), Table 1) ----------------------------------
ROW_SPACING = 0.300           # s_r
PLANTING_INTERVAL = 0.400     # s_p
POSITIONING_ALLOWANCE = 0.010 # e_p
H_MIN, H_MAX = 0.080, 0.310   # effector height band above the soil
CANOPY_HEIGHT = 0.310         # h_c
BASE_CLEARANCE = 0.120        # c_b

# ---- loads ------------------------------------------------------------------
F_REQ = 8.0                   # required pull force, N
F_CAD = 13.0                  # conservative extraction load of the preliminary CAD motion study, N
G = 9.81
M1_REF = 0.10                 # upper-arm mass of the prototype (scaled with L1)
M2_REF = 0.12                 # rod-pair mass per leg of the prototype (scaled with L2)
MP0 = 1.32                    # payload (platform + gripper + electronics), identified (Section 3.4)

# ---- actuators --------------------------------------------------------------
TAU_RATED = 4.5
TAU_PEAK = 8.0
K_PEAK = 0.85                 # margin on the peak torque

# ---- transmission ------------------------------------------------------------
LAMBDA_LTI = 0.5              # LTI threshold


def task_requirements(n_p=1, n_r=1, s_p=PLANTING_INTERVAL, s_r=ROW_SPACING, e_p=POSITIONING_ALLOWANCE,
                      h_min=H_MIN, h_max=H_MAX, h_c=CANOPY_HEIGHT, c_b=BASE_CLEARANCE):
    """Eq. (12): required task radius, cylinder height and minimum bottom depth."""
    R_req = 0.5 * ((n_p * s_p) ** 2 + (n_r * s_r) ** 2) ** 0.5 + e_p
    H_req = h_max - h_min
    d_min = h_c + c_b - h_min
    return R_req, H_req, d_min


SCENARIOS = {'S1': task_requirements(1, 1), 'S2': task_requirements(1, 2)}
