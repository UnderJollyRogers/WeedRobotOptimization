import numpy as np
from scipy.optimize import minimize

# --- Import your existing functions ---
from inverse_kinematics_opt import InverseKinematic_Opt
from direct_kinematic import DirectKinematic  # your previous file name
from inverse_kinematics import inverse_kinematic


# --- Helper function to compare both methods ---
def test_inverse_methods():
    # Geometric parameters [mm]
    L = np.array([0.2294, 0.1082, 0.287780011578225, 0.431670017367337]) * 1000
    alpha = np.deg2rad([0, 120, 240])

    # Test position for end-effector
    P = np.array([100, 150, -300])  # mm
    theta0 = np.deg2rad([25, 25, 25])  # initial guess for optimization

    print("\n=== Analytical Inverse Kinematics ===")
    theta_analytic, _ = inverse_kinematic(L / 1000, alpha, P / 1000)  # ensure consistent units
    print("θ (rad):", theta_analytic)
    print("θ (deg):", np.degrees(theta_analytic))

    print("\n=== Optimization-Based Inverse Kinematics ===")
    theta_opt = InverseKinematic_Opt(L, alpha, P, theta0)
    print("θ (rad):", theta_opt)
    print("θ (deg):", np.degrees(theta_opt))

    # --- Compare numerical differences
    diff = np.degrees(theta_opt - theta_analytic)
    print("\nAngle differences (deg):", diff)

    # --- Verify reconstruction via Direct Kinematics
    P_reconstructed = DirectKinematic(L, alpha, theta_opt)
    print("\nReconstructed position from DK (mm):", P_reconstructed)
    print("Original position (mm):", P)

    pos_error = np.linalg.norm(P - P_reconstructed)
    print(f"\nReconstruction error norm: {pos_error:.6f} mm")


if __name__ == "__main__":
    test_inverse_methods()
