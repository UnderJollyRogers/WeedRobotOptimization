import numpy as np

def rotZ(angle_deg):
    """Rotation matrix about Z-axis (angle in degrees)."""
    a = np.deg2rad(angle_deg)
    return np.array([
        [np.cos(a), -np.sin(a), 0],
        [np.sin(a),  np.cos(a), 0],
        [0, 0, 1]
    ])

def rotY(angle_deg):
    """Rotation matrix about Y-axis (angle in degrees)."""
    a = np.deg2rad(angle_deg)
    return np.array([
        [np.cos(a), 0, np.sin(a)],
        [0, 1, 0],
        [-np.sin(a), 0, np.cos(a)]
    ])

def inverse_kinematic(L, alpha, P):
    """
    Compute the actuator angles and unit vectors for the Delta robot.
    
    Parameters:
        L : list or np.ndarray (4,)
            [Rb, Rp, L1, L2]
        alpha : list or np.ndarray (3,)
            Angles of each leg (rad)
        P : list or np.ndarray (3,)
            End-effector position (x, y, z) [mm]
    
    Returns:
        theta : np.ndarray (3,)
            Actuator joint angles [rad]
        Si : np.ndarray (3,3)
            Unit vectors of lower arms (each column corresponds to a leg)
    """
    L = np.array(L).reshape(4,)
    P = np.array(P).reshape(3,)
    alp_deg = np.rad2deg(np.array(alpha).reshape(3,))

    Rb, Rp, L1, L2 = L
    theta = np.zeros(3)
    Si = np.zeros((3, 3))
    
    for ii in range(3):
        # Rotate coordinates to leg frame
        Rz = rotZ(alp_deg[ii])
        Pi = Rz.T @ P

        # Quadratic coefficients for tan(theta/2)
        A = (Pi[0] - Rb + Rp)**2 + 2*L1*(Pi[0] - Rb + Rp) + L1**2 - L2**2 + Pi[1]**2 + Pi[2]**2
        B = 4 * L1 * Pi[2]
        C = (Pi[0] - Rb + Rp)**2 - 2*L1*(Pi[0] - Rb + Rp) + L1**2 - L2**2 + Pi[1]**2 + Pi[2]**2
        coefs = [A, B, C]

        # Solve quadratic
        roots_u = np.roots(coefs)
        u = roots_u[1] if len(roots_u) > 1 else roots_u[0]
        theta[ii] = 2 * np.arctan(u)

        if np.isreal(u):
            # Compute unit vector of lower arm
            Ry = rotY(np.rad2deg(theta[ii]))
            OA = L1 * (Rz @ Ry @ np.array([1, 0, 0])) + Rb * (Rz @ np.array([1, 0, 0]))
            PC = P + Rp * (Rz @ np.array([1, 0, 0]))
            AC = PC - OA
            Si[:, ii] = AC / np.linalg.norm(AC)
    
    return theta, Si


if __name__ == "__main__":
    # Example test
    L = [0.2294, 0.1082, 0.2878, 0.4317]      # [Rb, Rp, L1, L2]
    alpha = np.deg2rad([0, 120, 240])          # radians
    P = [0.0, 0.0, -0.3]                       # end-effector position (m or mm consistent with L)
    
    theta, Si = inverse_kinematic(L, alpha, P)
    
    print("=== Inverse Kinematics Results ===")
    print("Joint Angles (rad):")
    print(theta)
    print("\nUnit Vectors (Si):")
    print(Si)
