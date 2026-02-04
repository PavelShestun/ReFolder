import numpy as np

def nerf_reconstruction(bond_lengths, bond_angles, dihedrals, start_coords=None):
    """
    Implementation of the Natural Extension Reference Frame (NeRF) algorithm.
    Converts internal coordinates (bond lengths, angles, dihedrals) to 3D.

    This is much faster and more numerically stable than matrix-chain multiplication.
    """
    n = len(bond_lengths) + 3
    coords = np.zeros((n, 3))

    # 1. Initialize first three atoms if not provided
    if start_coords is None:
        coords[0] = [0, 0, 0]
        coords[1] = [bond_lengths[0], 0, 0]
        # Atom 2 is in the XY plane
        cos_theta = np.cos(bond_angles[0])
        sin_theta = np.sin(bond_angles[0])
        coords[2] = coords[1] + bond_lengths[1] * np.array([-cos_theta, sin_theta, 0])
    else:
        coords[:3] = start_coords

    # 2. Iterate and place subsequent atoms
    # bond_lengths[i], bond_angles[i], dihedrals[i] correspond to atom i+3
    for i in range(len(bond_lengths) - 2):
        a, b, c = coords[i], coords[i+1], coords[i+2]

        # Bond length to next atom
        r = bond_lengths[i+2]
        # Bond angle (theta)
        theta = bond_angles[i+1]
        # Torsion angle (phi)
        phi = dihedrals[i]

        # Calculate unit vectors
        bc = (c - b) / np.linalg.norm(c - b)
        ab = (b - a) / np.linalg.norm(b - a)

        # Normal to the plane
        n_vec = np.cross(ab, bc)
        n_vec /= np.linalg.norm(n_vec)

        # Vector in the plane
        m_vec = np.cross(n_vec, bc)

        # Position in local frame
        d_local = r * np.array([
            -np.cos(theta),
            np.sin(theta) * np.cos(phi),
            np.sin(theta) * np.sin(phi)
        ])

        # Transformation matrix [bc, m_vec, n_vec]
        M = np.stack([bc, m_vec, n_vec]).T

        # Place atom D
        coords[i+3] = c + M @ d_local

    return coords

def calculate_dihedral(p0, p1, p2, p3):
    """
    Calculates the dihedral angle between four atoms.
    """
    b0 = -1.0 * (p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2

    # Normalize b1
    b1 /= np.linalg.norm(b1)

    # v = vector component of b0 perpendicular to b1
    v = b0 - np.dot(b0, b1) * b1
    # w = vector component of b2 perpendicular to b1
    w = b2 - np.dot(b2, b1) * b1

    # x = v.w, y = (b1 x v).w
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)

    return np.arctan2(y, x)
