import numpy as np

def nerf_reconstruction(bond_lengths, bond_angles, dihedrals, start_coords=None):
    """
    Implementation of the Natural Extension Reference Frame (NeRF) algorithm.
    Converts internal coordinates (bond lengths, angles, dihedrals) to 3D.

    This is much faster and more numerically stable than matrix-chain multiplication.

    Args:
        bond_lengths: array of length N-1
        bond_angles: array of length N-2
        dihedrals: array of length N-3
    """
    n = len(bond_lengths) + 1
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
    # bond_lengths[i+2], bond_angles[i+1], dihedrals[i] correspond to atom i+3
    for i in range(n - 3):
        a, b, c = coords[i], coords[i+1], coords[i+2]

        r = bond_lengths[i+2]
        theta = bond_angles[i+1]
        phi = dihedrals[i]

        bc = (c - b) / np.linalg.norm(c - b)
        ab = (b - a) / np.linalg.norm(b - a)

        # Normal to the plane
        n_vec = np.cross(ab, bc)
        norm_n = np.linalg.norm(n_vec)
        if norm_n < 1e-9:
            # Handle collinear atoms
            n_vec = np.array([0, 0, 1.0])
        else:
            n_vec /= norm_n

        # Vector in the plane
        m_vec = np.cross(n_vec, bc)

        # Position in local frame
        d_local = r * np.array([
            -np.cos(theta),
            np.sin(theta) * np.cos(phi),
            np.sin(theta) * np.sin(phi)
        ])

        M = np.stack([bc, m_vec, n_vec]).T
        coords[i+3] = c + M @ d_local

    return coords

def calculate_dihedral(p0, p1, p2, p3):
    """
    Calculates the dihedral angle between four atoms.
    """
    b0 = -1.0 * (p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1 /= np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return np.arctan2(y, x)
