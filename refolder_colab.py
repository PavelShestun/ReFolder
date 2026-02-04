import numpy as np
from scipy.linalg import eigh
import matplotlib.pyplot as plt

# =============================================================================
# 1. CORE DATA STRUCTURES
# =============================================================================

class ProteinStructure:
    """
    A simple class to hold protein coordinates using NumPy.
    Supports loading from PDB and basic manipulations.
    """
    def __init__(self, coords: np.ndarray = None):
        self.coords = coords if coords is not None else np.array([])
        self.num_atoms = len(self.coords)

    @classmethod
    def from_pdb(cls, pdb_file: str):
        """
        Parses a PDB file and extracts C-alpha coordinates.
        """
        coords = []
        try:
            with open(pdb_file, 'r') as f:
                for line in f:
                    if line.startswith("ATOM") and line[12:16].strip() == "CA":
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        coords.append([x, y, z])
        except FileNotFoundError:
            print(f"Warning: {pdb_file} not found.")
            return cls()
        return cls(np.array(coords))

    def get_internal_coordinates(self):
        """
        Converts Cartesian coordinates to internal coordinates (bond, angle, dihedral).
        """
        if self.num_atoms < 4:
            return None, None, None

        bond_lengths = []
        bond_angles = []
        dihedrals = []

        for i in range(self.num_atoms - 1):
            bond_lengths.append(np.linalg.norm(self.coords[i+1] - self.coords[i]))

        for i in range(self.num_atoms - 2):
            v1 = self.coords[i] - self.coords[i+1]
            v2 = self.coords[i+2] - self.coords[i+1]
            angle = np.arccos(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
            bond_angles.append(angle)

        for i in range(self.num_atoms - 3):
            phi = calculate_dihedral(self.coords[i], self.coords[i+1], self.coords[i+2], self.coords[i+3])
            dihedrals.append(phi)

        return np.array(bond_lengths), np.array(bond_angles), np.array(dihedrals)

# =============================================================================
# 2. SOTA ALGORITHMS: ANM (ANISOTROPIC NETWORK MODEL)
# =============================================================================

class ANM:
    """
    State-of-the-Art Anisotropic Network Model (ANM) implementation.
    Uses fully vectorized NumPy operations for maximum performance.
    """
    def __init__(self, cutoff: float = 15.0, gamma: float = 1.0):
        self.cutoff = cutoff
        self.gamma = gamma

    def build_hessian(self, coords: np.ndarray) -> np.ndarray:
        """
        Builds the ANM Hessian matrix (3N x 3N).
        Vectorized implementation is ~10-100x faster than loops in Python.
        """
        n = coords.shape[0]
        diffs = coords[:, np.newaxis, :] - coords[np.newaxis, :, :]
        dist_sq = np.sum(diffs**2, axis=-1)
        dist = np.sqrt(dist_sq)

        mask = (dist < self.cutoff) & (dist > 1e-6)
        outer_prods = diffs[:, :, :, np.newaxis] * diffs[:, :, np.newaxis, :]

        inv_dist_sq = np.zeros_like(dist_sq)
        inv_dist_sq[mask] = self.gamma / dist_sq[mask]

        sub_hessians = inv_dist_sq[:, :, np.newaxis, np.newaxis] * outer_prods

        hessian = np.zeros((3 * n, 3 * n))
        for i in range(3):
            for j in range(3):
                hessian[i::3, j::3] = -sub_hessians[:, :, i, j]

        diag_blocks = np.sum(sub_hessians, axis=1)
        for i in range(3):
            for j in range(3):
                idx = np.arange(n)
                hessian[3*idx + i, 3*idx + j] += diag_blocks[:, i, j]

        return hessian

    def calculate_modes(self, hessian: np.ndarray, n_modes: int = 10):
        """
        Calculates the normal modes (eigenvectors/eigenvalues).
        Excludes the first 6 trivial modes (rotation/translation).
        """
        evals, evecs = eigh(hessian)
        return evals[6:6+n_modes], evecs[:, 6:6+n_modes]

# =============================================================================
# 3. SOTA ALGORITHMS: NeRF KINEMATICS
# =============================================================================

def nerf_reconstruction(bond_lengths, bond_angles, dihedrals, start_coords=None):
    """
    Natural Extension Reference Frame (NeRF) algorithm.
    Efficiently reconstructs Cartesian coordinates from internal coordinates.
    """
    n = len(bond_lengths) + 1
    coords = np.zeros((n, 3))

    if start_coords is None:
        coords[0] = [0, 0, 0]
        coords[1] = [bond_lengths[0], 0, 0]
        cos_theta = np.cos(bond_angles[0])
        sin_theta = np.sin(bond_angles[0])
        coords[2] = coords[1] + bond_lengths[1] * np.array([-cos_theta, sin_theta, 0])
    else:
        coords[:3] = start_coords

    for i in range(n - 3):
        a, b, c = coords[i], coords[i+1], coords[i+2]
        r, theta, phi = bond_lengths[i+2], bond_angles[i+1], dihedrals[i]

        bc = (c - b) / np.linalg.norm(c - b)
        ab = (b - a) / np.linalg.norm(b - a)

        n_vec = np.cross(ab, bc)
        norm_n = np.linalg.norm(n_vec)
        if norm_n < 1e-9:
            n_vec = np.array([0, 0, 1.0])
        else:
            n_vec /= norm_n

        m_vec = np.cross(n_vec, bc)
        d_local = r * np.array([-np.cos(theta), np.sin(theta)*np.cos(phi), np.sin(theta)*np.sin(phi)])

        M = np.stack([bc, m_vec, n_vec]).T
        coords[i+3] = c + M @ d_local

    return coords

def calculate_dihedral(p0, p1, p2, p3):
    """
    Calculates the dihedral angle between four atoms using vector cross products.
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

# =============================================================================
# 4. DEMONSTRATION / TEST SUITE
# =============================================================================

def generate_random_protein(n_atoms=20):
    """
    Generates a mock protein backbone for testing.
    """
    bond_lengths = np.full(n_atoms - 1, 3.8) # Standard CA-CA distance
    bond_angles = np.full(n_atoms - 2, np.radians(110))
    dihedrals = np.random.uniform(-np.pi, np.pi, n_atoms - 3)
    coords = nerf_reconstruction(bond_lengths, bond_angles, dihedrals)
    return ProteinStructure(coords)

def main():
    print("--- ReFolder SOTA Python Prototype ---")

    # 1. Create a mock protein
    protein = generate_random_protein(30)
    print(f"Generated a mock protein with {protein.num_atoms} C-alpha atoms.")

    # 2. Build Hessian and Calculate Modes
    anm = ANM(cutoff=15.0)
    print("Building ANM Hessian (Vectorized)...")
    hessian = anm.build_hessian(protein.coords)

    print("Calculating Normal Modes...")
    evals, evecs = anm.calculate_modes(hessian, n_modes=3)
    print(f"Lowest non-trivial eigenvalues: {evals}")

    # 3. Kinematics Demo
    print("Extracting Internal Coordinates...")
    b, a, d = protein.get_internal_coordinates()
    print(f"Successfully extracted {len(d)} dihedrals.")

    print("Reconstructing from Internal Coordinates...")
    reconstructed_coords = nerf_reconstruction(b, a, d)
    error = np.linalg.norm(reconstructed_coords - protein.coords)
    print(f"Reconstruction Mean Square Error: {error:.2e}")

    # 4. Visualization (Plotting simple backbone)
    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_subplot(111, projection='3d')
    ax.plot(protein.coords[:,0], protein.coords[:,1], protein.coords[:,2], '-o', label='Original')
    ax.set_title("Mock Protein Backbone")
    plt.legend()
    print("Plotting complete. In Colab, the graph will appear below.")
    plt.show()

if __name__ == "__main__":
    main()
