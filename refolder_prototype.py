import numpy as np
from scipy.spatial.distance import pdist, squareform
from scipy.linalg import eigh

class ProteinStructure:
    """
    A simple class to hold protein coordinates using NumPy.
    """
    def __init__(self, pdb_file: str):
        self.coords = self._load_ca_atoms(pdb_file)
        self.num_atoms = len(self.coords)

    def _load_ca_atoms(self, pdb_file: str) -> np.ndarray:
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
            # For demonstration purposes, if file doesn't exist, return empty or random
            return np.array([])
        return np.array(coords)

class ANM:
    """
    Anisotropic Network Model (ANM) implementation.
    """
    def __init__(self, cutoff: float = 15.0, gamma: float = 1.0):
        self.cutoff = cutoff
        self.gamma = gamma

    def build_hessian(self, coords: np.ndarray) -> np.ndarray:
        """
        Builds the ANM Hessian matrix using a FULLY VECTORIZED approach.
        This is SOTA performance for Python/NumPy.
        """
        n = coords.shape[0]

        # 1. Compute pairwise differences (N, N, 3)
        # diffs[i, j] = coords[i] - coords[j]
        diffs = coords[:, np.newaxis, :] - coords[np.newaxis, :, :]

        # 2. Compute squared distances (N, N)
        dist_sq = np.sum(diffs**2, axis=-1)
        dist = np.sqrt(dist_sq)

        # 3. Create a mask for atoms within the cutoff (excluding self-interactions)
        # We use a small epsilon to avoid division by zero on the diagonal
        mask = (dist < self.cutoff) & (dist > 1e-6)

        # 4. Compute the 3x3 outer products for all pairs (N, N, 3, 3)
        # outer_prods[i, j] = diffs[i, j] \otimes diffs[i, j]
        outer_prods = diffs[:, :, :, np.newaxis] * diffs[:, :, np.newaxis, :]

        # 5. Compute the sub-hessians (N, N, 3, 3)
        # (gamma / d^2) * outer_product
        # We use np.where to handle the mask and avoid division by zero
        inv_dist_sq = np.zeros_like(dist_sq)
        inv_dist_sq[mask] = self.gamma / dist_sq[mask]

        sub_hessians = inv_dist_sq[:, :, np.newaxis, np.newaxis] * outer_prods

        # 6. Assemble the full Hessian (3N, 3N)
        hessian = np.zeros((3 * n, 3 * n))

        # Off-diagonal blocks: -sub_hessians
        # We can use block assignment if we reshape correctly
        for i in range(3):
            for j in range(3):
                # This fills the (i, j) components of all NxN blocks
                hessian[i::3, j::3] = -sub_hessians[:, :, i, j]

        # Diagonal blocks: sum of the sub_hessians for each atom
        diag_blocks = np.sum(sub_hessians, axis=1) # (N, 3, 3)
        for i in range(3):
            for j in range(3):
                # Add the diagonal blocks back to the main diagonal
                idx = np.arange(n)
                hessian[3*idx + i, 3*idx + j] += diag_blocks[:, i, j]

        return hessian

    def calculate_modes(self, hessian: np.ndarray, n_modes: int = 10):
        """
        Calculates the normal modes (eigenvectors/eigenvalues).
        """
        # Skip the first 6 modes (rotational and translational)
        evals, evecs = eigh(hessian)
        return evals[6:6+n_modes], evecs[:, 6:6+n_modes]
