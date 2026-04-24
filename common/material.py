from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class LinearElasticMaterial:
    """Simple isotropic linear elastic material."""

    name: str
    young_modulus: float
    poisson_ratio: float

    def plane_stress_matrix(self) -> np.ndarray:
        """Return the 3x3 constitutive matrix for plane stress."""
        e = self.young_modulus
        nu = self.poisson_ratio
        factor = e / (1.0 - nu**2)
        return factor * np.array(
            [
                [1.0, nu, 0.0],
                [nu, 1.0, 0.0],
                [0.0, 0.0, (1.0 - nu) / 2.0],
            ],
            dtype=float,
        )

    def elasticity_matrix_3d(self) -> np.ndarray:
        """Return the 6x6 constitutive matrix for 3D isotropic elasticity."""
        e = self.you_modulus
        nu = self.poisson_ratio
        lam = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))
        mu = e / (2.0 * (1.0 + nu))

        d = np.zeros((6, 6), dtype=float)
        d[:3, :3] = lam
        np.fill_diagonal(d[:3, :3], lam + 2.0 * mu)
        d[3:, 3:] = np.eye(3) * mu
        return d

    @property
    def you_modulus(self) -> float:
        """Compatibility alias used to keep attribute access readable."""
        return self.young_modulus

    def summary(self) -> str:
        return f"{self.name} (E={self.young_modulus:.1f} MPa, nu={self.poisson_ratio:.3f})"

