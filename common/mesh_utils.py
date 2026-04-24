from __future__ import annotations

from typing import Callable

import numpy as np


CellFilter2D = Callable[[float, float], bool]


def _compress_mesh(nodes: np.ndarray, elements: list[tuple[int, ...]]) -> tuple[np.ndarray, np.ndarray]:
    """Remove unused nodes and renumber element connectivity."""
    used = np.zeros(len(nodes), dtype=bool)
    for conn in elements:
        used[list(conn)] = True

    new_indices = -np.ones(len(nodes), dtype=int)
    kept = np.where(used)[0]
    new_indices[kept] = np.arange(len(kept))
    new_nodes = nodes[kept]
    new_elements = np.array(
        [[new_indices[node_id] for node_id in conn] for conn in elements],
        dtype=int,
    )
    return new_nodes, new_elements


def generate_rectangular_tri_mesh(
    width: float,
    height: float,
    nx: int,
    ny: int,
    origin: tuple[float, float] = (0.0, 0.0),
    cell_filter: CellFilter2D | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Generate a structured triangular mesh by splitting each quad into two CST triangles."""
    x0, y0 = origin
    xs = np.linspace(x0, x0 + width, nx + 1)
    ys = np.linspace(y0, y0 + height, ny + 1)
    xx, yy = np.meshgrid(xs, ys, indexing="xy")
    nodes = np.column_stack([xx.ravel(), yy.ravel()])

    def node_id(i: int, j: int) -> int:
        return j * (nx + 1) + i

    elements: list[tuple[int, int, int]] = []
    for j in range(ny):
        for i in range(nx):
            x_centroid = x0 + (i + 0.5) * width / nx
            y_centroid = y0 + (j + 0.5) * height / ny
            if cell_filter is not None and not cell_filter(x_centroid, y_centroid):
                continue

            n1 = node_id(i, j)
            n2 = node_id(i + 1, j)
            n3 = node_id(i, j + 1)
            n4 = node_id(i + 1, j + 1)

            elements.append((n1, n2, n4))
            elements.append((n1, n4, n3))

    return _compress_mesh(nodes, elements)


def generate_block_tet_mesh(
    length: float,
    width: float,
    height: float,
    nx: int,
    ny: int,
    nz: int,
    origin: tuple[float, float, float] = (0.0, 0.0, 0.0),
) -> tuple[np.ndarray, np.ndarray]:
    """Generate a structured tetrahedral mesh by splitting each brick into six tetrahedra."""
    x0, y0, z0 = origin
    xs = np.linspace(x0, x0 + length, nx + 1)
    ys = np.linspace(y0, y0 + width, ny + 1)
    zs = np.linspace(z0, z0 + height, nz + 1)
    nodes = np.array([[x, y, z] for z in zs for y in ys for x in xs], dtype=float)

    def node_id(i: int, j: int, k: int) -> int:
        return k * (nx + 1) * (ny + 1) + j * (nx + 1) + i

    def signed_volume(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
        return np.linalg.det(np.column_stack([b - a, c - a, d - a])) / 6.0

    elements: list[tuple[int, int, int, int]] = []
    tet_template = [
        (0, 1, 2, 6),
        (0, 2, 3, 6),
        (0, 3, 7, 6),
        (0, 7, 4, 6),
        (0, 4, 5, 6),
        (0, 5, 1, 6),
    ]

    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                brick = [
                    node_id(i, j, k),
                    node_id(i + 1, j, k),
                    node_id(i + 1, j + 1, k),
                    node_id(i, j + 1, k),
                    node_id(i, j, k + 1),
                    node_id(i + 1, j, k + 1),
                    node_id(i + 1, j + 1, k + 1),
                    node_id(i, j + 1, k + 1),
                ]
                for local in tet_template:
                    tet = [brick[index] for index in local]
                    tet_coords = nodes[tet]
                    if signed_volume(tet_coords[0], tet_coords[1], tet_coords[2], tet_coords[3]) < 0.0:
                        tet[2], tet[3] = tet[3], tet[2]
                    elements.append(tuple(tet))

    return nodes, np.array(elements, dtype=int)
