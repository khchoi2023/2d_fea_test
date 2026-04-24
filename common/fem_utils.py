from __future__ import annotations

from typing import Iterable

import numpy as np

from .material import LinearElasticMaterial


def von_mises_2d(stress: np.ndarray) -> np.ndarray:
    sigma_x = stress[:, 0]
    sigma_y = stress[:, 1]
    tau_xy = stress[:, 2]
    return np.sqrt(sigma_x**2 - sigma_x * sigma_y + sigma_y**2 + 3.0 * tau_xy**2)


def von_mises_3d(stress: np.ndarray) -> np.ndarray:
    sigma_x = stress[:, 0]
    sigma_y = stress[:, 1]
    sigma_z = stress[:, 2]
    tau_xy = stress[:, 3]
    tau_yz = stress[:, 4]
    tau_zx = stress[:, 5]
    return np.sqrt(
        0.5 * ((sigma_x - sigma_y) ** 2 + (sigma_y - sigma_z) ** 2 + (sigma_z - sigma_x) ** 2)
        + 3.0 * (tau_xy**2 + tau_yz**2 + tau_zx**2)
    )


def triangle_area(coords: np.ndarray) -> float:
    x1, y1 = coords[0]
    x2, y2 = coords[1]
    x3, y3 = coords[2]
    return 0.5 * ((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1))


def cst_b_matrix(coords: np.ndarray) -> tuple[np.ndarray, float]:
    area = triangle_area(coords)
    if abs(area) < 1e-12:
        raise ValueError("Degenerate 2D triangle element detected.")

    x1, y1 = coords[0]
    x2, y2 = coords[1]
    x3, y3 = coords[2]
    b = np.array([y2 - y3, y3 - y1, y1 - y2], dtype=float)
    c = np.array([x3 - x2, x1 - x3, x2 - x1], dtype=float)

    b_matrix = np.array(
        [
            [b[0], 0.0, b[1], 0.0, b[2], 0.0],
            [0.0, c[0], 0.0, c[1], 0.0, c[2]],
            [c[0], b[0], c[1], b[1], c[2], b[2]],
        ],
        dtype=float,
    ) / (2.0 * area)

    return b_matrix, abs(area)


def tetra_b_matrix(coords: np.ndarray) -> tuple[np.ndarray, float]:
    """Return the constant B matrix and positive volume of a 4-node tetrahedron."""
    c = np.ones((4, 4), dtype=float)
    c[:, 1:] = coords
    det_c = np.linalg.det(c)
    volume = abs(det_c) / 6.0
    if volume < 1e-12:
        raise ValueError("Degenerate 3D tetrahedral element detected.")

    inv_c = np.linalg.inv(c)
    grads = inv_c[1:, :]

    b_matrix = np.zeros((6, 12), dtype=float)
    for node in range(4):
        dnx, dny, dnz = grads[:, node]
        col = 3 * node
        b_matrix[:, col : col + 3] = np.array(
            [
                [dnx, 0.0, 0.0],
                [0.0, dny, 0.0],
                [0.0, 0.0, dnz],
                [dny, dnx, 0.0],
                [0.0, dnz, dny],
                [dnz, 0.0, dnx],
            ],
            dtype=float,
        )

    return b_matrix, volume


def assemble_2d_system(
    nodes: np.ndarray,
    elements: np.ndarray,
    material: LinearElasticMaterial,
    thickness: float,
) -> np.ndarray:
    ndof = len(nodes) * 2
    stiffness = np.zeros((ndof, ndof), dtype=float)
    d_matrix = material.plane_stress_matrix()

    for element in elements:
        coords = nodes[element]
        b_matrix, area = cst_b_matrix(coords)
        ke = thickness * area * (b_matrix.T @ d_matrix @ b_matrix)
        dofs = element_dofs(element, 2)
        stiffness[np.ix_(dofs, dofs)] += ke

    return stiffness


def assemble_3d_system(
    nodes: np.ndarray,
    elements: np.ndarray,
    material: LinearElasticMaterial,
) -> np.ndarray:
    ndof = len(nodes) * 3
    stiffness = np.zeros((ndof, ndof), dtype=float)
    d_matrix = material.elasticity_matrix_3d()

    for element in elements:
        coords = nodes[element]
        b_matrix, volume = tetra_b_matrix(coords)
        ke = volume * (b_matrix.T @ d_matrix @ b_matrix)
        dofs = element_dofs(element, 3)
        stiffness[np.ix_(dofs, dofs)] += ke

    return stiffness


def element_dofs(element: Iterable[int], ndpn: int) -> list[int]:
    dofs: list[int] = []
    for node_id in element:
        for comp in range(ndpn):
            dofs.append(node_id * ndpn + comp)
    return dofs


def solve_linear_system(
    stiffness: np.ndarray,
    force: np.ndarray,
    fixed_dofs: Iterable[int],
    fixed_values: Iterable[float] | None = None,
) -> np.ndarray:
    fixed_dofs = np.array(sorted(set(int(dof) for dof in fixed_dofs)), dtype=int)
    if len(fixed_dofs) == 0:
        raise ValueError("At least one constrained DOF is required to avoid rigid body motion.")

    all_dofs = np.arange(len(force), dtype=int)
    free_dofs = np.setdiff1d(all_dofs, fixed_dofs)
    if fixed_values is None:
        fixed_values_array = np.zeros(len(fixed_dofs), dtype=float)
    else:
        fixed_values_array = np.asarray(list(fixed_values), dtype=float)

    rhs = force[free_dofs] - stiffness[np.ix_(free_dofs, fixed_dofs)] @ fixed_values_array
    reduced = stiffness[np.ix_(free_dofs, free_dofs)]

    try:
        reduced_cond = np.linalg.cond(reduced)
    except np.linalg.LinAlgError as exc:
        raise np.linalg.LinAlgError("Failed to estimate the reduced stiffness matrix condition number.") from exc

    if not np.isfinite(reduced_cond) or reduced_cond > 1.0e16:
        raise np.linalg.LinAlgError(
            f"Reduced stiffness matrix is ill-conditioned or singular (cond={reduced_cond:.3e})."
        )

    displacement = np.zeros(len(force), dtype=float)
    displacement[fixed_dofs] = fixed_values_array
    displacement[free_dofs] = np.linalg.solve(reduced, rhs)
    return displacement


def compute_2d_element_stress(
    nodes: np.ndarray,
    elements: np.ndarray,
    displacement: np.ndarray,
    material: LinearElasticMaterial,
) -> tuple[np.ndarray, np.ndarray]:
    d_matrix = material.plane_stress_matrix()
    stresses = []
    centroids = []
    for element in elements:
        coords = nodes[element]
        b_matrix, _ = cst_b_matrix(coords)
        u_element = displacement[element_dofs(element, 2)]
        stress = d_matrix @ (b_matrix @ u_element)
        stresses.append(stress)
        centroids.append(coords.mean(axis=0))

    stress_array = np.asarray(stresses, dtype=float)
    return stress_array, np.asarray(centroids, dtype=float)


def compute_3d_element_stress(
    nodes: np.ndarray,
    elements: np.ndarray,
    displacement: np.ndarray,
    material: LinearElasticMaterial,
) -> tuple[np.ndarray, np.ndarray]:
    d_matrix = material.elasticity_matrix_3d()
    stresses = []
    centroids = []
    for element in elements:
        coords = nodes[element]
        b_matrix, _ = tetra_b_matrix(coords)
        u_element = displacement[element_dofs(element, 3)]
        stress = d_matrix @ (b_matrix @ u_element)
        stresses.append(stress)
        centroids.append(coords.mean(axis=0))

    stress_array = np.asarray(stresses, dtype=float)
    return stress_array, np.asarray(centroids, dtype=float)


def nodal_average_from_element_values(
    elements: np.ndarray,
    num_nodes: int,
    element_values: np.ndarray,
) -> np.ndarray:
    nodal_values = np.zeros(num_nodes, dtype=float)
    counts = np.zeros(num_nodes, dtype=float)
    for element, value in zip(elements, element_values):
        for node_id in element:
            nodal_values[node_id] += value
            counts[node_id] += 1.0
    counts[counts == 0.0] = 1.0
    return nodal_values / counts


def apply_uniform_edge_traction(
    force: np.ndarray,
    nodes: np.ndarray,
    edge_node_ids: np.ndarray,
    traction: np.ndarray,
    thickness: float,
) -> None:
    """Apply a constant traction over a polyline boundary."""
    sorted_nodes = np.asarray(edge_node_ids, dtype=int)
    coords = nodes[sorted_nodes]

    if len(sorted_nodes) < 2:
        raise ValueError("At least two nodes are required to apply an edge traction.")

    line_length = np.linalg.norm(coords[-1] - coords[0])
    sort_axis = np.argmax(np.ptp(coords, axis=0))
    order = np.argsort(coords[:, sort_axis])
    sorted_nodes = sorted_nodes[order]

    for n1, n2 in zip(sorted_nodes[:-1], sorted_nodes[1:]):
        segment = nodes[n2] - nodes[n1]
        length = np.linalg.norm(segment)
        nodal = traction * thickness * length / 2.0
        force[2 * n1 : 2 * n1 + 2] += nodal
        force[2 * n2 : 2 * n2 + 2] += nodal


def apply_uniform_face_load_z(
    force: np.ndarray,
    nodes: np.ndarray,
    face_node_ids: np.ndarray,
    total_force_z: float,
) -> None:
    """Distribute a total load equally to all nodes on a face in the global z direction."""
    face_node_ids = np.asarray(face_node_ids, dtype=int)
    if len(face_node_ids) == 0:
        raise ValueError("No nodes were supplied for the loaded face.")

    nodal_force = total_force_z / len(face_node_ids)
    for node_id in face_node_ids:
        force[3 * node_id + 2] += nodal_force

