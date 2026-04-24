from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.fem_utils import (
    apply_uniform_edge_traction,
    assemble_2d_system,
    compute_2d_element_stress,
    nodal_average_from_element_values,
    solve_linear_system,
    von_mises_2d,
)
from common.material import LinearElasticMaterial
from common.mesh_utils import generate_rectangular_tri_mesh
from common.plot_utils import ensure_results_dir, save_2d_von_mises_plot


def main() -> None:
    width = 400.0
    height = 200.0
    thickness = 5.0
    radius = 30.0
    applied_stress = 100.0
    nx, ny = 40, 20
    center_x = width / 2.0
    center_y = 0.0

    material = LinearElasticMaterial(name="Steel", young_modulus=200000.0, poisson_ratio=0.3)
    results_dir = ensure_results_dir(PROJECT_ROOT)

    def keep_cell(xc: float, yc: float) -> bool:
        # Remove cells whose centroids fall inside the circular hole.
        return (xc - center_x) ** 2 + (yc - center_y) ** 2 >= radius**2

    nodes, elements = generate_rectangular_tri_mesh(
        width=width,
        height=height,
        nx=nx,
        ny=ny,
        origin=(0.0, -height / 2.0),
        cell_filter=keep_cell,
    )

    stiffness = assemble_2d_system(nodes, elements, material, thickness)
    force = np.zeros(len(nodes) * 2, dtype=float)

    tol = 1e-9
    left_nodes = np.where(np.isclose(nodes[:, 0], 0.0, atol=tol))[0]
    right_nodes = np.where(np.isclose(nodes[:, 0], width, atol=tol))[0]

    # Apply nominal far-field tension using a uniform traction on the right edge.
    traction = np.array([applied_stress, 0.0], dtype=float)
    apply_uniform_edge_traction(force, nodes, right_nodes, traction, thickness)

    # Constrain x on the left edge and pin one y DOF to suppress rigid-body motion.
    fixed_dofs = [2 * node_id for node_id in left_nodes]
    anchor_node = left_nodes[np.argmin(np.abs(nodes[left_nodes, 1]))]
    fixed_dofs.append(2 * anchor_node + 1)

    displacement = solve_linear_system(stiffness, force, fixed_dofs)
    stresses, centroids = compute_2d_element_stress(nodes, elements, displacement, material)
    vm_element = von_mises_2d(stresses)
    vm_nodal = nodal_average_from_element_values(elements, len(nodes), vm_element)
    disp_nodes = displacement.reshape(-1, 2)
    disp_mag = np.linalg.norm(disp_nodes, axis=1)

    max_index = int(np.argmax(vm_element))
    max_point = centroids[max_index]

    vm_path = results_dir / "02-2_2d_plate_with_hole_von_mises.png"
    save_2d_von_mises_plot(
        nodes,
        elements,
        vm_nodal,
        "2D Plate with Hole von Mises Stress",
        vm_path,
        highlight_point=max_point,
        fixed_nodes=left_nodes,
        loaded_nodes=right_nodes,
        load_vector=traction,
    )

    print("=" * 70)
    print("해석 대상: 2D 구멍 있는 평판 인장 정적해석 (Plane Stress)")
    print(f"사용 재질: {material.summary()}")
    print(
        f"주요 치수: W={width:.1f} mm, H={height:.1f} mm, t={thickness:.1f} mm, "
        f"R={radius:.1f} mm"
    )
    print("경계조건: 왼쪽 끝 x=0의 x방향 구속, 왼쪽 중앙 노드의 y방향 추가 구속")
    print(
        f"하중조건: 오른쪽 끝 x=W에 x방향 균일 인장응력 {applied_stress:.1f} MPa 적용 "
        f"(총 인장력 약 {applied_stress * thickness * height:.1f} N)"
    )
    print(f"최대 변위: {disp_mag.max():.6f} mm")
    print(f"최대 von Mises 응력: {vm_element.max():.6f} MPa")
    print(f"최대 von Mises 응력 위치(요소 중심): x={max_point[0]:.3f} mm, y={max_point[1]:.3f} mm")
    print(f"결과 이미지 저장 위치: {vm_path}")
    print("=" * 70)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"[오류] 2D 구멍 있는 평판 해석 중 문제가 발생했습니다: {exc}")
        raise
