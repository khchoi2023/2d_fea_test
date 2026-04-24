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
from common.plot_utils import ensure_results_dir, save_2d_deformation_plot, save_2d_von_mises_plot


def main() -> None:
    width = 300.0
    height = 300.0
    thickness = 10.0
    vertical_leg_width = 80.0
    horizontal_leg_height = 80.0
    total_force = 500.0
    nx, ny = 30, 30

    material = LinearElasticMaterial(name="Steel", young_modulus=200000.0, poisson_ratio=0.3)
    results_dir = ensure_results_dir(PROJECT_ROOT)

    def keep_cell(xc: float, yc: float) -> bool:
        # Keep the left leg and the bottom leg to form an L-shaped domain.
        return xc <= vertical_leg_width or yc <= horizontal_leg_height

    nodes, elements = generate_rectangular_tri_mesh(
        width=width,
        height=height,
        nx=nx,
        ny=ny,
        origin=(0.0, 0.0),
        cell_filter=keep_cell,
    )

    stiffness = assemble_2d_system(nodes, elements, material, thickness)
    force = np.zeros(len(nodes) * 2, dtype=float)

    tol = 1e-9
    left_nodes = np.where(np.isclose(nodes[:, 0], 0.0, atol=tol))[0]
    loaded_nodes = np.where(
        np.isclose(nodes[:, 0], width, atol=tol) & (nodes[:, 1] <= horizontal_leg_height + tol)
    )[0]

    # Convert the end load to an equivalent edge traction over the loaded segment.
    traction = np.array([0.0, -total_force / (horizontal_leg_height * thickness)], dtype=float)
    apply_uniform_edge_traction(force, nodes, loaded_nodes, traction, thickness)

    fixed_dofs = []
    for node_id in left_nodes:
        fixed_dofs.extend([2 * node_id, 2 * node_id + 1])

    displacement = solve_linear_system(stiffness, force, fixed_dofs)
    stresses, centroids = compute_2d_element_stress(nodes, elements, displacement, material)
    vm_element = von_mises_2d(stresses)
    vm_nodal = nodal_average_from_element_values(elements, len(nodes), vm_element)
    disp_nodes = displacement.reshape(-1, 2)
    disp_mag = np.linalg.norm(disp_nodes, axis=1)

    max_index = int(np.argmax(vm_element))
    max_point = centroids[max_index]

    vm_path = results_dir / "04-2_l_bracket_von_mises.png"
    deform_path = results_dir / "04-2_l_bracket_deformation.png"
    save_2d_von_mises_plot(
        nodes,
        elements,
        vm_nodal,
        "L-Bracket von Mises Stress",
        vm_path,
        highlight_point=max_point,
        fixed_nodes=left_nodes,
        loaded_nodes=loaded_nodes,
        load_vector=traction,
    )
    save_2d_deformation_plot(
        nodes,
        elements,
        displacement,
        "L-Bracket Deformation",
        deform_path,
        fixed_nodes=left_nodes,
        loaded_nodes=loaded_nodes,
        load_vector=traction,
    )

    print("=" * 70)
    print("해석 대상: L형 브래킷 정적해석 (2D Plane Stress)")
    print(f"사용 재질: {material.summary()}")
    print(
        f"주요 치수: 전체 폭={width:.1f} mm, 전체 높이={height:.1f} mm, t={thickness:.1f} mm, "
        f"수직부 폭={vertical_leg_width:.1f} mm, 수평부 높이={horizontal_leg_height:.1f} mm"
    )
    print("경계조건: 왼쪽 수직면 x=0 전체 고정")
    print(f"하중조건: 수평부 오른쪽 끝에 아래 방향 총 하중 F={total_force:.1f} N")
    print(f"최대 변위: {disp_mag.max():.6f} mm")
    print(f"최대 von Mises 응력: {vm_element.max():.6f} MPa")
    print(f"최대 von Mises 응력 위치(요소 중심): x={max_point[0]:.3f} mm, y={max_point[1]:.3f} mm")
    print(f"결과 이미지 저장 위치: {vm_path}")
    print(f"변형 이미지 저장 위치: {deform_path}")
    print("=" * 70)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"[오류] L형 브래킷 해석 중 문제가 발생했습니다: {exc}")
        raise
