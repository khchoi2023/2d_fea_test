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
    length = 1000.0
    height = 100.0
    thickness = 10.0
    total_force = 1000.0
    nx, ny = 40, 8

    material = LinearElasticMaterial(name="Steel", young_modulus=200000.0, poisson_ratio=0.3)
    results_dir = ensure_results_dir(PROJECT_ROOT)

    # Structured rectangular mesh split into CST triangles.
    nodes, elements = generate_rectangular_tri_mesh(length, height, nx, ny)
    stiffness = assemble_2d_system(nodes, elements, material, thickness)
    force = np.zeros(len(nodes) * 2, dtype=float)

    tol = 1e-9
    left_nodes = np.where(np.isclose(nodes[:, 0], 0.0, atol=tol))[0]
    right_nodes = np.where(np.isclose(nodes[:, 0], length, atol=tol))[0]

    # Convert the total tip load to an equivalent uniform traction on the free edge.
    traction = np.array([0.0, -total_force / (height * thickness)], dtype=float)
    apply_uniform_edge_traction(force, nodes, right_nodes, traction, thickness)

    fixed_dofs = []
    for node_id in left_nodes:
        fixed_dofs.extend([2 * node_id, 2 * node_id + 1])

    displacement = solve_linear_system(stiffness, force, fixed_dofs)
    # For CST triangles the strain/stress is constant inside each element.
    stresses, _ = compute_2d_element_stress(nodes, elements, displacement, material)
    vm_element = von_mises_2d(stresses)
    vm_nodal = nodal_average_from_element_values(elements, len(nodes), vm_element)
    disp_nodes = displacement.reshape(-1, 2)
    disp_mag = np.linalg.norm(disp_nodes, axis=1)

    vm_path = results_dir / "01-2_2d_cantilever_von_mises.png"
    deform_path = results_dir / "01-2_2d_cantilever_deformation.png"
    save_2d_von_mises_plot(
        nodes,
        elements,
        vm_nodal,
        "2D Cantilever Beam von Mises Stress",
        vm_path,
        fixed_nodes=left_nodes,
        loaded_nodes=right_nodes,
        load_vector=traction,
    )
    save_2d_deformation_plot(
        nodes,
        elements,
        displacement,
        "2D Cantilever Beam Deformation",
        deform_path,
        fixed_nodes=left_nodes,
        loaded_nodes=right_nodes,
        load_vector=traction,
    )

    # Elementary beam theory values are printed as a quick sanity check.
    second_moment = thickness * height**3 / 12.0
    theory_deflection = total_force * length**3 / (3.0 * material.young_modulus * second_moment)
    theory_stress = total_force * length * (height / 2.0) / second_moment

    print("=" * 70)
    print("해석 대상: 2D 외팔보 정적해석 (Plane Stress)")
    print(f"사용 재질: {material.summary()}")
    print(f"주요 치수: L={length:.1f} mm, H={height:.1f} mm, t={thickness:.1f} mm")
    print("경계조건: 왼쪽 끝 x=0 전체 고정")
    print(f"하중조건: 오른쪽 끝 x=L에 아래 방향 총 하중 F={total_force:.1f} N")
    print(f"최대 변위: {disp_mag.max():.6f} mm")
    print(f"최대 von Mises 응력: {vm_element.max():.6f} MPa")
    print(f"보 이론 최대 처짐: {theory_deflection:.6f} mm")
    print(f"보 이론 최대 굽힘응력: {theory_stress:.6f} MPa")
    print(f"결과 이미지 저장 위치: {vm_path}")
    print(f"변형 이미지 저장 위치: {deform_path}")
    print("=" * 70)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"[오류] 2D 외팔보 해석 중 문제가 발생했습니다: {exc}")
        raise
