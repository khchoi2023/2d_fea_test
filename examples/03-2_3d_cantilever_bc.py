from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from common.fem_utils import (
    apply_uniform_face_load_z,
    assemble_3d_system,
    compute_3d_element_stress,
    nodal_average_from_element_values,
    solve_linear_system,
    von_mises_3d,
)
from common.material import LinearElasticMaterial
from common.mesh_utils import generate_block_tet_mesh
from common.plot_utils import ensure_results_dir, save_3d_von_mises_plot


def main() -> None:
    length = 1000.0
    width = 50.0
    height = 100.0
    total_force = 1000.0
    nx, ny, nz = 10, 2, 4

    material = LinearElasticMaterial(name="Steel", young_modulus=200000.0, poisson_ratio=0.3)
    results_dir = ensure_results_dir(PROJECT_ROOT)

    # A coarse tetrahedral mesh keeps the educational example quick to run.
    nodes, elements = generate_block_tet_mesh(length, width, height, nx, ny, nz)
    stiffness = assemble_3d_system(nodes, elements, material)
    force = np.zeros(len(nodes) * 3, dtype=float)

    tol = 1e-9
    left_nodes = np.where(np.isclose(nodes[:, 0], 0.0, atol=tol))[0]
    right_nodes = np.where(np.isclose(nodes[:, 0], length, atol=tol))[0]

    # Distribute the total vertical load evenly to the nodes on the free end face.
    apply_uniform_face_load_z(force, nodes, right_nodes, total_force_z=-total_force)

    fixed_dofs = []
    for node_id in left_nodes:
        fixed_dofs.extend([3 * node_id, 3 * node_id + 1, 3 * node_id + 2])

    displacement = solve_linear_system(stiffness, force, fixed_dofs)
    # Linear tetrahedral elements also produce element-wise constant stress.
    stresses, _ = compute_3d_element_stress(nodes, elements, displacement, material)
    vm_element = von_mises_3d(stresses)
    vm_nodal = nodal_average_from_element_values(elements, len(nodes), vm_element)
    disp_nodes = displacement.reshape(-1, 3)
    disp_mag = np.linalg.norm(disp_nodes, axis=1)

    vm_path = results_dir / "03-2_3d_cantilever_von_mises.png"
    save_3d_von_mises_plot(
        nodes,
        displacement,
        vm_nodal,
        "3D Cantilever Beam von Mises Stress",
        vm_path,
        fixed_nodes=left_nodes,
        loaded_nodes=right_nodes,
        load_vector=np.array([0.0, 0.0, -1.0], dtype=float),
    )

    print("=" * 70)
    print("해석 대상: 3D 외팔보 정적해석")
    print(f"사용 재질: {material.summary()}")
    print(f"주요 치수: L={length:.1f} mm, B={width:.1f} mm, H={height:.1f} mm")
    print("경계조건: 왼쪽 끝면 x=0 전체 고정")
    print(f"하중조건: 오른쪽 끝면 x=L에 아래 방향 총 하중 F={total_force:.1f} N")
    print(f"최대 변위: {disp_mag.max():.6f} mm")
    print(f"최대 von Mises 응력: {vm_element.max():.6f} MPa")
    print(f"결과 이미지 저장 위치: {vm_path}")
    print("=" * 70)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"[오류] 3D 외팔보 해석 중 문제가 발생했습니다: {exc}")
        raise
