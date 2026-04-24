from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np


def ensure_results_dir(project_root: Path) -> Path:
    results_dir = project_root / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    return results_dir


def _plot_2d_boundary_annotations(
    ax: plt.Axes,
    nodes: np.ndarray,
    fixed_nodes: np.ndarray | None = None,
    loaded_nodes: np.ndarray | None = None,
    load_vector: np.ndarray | None = None,
) -> None:
    """Overlay fixed supports and applied loads on a 2D plot."""
    legend_added = False

    if fixed_nodes is not None and len(fixed_nodes) > 0:
        fixed_coords = nodes[np.asarray(fixed_nodes, dtype=int)]
        ax.scatter(
            fixed_coords[:, 0],
            fixed_coords[:, 1],
            s=26,
            c="deepskyblue",
            marker="s",
            edgecolors="black",
            linewidths=0.3,
            label="Fixed BC",
            zorder=5,
        )
        legend_added = True

    if loaded_nodes is not None and len(loaded_nodes) > 0:
        loaded_nodes = np.asarray(loaded_nodes, dtype=int)
        load_coords = nodes[loaded_nodes]
        ax.scatter(
            load_coords[:, 0],
            load_coords[:, 1],
            s=34,
            c="red",
            marker="o",
            edgecolors="black",
            linewidths=0.3,
            label="Load BC",
            zorder=6,
        )

        if load_vector is not None and np.linalg.norm(load_vector) > 0.0:
            step = max(1, len(loaded_nodes) // 10)
            arrow_nodes = loaded_nodes[::step]
            arrow_coords = nodes[arrow_nodes]
            direction = np.asarray(load_vector, dtype=float)
            direction = direction / np.linalg.norm(direction)
            scale_length = 0.08 * max(np.ptp(nodes[:, 0]), np.ptp(nodes[:, 1]))
            ax.quiver(
                arrow_coords[:, 0],
                arrow_coords[:, 1],
                np.full(len(arrow_coords), direction[0] * scale_length),
                np.full(len(arrow_coords), direction[1] * scale_length),
                angles="xy",
                scale_units="xy",
                scale=1.0,
                color="red",
                width=0.003,
                zorder=6,
            )
        legend_added = True

    if legend_added:
        ax.legend(loc="best")


def _plot_3d_boundary_annotations(
    ax,
    nodes: np.ndarray,
    fixed_nodes: np.ndarray | None = None,
    loaded_nodes: np.ndarray | None = None,
    load_vector: np.ndarray | None = None,
) -> None:
    """Overlay fixed supports and applied loads on a 3D plot."""
    legend_added = False

    if fixed_nodes is not None and len(fixed_nodes) > 0:
        fixed_coords = nodes[np.asarray(fixed_nodes, dtype=int)]
        ax.scatter(
            fixed_coords[:, 0],
            fixed_coords[:, 1],
            fixed_coords[:, 2],
            s=30,
            c="deepskyblue",
            marker="s",
            edgecolors="black",
            linewidths=0.3,
            label="Fixed BC",
            zorder=5,
        )
        legend_added = True

    if loaded_nodes is not None and len(loaded_nodes) > 0:
        loaded_nodes = np.asarray(loaded_nodes, dtype=int)
        load_coords = nodes[loaded_nodes]
        ax.scatter(
            load_coords[:, 0],
            load_coords[:, 1],
            load_coords[:, 2],
            s=36,
            c="red",
            marker="o",
            edgecolors="black",
            linewidths=0.3,
            label="Load BC",
            zorder=6,
        )

        if load_vector is not None and np.linalg.norm(load_vector) > 0.0:
            step = max(1, len(loaded_nodes) // 10)
            arrow_nodes = loaded_nodes[::step]
            arrow_coords = nodes[arrow_nodes]
            direction = np.asarray(load_vector, dtype=float)
            direction = direction / np.linalg.norm(direction)
            scale_length = 0.1 * max(np.ptp(nodes[:, 0]), np.ptp(nodes[:, 1]), np.ptp(nodes[:, 2]))
            ax.quiver(
                arrow_coords[:, 0],
                arrow_coords[:, 1],
                arrow_coords[:, 2],
                np.full(len(arrow_coords), direction[0] * scale_length),
                np.full(len(arrow_coords), direction[1] * scale_length),
                np.full(len(arrow_coords), direction[2] * scale_length),
                color="red",
                linewidth=1.0,
            )
        legend_added = True

    if legend_added:
        ax.legend(loc="best")


def save_2d_von_mises_plot(
    nodes: np.ndarray,
    elements: np.ndarray,
    nodal_values: np.ndarray,
    title: str,
    output_path: Path,
    highlight_point: np.ndarray | None = None,
    fixed_nodes: np.ndarray | None = None,
    loaded_nodes: np.ndarray | None = None,
    load_vector: np.ndarray | None = None,
) -> None:
    triangulation = mtri.Triangulation(nodes[:, 0], nodes[:, 1], triangles=elements)

    fig, ax = plt.subplots(figsize=(10, 4))
    contour = ax.tripcolor(triangulation, nodal_values, shading="gouraud", cmap="turbo")
    ax.triplot(triangulation, color="k", linewidth=0.15, alpha=0.25)
    if highlight_point is not None:
        ax.scatter(highlight_point[0], highlight_point[1], s=80, c="white", edgecolors="black", marker="o")
    _plot_2d_boundary_annotations(ax, nodes, fixed_nodes=fixed_nodes, loaded_nodes=loaded_nodes, load_vector=load_vector)
    ax.set_aspect("equal")
    ax.set_title(title)
    ax.set_xlabel("X [mm]")
    ax.set_ylabel("Y [mm]")
    cbar = fig.colorbar(contour, ax=ax)
    cbar.set_label("von Mises stress [MPa]")
    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def save_2d_deformation_plot(
    nodes: np.ndarray,
    elements: np.ndarray,
    displacement: np.ndarray,
    title: str,
    output_path: Path,
    scale: float | None = None,
    fixed_nodes: np.ndarray | None = None,
    loaded_nodes: np.ndarray | None = None,
    load_vector: np.ndarray | None = None,
) -> None:
    disp_xy = displacement.reshape(-1, 2)
    magnitude = np.linalg.norm(disp_xy, axis=1)
    max_disp = np.max(magnitude)
    if scale is None:
        structure_size = max(np.ptp(nodes[:, 0]), np.ptp(nodes[:, 1]))
        scale = 1.0 if max_disp < 1e-12 else 0.15 * structure_size / max_disp

    deformed = nodes + scale * disp_xy
    triangulation_undeformed = mtri.Triangulation(nodes[:, 0], nodes[:, 1], triangles=elements)
    triangulation_deformed = mtri.Triangulation(deformed[:, 0], deformed[:, 1], triangles=elements)

    fig, ax = plt.subplots(figsize=(10, 4))
    ax.triplot(triangulation_undeformed, color="gray", linewidth=0.3, alpha=0.5, label="Undeformed")
    contour = ax.tripcolor(triangulation_deformed, magnitude, shading="gouraud", cmap="viridis")
    ax.triplot(triangulation_deformed, color="k", linewidth=0.2, alpha=0.4, label="Deformed")
    _plot_2d_boundary_annotations(ax, nodes, fixed_nodes=fixed_nodes, loaded_nodes=loaded_nodes, load_vector=load_vector)
    ax.set_aspect("equal")
    ax.set_title(f"{title} (scale={scale:.1f}x)")
    ax.set_xlabel("X [mm]")
    ax.set_ylabel("Y [mm]")
    cbar = fig.colorbar(contour, ax=ax)
    cbar.set_label("Displacement magnitude [mm]")
    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)


def save_3d_von_mises_plot(
    nodes: np.ndarray,
    displacement: np.ndarray,
    nodal_values: np.ndarray,
    title: str,
    output_path: Path,
    scale: float | None = None,
    fixed_nodes: np.ndarray | None = None,
    loaded_nodes: np.ndarray | None = None,
    load_vector: np.ndarray | None = None,
) -> None:
    disp_xyz = displacement.reshape(-1, 3)
    disp_mag = np.linalg.norm(disp_xyz, axis=1)
    max_disp = np.max(disp_mag)
    if scale is None:
        structure_size = max(np.ptp(nodes[:, 0]), np.ptp(nodes[:, 1]), np.ptp(nodes[:, 2]))
        scale = 1.0 if max_disp < 1e-12 else 0.2 * structure_size / max_disp

    deformed = nodes + scale * disp_xyz

    fig = plt.figure(figsize=(10, 6))
    ax = fig.add_subplot(111, projection="3d")
    scatter = ax.scatter(
        deformed[:, 0],
        deformed[:, 1],
        deformed[:, 2],
        c=nodal_values,
        cmap="turbo",
        s=28,
        edgecolors="black",
        linewidths=0.2,
    )
    _plot_3d_boundary_annotations(
        ax,
        nodes,
        fixed_nodes=fixed_nodes,
        loaded_nodes=loaded_nodes,
        load_vector=load_vector,
    )
    ax.set_title(f"{title} (scale={scale:.1f}x)")
    ax.set_xlabel("X [mm]")
    ax.set_ylabel("Y [mm]")
    ax.set_zlabel("Z [mm]")
    fig.colorbar(scatter, ax=ax, shrink=0.7, pad=0.1, label="von Mises stress [MPa]")
    fig.tight_layout()
    fig.savefig(output_path, dpi=200)
    plt.close(fig)
