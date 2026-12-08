"""Visualization of the LMA benchmark (lma_benchmark.c --vtk prefix) with pyvista.

M. Raous, P. Chabrand, F. Lebon, Numerical methods for frictional contact problems and
applications, Journal de Mecanique Theorique et Appliquee 7(1), 111-128, 1988, section 7.1.

For each file: the deformed block (displacements amplified) colored by the von Mises stress,
the undeformed mesh in grey, and the contact nodes of AD colored by their state (separated,
sliding, stuck). In 2D, the last panel shows the normal and tangential reactions along AD.

    ./lma_benchmark --nx 32 --ny 8 --grade 1.38 --vtk lma2d        # 5 cases of Table 1
    python lma_viz.py lma2d_case*.vtk -o lma2d.png
    ./lma_benchmark --3d 4 --case 1 --vtk lma3d
    python lma_viz.py lma3d_case1.vtk --show
"""

import argparse

import numpy as np
import pyvista as pv

STATE_COLORS = {0: "#d62728", 1: "#ff7f0e", 2: "#1f77b4"}
STATE_NAMES = {0: "separated", 1: "sliding", 2: "stuck"}


def read_case(filename):
    """The mesh and the title stored in the second line of the legacy VTK file."""
    with open(filename) as f:
        f.readline()
        title = f.readline().strip().replace("LMA benchmark ", "")
    return pv.read(filename), title


def contact_nodes(mesh, scale):
    """Contact nodes ordered along AD: indices, undeformed and deformed positions, states."""
    state = mesh.point_data["contact_state"]
    idx = np.flatnonzero(state >= 0)
    idx = idx[np.lexsort((mesh.points[idx, 2], mesh.points[idx, 0]))]
    x0 = mesh.points[idx]
    return idx, x0, x0 + scale * mesh.point_data["displacement"][idx], state[idx]


def add_case(plotter, mesh, title, scale, clim, is_3d, scalar_bar):
    deformed = mesh.warp_by_vector("displacement", factor=scale)
    if is_3d:
        outline = mesh.outline()
    else:
        outline = mesh.extract_feature_edges(
            boundary_edges=True,
            feature_edges=False,
            manifold_edges=False,
            non_manifold_edges=False,
        )
    plotter.add_mesh(outline, color="grey", line_width=1.5)
    plotter.add_mesh(
        deformed,
        scalars="von_mises",
        cmap="viridis",
        clim=clim,
        show_edges=mesh.n_cells < 20000,
        edge_color="#404040",
        line_width=0.2,
        show_scalar_bar=scalar_bar,
        scalar_bar_args={
            "title": "von Mises\n(daN/mm²)",
            "n_labels": 5,
            "fmt": "%.0f",
            "vertical": True,
            "position_x": 0.87,
            "position_y": 0.2,
            "height": 0.6,
            "width": 0.05,
            "title_font_size": 14,
            "label_font_size": 12,
        },
    )
    _, x0, pts, state = contact_nodes(mesh, scale)
    # 3D: count the contact nodes of the mid plane, as in the paper (2D)
    z = x0[:, 2]
    mid = (
        np.isclose(z, np.unique(z)[len(np.unique(z)) // 2])
        if is_3d
        else np.ones_like(z, bool)
    )
    counts = [int(np.count_nonzero((state == s) & mid)) for s in STATE_COLORS]
    for s, color in STATE_COLORS.items():
        sel = state == s
        if np.any(sel):
            plotter.add_points(
                pts[sel], color=color, point_size=9, render_points_as_spheres=True
            )
    plotter.add_text(
        f"{title}\nAB / BC / CD = {counts[0]} / {counts[1]} / {counts[2]} nodes"
        + (" (mid plane)" if is_3d else ""),
        font_size=9,
        position="upper_left",
    )
    plotter.enable_parallel_projection()
    if is_3d:  # from the front (z > 0), left and above, y up
        c = np.array(mesh.center)
        plotter.camera_position = [
            tuple(c + 100.0 * np.array([-0.45, 0.35, 1.0])),
            tuple(c),
            (0.0, 1.0, 0.0),
        ]
        plotter.reset_camera()
    else:
        plotter.view_xy()
    plotter.camera.zoom(0.9)


def add_reactions(plotter, meshes, titles):
    """Normal and tangential reactions along AD (2D)."""
    chart = pv.Chart2D(x_label="x (mm), from A to D", y_label="nodal reaction (daN/mm)")
    colors = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"]
    for (mesh, title), color in zip(zip(meshes, titles), colors):
        idx, _, _, _ = contact_nodes(mesh, 0.0)
        x = mesh.points[idx, 0]
        r = mesh.point_data["reaction"][idx]
        chart.line(x, r[:, 1], color=color, width=2.0, label=f"r_N {title}")
        chart.line(x, r[:, 0], color=color, width=1.0, style="--", label=f"r_T {title}")
    chart.legend_visible = True
    plotter.add_chart(chart)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "files", nargs="+", help="VTK files written by lma_benchmark --vtk"
    )
    parser.add_argument(
        "--scale",
        type=float,
        default=None,
        help="displacement amplification (default: max 12%% of the block)",
    )
    parser.add_argument("-o", "--output", default="lma.png", help="screenshot file")
    parser.add_argument("--show", action="store_true", help="interactive window")
    args = parser.parse_args()

    cases = [read_case(f) for f in args.files]
    meshes = [m for m, _ in cases]
    titles = [t for _, t in cases]
    is_3d = meshes[0].bounds[5] > meshes[0].bounds[4]
    umax = max(np.abs(m.point_data["displacement"]).max() for m in meshes)
    scale = args.scale if args.scale is not None else 0.12 * 40.0 / umax
    vmax = max(m.cell_data["von_mises"].max() for m in meshes)

    npanel = len(meshes) + (0 if is_3d else 1)
    ncol = min(npanel, 3)
    nrow = (npanel + ncol - 1) // ncol
    plotter = pv.Plotter(
        shape=(nrow, ncol),
        window_size=(560 * ncol, 480 * nrow),
        off_screen=not args.show,
    )
    for k, (mesh, title) in enumerate(cases):
        plotter.subplot(k // ncol, k % ncol)
        add_case(plotter, mesh, title, scale, (0.0, vmax), is_3d, scalar_bar=(k == 0))
    if not is_3d:
        plotter.subplot((npanel - 1) // ncol, (npanel - 1) % ncol)
        add_reactions(plotter, meshes, titles)
    plotter.subplot(0, 0)
    plotter.add_text(
        "contact nodes: red separated, orange sliding, blue stuck\n"
        f"grey: undeformed block; displacements x {scale:.0f}",
        font_size=9,
        position="lower_left",
    )
    if args.show:
        plotter.show()
    else:
        plotter.screenshot(args.output)
        print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
