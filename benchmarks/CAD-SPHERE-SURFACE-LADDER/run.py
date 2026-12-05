#!/usr/bin/env python3
"""Benchmark runner for CAD-SPHERE-SURFACE-LADDER.

UV-sphere mesh-integrated surface area vs the analytic ``A = 4 pi r^2`` on a
3-rung resolution ladder.  Each rung is a UV-sphere (latitude/longitude
parametrisation) with ``[n_theta, n_phi]`` = [polar divisions, azimuthal
divisions] -- the same construction as the sibling case
``CAD-SPHERE-VOLUME-LADDER`` (whose ``uv_sphere`` helper this file mirrors
verbatim so the two ladders stay mesh-identical).  Every vertex lies on the
sphere, so the mesh is an inscribed polyhedron whose surface area is strictly
below the analytic value; the deficit must go to zero at ``O(h^2)`` as the mesh
is refined, and ``abs(rel_err)`` must decrease rung-to-rung.

Surface area is the geometric functional the existing sphere cases never
measured (volume: CAD-SPHERE-VOLUME-LADDER; curvature: CAD-CURVATURE-SPHERE);
this case is the smooth-convex baseline for later non-convex/singular surface
ladders.

The measurement reuses TensorCAD's existing closed-body machinery
(:mod:`tensorcad.mesh_volume`): the triangle-area sum, the divergence-theorem
volume (recorded for context), and the watertightness/topology audit.  The
analytic reference is evaluated in code -- ``4 pi r^2`` and the independent
Archimedes circumscribed-cylinder lateral-area form ``2 pi r (2r)`` -- never
transcribed.

    python benchmarks/CAD-SPHERE-SURFACE-LADDER/run.py --out runs/case_cad_sphere_surface_ladder

Writes ``results.json``, ``convergence.png`` and ``deficit_map.png`` into the
output directory and ``verdict.json`` into the benchmark directory (the
committed artifact).  Prints the verdict and exits non-zero when a gate breaks.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.mesh_volume import (
    analytic_sphere_area,
    analytic_sphere_volume,
    check_closed_body,
    observed_order,
)
from tensorcad.mesh_xval import TriMesh


def uv_sphere(radius: float, n_theta: int, n_phi: int) -> TriMesh:
    """Closed UV-sphere: ``n_theta`` polar x ``n_phi`` azimuthal divisions.

    Identical construction to ``CAD-SPHERE-VOLUME-LADDER/run.py::uv_sphere``
    (kept verbatim so both ladders mesh the same body).  Standard
    latitude/longitude parametrisation with single pole vertices; all
    non-pole vertices lie exactly on the sphere surface, so the mesh is an
    inscribed polyhedron of a convex body: its surface area is strictly below
    the analytic value and the deficit converges at ``O(h^2)``.  Faces are
    ``2 * (n_theta - 1) * n_phi``, consistently oriented with outward normals.
    """
    r = float(radius)
    nt, np_ = int(n_theta), int(n_phi)
    if nt < 2 or np_ < 3:
        raise ValueError(f"need n_theta>=2 and n_phi>=3, got {(nt, np_)}")

    verts: list[tuple[float, float, float]] = [(0.0, 0.0, r)]  # north pole
    for i in range(1, nt):
        theta = math.pi * i / nt
        st, ct = math.sin(theta), math.cos(theta)
        for k in range(np_):
            phi = 2.0 * math.pi * k / np_
            verts.append((r * st * math.cos(phi), r * st * math.sin(phi), r * ct))
    verts.append((0.0, 0.0, -r))  # south pole
    south = len(verts) - 1

    faces: list[tuple[int, int, int]] = []
    # north cap: (north, ring1[k], ring1[k+1]) -- outward
    for k in range(np_):
        k2 = (k + 1) % np_
        faces.append((0, 1 + k, 1 + k2))
    # middle bands: ring i (1..nt-2) to ring i+1, each quad -> 2 triangles
    for i in range(1, nt - 1):
        base = 1 + (i - 1) * np_
        nxt = 1 + i * np_
        for k in range(np_):
            k2 = (k + 1) % np_
            a, b = base + k, base + k2
            c, d = nxt + k2, nxt + k
            faces.append((a, c, b))
            faces.append((a, d, c))
    # south cap: (south, ring_last[k+1], ring_last[k]) -- outward
    last = 1 + (nt - 2) * np_
    for k in range(np_):
        k2 = (k + 1) % np_
        faces.append((south, last + k2, last + k))

    return TriMesh(
        np.array(verts, dtype=np.float64),
        np.array(faces, dtype=np.int64),
        f"uvsphere_r{r:g}_nt{nt}_np{np_}",
    )


def cell_area_deficit(mesh: TriMesh, r: float, nt: int, np_: int) -> np.ndarray:
    """Per-UV-cell relative area deficit ``1 - A_mesh_cell / A_exact_cell``.

    The UV grid has ``nt`` rows x ``np_`` columns: row 0 is the north-cap
    sector, rows 1..nt-2 the latitude bands, row nt-1 the south-cap sector.
    The exact sector area between colatitudes ``t0 < t1`` over one azimuthal
    step ``dphi`` is ``r^2 (cos t0 - cos t1) dphi`` (spherical zone strip), so
    no quadrature is involved in the reference.  Diagnostic only -- not a gate.
    """
    r = float(r)
    dphi = 2.0 * math.pi / np_
    thetas = [math.pi * i / nt for i in range(nt + 1)]
    deficit = np.empty((nt, np_), dtype=np.float64)
    pts = mesh.points
    tri_area = np.empty(len(mesh.faces), dtype=np.float64)
    for f, (a, b, c) in enumerate(mesh.faces):
        v0, v1, v2 = pts[a], pts[b], pts[c]
        tri_area[f] = 0.5 * float(np.linalg.norm(np.cross(v1 - v0, v2 - v0)))

    # face order matches the construction: north cap (np_), then bands
    # (nt-2) * np_ quads * 2 triangles, then south cap (np_)
    f = 0
    for k in range(np_):
        exact = r * r * (1.0 - math.cos(thetas[1])) * dphi
        deficit[0, k] = 1.0 - tri_area[f] / exact
        f += 1
    for i in range(1, nt - 1):
        exact = r * r * (math.cos(thetas[i]) - math.cos(thetas[i + 1])) * dphi
        for k in range(np_):
            deficit[i, k] = 1.0 - (tri_area[f] + tri_area[f + 1]) / exact
            f += 2
    for k in range(np_):
        exact = r * r * (1.0 + math.cos(thetas[nt - 1])) * dphi
        deficit[nt - 1, k] = 1.0 - tri_area[f] / exact
        f += 1
    assert f == len(mesh.faces), f"face walk consumed {f} of {len(mesh.faces)}"
    return deficit


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    case_path = bench_dir / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    r = float(params["r_m"])
    grids = [tuple(g) for g in params["grids"]]
    tolerance = float(params["tolerance"])

    # analytic reference, evaluated in code (two independent derivations)
    ref_area = analytic_sphere_area(r)
    # Archimedes: sphere area = lateral area of the circumscribed cylinder
    ref_area_arch = 2.0 * math.pi * r * (2.0 * r)
    if abs(ref_area - ref_area_arch) / ref_area > 1e-15:
        raise RuntimeError("reference derivations disagree -- do not trust the ref")
    ref_volume = analytic_sphere_volume(r)  # context only; not gated here

    checks = []
    rows = []
    for rung, (nt, np_) in enumerate(grids, start=1):
        mesh = uv_sphere(r, nt, np_)
        check = check_closed_body(
            mesh,
            name=f"sphere_r{r:g}_nt{nt}_np{np_}",
            family="sphere",
            reference_volume=ref_volume,
            reference_area=ref_area,
            length=2.0 * r,
        )
        checks.append(check)
        rows.append(
            {
                "rung": rung,
                "grid": {"n_theta": nt, "n_phi": np_},
                "triangles": check.faces,
                "vertices": check.vertices,
                "mean_edge_length": check.mean_edge_length,
                "mesh_values": {
                    "surface_area": check.measured_area,
                    "volume": check.measured_volume,
                },
                "rel_errors": {
                    "surface_area": check.area_error,
                    "volume": check.volume_error,
                },
                "abs_rel_errors": {
                    "surface_area": abs(check.area_error),
                    "volume": abs(check.volume_error),
                },
                "topology": {
                    "open_edges": check.open_edges,
                    "euler": check.euler_characteristic,
                    "watertight": check.watertight,
                    "defects": list(check.audit_defects),
                },
            }
        )

    # -- gates (declared before the run, in the case spec) ------------------
    area_errors = [row["abs_rel_errors"]["surface_area"] for row in rows]
    monotonic = all(
        area_errors[j] > area_errors[j + 1] for j in range(len(area_errors) - 1)
    )
    watertight_all = all(row["topology"]["watertight"] for row in rows)
    area_err_finest = area_errors[-1]
    pass_tol = area_err_finest <= tolerance

    # observed order of the area deficit (least-squares slope of log|err| vs log h)
    order = observed_order(checks, metric="area_error")

    verdict = "PASS" if (monotonic and pass_tol and watertight_all) else "FAIL"

    output = {
        "mission_id": "m30359",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "surface_area": ref_area,
            "surface_area_archimedes_cylinder": ref_area_arch,
            "unit": "m^2",
        },
        "got": {
            row["rung"]: {
                "surface_area": row["mesh_values"]["surface_area"],
                "triangles": row["triangles"],
                "mean_edge_length": row["mean_edge_length"],
            }
            for row in rows
        },
        "rel_error": {
            row["rung"]: {"surface_area": row["rel_errors"]["surface_area"]}
            for row in rows
        },
        "abs_rel_error": {
            row["rung"]: {"surface_area": row["abs_rel_errors"]["surface_area"]}
            for row in rows
        },
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "abs_rel_error_surface_area_at_finest_rung",
        },
        "monotonicity": monotonic,
        "watertight_all_rungs": watertight_all,
        "observed_order_area": order,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
            str(out_path / "deficit_map.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Grids interpreted as [n_theta, n_phi] "
            f"(polar x azimuthal) UV-sphere divisions, same construction as "
            f"CAD-SPHERE-VOLUME-LADDER. Monotonicity of abs area rel err: "
            f"{monotonic}; watertight at all rungs: {watertight_all}. Finest rung "
            f"({rows[-1]['grid']['n_theta']}x{rows[-1]['grid']['n_phi']}) abs rel "
            f"area error {area_err_finest:.6e} vs tolerance {tolerance}. Observed "
            f"order of the area deficit: {order:.3f} (second order expected for a "
            f"piecewise-linear inscribed polyhedron). Reference provenance: "
            f"4*pi*r^2 vs Archimedes circumscribed-cylinder lateral area "
            f"2*pi*r*(2r) agree to {abs(ref_area - ref_area_arch) / ref_area:.1e}. "
            f"Spec locator cited 'Euclid XII.18 sphere area'; XII.18 is the "
            f"volume theorem (sphere = 2/3 of the circumscribed cylinder) -- the "
            f"area result is Archimedes', used here as the cross-derivation. "
            f"Reference value unchanged."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- convergence figure -------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 5))
        hs = [row["mean_edge_length"] for row in rows]
        ax.loglog(hs, area_errors, "o-", label="|area rel err| (UV-sphere)")
        ax.loglog(
            [hs[0], hs[-1]],
            [area_errors[0], area_errors[0] * (hs[0] / hs[-1]) ** 2],
            "--",
            color="gray",
            label="O(h^2) reference slope",
        )
        ax.axhline(tolerance, color="r", ls=":", label=f"tolerance {tolerance}")
        ax.set_xlabel("mean edge length h (m)")
        ax.set_ylabel("|relative surface-area error|")
        ax.set_title("CAD-SPHERE-SURFACE-LADDER: sphere area convergence")
        ax.legend()
        fig.tight_layout()
        fig.savefig(out_path / "convergence.png", dpi=150)
        plt.close(fig)
    except Exception as exc:  # figure is a nicety, not a gate
        print(f"[warn] convergence figure not written: {exc}", file=sys.stderr)

    # -- per-cell deficit map (finest rung) ----------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        nt, np_ = grids[-1]
        deficit = cell_area_deficit(uv_sphere(r, nt, np_), r, nt, np_)
        theta_c = np.linspace(0.0, math.pi, nt + 1)
        phi_c = np.linspace(0.0, 2.0 * math.pi, np_ + 1)
        fig, ax = plt.subplots(figsize=(8, 4.5))
        pcm = ax.pcolormesh(
            phi_c, theta_c, deficit, shading="flat", cmap="viridis"
        )
        ax.set_xlabel("azimuth phi (rad)")
        ax.set_ylabel("colatitude theta (rad)")
        ax.set_title(
            f"per-cell relative area deficit, finest rung {nt}x{np_} "
            f"(max {deficit.max():.3e})"
        )
        fig.colorbar(pcm, ax=ax, label="1 - A_mesh/A_exact")
        fig.tight_layout()
        fig.savefig(out_path / "deficit_map.png", dpi=150)
        plt.close(fig)
    except Exception as exc:  # figure is a nicety, not a gate
        print(f"[warn] deficit map not written: {exc}", file=sys.stderr)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_sphere_surface_ladder")
    args = parser.parse_args()
    result = run_benchmark(args.out)
    sys.exit(0 if result["verdict"] == "PASS" else 1)
