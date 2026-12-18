#!/usr/bin/env python3
"""Benchmark runner for CAD-CONICAL-SHELL-AREA.

Mesh-integrated lateral surface area of a conical frustum (R=1.0, r=0.5,
h=1.0) against the analytic closed form ``A = pi*(R+r)*s`` with
``s = sqrt(h^2 + (R-r)^2)``.

The frustum mesh reuses TensorCAD's existing closed-body conventions
(:mod:`tensorcad.mesh_xval`, :class:`~tensorcad.mesh_xval.TriMesh`,
:func:`tensorcad.mesh_volume.triangle_area`): rings of ``n_radial`` vertices
with the ring radius interpolated linearly from ``R`` at ``z=0`` to ``r`` at
``z=h``, quads split into two triangles, end caps triangulated from a centre
vertex, outward normals -- exactly the pattern of
:func:`tensorcad.mesh_xval.cylinder`.  The lateral area is summed over the
side faces only; side faces are identified *geometrically* (a cap face has all
three vertices in one plane ``z = const``, a side face does not), not by index
convention.

Reference provenance (task rule 0): the spec's design value
``5.263789084341391`` was re-derived independently by three routes -- the
closed form, a 2e6-point surface integral, and big-cone-minus-small-cone --
and found in error by 0.0915 % (the spec's slant height is correct).  The
verified value ``5.268611048280545`` is the gate reference; the three routes
are re-evaluated in code at every run and must agree to 1e-12 or the run
aborts (never trust a ref you cannot reproduce).

    python benchmarks/CAD-CONICAL-SHELL-AREA/run.py --out runs/case_cad_conical_shell_area

Writes ``results.json`` and ``convergence.png`` into the output directory and
``verdict.json`` into the benchmark directory (the committed artifact).
Prints the verdict and exits non-zero when the gate breaks.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.mesh_xval import TriMesh
from tensorcad.mesh_volume import triangle_area

MISSION_ID = "m33228"
ROUND = 1
SPEC_DESIGN_REF = 5.263789084341391  # design value from the scheme ticket (in error)


def frustum_mesh(R: float, r: float, h: float, n_radial: int, n_axial: int) -> TriMesh:
    """Closed conical-frustum mesh (lateral band + two end caps).

    Same conventions as :func:`tensorcad.mesh_xval.cylinder`: ``n_axial``
    rings of ``n_radial`` vertices, ring radius linear in ``z`` from ``R`` at
    ``z=0`` to ``r`` at ``z=h``; each quad split into two triangles; caps
    triangulated from a centre vertex; outward normals.
    """
    R, r, h = float(R), float(r), float(h)
    nr, na = int(n_radial), int(n_axial)
    if nr < 3:
        raise ValueError(f"n_radial must be >= 3, got {nr}")
    if na < 1:
        raise ValueError(f"n_axial must be >= 1, got {na}")

    theta = np.linspace(0.0, 2.0 * np.pi, nr, endpoint=False)
    cos_t, sin_t = np.cos(theta), np.sin(theta)
    z_ring = np.linspace(0.0, h, na + 1)
    rho_ring = R + (r - R) * z_ring / h  # linear generatrix

    pts = []
    for z, rho in zip(z_ring, rho_ring):
        for ct, st in zip(cos_t, sin_t):
            pts.append((rho * ct, rho * st, z))
    top_idx = len(pts)
    pts.append((0.0, 0.0, h))
    bot_idx = len(pts)
    pts.append((0.0, 0.0, 0.0))

    points = np.array(pts, dtype=np.float64)
    faces = []
    # Lateral band: na rings x nr columns, quad -> 2 triangles, outward.
    for iz in range(na):
        for it in range(nr):
            it_next = (it + 1) % nr
            v0 = iz * nr + it
            v1 = iz * nr + it_next
            v2 = (iz + 1) * nr + it_next
            v3 = (iz + 1) * nr + it
            faces.append((v0, v1, v2))
            faces.append((v0, v2, v3))
    # Top cap (z=h, radius r): outward = +z.
    top_start = na * nr
    for it in range(nr):
        it_next = (it + 1) % nr
        faces.append((top_idx, top_start + it, top_start + it_next))
    # Bottom cap (z=0, radius R): outward = -z.
    for it in range(nr):
        it_next = (it + 1) % nr
        faces.append((bot_idx, it_next, it))

    return TriMesh(points, np.array(faces, dtype=np.int64),
                   f"frustum_R{R:g}_r{r:g}_h{h:g}_nr{nr}_na{na}")


def lateral_face_mask(mesh: TriMesh) -> np.ndarray:
    """Geometric test: a cap face has all three vertices in one z-plane."""
    z = mesh.points[mesh.faces][:, :, 2]
    return ~np.all(np.abs(z - z[:, 0:1]) <= 1.0e-14, axis=1)


def analytic_lateral_area(R: float, r: float, h: float) -> float:
    """``A = pi*(R+r)*s``, ``s = sqrt(h^2 + (R-r)^2)`` -- closed form."""
    s = math.sqrt(h * h + (R - r) ** 2)
    return math.pi * (R + r) * s


def lateral_area_via_integral(R: float, r: float, h: float, n: int = 2_000_000) -> float:
    """``A = int_0^h 2*pi*rho(z)*sqrt(1+(drho/dz)^2) dz`` -- independent route."""
    zs = np.linspace(0.0, h, n)
    rho = R + (r - R) * zs / h
    dsdz = math.sqrt(1.0 + ((r - R) / h) ** 2)
    return float(2.0 * math.pi * np.trapezoid(rho, zs) * dsdz)


def lateral_area_via_cone_difference(R: float, r: float, h: float) -> float:
    """Big cone minus small cone (apex at ``a = h*r/(R-r)`` above the top ring)."""
    a = h * r / (R - r)
    l1 = math.sqrt((a + h) ** 2 + R * R)
    l2 = math.sqrt(a * a + r * r)
    return math.pi * R * l1 - math.pi * r * l2


def analytic_frustum_volume(R: float, r: float, h: float) -> float:
    """``V = pi*h/3 * (R^2 + R*r + r^2)``."""
    return math.pi * h / 3.0 * (R * R + R * r + r * r)


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    with open(bench_dir / "case.json") as f:
        case = json.load(f)

    p = case["params"]
    R, r, h = float(p["R_m"]), float(p["r_m"]), float(p["h_m"])
    n_radial, n_axial = (int(v) for v in p["grid"])
    ladder = [(int(a), int(b)) for a, b in p["convergence_ladder"]]
    rel_tol = float(case["tolerance"]["rel_tol"])

    # -- reference: three independent routes must agree ----------------------
    ref1 = analytic_lateral_area(R, r, h)
    ref2 = lateral_area_via_integral(R, r, h)
    ref3 = lateral_area_via_cone_difference(R, r, h)
    ref = ref1
    for name, alt in (("integral", ref2), ("cone-difference", ref3)):
        if abs(alt - ref) / ref > 1.0e-12:
            raise RuntimeError(f"reference route '{name}' disagrees: {alt} vs {ref}")
    slant = math.sqrt(h * h + (R - r) ** 2)
    if abs(slant - float(p["slant_height_m"])) / slant > 1.0e-12:
        raise RuntimeError("case slant_height_m does not match sqrt(h^2+(R-r)^2)")
    spec_ref_error = abs(SPEC_DESIGN_REF - ref) / ref

    # -- main grid ------------------------------------------------------------
    t0 = time.time()
    mesh = frustum_mesh(R, r, h, n_radial, n_axial)
    wall = time.time() - t0
    side = lateral_face_mask(mesh)
    got_lateral = triangle_area(TriMesh(mesh.points, mesh.faces[side], mesh.name))
    got_total = triangle_area(mesh)
    got_volume = mesh.volume()
    ref_volume = analytic_frustum_volume(R, r, h)
    rel_err = (got_lateral - ref) / ref
    pass_gate = abs(rel_err) <= rel_tol

    # -- convergence ladder (sensitivity: both resolutions doubled) ----------
    rows = []
    for nr, na in ladder:
        m = frustum_mesh(R, r, h, nr, na)
        s = lateral_face_mask(m)
        lat = triangle_area(TriMesh(m.points, m.faces[s], m.name))
        rows.append({
            "n_radial": nr,
            "n_axial": na,
            "triangles": int(m.faces.shape[0]),
            "lateral_area": lat,
            "rel_error": (lat - ref) / ref,
            "abs_rel_error": abs(lat - ref) / ref,
        })
    orders = []
    for j in range(len(rows) - 1):
        e0, e1 = rows[j]["abs_rel_error"], rows[j + 1]["abs_rel_error"]
        if e0 > 0 and e1 > 0:
            orders.append(math.log(e0 / e1) / math.log(2.0))

    verdict = "PASS" if pass_gate else "FAIL"
    output = {
        "mission_id": MISSION_ID,
        "round": ROUND,
        "verdict": verdict,
        "ref": {
            "lateral_surface_area": ref,
            "lateral_surface_area_via_integral": ref2,
            "lateral_surface_area_via_cone_difference": ref3,
            "slant_height": slant,
            "volume": ref_volume,
            "spec_design_value": SPEC_DESIGN_REF,
            "spec_design_value_rel_error": spec_ref_error,
        },
        "got": {
            "lateral_surface_area": got_lateral,
            "total_surface_area": got_total,
            "volume": got_volume,
            "triangles": int(mesh.faces.shape[0]),
            "side_triangles": int(side.sum()),
            "wall_time_s": wall,
        },
        "rel_error": {
            "lateral_surface_area": rel_err,
            "volume": (got_volume - ref_volume) / ref_volume,
        },
        "tolerance": {"rel_tol": rel_tol, "quantity": "lateral_surface_area"},
        "convergence_ladder": rows,
        "observed_order_vs_2x_refinement": orders,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Frustum R={R:g}, r={r:g}, h={h:g}, "
            f"s=sqrt(h^2+(R-r)^2)={slant:.15g}; main grid n_radial={n_radial}, "
            f"n_axial={n_axial} ({int(mesh.faces.shape[0])} triangles, "
            f"{int(side.sum())} lateral). Mesh-integrated lateral area "
            f"{got_lateral:.15g} vs verified analytic {ref:.15g}: rel error "
            f"{rel_err:+.6e} (tolerance {rel_tol}). REF CORRECTION: spec design "
            f"value {SPEC_DESIGN_REF} is in error by {spec_ref_error:.4%}; "
            f"verified value {ref:.15g} used (closed form pi*(R+r)*s, confirmed "
            f"by surface integral and big-cone-minus-small-cone to <1e-12; "
            f"MathWorld 'Circular Conical Frustum'). Volume cross-check: "
            f"{got_volume:.15g} vs {ref_volume:.15g} "
            f"({(got_volume - ref_volume) / ref_volume:+.3e}). Lateral faces "
            f"identified geometrically (cap faces planar in z). Mesh is an "
            f"inscribed polyhedron of a convex body, so the area deficit is "
            f"negative and converges at O(h^2); observed orders on the "
            f"{ladder} ladder: {[f'{o:.2f}' for o in orders]}."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- figure: mesh + convergence (a nicety, not a gate) --------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig = plt.figure(figsize=(10, 4.5))
        ax1 = fig.add_subplot(1, 2, 1, projection="3d")
        ax2 = fig.add_subplot(1, 2, 2)
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection

        tri_pts = mesh.points[mesh.faces]
        cols = np.where(side, "#4878cf", "#d95f02")
        ax1.add_collection3d(Poly3DCollection(tri_pts, facecolors=cols,
                                               edgecolors="none", alpha=0.9))
        ax1.set_xlim(-R, R)
        ax1.set_ylim(-R, R)
        ax1.set_zlim(0, h)
        ax1.set_xlabel("x")
        ax1.set_ylabel("y")
        ax1.set_zlabel("z")
        ax1.set_title(f"frustum mesh (blue=lateral, orange=caps)\nn_radial={n_radial}, n_axial={n_axial}")

        xs = [row["n_radial"] for row in rows]
        ys = [row["abs_rel_error"] for row in rows]
        ax2.loglog(xs, ys, "o-", label="|lateral area rel err|")
        ax2.loglog([xs[0], xs[-1]], [ys[0], ys[0] * (xs[0] / xs[-1]) ** 2],
                   "--", color="gray", label="O(h^2) reference slope")
        ax2.axhline(rel_tol, color="r", ls=":", label=f"tolerance {rel_tol}")
        ax2.set_xlabel("n_radial (n_axial doubled in lockstep)")
        ax2.set_ylabel("|relative lateral area error|")
        ax2.set_title("CAD-CONICAL-SHELL-AREA: convergence")
        ax2.legend()
        fig.tight_layout()
        fig.savefig(out_path / "convergence.png", dpi=90)
        plt.close(fig)
    except Exception as exc:  # figure is a nicety, not a gate
        print(f"[warn] figure not written: {exc}", file=sys.stderr)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_conical_shell_area")
    args = parser.parse_args()
    result = run_benchmark(args.out)
    sys.exit(0 if result["verdict"] == "PASS" else 1)
