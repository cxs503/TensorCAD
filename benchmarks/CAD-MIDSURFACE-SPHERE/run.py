#!/usr/bin/env python3
"""Benchmark runner for CAD-MIDSURFACE-SPHERE.

Mid-surface of a thin spherical shell (outer radius ``R=1.0``, wall
``t=0.1``) extracted by TensorCAD's ray-cast wall-pairing idealiser
(:func:`tensorcad.midsurface.extract_midsurface`) and compared against the
analytic mid-sphere of radius ``R - t/2 = 0.95``.

The shell skin (two concentric lat-long sphere meshes, outer + inverted inner)
is built by the package's own :func:`tensorcad.midsurface.sphere_skin` -- no
geometry is re-implemented here.  The extractor ray-casts every face along its
inward normal, pairs it with the nearest antiparallel partner inside the
thickness band, and displaces the owning face by ``-n t/2``; the primary metric
is the **mean distance of the mid-surface vertices from the origin**, which for
a perfect mid-sphere equals ``R - t/2`` exactly.

Reference provenance (task rule 0): the spec's design values were re-derived
independently at every run and must agree to 1e-12 or the run aborts --

* ``mid_radius``: closed form ``R - t/2``; cross-checked by the *index-averaged
  midpoint* route (:func:`tensorcad.midsurface.mid_surface_between` on the two
  co-radial lat-long spheres), whose vertex radii are exactly ``R - t/2`` by
  construction;
* ``mid_area``: closed form ``4*pi*(R - t/2)^2`` (diagnostic reference only).

The mesh area of the extracted mid-surface is a **diagnostic, not a gate**: the
extractor translates each outer triangle by ``-n t/2`` without re-triangulating,
so the mid triangles keep the outer sphere's size and their summed area runs
~10 % above the true mid-sphere area (surfaced honestly, per the spec).

    python benchmarks/CAD-MIDSURFACE-SPHERE/run.py --out runs/case_cad_midsurface_sphere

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

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.geometry import Mesh
from tensorcad.midsurface import (
    extract_midsurface,
    mid_surface_between,
    sphere_skin,
)

MISSION_ID = "m35753"
ROUND = 1


def latlong_sphere(radius: float, rings: int, segments: int) -> Mesh:
    """One lat-long sphere, vertex-for-vertex identical to ``sphere_skin``'s
    outer/inner halves (same ordering), so the two are index-aligned."""
    radius = float(radius)
    rings, segments = int(rings), int(segments)
    if radius <= 0.0:
        raise ValueError(f"radius must be positive, got {radius}")
    if rings < 4 or segments < 8:
        raise ValueError("rings >= 4 and segments >= 8 are required")
    vertices = []
    for i in range(rings + 1):
        polar = math.pi * i / rings
        for k in range(segments):
            azimuth = 2.0 * math.pi * k / segments
            vertices.append(
                (
                    radius * math.sin(polar) * math.cos(azimuth),
                    radius * math.sin(polar) * math.sin(azimuth),
                    radius * math.cos(polar),
                )
            )
    faces = []
    for i in range(rings):
        for k in range(segments):
            k2 = (k + 1) % segments
            a = i * segments + k
            b = i * segments + k2
            c = (i + 1) * segments + k2
            d = (i + 1) * segments + k
            faces.append((a, c, b))
            faces.append((a, d, c))
    return Mesh(vertices=tuple(vertices), faces=tuple(faces), units="m")


def mean_vertex_radius(mesh: Mesh) -> float:
    """Arithmetic mean of the distances of ``mesh`` vertices from the origin."""
    if not mesh.vertices:
        raise ValueError("the mesh has no vertices")
    total = 0.0
    for v in mesh.vertices:
        total += math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    return total / len(mesh.vertices)


def _ladder_row(r_i: int, s_i: int, sk: Mesh, rs, mr: float, ref_radius: float,
                wt: float) -> dict:
    return {
        "rings": r_i,
        "segments": s_i,
        "faces": len(sk.faces),
        "paired_faces": rs.paired_face_count,
        "unpaired_faces": len(rs.unpaired),
        "mid_radius": mr,
        "rel_error": (mr - ref_radius) / ref_radius,
        "abs_rel_error": abs(mr - ref_radius) / ref_radius,
        "mid_area": rs.area,
        "wall_time_s": round(wt, 2),
    }


def run_benchmark(out_dir: str) -> dict:
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    with open(bench_dir / "case.json") as f:
        case = json.load(f)

    p = case["params"]
    R, t = float(p["R_m"]), float(p["thickness_m"])
    rings, segments = int(p["rings"]), int(p["segments"])
    ladder = [(int(a), int(b)) for a, b in p["convergence_ladder"]]
    rel_tol = float(case["tolerance"]["rel_tol"])

    # -- reference: closed form + index-averaged midpoint must agree ---------
    ref_radius = R - t / 2.0
    ref_area = 4.0 * math.pi * ref_radius ** 2
    outer = latlong_sphere(R, rings, segments)
    inner = latlong_sphere(R - t, rings, segments)
    mid_index = mid_surface_between(outer, inner)
    ref_radius_index = mean_vertex_radius(mid_index)
    if abs(ref_radius_index - ref_radius) / ref_radius > 1.0e-12:
        raise RuntimeError(
            f"reference route 'index-averaged midpoint' disagrees: "
            f"{ref_radius_index} vs {ref_radius}"
        )
    # spec design values must match the re-derived closed forms (rule 0)
    for entry in case["ref"]:
        if entry["quantity"] == "mid_radius" and abs(entry["value"] - ref_radius) > 1e-12:
            raise RuntimeError(f"spec mid_radius {entry['value']} != closed form {ref_radius}")
        if entry["quantity"] == "mid_area" and abs(entry["value"] - ref_area) > 1e-9:
            raise RuntimeError(f"spec mid_area {entry['value']} != closed form {ref_area}")

    # -- main grid ------------------------------------------------------------
    t0 = time.time()
    skin = sphere_skin(R, t, rings=rings, segments=segments)
    result = extract_midsurface(skin)
    wall = time.time() - t0

    got_radius = mean_vertex_radius(result.mesh)
    got_area = result.area
    rel_err_radius = (got_radius - ref_radius) / ref_radius
    rel_err_area = (got_area - ref_area) / ref_area
    pass_gate = abs(rel_err_radius) <= rel_tol

    # -- convergence ladder (sensitivity: resolution doubled each rung) ------
    # The finest rung *is* the main grid, so it is reused rather than re-run.
    rows = []
    for r_i, s_i in ladder:
        if (r_i, s_i) == (rings, segments):
            rows.append(_ladder_row(r_i, s_i, skin, result, got_radius,
                                    ref_radius, wall))
            continue
        m0 = time.time()
        sk = sphere_skin(R, t, rings=r_i, segments=s_i)
        rs = extract_midsurface(sk)
        mr = mean_vertex_radius(rs.mesh)
        rows.append(_ladder_row(r_i, s_i, sk, rs, mr, ref_radius, time.time() - m0))
    orders = []
    for j in range(len(rows) - 1):
        e0, e1 = rows[j]["abs_rel_error"], rows[j + 1]["abs_rel_error"]
        if e0 > 0.0 and e1 > 0.0:
            orders.append(math.log(e0 / e1) / math.log(2.0))

    verdict = "PASS" if pass_gate else "FAIL"
    output = {
        "mission_id": MISSION_ID,
        "round": ROUND,
        "verdict": verdict,
        "ref": {
            "mid_radius": ref_radius,
            "mid_radius_via_index_midpoint": ref_radius_index,
            "mid_area": ref_area,
        },
        "got": {
            "mid_radius": got_radius,
            "mid_area": got_area,
            "source_faces": result.source_face_count,
            "paired_faces": result.paired_face_count,
            "unpaired_faces": len(result.unpaired),
            "paired_fraction": result.paired_fraction,
            "mean_thickness": result.mean_thickness,
            "min_thickness": result.min_measured,
            "max_thickness": result.max_measured,
            "mid_vertex_count": len(result.mesh.vertices),
            "mid_face_count": len(result.mesh.faces),
            "wall_time_s": round(wall, 2),
        },
        "rel_error": {
            "mid_radius": rel_err_radius,
            "mid_area": rel_err_area,
        },
        "tolerance": {"rel_tol": rel_tol, "quantity": "mid_radius"},
        "convergence_ladder": rows,
        "observed_order_vs_2x_refinement": orders,
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}",
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": (
            f"Verdict: {verdict}. Spherical shell R={R:g}, t={t:g} "
            f"(t/R={t / R:.0%}); main grid rings={rings}, segments={segments} "
            f"({result.source_face_count} faces, {result.paired_face_count} paired, "
            f"{len(result.unpaired)} unpaired). Ray-cast mid-surface vertex mean "
            f"radius {got_radius:.15g} vs analytic R-t/2={ref_radius:.15g}: rel error "
            f"{rel_err_radius:+.6e} (tolerance {rel_tol}). REF VERIFIED: closed form "
            f"R-t/2 and the index-averaged midpoint route agree to <1e-12; spec design "
            f"values match the closed forms exactly (no correction needed). "
            f"DIAGNOSTIC (not gating): extracted mid-surface mesh area "
            f"{got_area:.15g} vs 4*pi*(R-t/2)^2={ref_area:.15g}: rel error "
            f"{rel_err_area:+.4%} -- the extractor translates each outer triangle by "
            f"-n*t/2 without re-triangulating, so the mid triangles keep the outer "
            f"sphere's size and do not tile the mid-sphere cleanly (the ~10 % surplus "
            f"predicted by the design-time smoke test). Convergence of mid_radius on "
            f"the {ladder} ladder: "
            + ", ".join(f"{r['rings']}/{r['segments']}->{r['rel_error']:+.2e}" for r in rows)
            + f"; observed orders {[f'{o:.2f}' for o in orders]} (O(h^2) as expected "
            f"for a translated-triangle mid-surface). Mean measured wall thickness "
            f"{result.mean_thickness:.6g} vs t={t:g} (ray from a face centroid starts "
            f"inside the outer sphere, so the measured gap is marginally short)."
        ),
    }

    with open(out_path / "results.json", "w") as f:
        json.dump(output, f, indent=2)
    with open(bench_dir / "verdict.json", "w") as f:
        json.dump(output, f, indent=2)

    # -- figure: mid-surface mesh + convergence (a nicety, not a gate) --------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection

        fig = plt.figure(figsize=(9, 4))
        ax1 = fig.add_subplot(1, 2, 1, projection="3d")
        tri_pts = [
            [result.mesh.vertices[i] for i in face] for face in result.mesh.faces
        ]
        ax1.add_collection3d(Poly3DCollection(tri_pts, facecolors="#4878cf",
                                               edgecolors="none", alpha=0.85))
        ax1.set_xlim(-R, R)
        ax1.set_ylim(-R, R)
        ax1.set_zlim(-R, R)
        ax1.set_xlabel("x")
        ax1.set_ylabel("y")
        ax1.set_zlabel("z")
        ax1.set_title(
            f"ray-cast mid-surface (R-t/2={ref_radius:g})\n"
            f"rings={rings}, segments={segments}, "
            f"mean r={got_radius:.5f}"
        )

        ax2 = fig.add_subplot(1, 2, 2)
        xs = [row["rings"] for row in rows]
        ys = [row["abs_rel_error"] for row in rows]
        ax2.loglog(xs, ys, "o-", label="|mid_radius rel err|")
        if orders:
            slope = sum(orders) / len(orders)
            ax2.loglog(
                [xs[0], xs[-1]],
                [ys[0], ys[0] * (xs[0] / xs[-1]) ** slope],
                "--", color="gray", label=f"O(h^{slope:.1f}) fit slope",
            )
        ax2.axhline(rel_tol, color="r", ls=":", label=f"tolerance {rel_tol}")
        ax2.set_xlabel("rings (segments = 2*rings)")
        ax2.set_ylabel("|mid_radius - (R-t/2)| / (R-t/2)")
        ax2.set_title("mid_radius convergence to analytic R-t/2")
        ax2.legend()
        fig.tight_layout()
        fig.savefig(out_path / "convergence.png", dpi=100)
        plt.close(fig)
    except Exception as exc:  # figure is a nicety; never fail the gate on it
        print(f"[warn] figure generation skipped: {exc}", file=sys.stderr)

    print(json.dumps({
        "verdict": verdict,
        "mid_radius": got_radius,
        "ref_mid_radius": ref_radius,
        "rel_error_mid_radius": rel_err_radius,
        "mid_area": got_area,
        "ref_mid_area": ref_area,
        "rel_error_mid_area": rel_err_area,
        "paired_fraction": result.paired_fraction,
    }, indent=2))
    return output


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/case_cad_midsurface_sphere",
                        help="output directory for results.json / convergence.png")
    args = parser.parse_args()
    output = run_benchmark(args.out)
    return 0 if output["verdict"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
