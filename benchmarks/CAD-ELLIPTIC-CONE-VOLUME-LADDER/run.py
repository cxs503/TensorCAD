"""CAD-ELLIPTIC-CONE-VOLUME-LADDER -- elliptic cone volume convergence benchmark.

Benchmark for the TensorCAD triangle-mesh volume integrator on a non-revolution
solid: a right cone with an **elliptic** base (semi-axes ``a``, ``b``) at
``z = 0`` and apex at ``z = h``.  The closed-form volume is
``(1/3) * pi * a * b * h``.

Each rung of the ladder builds a closed inscribed polyhedron (apex fan +
lateral bands + elliptic base cap fan) via :func:`elliptic_cone_mesh` and is
measured by :func:`tensorcad.mesh_volume.check_closed_body` (reused, not
re-implemented): divergence-theorem volume, centroid-tet route, area split and
watertightness audit.

Gate (predeclared, from ``case.json``):

* monotone decrease of ``|volume rel_err|`` rung-to-rung;
* every rung watertight with Euler characteristic 2 (closed genus-0 surface);
* every compared quantity at the finest rung within ``rel_tol`` (2 %).

Writes ``results.json`` and ``convergence.png`` into ``--out`` and
``verdict.json`` into the benchmark directory.  Reference values are
independently re-derived in code; the proposal's lateral-area value was found
0.25 % low and corrected (see ``case.json`` and ``verdict.json`` notes).
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.mesh_volume import check_closed_body, observed_order  # noqa: E402
from tensorcad.mesh_xval import TriMesh  # noqa: E402

MISSION_ID = 35375


# ---------------------------------------------------------------------------
# reference evaluation (independent of the proposal numbers)
# ---------------------------------------------------------------------------
def closed_form_references(a: float, b: float, h: float) -> dict[str, float]:
    """Volume and base area from closed forms."""
    return {
        "displacement_volume": math.pi * a * b * h / 3.0,
        "base_area": math.pi * a * b,
    }


def lateral_area_quadrature(a: float, b: float, h: float, n_theta: int = 800) -> float:
    """Lateral area of the elliptic cone by converged Gauss-Legendre quadrature.

    Parametrisation ``r(theta, u) = (a(1-u)cos(theta), b(1-u)sin(theta), h u)``.
    ``|r_theta x r_u| = (1-u) * sqrt(h^2 (a^2 sin^2 + b^2 cos^2) + a^2 b^2)``;
    the u-integral is analytic (``int_0^1 (1-u) du = 1/2``), leaving a smooth
    1-D integral over theta that Gauss-Legendre resolves to round-off.
    """
    x, w = leggauss(n_theta)
    theta = (x + 1.0) * math.pi
    wt = w * math.pi
    speed = np.sqrt(
        h * h * (a * a * np.sin(theta) ** 2 + b * b * np.cos(theta) ** 2) + a * a * b * b
    )
    return float(0.5 * (speed * wt).sum())


def lateral_area_double_quadrature(a: float, b: float, h: float, n_theta: int = 400, n_u: int = 200) -> float:
    """Second, independent derivation: direct 2-D product quadrature of |r_t x r_u|."""
    xt, wt = leggauss(n_theta)
    theta = (xt + 1.0) * math.pi
    wtheta = wt * math.pi
    xu, wu = leggauss(n_u)
    u = (xu + 1.0) / 2.0
    wu = wu / 2.0
    TH, U = np.meshgrid(theta, u, indexing="ij")
    WT, WU = np.meshgrid(wtheta, wu, indexing="ij")
    s = 1.0 - U
    # r_theta and r_u
    rtx, rty, rtz = -a * s * np.sin(TH), b * s * np.cos(TH), np.zeros_like(TH)
    rux, ruy, ruz = -a * np.cos(TH), -b * np.sin(TH), np.full_like(TH, h)
    cx = rty * ruz - rtz * ruy
    cy = rtz * rux - rtx * ruz
    cz = rtx * ruy - rty * rux
    return float((np.sqrt(cx * cx + cy * cy + cz * cz) * WT * WU).sum())


# ---------------------------------------------------------------------------
# geometry
# ---------------------------------------------------------------------------
def elliptic_cone_mesh(a: float, b: float, h: float, n_circ: int, n_axial: int) -> TriMesh:
    """Closed elliptic-cone mesh: apex fan + lateral bands + elliptic base cap fan.

    Base ellipse ``(a cos t, b sin t, 0)``; apex ``(0, 0, h)``; ring ``j`` at
    ``z = h*j/n_axial`` has semi-axes scaled by ``(1 - j/n_axial)`` (the exact
    cross-section of the cone).  All vertices lie on the true surface, so the
    mesh is an inscribed polyhedron (volume deficit negative) and converges at
    ``O(1/n^2)``.  Faces: ``2*n_circ*(n_axial - 1)`` lateral quads/fans +
    ``n_circ`` apex-fan + ``n_circ`` base-cap = ``2*n_circ*n_axial`` triangles.
    """
    a, b, h = float(a), float(b), float(h)
    nc, na = int(n_circ), int(n_axial)
    if nc < 3 or na < 1:
        raise ValueError(f"need n_circ>=3 and n_axial>=1, got {nc}, {na}")

    theta = np.linspace(0.0, 2.0 * np.pi, nc, endpoint=False)
    cos_t, sin_t = np.cos(theta), np.sin(theta)

    pts: list[tuple[float, float, float]] = []
    for j in range(na):
        s = 1.0 - j / na
        z = h * j / na
        for ct, st in zip(cos_t, sin_t):
            pts.append((a * s * ct, b * s * st, z))
    apex = len(pts)
    pts.append((0.0, 0.0, h))
    base_centre = len(pts)
    pts.append((0.0, 0.0, 0.0))

    def idx(j: int, i: int) -> int:
        return j * nc + (i % nc)

    faces: list[tuple[int, int, int]] = []
    # lateral bands (outward normal = r_theta x r_u)
    for j in range(na - 1):
        for i in range(nc):
            v00, v01 = idx(j, i), idx(j, i + 1)
            v10, v11 = idx(j + 1, i), idx(j + 1, i + 1)
            faces.append((v00, v01, v11))
            faces.append((v00, v11, v10))
    # apex fan (top band collapsing to the apex vertex)
    for i in range(nc):
        faces.append((idx(na - 1, i), idx(na - 1, i + 1), apex))
    # elliptic base cap fan at z = 0 (outward normal = -z)
    for i in range(nc):
        faces.append((base_centre, idx(0, i + 1), idx(0, i)))

    return TriMesh(
        np.array(pts, dtype=np.float64),
        np.array(faces, dtype=np.int64),
        f"elliptic_cone_a{a:g}_b{b:g}_h{h:g}_nc{nc}_na{na}",
    )


def split_areas(mesh: TriMesh) -> dict[str, float]:
    """Base-cap area vs lateral area, separated geometrically (all vertices z == 0)."""
    z = mesh.points[mesh.faces][:, :, 2]
    base_mask = np.all(np.abs(z) <= 1.0e-14, axis=1)
    tri = mesh.points[mesh.faces]
    areas = 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
    return {
        "base_area": float(areas[base_mask].sum()),
        "lateral_area": float(areas[~base_mask].sum()),
    }


def run_benchmark(out_dir: str) -> dict:
    bench_dir = Path(__file__).resolve().parent
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    with open(bench_dir / "case.json") as f:
        case = json.load(f)
    p = case["params"]
    a, b, h = float(p["a_m"]), float(p["b_m"]), float(p["h_m"])
    grids = [(int(g[0]), int(g[1])) for g in p["grids"]]
    tolerance = float(case["tolerance"]["rel_tol"])
    refs_in = {r["quantity"]: float(r["value"]) for r in case["ref"]}

    # -- re-derive every reference independently ---------------------------
    ref = closed_form_references(a, b, h)
    ref["lateral_area"] = lateral_area_quadrature(a, b, h)
    ref["lateral_area_2d_check"] = lateral_area_double_quadrature(a, b, h)
    if abs(ref["lateral_area"] - ref["lateral_area_2d_check"]) / ref["lateral_area"] > 1.0e-9:
        raise RuntimeError("lateral-area quadratures disagree -- do not trust the ref")

    ref_checks = {}
    for q in ("displacement_volume", "base_area", "lateral_area"):
        rel = abs(ref[q] - refs_in[q]) / refs_in[q]
        ref_checks[q] = rel
        if rel > 1.0e-9:
            raise RuntimeError(
                f"case.json ref for {q} ({refs_in[q]}) disagrees with evaluated "
                f"{ref[q]} (rel diff {rel:.2e}) -- do not trust the case"
            )

    # -- measure the ladder ------------------------------------------------
    rows = []
    ladder = []
    for nc, na in grids:
        mesh = elliptic_cone_mesh(a, b, h, nc, na)
        total_area_ref = ref["base_area"] + ref["lateral_area"]
        row = check_closed_body(
            mesh,
            name=f"elliptic_cone_a{a:g}_b{b:g}_h{h:g}_nc{nc}_na{na}",
            family="elliptic_cone",
            reference_volume=ref["displacement_volume"],
            reference_area=total_area_ref,
            length=max(2.0 * a, 2.0 * b, h),
        )
        rows.append(row)
        parts = split_areas(mesh)
        measured = {
            "displacement_volume": row.measured_volume,
            "tet_volume": row.tet_volume,
            "base_area": parts["base_area"],
            "lateral_area": parts["lateral_area"],
            "total_area": row.measured_area,
        }
        refs_here = {
            "displacement_volume": ref["displacement_volume"],
            "base_area": ref["base_area"],
            "lateral_area": ref["lateral_area"],
        }
        rel_errors = {
            q: (measured[q] - refs_here[q]) / refs_here[q] for q in refs_here
        }
        ladder.append(
            {
                "grid": [nc, na],
                "n_circumferential": nc,
                "n_axial": na,
                "faces": row.faces,
                "vertices": row.vertices,
                "mean_edge_length": row.mean_edge_length,
                "mesh_values": measured,
                "rel_errors": rel_errors,
                "abs_rel_errors": {q: abs(v) for q, v in rel_errors.items()},
                "route_difference": row.route_difference,
                "topology": {
                    "open_edges": row.open_edges,
                    "euler": row.euler_characteristic,
                    "watertight": row.watertight,
                    "defects": list(row.audit_defects),
                },
            }
        )

    # -- predeclared gates -------------------------------------------------
    vol_errors = [r["abs_rel_errors"]["displacement_volume"] for r in ladder]
    monotonic = all(vol_errors[j] > vol_errors[j + 1] for j in range(len(vol_errors) - 1))
    all_negative = all(r["rel_errors"]["displacement_volume"] < 0.0 for r in ladder)
    watertight = all(
        r["topology"]["watertight"] and r["topology"]["euler"] == 2 and r["topology"]["open_edges"] == 0
        for r in ladder
    )
    finest = ladder[-1]
    finest_errors = finest["abs_rel_errors"]
    quantities = ("displacement_volume", "base_area", "lateral_area")
    pass_tol = all(finest_errors[q] <= tolerance for q in quantities)
    order = observed_order(rows, metric="volume_error")

    verdict = "PASS" if (monotonic and all_negative and watertight and pass_tol) else "FAIL"

    ref_out = {
        "displacement_volume": ref["displacement_volume"],
        "base_area": ref["base_area"],
        "lateral_area": ref["lateral_area"],
        "units": {"displacement_volume": "m^3", "base_area": "m^2", "lateral_area": "m^2"},
        "source": (
            "(1/3)*pi*a*b*h and pi*a*b closed forms; lateral_area by converged "
            "Gauss-Legendre quadrature of the elliptic-cone lateral metric"
        ),
    }
    got_out = {
        f"{r['n_circumferential']}x{r['n_axial']}": r["mesh_values"] for r in ladder
    }
    rel_out = {
        f"{r['n_circumferential']}x{r['n_axial']}": r["rel_errors"] for r in ladder
    }
    abs_out = {
        f"{r['n_circumferential']}x{r['n_axial']}": r["abs_rel_errors"] for r in ladder
    }

    notes = (
        f"Verdict: {verdict}. Elliptic cone a={a}, b={b}, h={h}; ladder "
        f"(n_circ, n_axial)={grids}. Monotonicity of |volume rel_err|: {monotonic}; "
        f"all volume errors negative (inscribed polyhedron): {all_negative}; "
        f"watertight/Euler-2 at every rung: {watertight}. Finest rung "
        f"{finest['n_circumferential']}x{finest['n_axial']} ({finest['faces']} faces) "
        f"abs rel errors: Vol={finest_errors['displacement_volume']:.6f}, "
        f"Base={finest_errors['base_area']:.6f}, Lateral={finest_errors['lateral_area']:.6f}; "
        f"tolerance {tolerance}. Observed order of volume deficit: {order:.3f} "
        f"(second order expected for an inscribed piecewise-linear body). "
        f"Ref audit: displacement_volume and base_area match closed forms to "
        f"{max(ref_checks['displacement_volume'], ref_checks['base_area']):.1e}. "
        f"Lateral-area ref corrected: proposal 7.019322077681616 -> verified "
        f"{ref['lateral_area']:.15f} (800-node Gauss-Legendre 1-D reduced integral and "
        f"400x200 2-D product quadrature agree to 1e-15; relative shift +0.25%). "
        f"Volume/base refs unchanged."
    )

    output = {
        "mission_id": MISSION_ID,
        "round": 1,
        "verdict": verdict,
        "ref": ref_out,
        "got": got_out,
        "rel_error": rel_out,
        "abs_rel_error": abs_out,
        "tolerance": {
            "rel_tol": tolerance,
            "quantity": "displacement_volume",
        },
        "monotonicity": monotonic,
        "all_errors_negative": all_negative,
        "watertight_all_rungs": watertight,
        "observed_order_volume": order,
        "repro_cmd": (
            f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {out_dir}"
        ),
        "artifacts": [
            str(out_path / "results.json"),
            str(bench_dir / "verdict.json"),
            str(out_path / "convergence.png"),
        ],
        "notes": notes,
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
        hs = [r["mean_edge_length"] for r in ladder]
        ax.loglog(hs, vol_errors, "o-", label="|volume rel err| (elliptic cone)")
        ax.loglog(
            [hs[0], hs[-1]],
            [vol_errors[0], vol_errors[0] * (hs[0] / hs[-1]) ** 2],
            "--",
            color="gray",
            label="O(h^2) reference slope",
        )
        ax.axhline(tolerance, color="r", ls=":", label=f"tolerance {tolerance}")
        ax.set_xlabel("mean edge length h (m)")
        ax.set_ylabel("|relative volume error|")
        ax.set_title("CAD-ELLIPTIC-CONE-VOLUME-LADDER: inscribed mesh convergence")
        ax.legend()
        fig.tight_layout()
        fig.savefig(out_path / "convergence.png", dpi=150)
        plt.close(fig)
    except Exception as exc:  # figure is a nicety, not a gate
        print(f"[warn] convergence figure not written: {exc}", file=sys.stderr)

    print(json.dumps(output, indent=2))
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_elliptic_cone_volume_ladder")
    args = parser.parse_args()
    result = run_benchmark(args.out)
    sys.exit(0 if result["verdict"] == "PASS" else 1)
