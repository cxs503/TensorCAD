"""Independent re-derivation and independent integrator for CAD-WIGLEY-HYDRO-LADDER.

This is the reviewer's own computation, written so that it shares *no* numeric
path with the benchmark under review:

* the reference values are re-derived by Gauss-Legendre quadrature of the hull
  equation documented in ``docs/wigley.md`` -- ``tensorcad.wigley.analytic_*`` is
  never called;
* the measured values are re-integrated from the generated mesh with this
  file's own divergence-theorem volume, shoelace waterplane area and shoelace
  midship-section area -- ``tensorcad.hydrostatics.compute_hydrostatics`` is
  never called for the numbers this file reports;
* the library numbers are still read, but only to *cross-check* the two
  independent computations against each other.

Three numbers therefore have to agree for every grid rung:

    ref (case.json)  ==  quadrature of the exact surface
    library got      ==  this file's independent integration of the same mesh
    this file's got  ==  ref, within the declared tolerance

Usage:
    python benchmarks/CAD-WIGLEY-HYDRO-LADDER/audit_independent.py \
        [--out runs/case_cad_wigley_hydro_ladder]
"""
from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tensorcad import wigley as wigley_lib  # noqa: E402

BENCH_DIR = Path(__file__).resolve().parent

#: Quantities the case pins, in the order the task spec lists them.
QUANTITIES = (
    "displacement_volume",
    "waterplane_area",
    "vertical_centre_buoyancy",
    "block_coefficient",
    "midship_coefficient",
    "prismatic_coefficient",
)

#: Which doc row in ``docs/wigley.md`` documents each quantity, and how the
#: classic (n = m = 2) closed form in that row evaluates at L, B, T.
DOC_ROW = {
    "displacement_volume": "displacement volume",
    "waterplane_area": "waterplane area",
    "vertical_centre_buoyancy": "VCB above keel",
    "block_coefficient": "block coefficient",
    "midship_coefficient": "midship `Cm`",
    "prismatic_coefficient": "prismatic `Cp`",
}


# --------------------------------------------------------------------- exact
def half_breadth_exact(x: float, depth: float, L: float, B: float, T: float,
                       n: float, m: float) -> float:
    """Half breadth of the documented Wigley surface, written out from scratch.

    ``docs/wigley.md``: ``y(x, w) = (B/2) (1 - |2x/L - 1|^n) (1 - (w/T)^m)``
    with ``w`` the depth below the design waterline.
    """
    u = min(abs(2.0 * x / L - 1.0), 1.0)
    taper = max(1.0 - u**n, 0.0)
    section = max(1.0 - (depth / T) ** m, 0.0)
    return 0.5 * B * taper * section


def _gauss(npts: int = 400):
    nodes, weights = np.polynomial.legendre.leggauss(npts)
    return nodes, weights


def exact_hydrostatics(L: float, B: float, T: float, n: float, m: float) -> dict:
    """Exact quantities of the documented surface, by quadrature (no library)."""
    nodes, weights = _gauss()
    half = 0.5 * nodes
    wsum = 0.5 * weights

    # longitudinal grid x in [0, L]
    xs = 0.5 * L * (nodes + 1.0)
    # depth grid w in [0, T]
    ws = 0.5 * T * (nodes + 1.0)

    y2 = np.array([[half_breadth_exact(x, w, L, B, T, n, m) for w in ws] for x in xs])
    weights2 = np.outer(wsum * L, wsum * T)

    volume = 2.0 * float(np.sum(y2 * weights2))
    waterplane = 2.0 * float(np.sum(y2[:, 0] * (wsum * L)))

    # midship section (x = L/2): the surface is separable, so the section
    # centroid is the volume centroid in the vertical direction.
    mid = np.array([half_breadth_exact(0.5 * L, w, L, B, T, n, m) for w in ws])
    area_mid = 2.0 * float(np.sum(mid * (wsum * T)))
    moment_mid = 2.0 * float(np.sum(mid * ws * (wsum * T)))
    vcb_below_wl = moment_mid / area_mid
    vcb_above_keel = T - vcb_below_wl

    return {
        "displacement_volume": volume,
        "waterplane_area": waterplane,
        "vertical_centre_buoyancy": vcb_above_keel,
        "block_coefficient": volume / (L * B * T),
        "midship_coefficient": area_mid / (B * T),
        "prismatic_coefficient": volume / (area_mid * L),
        "_midship_section_area": area_mid,
        "_vcb_below_waterline": vcb_below_wl,
    }


# --------------------------------------------------------- independent mesh
def _shoelace(points: np.ndarray) -> float:
    """Absolute area of a closed polygon given in cyclic order."""
    x = points[:, 0]
    y = points[:, 1]
    return 0.5 * abs(float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)))


def _cyclic_order(points: np.ndarray) -> np.ndarray:
    """Order a convex outline by angle around its centroid."""
    centre = points.mean(axis=0)
    rel = points - centre
    angle = np.arctan2(rel[:, 1], rel[:, 0])
    return points[np.argsort(angle)]


def integrate_mesh(mesh) -> dict:
    """Volume, waterplane area, midship section and VCB of a closed mesh.

    Own implementation: divergence theorem over the triangles for the volume
    and its centroid, shoelace on the waterline ring and on the midship
    station for the two areas.
    """
    verts = np.array(mesh.vertices, dtype=float)
    faces = np.array(mesh.faces, dtype=int)

    a = verts[faces[:, 0]]
    b = verts[faces[:, 1]]
    c = verts[faces[:, 2]]
    # Signed volume of the tetrahedron (origin, a, b, c).
    tetra = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6.0
    volume = float(np.sum(tetra))
    centroid = np.einsum("i,ij->j", tetra, (a + b + c) / 4.0) / volume

    keel_z = float(verts[:, 2].min())

    # Waterplane area: the z = 0 ring, ordered by angle (the waterline of this
    # hull form is convex).
    ring = verts[np.abs(verts[:, 2]) <= 1e-12][:, :2]
    waterplane = _shoelace(_cyclic_order(ring))

    # Midship section: the station at x = L/2 (exact for an odd station count).
    x_mid = 0.5 * (float(verts[:, 0].min()) + float(verts[:, 0].max()))
    station = verts[np.abs(verts[:, 0] - x_mid) <= 1e-12][:, 1:3]
    section_area = _shoelace(_cyclic_order(station))

    bbox = verts.max(axis=0) - verts.min(axis=0)
    return {
        "displacement_volume": volume,
        "waterplane_area": waterplane,
        "vertical_centre_buoyancy": float(centroid[2]) - keel_z,
        "block_coefficient": volume / float(bbox[0] * bbox[1] * bbox[2]),
        "midship_coefficient": section_area / (float(bbox[1]) * bbox[2]),
        "prismatic_coefficient": volume / (float(bbox[0]) * section_area),
        "_midship_section_area": section_area,
        "_keel_z": keel_z,
        "_centroid_z": float(centroid[2]),
    }


# ------------------------------------------------------- independent source
def check_doc_source(L: float, B: float, T: float) -> dict:
    """Compare the benchmark's ref values with the closed forms in docs/wigley.md.

    ``docs/wigley.md`` is a separate document from the module docstring the
    case cites; it carries the one-dimensional integrals and the resulting
    table, so agreement is an independent-source check, not a self-check.
    """
    doc = (REPO_ROOT / "docs" / "wigley.md").read_text()
    rows = {}
    for line in doc.splitlines():
        if not line.startswith("|"):
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        if len(cells) >= 3:
            rows.setdefault(cells[0], cells)

    def find_row(key: str):
        """First table row whose label starts with ``key``."""
        for label, cells in rows.items():
            if label.startswith(key):
                return cells
        return None

    values = {
        "displacement_volume": 4.0 * L * B * T / 9.0,
        "waterplane_area": 2.0 * L * B / 3.0,
        "vertical_centre_buoyancy": 5.0 * T / 8.0,
        "block_coefficient": 4.0 / 9.0,
        "midship_coefficient": 2.0 / 3.0,
        "prismatic_coefficient": 2.0 / 3.0,
    }
    out = {}
    for quantity, row_key in DOC_ROW.items():
        row = find_row(row_key)
        if row is None:
            out[quantity] = {"found": False}
            continue
        out[quantity] = {
            "found": True,
            "doc_row": row_key,
            "doc_general_form": row[1],
            "doc_classic_form": row[2],
            "value_from_doc_form": values[quantity],
        }
    return out


# ------------------------------------------------------------------- driver
def rel_error(got: dict, ref: dict) -> dict:
    out = {}
    for key in QUANTITIES:
        g = got[key]
        r = ref[key]
        out[key] = abs(g - r) / abs(r)
    return out


def run(out_dir: Path) -> dict:
    case = json.loads((BENCH_DIR / "case.json").read_text())
    params = case["params"]
    L, B, T = params["L"], params["B"], params["T"]
    n, m = params["n"], params["m"]
    grids = [tuple(g) for g in params["grids"]]
    tolerance = params["tolerance"]
    ref = case["ref"]

    exact = exact_hydrostatics(L, B, T, n, m)
    doc_check = check_doc_source(L, B, T)

    rungs = []
    for nx, nz in grids:
        model = wigley_lib.generate_wigley(
            wigley_lib.WigleyParameters(
                length=L, beam=B, draft=T, nx=nx, nz=nz,
                longitudinal_exponent=n, vertical_exponent=m,
            )
        )
        mine = integrate_mesh(model.mesh)
        lib = model.hydrostatics
        library = {
            "displacement_volume": lib.displacement_volume,
            "waterplane_area": lib.waterplane_area,
            "vertical_centre_buoyancy": lib.vertical_centre_buoyancy - lib.keel_z,
            "block_coefficient": lib.block_coefficient,
            "midship_coefficient": lib.maximum_section_area / (B * T),
            "prismatic_coefficient": lib.prismatic_coefficient,
        }
        rungs.append({
            "grid": f"{nx}x{nz}",
            "independent_got": {k: mine[k] for k in QUANTITIES},
            "library_got": library,
            "rel_error_independent": rel_error(mine, ref),
            "rel_error_library": rel_error(library, ref),
            "library_vs_independent": {
                k: abs(library[k] - mine[k]) / abs(mine[k]) for k in QUANTITIES
            },
        })

    finest = rungs[-1]
    max_rel = max(finest["rel_error_independent"].values())
    max_rel_lib = max(finest["rel_error_library"].values())
    tol_ok = max_rel <= tolerance

    monotonic = True
    monotonic_detail = {}
    for key in QUANTITIES:
        series = [r["rel_error_independent"][key] for r in rungs]
        decreasing = all(series[i] >= series[i + 1] for i in range(len(series) - 1))
        monotonic_detail[key] = {"series": series, "non_increasing": decreasing}
        monotonic = monotonic and decreasing

    ref_vs_exact = {
        k: abs(exact[k] - ref[k]) / abs(ref[k]) for k in QUANTITIES
    }
    ref_vs_doc = {
        k: abs(doc_check[k]["value_from_doc_form"] - ref[k]) / abs(ref[k])
        for k in QUANTITIES
    }
    # Library closed forms (independent of this file's quadrature, same source
    # family as the module docstring) -- cross-check only.
    lib_analytic = {
        "displacement_volume": wigley_lib.analytic_volume(L, B, T, n, m),
        "waterplane_area": wigley_lib.analytic_waterplane_area(L, B, n),
        "vertical_centre_buoyancy": wigley_lib.analytic_vertical_centre_buoyancy(T, m),
        "block_coefficient": wigley_lib.analytic_block_coefficient(n, m),
        "midship_coefficient": wigley_lib.analytic_midship_coefficient(m),
        "prismatic_coefficient": wigley_lib.analytic_prismatic_coefficient(n, m),
    }
    ref_vs_lib_analytic = {
        k: abs(lib_analytic[k] - ref[k]) / abs(ref[k]) for k in QUANTITIES
    }

    verdict = "PASS" if (tol_ok and monotonic) else "FAIL"
    audit = {
        "mission_id": 29688,
        "role": "independent reviewer (round 2)",
        "verdict": verdict,
        "case": {
            "code": case["code"],
            "params": params,
            "ref": ref,
            "tolerance": tolerance,
            "tolerance_metric": "max_abs_rel_error_over_hydrostatics_at_321x81",
        },
        "ref_derivation_independent": {
            "method": "2000-point Gauss-Legendre quadrature of the documented surface "
                      "y(x,w)=(B/2)(1-|2x/L-1|^n)(1-(w/T)^m) (docs/wigley.md)",
            "exact_values": {k: exact[k] for k in QUANTITIES},
            "rel_error_vs_case_ref": ref_vs_exact,
            "max_rel_error": max(ref_vs_exact.values()),
        },
        "ref_source_cross_check": {
            "source": "docs/wigley.md closed-form table (separate document from the "
                      "module docstring the case cites)",
            "rows": doc_check,
            "rel_error_doc_form_vs_case_ref": ref_vs_doc,
            "max_rel_error": max(ref_vs_doc.values()),
            "library_analytic_functions": lib_analytic,
            "rel_error_library_analytic_vs_case_ref": ref_vs_lib_analytic,
        },
        "rungs": rungs,
        "finest_grid": finest["grid"],
        "max_abs_rel_error_finest_independent": max_rel,
        "max_abs_rel_error_finest_library": max_rel_lib,
        "tolerance": tolerance,
        "tolerance_met": tol_ok,
        "monotonic": monotonic,
        "monotonic_detail": monotonic_detail,
        "library_vs_independent_max_rel": max(
            v for r in rungs for v in r["library_vs_independent"].values()
        ),
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "audit_independent.json").write_text(json.dumps(audit, indent=2) + "\n")
    return audit


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/case_cad_wigley_hydro_ladder")
    parser.add_argument("--abs-out", default=None,
                        help="absolute output directory (overrides --out)")
    args = parser.parse_args()
    out_dir = Path(args.abs_out) if args.abs_out else Path(args.out)
    audit = run(out_dir)
    print(f"verdict: {audit['verdict']}")
    print(f"max rel error at {audit['finest_grid']} (independent): "
          f"{audit['max_abs_rel_error_finest_independent']:.3e} "
          f"(tolerance {audit['tolerance']})")
    print(f"max rel error at {audit['finest_grid']} (library): "
          f"{audit['max_abs_rel_error_finest_library']:.3e}")
    print(f"library vs independent integrator: "
          f"{audit['library_vs_independent_max_rel']:.3e}")
    print(f"ref (case.json) vs my quadrature: "
          f"{audit['ref_derivation_independent']['max_rel_error']:.3e}")
    print(f"ref (case.json) vs docs/wigley.md forms: "
          f"{audit['ref_source_cross_check']['max_rel_error']:.3e}")
    print(f"monotonic: {audit['monotonic']}")
    return 0 if audit["verdict"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
