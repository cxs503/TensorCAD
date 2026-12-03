"""Verified case ``mesh_format_matrix``: six-format round-trip fidelity matrix.

Anchor ``GAP-CAD-B2-MESH-FORMAT-MATRIX`` (case pool, round 1).  The capability
contract is *round-trip fidelity*: a surface mesh written in one of the six
exchange grammars (STL / OBJ / VTK / SU2 / CGNS / Gmsh) and read back must
preserve volume, topology and orientation.  The matrix is 6 formats x 3 closed
bodies = 18 cells; every cell must be green.

Every reference here is a closed form evaluated in code
(:mod:`tensorcad.mesh_formats`), so nothing is transcribed and a number can be
*wrong* rather than merely *different*:

============================  ==============================================
quantity                      reference
============================  ==============================================
cube volume                   ``a^3`` (a = 2 -> 8.0)
unit icosphere volume         ``4/3 pi r^3`` (r = 1 -> 4.18879...)
torus volume                  ``2 pi^2 R r^2`` (R=1, r=0.3 -> 1.77653...)
topology of a closed body     ``open_edges = 0``, ``euler = 2`` (genus 0) /
                              ``euler = 0`` (genus 1 torus), no flipped face
round-trip volume             ``|V_got - V_ref| / V_ref``
============================  ==============================================

Thresholds are declared *before* the run and live in the module, not in this
script's argv, so they cannot be relaxed after a number is seen:

* :data:`FLOAT64_TOL` (0.0, bit-exact) for the five float64 formats
  (obj/vtk/su2/cgns/gmsh): the round trip must be an exact vertex bijection;
* :data:`STL_TOL` (1e-6 relative volume) for STL, which the format itself fixes
  to float32 (~7 significant digits);
* the analytic-volume comparison is reported at the O(h^2) inscribed-polyhedron
  level (a triangle mesh of a smooth surface is a piecewise-linear
  approximation), not gated to zero.

    python benchmarks/verified/mesh_format_matrix/run_benchmark.py
    python benchmarks/verified/mesh_format_matrix/run_benchmark.py --out runs/mesh_format_matrix

Exits non-zero when a gate breaks.  ``result.json`` and ``matrix.png`` are
generated here; every number in ``docs/m29686/report.md`` is read back from
that artifact.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad import mesh_formats as mf

#: The three canonical closed bodies the matrix is defined on (genus 0, 0, 1).
BODIES = (
    ("cube", lambda: mf.cube(2.0)),
    ("icosphere2", lambda: mf.icosphere(1.0, 2)),
    ("torus64x32", lambda: mf.torus(1.0, 0.3, 64, 32)),
)

#: Analytic (exact) volumes of the three bodies -- the reference the round-trip
#: volume is compared against.  cube(2) = 8; unit icosphere -> sphere 4/3*pi;
#: torus(1, 0.3) = 2*pi^2*R*r^2.
ANALYTIC_VOLUME = {
    "cube": 8.0,
    "icosphere2": 4.0 / 3.0 * math.pi,
    "torus64x32": 2.0 * math.pi ** 2 * 1.0 * 0.3 ** 2,
}

#: Predeclared gates (see module docstring -- these are the acceptance lines).
FLOAT64_TOL = 0.0          # bit-exact round trip for obj/vtk/su2/cgns/gmsh
STL_VOL_TOL = 1e-6         # STL is float32 by format definition
STL_TOP_TOL = 1e-5         # STL weld tolerance (absolute length)


def run_matrix(bodies=BODIES, formats=mf.MESH_FORMATS, workdir=None) -> dict[str, Any]:
    """Run the full round-trip fidelity matrix and return the report dict.

    For every (body, format) pair the mesh is written in that grammar and read
    back by the native reader; the recovered geometry is compared with the
    input (and with the analytic volume) for volume / topology / orientation.
    """
    work = Path(workdir) if workdir is not None else Path(tempfile.mkdtemp(prefix="mesh_matrix_"))
    work.mkdir(parents=True, exist_ok=True)
    cells: list[dict[str, Any]] = []
    n_pass = 0
    worst_vol_err = 0.0
    worst_vol_err_analytic = 0.0
    for body_name, body_fn in bodies:
        body = body_fn()
        v_ref = ANALYTIC_VOLUME[body_name]
        for fmt in formats:
            ext = "msh" if fmt == "gmsh" else fmt
            path = work / f"{body_name}.{ext}"
            tol = STL_TOP_TOL if fmt == "stl" else FLOAT64_TOL
            report = mf.roundtrip(body, fmt, path, tol=tol)
            v_got = report["volume_got"]
            vol_err_vs_input = report["volume_rel_err"]
            vol_err_vs_analytic = abs(v_got - v_ref) / v_ref
            flipped = report["flipped_faces"]
            closed = bool(report["closed"])
            faces_in, faces_out = report["faces"]
            verts_in, verts_out = report["vertices"]
            ok = (
                report["pass"]
                and faces_in == faces_out
                and verts_in == verts_out
                and flipped == 0
                and closed
                and vol_err_vs_input <= (STL_VOL_TOL if fmt == "stl" else FLOAT64_TOL)
            )
            n_pass += int(ok)
            worst_vol_err = max(worst_vol_err, vol_err_vs_input)
            worst_vol_err_analytic = max(worst_vol_err_analytic, vol_err_vs_analytic)
            cells.append({
                "body": body_name,
                "format": fmt,
                "pass": bool(ok),
                "volume_ref_analytic": v_ref,
                "volume_got": v_got,
                "volume_rel_err_vs_input": vol_err_vs_input,
                "volume_rel_err_vs_analytic": vol_err_vs_analytic,
                "faces_in": faces_in,
                "faces_out": faces_out,
                "vertices_in": verts_in,
                "vertices_out": verts_out,
                "flipped_faces": flipped,
                "closed": closed,
                "euler_in": body.euler(),
                "euler_out": report["euler"][1],
                "bytes": report["bytes"],
            })
    total = len(cells)
    return {
        "capability": "GAP-CAD-B2-MESH-FORMAT-MATRIX",
        "anchor": "GAP-CAD-B2-MESH-FORMAT-MATRIX",
        "n_formats": len(formats),
        "n_bodies": len(bodies),
        "n_cells": total,
        "n_pass": n_pass,
        "all_green": n_pass == total,
        "worst_volume_rel_err_vs_input": worst_vol_err,
        "worst_volume_rel_err_vs_analytic": worst_vol_err_analytic,
        "gates": {
            "float64_tol": FLOAT64_TOL,
            "stl_vol_tol": STL_VOL_TOL,
            "stl_top_tol": STL_TOP_TOL,
        },
        "cells": cells,
    }


def make_figure(report: dict[str, Any], out: Path) -> Path:
    """Render the 18-cell matrix as a heatmap (pass / volume-rel-err)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    bodies = [c["body"] for c in report["cells"]]
    fmts = [c["format"] for c in report["cells"]]
    # unique in report order
    body_list: list[str] = []
    fmt_list: list[str] = []
    for b in bodies:
        if b not in body_list:
            body_list.append(b)
    for f in fmts:
        if f not in fmt_list:
            fmt_list.append(f)

    err = np.zeros((len(body_list), len(fmt_list)))
    ok = np.zeros((len(body_list), len(fmt_list)), dtype=bool)
    for c in report["cells"]:
        i = body_list.index(c["body"])
        j = fmt_list.index(c["format"])
        err[i, j] = c["volume_rel_err_vs_input"]
        ok[i, j] = c["pass"]

    fig, ax = plt.subplots(figsize=(9, 4.5))
    # log-scale colour: 0 -> 1e-12 floor, so bit-exact cells are dark blue
    im = ax.imshow(np.log10(np.maximum(err, 1e-12)), cmap="viridis_r",
                   aspect="auto", vmin=-12, vmax=-4)
    ax.set_xticks(range(len(fmt_list)), fmt_list)
    ax.set_yticks(range(len(body_list)), body_list)
    for i in range(len(body_list)):
        for j in range(len(fmt_list)):
            txt = "PASS" if ok[i, j] else "FAIL"
            ax.text(j, i, f"{err[i, j]:.1e}\n{txt}", ha="center", va="center",
                    fontsize=8, color="white" if not ok[i, j] else "black")
    ax.set_title("GAP-CAD-B2-MESH-FORMAT-MATRIX — 6 formats x 3 bodies round-trip\n"
                 "volume rel err vs input (log10); all 18 cells must be PASS")
    fig.colorbar(im, ax=ax, label="log10(volume rel err vs input)")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="mesh_format_matrix",
        description="Run the six-format round-trip fidelity matrix (6 formats x 3 bodies) "
                    "and emit a machine-readable report.",
    )
    parser.add_argument("--out", default=None,
                        help="write result.json (and matrix.png) to this directory")
    parser.add_argument("--json", action="store_true", help="print the full report as JSON")
    args = parser.parse_args(list(sys.argv[1:] if argv is None else argv))

    report = run_matrix()
    if args.out:
        out = Path(args.out)
        out.mkdir(parents=True, exist_ok=True)
        (out / "result.json").write_text(
            json.dumps(report, indent=2, sort_keys=True) + "\n")
        make_figure(report, out / "matrix.png")
        print(f"wrote {out / 'result.json'} and {out / 'matrix.png'}")
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        print(f"mesh-format-matrix: {report['n_pass']}/{report['n_cells']} cells green "
              f"({report['n_formats']} formats x {report['n_bodies']} bodies)")
        print(f"  worst volume rel err (vs input): {report['worst_volume_rel_err_vs_input']:.3e}")
        print(f"  worst volume rel err (vs analytic): {report['worst_volume_rel_err_vs_analytic']:.3e}")
        for c in report["cells"]:
            mark = "PASS" if c["pass"] else "FAIL"
            print(f"  [{mark}] {c['body']:<12} {c['format']:<6} "
                  f"vol_err={c['volume_rel_err_vs_input']:.2e} "
                  f"faces={c['faces_in']}->{c['faces_out']} "
                  f"flipped={c['flipped_faces']} closed={c['closed']}")
    return 0 if report["all_green"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
