"""Product console entry for the six-format round-trip fidelity matrix.

Why this module exists
----------------------
The native six-format exchange (:mod:`tensorcad.mesh_formats`) is verified by
``tests/test_mesh_formats.py`` (18 = 6 formats x 3 geometries round trips).  A
test-only capability is not a product capability: an operator who receives a
mesh from a CAD system or solver deck needs a *command* that runs the whole
fidelity matrix and emits a machine-readable report they can archive and diff.

This module is that command.  It is the integration caller that puts the
capability on a product entry point (``tensorcad-hull mesh-matrix``) rather than
only on a module the tests happen to import, mirroring the established pattern
used by ``volume-xval`` / ``fairness`` / ``series60`` / ``fleet`` /
``shipd-rebuild`` in :mod:`tensorcad.cli`.

Nothing here is ship-specific: it is pure geometry-exchange plumbing.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import tempfile
from pathlib import Path
from typing import Any

from . import mesh_formats as mf

#: The three canonical closed bodies the matrix is defined on (genus 0, 0, 1).
BODIES = (
    ("cube", lambda: mf.cube(2.0)),
    ("icosphere2", lambda: mf.icosphere(1.0, 2)),
    ("torus64x32", lambda: mf.torus(1.0, 0.3, 64, 32)),
)

#: Analytic (exact) volumes of the three bodies, the reference the round-trip
#: volume is compared against.  cube(2) = 8; unit icosphere -> sphere 4/3*pi;
#: torus(1, 0.3) = 2*pi^2*R*r^2.
ANALYTIC_VOLUME = {
    "cube": 8.0,
    "icosphere2": 4.0 / 3.0 * math.pi,
    "torus64x32": 2.0 * math.pi ** 2 * 1.0 * 0.3 ** 2,
}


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
    for body_name, body_fn in bodies:
        body = body_fn()
        v_ref = ANALYTIC_VOLUME[body_name]
        for fmt in formats:
            ext = "msh" if fmt == "gmsh" else fmt
            path = work / f"{body_name}.{ext}"
            tol = 1e-5 if fmt == "stl" else 0.0  # STL is float32 by format definition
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
                and vol_err_vs_input <= (1e-6 if fmt == "stl" else 0.0)
            )
            n_pass += int(ok)
            worst_vol_err = max(worst_vol_err, vol_err_vs_input)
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
        "cells": cells,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="tensorcad-hull mesh-matrix",
        description="Run the six-format round-trip fidelity matrix (6 formats x 3 bodies) "
                    "and emit a machine-readable report.",
    )
    parser.add_argument("--json", action="store_true", help="print the full report as JSON")
    parser.add_argument("--out", default=None, help="also write the JSON report to this path")
    args = parser.parse_args(list(sys.argv[1:] if argv is None else argv))

    report = run_matrix()
    if args.out:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        print(f"mesh-matrix: {report['n_pass']}/{report['n_cells']} cells green "
              f"({report['n_formats']} formats x {report['n_bodies']} bodies)")
        print(f"  worst volume rel err (vs input): {report['worst_volume_rel_err_vs_input']:.3e}")
        for c in report["cells"]:
            mark = "PASS" if c["pass"] else "FAIL"
            print(f"  [{mark}] {c['body']:<12} {c['format']:<6} "
                  f"vol_err={c['volume_rel_err_vs_input']:.2e} "
                  f"faces={c['faces_in']}->{c['faces_out']} "
                  f"flipped={c['flipped_faces']} closed={c['closed']}")
    return 0 if report["all_green"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
