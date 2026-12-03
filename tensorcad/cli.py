"""Command-line entry point for the TensorCAD hull geometry model.

The CLI is the agent-facing surface: it takes parameters, prints measured
results (not just "done"), and exits non-zero with the full validation list when
a model is unusable. ``--json`` emits the complete reproducibility record for a
machine consumer.
"""
from __future__ import annotations

import argparse
import json
import sys
from typing import Any

from .export import export_hull
from .hull import HullParameters, generate_hull, resolve_resolution

SUMMARY_KEYS = (
    ("displacement_volume_m3", "displacement volume"),
    ("displacement_mass_kg", "displacement mass"),
    ("wetted_surface_area_m2", "wetted surface"),
    ("waterplane_area_m2", "waterplane area"),
    ("block_coefficient", "block coeff Cb"),
    ("prismatic_coefficient", "prismatic coeff Cp"),
    ("longitudinal_centre_buoyancy_m", "LCB from x=0"),
    ("vertical_centre_buoyancy_m", "VCB"),
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="tensorcad-hull",
        description="Generate a closed, validated parametric hull surface with metadata.",
    )
    parser.add_argument("--length", type=float, default=10.0, help="length in metres (required to be > 0)")
    parser.add_argument("--beam", type=float, default=2.0, help="maximum moulded breadth in metres")
    parser.add_argument("--draft", type=float, default=0.8, help="keel-to-waterline draft in metres")
    parser.add_argument("--nx", type=int, default=41,
                        help="longitudinal stations (an odd value lands on midship)")
    parser.add_argument("--nz", type=int, default=13, help="vertical levels from keel to waterline")
    parser.add_argument("--fore-exponent", type=float, default=0.7,
                        help="sine-taper exponent forward of midship (0.7 is the symmetric form; "
                             "a different aft exponent gives an asymmetric hull)")
    parser.add_argument("--aft-exponent", type=float, default=0.7,
                        help="sine-taper exponent abaft midship")
    parser.add_argument("--density", type=float, default=1025.0,
                        help="water density in kg/m^3 used for displacement mass (1025 seawater, 1000 fresh)")
    parser.add_argument("--output", default="tensorcad-output", help="directory for the exported artifacts")
    parser.add_argument("--no-export", action="store_true", help="validate and report only, write no files")
    parser.add_argument("--no-convergence", action="store_true",
                        help="skip the refined-grid discretisation estimate (faster, less informative)")
    parser.add_argument("--stl", action="store_true",
                        help="also write a binary STL and verify it by reading it back")
    parser.add_argument("--gate", action="store_true",
                        help="refuse to export unless the mesh passes the machine gate "
                             "(closed, one component, Euler 2, outward, analytic volume)")
    parser.add_argument("--target-volume-error", type=float, default=None,
                        help="refine nx/nz until the integrated displacement is within this "
                             "relative error of the analytic volume (implies --gate)")
    parser.add_argument("--json", action="store_true",
                        help="print the full metadata record instead of a summary")
    return parser


def _summary(model: Any) -> dict[str, Any]:
    metadata = model.metadata()
    hydro = metadata.get("hydrostatics", {})
    lines: dict[str, Any] = {
        "parameters": metadata["parameters"],
        "mesh": {
            "vertex_count": metadata["mesh"]["vertex_count"],
            "triangle_count": metadata["mesh"]["triangle_count"],
            "bounding_box_size": metadata["mesh"]["bounding_box"]["size"],
        },
        "validation": {
            "passed": metadata["validation"]["passed"],
            "errors": metadata["validation"]["errors"],
            "warnings": metadata["validation"]["warnings"],
        },
        "hydrostatics": {key: hydro.get(key) for key, _ in SUMMARY_KEYS},
    }
    return lines


def main(argv: list[str] | None = None) -> int:
    argv_list = list(sys.argv[1:] if argv is None else argv)
    if argv_list and argv_list[0] == "volume-xval":
        # Integration caller for XVAL-GEOM-VOLCROSS: the product console script reaches
        # the cross-engine displacement-volume check, so an operator can ask for the
        # second, code-independent volume opinion on a hull they already have.
        from tensorcad.volume_xval_cli import main as volume_xval_main

        return volume_xval_main(argv_list[1:])
    if argv_list and argv_list[0] == "fairness":
        # Integration caller for GAP-CAD-A3-CURVATURE-FAIRNESS: the package console
        # script reaches the curvature-field / smoothing-energy entry, so the
        # capability sits on a product entry point and not only on an import.
        from tensorcad.fairness_cli import main as fairness_main

        return fairness_main(argv_list[1:])
    if argv_list and argv_list[0] == "series60":
        # Integration caller for GAP-CAD-T2-PARAM-SERIES: the package console script
        # reaches the Series 60 parent-form family (generate -> export -> gate), so the
        # capability sits on a product entry point and not only on an import.
        from tensorcad.series60_cli import main as series60_main

        return series60_main(argv_list[1:])
    if argv_list and argv_list[0] == "fleet":
        # Integration caller for GAP-CAD-T1-BASELINE-FLEET: the package CLI reaches the
        # baseline-fleet intake gate, so the gate is on a product entry point and not only
        # on a module the tests happen to import.
        from tensorcad.fleet.cli import main as fleet_main

        return fleet_main(argv_list[1:])
    if argv_list and argv_list[0] == "shipd-rebuild":
        # Integration caller for GAP-CAD-C2-SHIPD-REBUILD: the package CLI reaches the
        # ShipD rebuild pipeline (parameter vectors → hull mesh → quality gate → report),
        # so the capability sits on a product entry point and not only on an import.
        from tensorcad.shipd_rebuild import main as shipd_rebuild_main

        return shipd_rebuild_main(argv_list[1:])
    if argv_list and argv_list[0] == "mesh-matrix":
        # Integration caller for GAP-CAD-B2-MESH-FORMAT-MATRIX: the package CLI reaches
        # the six-format round-trip fidelity matrix (write->read in STL/OBJ/VTK/SU2/CGNS/
        # Gmsh over 3 closed bodies), so the capability sits on a product entry point and
        # not only on a module the tests happen to import.
        from tensorcad.mesh_matrix_cli import main as mesh_matrix_main

        return mesh_matrix_main(argv_list[1:])
    args = build_parser().parse_args(argv_list)
    parameters = HullParameters(
        args.length,
        args.beam,
        args.draft,
        args.nx,
        args.nz,
        args.density,
        fore_exponent=args.fore_exponent,
        aft_exponent=args.aft_exponent,
    )
    plan = None

    def fail(stage: str, exc: Exception) -> int:
        """One error contract: humans on stderr, machines on stdout, exit 2."""
        message = f"{type(exc).__name__}: {exc}" if not isinstance(exc, ValueError) else str(exc)
        print(f"tensorcad-hull: {stage} failed: {message}", file=sys.stderr)
        if args.json:
            print(json.dumps({"error": message, "stage": stage}, sort_keys=True))
        return 2

    try:
        if args.target_volume_error is not None:
            plan = resolve_resolution(parameters, target_volume_error=args.target_volume_error)
            if not plan.accepted:
                raise ValueError(
                    f"no grid within the generator caps reaches "
                    f"{100.0 * plan.target_volume_error:g} % volume error "
                    f"(best {100.0 * plan.relative_error:+.3f} % at "
                    f"{plan.parameters.nx}x{plan.parameters.nz})"
                )
            parameters = plan.parameters
        model = generate_hull(parameters)
    except ValueError as exc:
        print(f"tensorcad-hull: invalid model: {exc}", file=sys.stderr)
        if args.json:
            print(json.dumps({"error": str(exc), "stage": "validate"}, sort_keys=True))
        return 2

    # One metadata document, computed once: the convergence estimate regenerates
    # a refined mesh, so paying for it twice (file + stdout) is real work.
    try:
        metadata = model.metadata(with_discretisation=not args.no_convergence)
        if plan is not None:
            metadata["resolution"] = plan.to_dict()
    except Exception as exc:
        return fail("metadata", exc)

    artifacts: dict[str, str] = {}
    if not args.no_export:
        try:
            artifacts = export_hull(
                model,
                args.output,
                metadata=metadata,
                stl=args.stl,
                gate=args.gate or plan is not None,
                gate_tolerance=args.target_volume_error,
            )
        except Exception as exc:
            return fail("export", exc)

    if args.json:
        payload: dict[str, Any] = dict(metadata)
        payload["artifacts"] = artifacts
        try:
            print(json.dumps(payload, indent=2, sort_keys=True))
        except (TypeError, ValueError) as exc:
            return fail("serialise", exc)
    else:
        report = _summary(model)
        report["artifacts"] = artifacts
        print(json.dumps(report, indent=2))
    return 0 if model.validation.passed else 1


if __name__ == "__main__":  # pragma: no cover - module entry point
    raise SystemExit(main(sys.argv[1:]))
