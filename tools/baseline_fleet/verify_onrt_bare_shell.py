"""Compare the complete ONRT hull and its two named side sheets on identical lattices."""
import argparse
import json
import math
from pathlib import Path

from tensorcad.fleet_baseline import (
    build_solid, field_from_points, field_integrals, measure_mesh, sample_mixed_sheet, sample_trimmed_patches,
)
from tensorcad.iges import read_iges
from tools.baseline_fleet.verify_onrt_mixed_patches import SPEC

BASIS = (2211, 2373)
RECORD = Path(__file__).resolve().parents[2] / "docs/benchmarks/onrt-mixed-patches/bare-shell.json"


def dimensions(points, draft):
    """Depth from the stated waterplane before clipping to the nominal keel."""
    wet = [(y, z) for _, y, z in points if z <= draft]
    half_beam = max(abs(y) for y, _ in wet)
    return dict(depth_m=draft-min(z for _, z in wet), beam_m=2*half_beam,
                depth_at_98_percent_beam_m=draft-min(z for y, z in wet if abs(y) >= .98*half_beam))


def measure(path):
    raw = next(r for r in json.loads(SPEC.read_text())["ships"] if r["name"] == "ONRT")
    model = read_iges(str(path))
    if model.sha256 != raw["iges_sha256"]:
        raise ValueError("ONRT geometry digest differs from the declared source")
    factor, draft = raw["geometry_scale"], raw["draft"]
    waterline = raw["waterline_z_file"]
    refs = {r["family"]: r["value"] for r in raw["published_references"]["displacement_volume"]["values"]}
    runs = []
    for density in (2, 8):
        spacing = 1/(factor*density)
        complete, _ = sample_mixed_sheet(model, model.surfaces(), spacing)
        shell, trim = sample_trimmed_patches(model, spacing=spacing, include_boundaries=True, basis_pointers=BASIS)
        if trim["patches_used"] != 2:
            raise ValueError("both bounded side sheets must carry usable samples")
        def physical(points):
            return [(x*factor, y*factor, (z-waterline)*factor+draft) for x,y,z in points]
        all_points, shell_points = physical(complete), physical(shell)
        wet_x = [x for x,y,z in all_points if 0 <= z <= draft and abs(y) > 1e-9]
        lo, hi = min(wet_x), max(wet_x)
        for dx, dz in ((1., .25), (.5, .125)):
            pair = {}
            for name, points in (("complete", all_points), ("bare_shell", shell_points)):
                field = field_from_points(points, draft, dx=dx, dz=dz, min_x=lo, max_x=hi, fit_bounds=True)
                mesh, _ = build_solid(field, ring_points=120, draft=draft)
                stats = measure_mesh(mesh, draft)
                if not (stats["is_watertight"] and stats["is_edge_manifold"]):
                    raise ValueError(f"open mesh for {name} at density {density}")
                vol = stats["volume_m3"]
                pair[name] = dict(mesh_volume_m3=vol, field_volume_m3=field_integrals(field)["volume_m3"],
                                  observed_nodes=field.filled_nodes, interpolated_nodes=field.interpolated_nodes,
                                  watertight=stats["is_watertight"], edge_manifold=stats["is_edge_manifold"],
                                  error_percent={k:100*(vol/v-1) for k,v in refs.items()})
            runs.append(dict(samples_per_metre=density, dx_max_m=dx, dz_max_m=dz, nx=field.nx, nz=field.nz,
                             x_bounds_m=[lo, hi], shell_dimensions=dimensions(shell_points, draft), **pair,
                             volume_change_m3=pair["complete"]["mesh_volume_m3"]-pair["bare_shell"]["mesh_volume_m3"]))
    return dict(iges_sha256=model.sha256, shell_basis_de=list(BASIS), metres_per_unit=factor,
                reference_draft_m=draft, reference_beam_m=raw["beam"], reference_volumes_m3=refs, runs=runs)


def verify(actual, expected):
    if isinstance(expected, dict):
        if actual.keys() != expected.keys():
            raise ValueError("record keys differ")
        for key in expected:
            verify(actual[key], expected[key])
    elif isinstance(expected, list):
        for a,e in zip(actual, expected, strict=True):
            verify(a,e)
    elif isinstance(expected, float):
        if not math.isclose(actual, expected, rel_tol=1e-9, abs_tol=1e-9):
            raise ValueError(f"expected {expected}, got {actual}")
    elif actual != expected:
        raise ValueError(f"expected {expected}, got {actual}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("iges",type=Path)
    parser.add_argument("--check",action="store_true")
    args = parser.parse_args()
    result = measure(args.iges)
    if args.check:
        verify(result,json.loads(RECORD.read_bytes()))
    print(json.dumps(result,indent=2,allow_nan=False))
