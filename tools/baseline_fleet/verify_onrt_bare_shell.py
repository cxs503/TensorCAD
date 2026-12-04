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


def held_out_errors(sampled, interpolation="linear"):
    """Leave each fourth longitudinal column out and predict directly measured ordinates.

    Neighbours must be independently observed on the same waterline. Ends without
    a bracket are counted but not scored. All distances and errors are in metres.
    """
    from bisect import bisect_left
    from tensorcad.fleet_baseline import _fill_interior_holes

    errors, nearest_errors, gaps = [], [], []
    unbracketed = 0
    for fold in range(4):
        grid = [[value if i % 4 != fold else 0. for value in column]
                for i, column in enumerate(sampled.b)]
        seen = [[value > 0. for value in column] for column in grid]
        _fill_interior_holes(grid, seen, interpolation)
        for k in range(sampled.nz):
            known = [i for i in range(sampled.nx) if seen[i][k]]
            for i in range(fold, sampled.nx, 4):
                target = sampled.b[i][k]
                if target <= 0.:
                    continue
                upper = bisect_left(known,i)
                if not 0 < upper < len(known):
                    unbracketed += 1
                    continue
                left,right = known[upper-1],known[upper]
                nearest = left if i-left <= right-i else right
                errors.append(grid[i][k]-target)
                nearest_errors.append(sampled.b[nearest][k]-target)
                gaps.append((right-left)*sampled.dx)
    n = len(errors)
    if n + unbracketed != sampled.filled_nodes:
        raise ValueError("held-out folds do not cover the direct observations")
    result = dict(scored=n, unbracketed=unbracketed)
    if n:
        result[f"{interpolation}_rms_m"] = math.sqrt(math.fsum(e*e for e in errors)/n)
        result.update(
            nearest_rms_m=math.sqrt(math.fsum(e*e for e in nearest_errors)/n),
            signed_mean_error_m=math.fsum(errors)/n,
            largest_absolute_error_m=max(map(abs, errors)),
            widest_bracket_m=max(gaps),
        )
    return result


def interpolation_budget(points, field, draft, dx, dz, lo, hi, *, with_holdouts=False, interpolation="linear"):
    sampled = field_from_points(points, draft, dx=dx, dz=dz, min_x=lo, max_x=hi,
                                fit_bounds=True, fill_longitudinal_gaps=False)
    observed_volume = field_integrals(sampled)["volume_m3"]
    filled_volume = field_integrals(field)["volume_m3"]
    contributions = []
    for i in range(field.nx):
        wx = .5 if i in (0, field.nx-1) else 1.
        for k in range(field.nz):
            increment = field.b[i][k] - sampled.b[i][k]
            if increment:
                if increment < 0 or sampled.b[i][k] != 0.:
                    raise ValueError("interpolation must preserve directly observed half-breadths")
                wz = .5 if k in (0, field.nz-1) else 1.
                contributions.append(2.*field.dx*field.dz*wx*wz*increment)
    added = math.fsum(contributions)
    if len(contributions) != field.interpolated_nodes or not math.isclose(
            observed_volume + added, filled_volume, rel_tol=1.e-12, abs_tol=1.e-10):
        raise ValueError("nodal contributions do not close the integrated volume budget")
    result = dict(observed_volume_m3=observed_volume, filled_node_contribution_m3=added,
                filled_volume_fraction=added/filled_volume, nodal_terms=len(contributions))
    if with_holdouts:
        result["held_out"] = held_out_errors(sampled, interpolation)
    return result


def regional_envelope(complete, bare):
    """Allocate the full-minus-side-sheet volume integral to trapezoidal nodes."""
    full, shell = complete[0], bare[0]
    def lattice(f):
        return f.x0, f.dx, f.dz, f.nx, f.nz
    if any(lattice(f) != lattice(full) for f in (*complete, *bare)):
        raise ValueError("both envelopes and both direct fields must share a lattice")
    bins = [[] for _ in range(8)]
    by_support = {name: [] for name in ("both_direct", "complete_direct", "shell_direct", "neither_direct")}
    labels = {(True,True): "both_direct", (True,False): "complete_direct",
              (False,True): "shell_direct", (False,False): "neither_direct"}
    for i in range(full.nx):
        station = min(3, 4*i//(full.nx-1))
        wx = .5 if i in (0, full.nx-1) else 1.
        for k in range(full.nz):
            band = min(1, 2*k//(full.nz-1))
            wz = .5 if k in (0,full.nz-1) else 1.
            volume = 2.*full.dx*full.dz*wx*wz*(full.b[i][k]-shell.b[i][k])
            bins[2*station+band].append(volume)
            key = (complete[1].b[i][k] > 0., bare[1].b[i][k] > 0.)
            by_support[labels[key]].append(volume)
    regions = [math.fsum(values) for values in bins]
    support = {key: math.fsum(values) for key,values in by_support.items()}
    direct = field_integrals(full)["volume_m3"]-field_integrals(shell)["volume_m3"]
    for subtotal in (math.fsum(regions),sum(support.values())):
        if not math.isclose(subtotal, direct, abs_tol=1.e-8, rel_tol=1.e-12):
            raise ValueError("regional envelope contributions do not close")
    return dict(field_difference_m3=direct, quarter_band_m3=regions, support_m3=support)


def measure(path, *, with_fill_budget=False, with_holdouts=False, interpolation="linear", with_regions=False, with_sheet_groups=False):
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
        complete, mixed = sample_mixed_sheet(model, model.surfaces(), spacing)
        shell, trim = sample_trimmed_patches(model, spacing=spacing, include_boundaries=True, basis_pointers=BASIS)
        if trim["patches_used"] != 2:
            raise ValueError("both bounded side sheets must carry usable samples")
        def physical(points):
            return [(x*factor, y*factor, (z-waterline)*factor+draft) for x,y,z in points]
        all_points, shell_points = physical(complete), physical(shell)
        selections = [("complete", all_points), ("bare_shell", shell_points)]
        if with_sheet_groups:
            bounded, metadata = sample_trimmed_patches(model, spacing=spacing, include_boundaries=True)
            if metadata["patches_used"] != mixed["patches_total"]:
                raise ValueError("all trimmed patches are required for this comparison")
            selections.append(("all_bounded", physical(bounded)))
        wet_x = [x for x,y,z in all_points if 0 <= z <= draft and abs(y) > 1e-9]
        lo, hi = min(wet_x), max(wet_x)
        for dx, dz in ((1., .25), (.5, .125)):
            pair = {}
            fields = {}
            for name, points in selections:
                field = field_from_points(points, draft, dx=dx, dz=dz, min_x=lo, max_x=hi, fit_bounds=True,
                                          interpolation=interpolation)
                if with_regions or with_sheet_groups:
                    direct = field_from_points(points, draft, dx=dx, dz=dz, min_x=lo, max_x=hi,
                                               fit_bounds=True, fill_longitudinal_gaps=False)
                    fields[name] = (field, direct)
                mesh, _ = build_solid(field, ring_points=120, draft=draft)
                stats = measure_mesh(mesh, draft)
                if not (stats["is_watertight"] and stats["is_edge_manifold"]):
                    raise ValueError(f"open mesh for {name} at density {density}")
                vol = stats["volume_m3"]
                pair[name] = dict(mesh_volume_m3=vol, field_volume_m3=field_integrals(field)["volume_m3"],
                                  observed_nodes=field.filled_nodes, interpolated_nodes=field.interpolated_nodes,
                                  watertight=stats["is_watertight"], edge_manifold=stats["is_edge_manifold"],
                                  error_percent={k:100*(vol/v-1) for k,v in refs.items()})
                if with_fill_budget or with_holdouts:
                    pair[name]["interpolation"] = interpolation_budget(points, field, draft, dx, dz, lo, hi,
                                                                       with_holdouts=with_holdouts, interpolation=interpolation)
            if with_regions or with_sheet_groups:
                def difference(upper, lower):
                    budget = regional_envelope(fields[upper], fields[lower])
                    mesh_delta = pair[upper]["mesh_volume_m3"] - pair[lower]["mesh_volume_m3"]
                    budget["mesh_minus_field_difference_m3"] = mesh_delta - budget["field_difference_m3"]
                    return budget

                pair["regions"] = difference("complete", "bare_shell")
                if with_sheet_groups:
                    bounded = difference("all_bounded", "bare_shell")
                    free = difference("complete", "all_bounded")
                    for x, y, total in zip(bounded["quarter_band_m3"], free["quarter_band_m3"],
                                           pair["regions"]["quarter_band_m3"], strict=True):
                        if not math.isclose(x+y, total, abs_tol=1.e-9, rel_tol=1.e-12):
                            raise ValueError("component increments do not close in a regional bin")
                    pair["sheet_groups"] = dict(bounded_minus_shell=bounded, complete_minus_bounded=free,
                                                trimmed_faces=mixed["patches_total"],
                                                independent_free_surfaces=mixed["independent_free_surfaces"])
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
    parser.add_argument("--sheet-groups", action="store_true", help="insert all bounded IGES faces between the side sheets and the complete envelope")
    parser.add_argument("--regions", action="store_true", help="attribute the default envelope difference by position and sampling support")
    parser.add_argument("--hermite", action="store_true", help="validate shape-preserving cubic waterlines and displacement")
    parser.add_argument("--holdouts", action="store_true", help="score the normal fill rule on withheld observed columns")
    parser.add_argument("--fill-budget", action="store_true", help="compare sampled versus interpolated contributions to the volume integral")
    parser.add_argument("--check",action="store_true")
    args = parser.parse_args()
    if (args.regions or args.sheet_groups) and (args.hermite or args.fill_budget or args.holdouts):
        parser.error("regional studies use the default linear envelope study")
    result = measure(args.iges, with_regions=args.regions, with_sheet_groups=args.sheet_groups, with_fill_budget=args.fill_budget, with_holdouts=args.holdouts or args.hermite,
                     interpolation="hermite" if args.hermite else "linear")
    if args.check:
        record = RECORD.with_name("fill-volume.json") if args.fill_budget else RECORD
        if args.holdouts:
            record = RECORD.with_name("held-out-waterlines.json")
        if args.hermite:
            record = RECORD.with_name("hermite-waterlines.json")
        if args.regions:
            record = RECORD.with_name("regional-envelope.json")
        if args.sheet_groups:
            record = RECORD.with_name("bounded-sheets.json")
        verify(result,json.loads(record.read_bytes()))
    print(json.dumps(result,indent=2,allow_nan=False))
