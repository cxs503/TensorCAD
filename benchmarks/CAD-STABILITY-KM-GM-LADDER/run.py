#!/usr/bin/env python3
"""Benchmark runner for CAD-STABILITY-KM-GM-LADDER.

Runs the initial-stability (KM/GM) benchmark: a box (exact 12-triangle
triangulation), a hemisphere (lat/lon grid) and a parametric sine-taper hull on
a 3-rung resolution ladder, comparing the mesh-integrated metacentric heights
against the analytic closed forms.

    cd <repo-root>
    python benchmarks/CAD-STABILITY-KM-GM-LADDER/run.py --out runs/case_cad_stability_km_gm

Writes ``result.json`` (TensorBench benchmark-result schema v1.0.0) and
``results.json`` (per-body detail) into the output directory, and the
``verdict.json`` into the benchmark directory (the committed artifact). Prints
the verdict and exits non-zero when a gate breaks.
"""
from __future__ import annotations

import argparse
import datetime
import json
import math
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent

# Add the repo root to the path so we can import tensorcad
sys.path.insert(0, str(REPO_ROOT))

from tensorcad.geometry import Mesh, MeshBuilder
from tensorcad.hull import HullParameters, generate_hull
from tensorcad.hydrostatics_analytic import (
    analytic_hydrostatics,
    taper_integral,
)
from tensorcad.stability import initial_stability

#: How far the declared reference may sit from the closed form before the case
#: is called inconsistent. The declared values are rounded to six decimals, so
#: 1e-6 is generous but far below any tolerance the benchmark cares about.
REF_CONSISTENCY_TOL = 1e-4

#: The benchmark's own identity (matches spec.json benchmark_id).
BENCHMARK_ID = "tensorbench.geometry.stability_km_gm_ladder"
BENCHMARK_VERSION = "1.0.0"
WORKLOAD_ID = "stability_km_gm_ladder"
WORKLOAD_VERSION = "1.0.0"
SCHEMA_VERSION = "1.0.0"


# ---------------------------------------------------------------------------
# reference bodies
# ---------------------------------------------------------------------------
def box(length: float, beam: float, draft: float) -> Mesh:
    """A 10 x 2 x 0.8 m box as an exact 12-triangle closed triangulation."""
    builder = MeshBuilder()
    corner = {}
    for x in (0.0, length):
        for y in (-0.5 * beam, 0.5 * beam):
            for z in (-draft, 0.0):
                corner[(x, y, z)] = builder.add_vertex((x, y, z))

    def quad(p0, p1, p2, p3) -> None:
        a, b, c, d = (corner[point] for point in (p0, p1, p2, p3))
        builder.add_triangle(a, b, c)
        builder.add_triangle(a, c, d)

    lo, hi, top, bottom, right = -0.5 * beam, 0.5 * beam, 0.0, -draft, length
    quad((0.0, lo, bottom), (0.0, hi, bottom), (right, hi, bottom), (right, lo, bottom))
    quad((0.0, lo, top), (right, lo, top), (right, hi, top), (0.0, hi, top))
    quad((0.0, lo, bottom), (right, lo, bottom), (right, lo, top), (0.0, lo, top))
    quad((0.0, hi, bottom), (0.0, hi, top), (right, hi, top), (right, hi, bottom))
    quad((0.0, lo, bottom), (0.0, lo, top), (0.0, hi, top), (0.0, hi, bottom))
    quad((right, lo, bottom), (right, hi, bottom), (right, hi, top), (right, lo, top))
    return builder.build()


def hemisphere(radius: float, n_lat: int, n_lon: int) -> Mesh:
    """A hemisphere of radius ``radius`` as a lat/lon grid (``n_lat`` x ``n_lon``)."""
    from tensorcad import mesh as meshlib

    builder = MeshBuilder()
    rings = []
    for i in range(n_lat):
        theta = 0.5 * math.pi * i / n_lat
        ring = []
        for j in range(n_lon):
            phi = 2.0 * math.pi * j / n_lon
            ring.append(
                builder.add_vertex(
                    (
                        radius * math.cos(theta) * math.cos(phi),
                        radius * math.cos(theta) * math.sin(phi),
                        -radius * math.sin(theta),
                    )
                )
            )
        rings.append(ring)
    pole = builder.add_vertex((0.0, 0.0, -radius))
    for i in range(n_lat - 1):
        upper, lower = rings[i], rings[i + 1]
        for j in range(n_lon):
            j2 = (j + 1) % n_lon
            builder.add_triangle(upper[j], lower[j], lower[j2])
            builder.add_triangle(upper[j], lower[j2], upper[j2])
    last = rings[-1]
    for j in range(n_lon):
        j2 = (j + 1) % n_lon
        builder.add_triangle(last[j], pole, last[j2])
    centre = builder.add_vertex((0.0, 0.0, 0.0))
    for j in range(n_lon):
        j2 = (j + 1) % n_lon
        builder.add_triangle(centre, rings[0][j], rings[0][j2])
    mesh = builder.build()
    if meshlib.total_signed_volume(mesh) < 0.0:
        mesh = Mesh(
            vertices=mesh.vertices,
            faces=tuple((f[0], f[2], f[1]) for f in mesh.faces),
            units=mesh.units,
            coordinate_frame=mesh.coordinate_frame,
        )
    return mesh


def relative(value: float, reference: float) -> float:
    return value / reference - 1.0


def _git_revision() -> str:
    """Best-effort repo revision for the implementation block (never fatal)."""
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=str(REPO_ROOT), capture_output=True, text=True, timeout=5,
        )
        if out.returncode == 0:
            return out.stdout.strip()
    except Exception:
        pass
    return "unknown"


def _git_dirty() -> bool | None:
    try:
        out = subprocess.run(
            ["git", "status", "--porcelain"],
            cwd=str(REPO_ROOT), capture_output=True, text=True, timeout=5,
        )
        return bool(out.stdout.strip())
    except Exception:
        return None


def _artifact_path(path: Path) -> str:
    """Repo-root-relative path when possible, so verdict.json is machine-independent."""
    try:
        return str(Path(path).resolve().relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


# ---------------------------------------------------------------------------
# the measurements
# ---------------------------------------------------------------------------
def measure_box(case: dict) -> dict[str, object]:
    """Exact box: GM must reproduce the rational closed form to round-off."""
    box_p = case["params"]["box"]
    L, B, T, KG = box_p["L_m"], box_p["B_m"], box_p["T_m"], box_p["KG_m"]
    mesh = box(L, B, T)
    result = initial_stability(mesh, kg=KG)
    reference = {
        "gm_transverse": 0.5 * T + B**2 / (12.0 * T) - KG,
        "km_transverse": 0.5 * T + B**2 / (12.0 * T),
    }
    measured = {
        "gm_transverse": result.gm_transverse,
        "km_transverse": result.km_transverse,
        "kb": result.kb,
        "bm_transverse": result.bm_transverse,
        "displacement_volume": result.displacement_volume,
        "waterplane_area": result.waterplane.area,
    }
    rows = {
        name: {
            "measured": measured[name],
            "reference": reference[name],
            "relative_error": relative(measured[name], reference[name]),
        }
        for name in reference
    }
    worst = max(abs(row["relative_error"]) for row in rows.values())
    return {
        "parameters": {"L_m": L, "B_m": B, "T_m": T, "KG_m": KG},
        "mesh": {"faces": len(mesh.faces)},
        "rows": rows,
        "worst_relative_error": worst,
    }


def measure_hemisphere(case: dict) -> dict[str, object]:
    """Hemisphere: two independent integrations (KB from volume, BM from the
    waterplane) must sum to KM = R."""
    hemi = case["params"]["hemisphere"]
    R, n_lat, n_lon = hemi["R_m"], hemi["n_lat"], hemi["n_lon"]
    mesh = hemisphere(R, n_lat, n_lon)
    result = initial_stability(mesh, kg=0.5 * R)
    reference = {
        "km_transverse": R,
        "kb": 5.0 * R / 8.0,
        "bm_transverse": 3.0 * R / 8.0,
    }
    measured = {
        "km_transverse": result.km_transverse,
        "kb": result.kb,
        "bm_transverse": result.bm_transverse,
        "waterplane_area": result.waterplane.area,
        "transverse_second_moment": result.waterplane.transverse_second_moment,
        "displacement_volume": result.displacement_volume,
    }
    rows = {
        name: {
            "measured": measured[name],
            "reference": reference[name],
            "relative_error": relative(measured[name], reference[name]),
        }
        for name in reference
    }
    worst = max(abs(row["relative_error"]) for row in rows.values())
    return {
        "parameters": {"R_m": R, "n_lat": n_lat, "n_lon": n_lon},
        "mesh": {"faces": len(mesh.faces)},
        "rows": rows,
        "worst_relative_error": worst,
    }


def measure_hull_ladder(case: dict) -> dict[str, object]:
    """Parametric sine-taper hull on a 3-rung grid ladder: GM must converge to
    the analytic closed form (I_T = (B³L/12)·taper_integral(3e), KB = 0.6T)."""
    hull = case["params"]["hull"]
    L, B, T = hull["L_m"], hull["B_m"], hull["T_m"]
    e, KG = hull["breadth_exponent"], hull["KG_m"]
    grids = case["params"]["grids"]

    # Analytic reference: I_T through the Beta integral, KB = 0.6 T.
    inertia_t = (B**3 * L / 12.0) * taper_integral(3 * e)
    analytic = analytic_hydrostatics(HullParameters(length=L, beam=B, draft=T))
    volume = analytic.displacement_volume
    kb = 0.6 * T
    bm_t = inertia_t / volume
    km_t = kb + bm_t
    gm_ref = km_t - KG

    levels = []
    for nx, nz in grids:
        mesh = generate_hull(HullParameters(length=L, beam=B, draft=T, nx=nx, nz=nz)).mesh
        result = initial_stability(mesh, kg=KG)
        levels.append(
            {
                "nx": nx,
                "nz": nz,
                "step": 1.0 / (nx - 1),
                "gm_transverse": result.gm_transverse,
                "gm_reference": gm_ref,
                "gm_transverse_error": relative(result.gm_transverse, gm_ref),
                "km_transverse": result.km_transverse,
                "km_reference": km_t,
                "km_transverse_error": relative(result.km_transverse, km_t),
                "waterplane_area": result.waterplane.area,
                "waterplane_area_error": relative(result.waterplane.area, analytic.waterplane_area),
                "displacement_volume": result.displacement_volume,
                "displacement_volume_error": relative(result.displacement_volume, volume),
            }
        )

    # Monotonicity: |GM error| must decrease rung-to-rung.
    gm_errors = [abs(level["gm_transverse_error"]) for level in levels]
    monotonic = all(
        gm_errors[i] >= gm_errors[i + 1] for i in range(len(gm_errors) - 1)
    )

    return {
        "parameters": {"L_m": L, "B_m": B, "T_m": T, "breadth_exponent": e, "KG_m": KG},
        "reference": {
            "displacement_volume": volume,
            "waterplane_area": analytic.waterplane_area,
            "kb": kb,
            "bm_transverse": bm_t,
            "km_transverse": km_t,
            "gm_transverse": gm_ref,
        },
        "levels": levels,
        "monotonic": monotonic,
    }


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def run_benchmark(out_dir: str) -> int:
    case_path = Path(__file__).parent / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    rel_tol = case["tolerance"]["rel_tol"]

    # ---- reference consistency: the declared refs must be the closed forms ----
    declared = {r["quantity"]: r["value"] for r in case["ref"]}
    closed_forms = {
        "box_GM_T": 0.5 * case["params"]["box"]["T_m"]
        + case["params"]["box"]["B_m"] ** 2 / (12.0 * case["params"]["box"]["T_m"])
        - case["params"]["box"]["KG_m"],
        "hemisphere_KM_T": case["params"]["hemisphere"]["R_m"],
        "hull_GM_T_finest": None,  # filled below from the analytic hull
    }
    hull = case["params"]["hull"]
    inertia_t = (hull["B_m"] ** 3 * hull["L_m"] / 12.0) * taper_integral(3 * hull["breadth_exponent"])
    analytic = analytic_hydrostatics(HullParameters(length=hull["L_m"], beam=hull["B_m"], draft=hull["T_m"]))
    closed_forms["hull_GM_T_finest"] = (
        0.6 * hull["T_m"] + inertia_t / analytic.displacement_volume - hull["KG_m"]
    )

    reference_consistent = True
    reference_mismatch = {}
    for key, value in declared.items():
        closed = closed_forms.get(key)
        if closed is None or abs(value - closed) > REF_CONSISTENCY_TOL * abs(closed):
            reference_consistent = False
            reference_mismatch[key] = {"declared": value, "closed_form": closed}

    started_at = datetime.datetime.now(datetime.timezone.utc).isoformat()
    t0 = time.monotonic()

    # ---- measure ----
    box_result = measure_box(case)
    hemi_result = measure_hemisphere(case)
    hull_result = measure_hull_ladder(case)

    # ---- assemble ref / got / rel_error ----
    ref = {
        "box_GM_T": declared["box_GM_T"],
        "hemisphere_KM_T": declared["hemisphere_KM_T"],
        "hull_GM_T_finest": declared["hull_GM_T_finest"],
    }
    got = {
        "box_GM_T": box_result["rows"]["gm_transverse"]["measured"],
        "hemisphere_KM_T": hemi_result["rows"]["km_transverse"]["measured"],
        "hull_GM_T_finest": hull_result["levels"][-1]["gm_transverse"],
    }
    rel_error = {
        "box_GM_T": box_result["rows"]["gm_transverse"]["relative_error"],
        "hemisphere_KM_T": hemi_result["rows"]["km_transverse"]["relative_error"],
        "hull_GM_T_finest": hull_result["levels"][-1]["gm_transverse_error"],
    }
    abs_rel_error = {k: abs(v) for k, v in rel_error.items()}

    # ---- gate: all three finest-rung quantities within rel_tol ----
    all_pass = True
    for key, err in abs_rel_error.items():
        if err > rel_tol:
            all_pass = False
            print(f"FAIL: {key} abs_rel_error={err:.6f} > {rel_tol}")

    # The hull ladder must also be monotonic (convergence, not just smallness).
    if not hull_result["monotonic"]:
        all_pass = False
        print("FAIL: hull GM error is not monotonic rung-to-rung")

    if not reference_consistent:
        all_pass = False
        print(f"FAIL: declared reference disagrees with the closed form: {reference_mismatch}")

    verdict = "PASS" if all_pass else "FAIL"
    max_abs_rel_err_finest = max(abs_rel_error.values())

    ended_at = datetime.datetime.now(datetime.timezone.utc).isoformat()
    duration_seconds = time.monotonic() - t0

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # ---- verdict.json (committed artifact: written into the benchmark dir) ----
    verdict_data = {
        "mission_id": "m30551",
        "round": 1,
        "verdict": verdict,
        "ref": ref,
        "got": got,
        "rel_error": rel_error,
        "abs_rel_error": abs_rel_error,
        "tolerance": {
            "rel_tol": rel_tol,
            "quantity": case["tolerance"]["quantity"],
            "note": case["tolerance"]["note"],
        },
        "max_abs_rel_error_KM_GM_at_finest_rung": max_abs_rel_err_finest,
        "hull_ladder": {
            "monotonic": hull_result["monotonic"],
            "rungs": [
                {
                    "grid": f"{level['nx']}x{level['nz']}",
                    "gm_transverse": level["gm_transverse"],
                    "gm_transverse_error": level["gm_transverse_error"],
                    "km_transverse": level["km_transverse"],
                    "km_transverse_error": level["km_transverse_error"],
                }
                for level in hull_result["levels"]
            ],
        },
        "reference_source": "case.json (closed forms in docs/stability.md, independently re-derived in this harness)",
        "reference_consistency": {
            "consistent": reference_consistent,
            "tolerance_rel": REF_CONSISTENCY_TOL,
            "mismatch": reference_mismatch,
        },
        "repro_cmd": f"python {Path(__file__).name} --out {out_dir}",
        "artifacts": [
            _artifact_path(out_path / "result.json"),
            _artifact_path(out_path / "results.json"),
            _artifact_path(Path(__file__).parent / "verdict.json"),
        ],
        "notes": (
            f"Verdict: {verdict}. Box GM is exact (rel err {rel_error['box_GM_T']:.2e}); "
            f"hemisphere KM at 32x64 is {rel_error['hemisphere_KM_T']:+.4%}; "
            f"hull GM at the finest rung (81x25) is {rel_error['hull_GM_T_finest']:+.4%}. "
            f"Max abs rel error of KM/GM at the finest rung = {max_abs_rel_err_finest:.4f} "
            f"(bar {rel_tol}). Hull ladder monotonic: {hull_result['monotonic']}."
        ),
    }

    # ---- result.json (TensorBench benchmark-result schema v1.0.0) ----
    metric_entries = [
        {
            "name": "box_GM_T",
            "value": got["box_GM_T"],
            "unit": "m",
            "kind": "measured",
            "aggregation": "single_run",
            "better": "target",
            "method": "initial_stability on the exact 12-triangle box mesh (tensorcad.stability)",
            "samples": [got["box_GM_T"]],
        },
        {
            "name": "hemisphere_KM_T",
            "value": got["hemisphere_KM_T"],
            "unit": "m",
            "kind": "measured",
            "aggregation": "single_run",
            "better": "target",
            "method": "initial_stability on the 32x64 lat/lon hemisphere mesh (tensorcad.stability)",
            "samples": [got["hemisphere_KM_T"]],
        },
        {
            "name": "hull_GM_T_finest",
            "value": got["hull_GM_T_finest"],
            "unit": "m",
            "kind": "measured",
            "aggregation": "ladder_finest_rung",
            "better": "target",
            "method": "initial_stability on the 81x25 parametric sine-taper hull (tensorcad.stability)",
            "samples": [level["gm_transverse"] for level in hull_result["levels"]],
        },
        {
            "name": "max_abs_rel_error_KM_GM_at_finest_rung",
            "value": max_abs_rel_err_finest,
            "unit": "dimensionless",
            "kind": "derived",
            "aggregation": "single_run",
            "better": "lower",
            "method": "max over |got-ref|/|ref| of box_GM_T, hemisphere_KM_T and hull_GM_T_finest",
        },
    ]

    acceptance_criteria = [
        {
            "criterion_id": "max_rel_err_finest_rung",
            "metric": "max_abs_rel_error_KM_GM_at_finest_rung",
            "comparator": "<=",
            "threshold": rel_tol,
            "unit": "dimensionless",
            "rationale": "Predeclared rel_tol = 0.02; see case.json tolerance and spec.json",
            "value": max_abs_rel_err_finest,
            "passed": max_abs_rel_err_finest <= rel_tol,
            "state": "passed" if max_abs_rel_err_finest <= rel_tol else "failed",
        },
        {
            "criterion_id": "hull_ladder_monotonic",
            "metric": "hull_ladder.monotonic",
            "comparator": "==",
            "threshold": True,
            "unit": "boolean",
            "rationale": "The 3-rung ladder must show |GM error| decreasing rung-to-rung (convergence)",
            "value": hull_result["monotonic"],
            "passed": hull_result["monotonic"],
            "state": "passed" if hull_result["monotonic"] else "failed",
        },
    ]

    result_data = {
        "schema": SCHEMA_VERSION,
        "benchmark": {
            "benchmark_id": BENCHMARK_ID,
            "name": case["title"],
            "version": BENCHMARK_VERSION,
        },
        "workload": {
            "workload_id": WORKLOAD_ID,
            "version": WORKLOAD_VERSION,
            "command": ["python3", str(Path(__file__).name), "--out", out_dir],
            "cwd": ".",
        },
        "run": {
            "started_at": started_at,
            "ended_at": ended_at,
            "duration_seconds": duration_seconds,
            "platform": platform.platform(),
            "python": platform.python_version(),
            "git_revision": _git_revision(),
            "git_dirty": _git_dirty(),
            "host": os.uname().nodename if hasattr(os, "uname") else "unknown",
        },
        "metrics": metric_entries,
        "acceptance": {
            "criteria": acceptance_criteria,
            "verdict": verdict,
        },
    }

    # ---- results.json (per-body detail) ----
    results_detail = {
        "box": box_result,
        "hemisphere": hemi_result,
        "hull": hull_result,
        "ref": ref,
        "got": got,
        "rel_error": rel_error,
        "abs_rel_error": abs_rel_error,
        "verdict": verdict,
    }

    (out_path / "result.json").write_text(json.dumps(result_data, indent=2, sort_keys=True) + "\n")
    (out_path / "results.json").write_text(json.dumps(results_detail, indent=2, sort_keys=True) + "\n")
    (Path(__file__).parent / "verdict.json").write_text(json.dumps(verdict_data, indent=2, sort_keys=True) + "\n")

    # ---- console ----
    print(f"[stability-km-gm] box GM_T          {got['box_GM_T']:.9f} m  (ref {ref['box_GM_T']}, rel {rel_error['box_GM_T']:+.2e})")
    print(f"[stability-km-gm] hemisphere KM_T   {got['hemisphere_KM_T']:.9f} m  (ref {ref['hemisphere_KM_T']}, rel {rel_error['hemisphere_KM_T']:+.4%})")
    for level in hull_result["levels"]:
        print(
            f"[stability-km-gm] hull {level['nx']:>3}x{level['nz']:<3} GM {level['gm_transverse']:.6f} m "
            f"(ref {level['gm_reference']:.6f}, rel {level['gm_transverse_error']:+.4%})"
        )
    print(f"[stability-km-gm] max abs rel err (finest rung) {max_abs_rel_err_finest:.4f}  bar {rel_tol}")
    print(f"[stability-km-gm] VERDICT {verdict}")

    return 0 if verdict == "PASS" else 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/case_cad_stability_km_gm", help="output directory")
    args = parser.parse_args()
    return run_benchmark(args.out)


if __name__ == "__main__":
    raise SystemExit(main())
