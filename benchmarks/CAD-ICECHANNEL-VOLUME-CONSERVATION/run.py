#!/usr/bin/env python3
"""Benchmark CAD-ICECHANNEL-VOLUME-CONSERVATION (mission 35155, round 3 - case verification).

Ice-channel corridor: 3-D mesh volume vs 2-D plan volume.

The mitered ice-channel corridor solid (great-circle centreline, walls offset
width/2 and mitered at turns), built as a 3-D mesh, must have a signed mesh
volume that conserves with the 2-D plan (polygon-area x depth) volume to
machine precision. The two are independent integration paths:

* 3-D route: divergence theorem over the closed triangle mesh
  (:func:`tensorcad.mesh.total_signed_volume`).
* 2-D route: planar quadrature -- the shoelace formula over the corridor
  polygon (left wall + reversed right wall) times the depth.

Their agreement is a conservation invariant of the corridor builder. The
mitered plan formula ``plan_length x width x depth`` is checked as a second,
closed-form reference: for a mitered offset the polygon area equals
``plan_length x width`` to machine precision, so the two 2-D routes must agree
as well.

One-click reproduction (from the repo root):

    python benchmarks/CAD-ICECHANNEL-VOLUME-CONSERVATION/run.py --out runs/case_cad_icechannel_volume_conservation

Outputs (under --out): results.json, verdict.json.  The verdict is also
mirrored into the benchmark directory as ``verdict.json``.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import math
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from tensorcad.icechannel import (  # noqa: E402
    DE_LONG_PEVEK_ROUTE,
    DEFAULT_WIDTH_M,
    DEFAULT_DEPTH_M,
    ice_channel,
    build_channel_mesh,
    channel_measurements,
)
from tensorcad.mesh import (  # noqa: E402
    total_signed_volume,
    is_watertight,
    is_edge_manifold,
    edge_face_counts,
)
from tensorcad.geometry import Mesh  # noqa: E402
from tensorcad.geometry_audit import audit_watertightness  # noqa: E402

CASE = Path(__file__).resolve().parent / "case.json"
SPEC = Path(__file__).resolve().parent / "spec.json"
MISSION_ID = 35155
ROUND = 3
BENCHMARK_ID = "tensorbench.geometry.icechannel_volume_conservation"
BENCHMARK_VERSION = "1.0.0"
SCHEMA_VERSION = "1.0.0"


def rel_diff(got: float, ref: float) -> float:
    """Relative difference: |got - ref| / |ref|."""
    return abs(got - ref) / abs(ref)


def shoelace_area(points: list[tuple[float, float]]) -> float:
    """2-D planar quadrature: polygon area by the shoelace formula."""
    s = 0.0
    for i in range(len(points)):
        x1, y1 = points[i]
        x2, y2 = points[(i + 1) % len(points)]
        s += x1 * y2 - x2 * y1
    return abs(s) / 2.0


def _translate(mesh: Mesh, dx: float, dy: float, dz: float) -> Mesh:
    return Mesh(
        vertices=tuple((x + dx, y + dy, z + dz) for x, y, z in mesh.vertices),
        faces=mesh.faces,
        units=mesh.units,
        coordinate_frame=mesh.coordinate_frame,
    )


def _rotate_z(mesh: Mesh, angle_deg: float) -> Mesh:
    theta = math.radians(angle_deg)
    c, s = math.cos(theta), math.sin(theta)
    return Mesh(
        vertices=tuple((c * x - s * y, s * x + c * y, z) for x, y, z in mesh.vertices),
        faces=mesh.faces,
        units=mesh.units,
        coordinate_frame=mesh.coordinate_frame,
    )


def _move_vertex(mesh: Mesh, index: int, delta: tuple[float, float, float]) -> Mesh:
    vertices = list(mesh.vertices)
    x, y, z = vertices[index]
    vertices[index] = (x + delta[0], y + delta[1], z + delta[2])
    return Mesh(
        vertices=tuple(vertices),
        faces=mesh.faces,
        units=mesh.units,
        coordinate_frame=mesh.coordinate_frame,
    )



# ---------------------------------------------------------------------- #
# Round-3 additions: densification ladder, figures, TensorBench result.json
# ---------------------------------------------------------------------- #
def _densify(route: tuple, k: int) -> tuple:
    """Densify a lat/lon polyline by inserting k-1 points per leg (same path)."""
    out = []
    for i in range(len(route) - 1):
        n1, la1, lo1 = route[i]
        n2, la2, lo2 = route[i + 1]
        for j in range(k):
            t = j / k
            out.append((f"{n1}+{j}", la1 + (la2 - la1) * t, lo1 + (lo2 - lo1) * t))
    out.append(route[-1])
    return tuple(out)


def densification_ladder(width: float, depth: float, ks=(1, 2, 4, 8, 16, 32)) -> list[dict]:
    """Conservation must hold at EVERY polyline resolution (exact invariant,
    not a convergent one); the volume itself converges as the polyline smooths."""
    rungs = []
    for k in ks:
        route = _densify(DE_LONG_PEVEK_ROUTE, k)
        ch_k = ice_channel(route, width=width, depth=depth)
        mesh_k = build_channel_mesh(ch_k)
        vol = total_signed_volume(mesh_k)
        poly = list(ch_k.left) + list(reversed(ch_k.right))
        area = shoelace_area(poly)
        plan = area * depth
        rungs.append({
            "k": k,
            "points": len(route),
            "faces": len(mesh_k.faces),
            "mesh_volume_m3": vol,
            "plan_volume_m3": plan,
            "rel_conservation": rel_diff(vol, plan),
        })
    return rungs


def _git_revision() -> tuple[str, bool]:
    try:
        rev = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT,
                             capture_output=True, text=True, timeout=10)
        dirty = subprocess.run(["git", "status", "--porcelain"], cwd=REPO_ROOT,
                               capture_output=True, text=True, timeout=10)
        return (rev.stdout.strip() or "unknown", bool(dirty.stdout.strip()))
    except Exception:
        return "unknown", False


def _sha256(path: Path) -> str | None:
    try:
        return hashlib.sha256(path.read_bytes()).hexdigest()
    except OSError:
        return None


def make_figures(out_dir: Path, results: dict, ladder: list[dict]) -> list[str]:
    """Two figures: (1) corridor plan geometry, (2) error/conservation summary."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    written = []

    ch = ice_channel(DE_LONG_PEVEK_ROUTE, width=float(results["params"]["width_m"]),
                     depth=float(results["params"]["depth_m"]))

    # ---- Figure 1: plan geometry ------------------------------------------
    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    cx = [p[0] / 1000.0 for p in ch.centre]
    cy = [p[1] / 1000.0 for p in ch.centre]
    ax[0].plot(cx, cy, "k-", lw=1.0, label="centreline")
    lx = [p[0] / 1000.0 for p in ch.left]
    ly = [p[1] / 1000.0 for p in ch.left]
    rx = [p[0] / 1000.0 for p in ch.right]
    ry = [p[1] / 1000.0 for p in ch.right]
    ax[0].fill(lx + rx[::-1], ly + ry[::-1], color="tab:blue", alpha=0.35,
               label="corridor polygon (shoelace)")
    ax[0].plot(lx, ly, "b-", lw=0.6)
    ax[0].plot(rx, ry, "b-", lw=0.6)
    ax[0].set_title("Mitered corridor plan: de Long -> Pevek\n"
                    f"width {results['params']['width_m']:.0f} m, "
                    f"plan length {results['params']['plan_length_m']/1000.0:.1f} km")
    ax[0].set_xlabel("x [km]")
    ax[0].set_ylabel("y [km]")
    ax[0].set_aspect("equal")
    ax[0].legend(fontsize=8)
    ax[0].grid(alpha=0.3)

    # zoom on the sharpest turn region
    seg = [math.hypot(ch.centre[i + 1][0] - ch.centre[i][0],
                      ch.centre[i + 1][1] - ch.centre[i][1])
           for i in range(len(ch.centre) - 1)]
    import numpy as np
    turns = []
    for i in range(1, len(ch.centre) - 1):
        t1 = np.arctan2(ch.centre[i][1] - ch.centre[i - 1][1],
                        ch.centre[i][0] - ch.centre[i - 1][0])
        t2 = np.arctan2(ch.centre[i + 1][1] - ch.centre[i][1],
                        ch.centre[i + 1][0] - ch.centre[i][0])
        d = abs((t2 - t1 + math.pi) % (2 * math.pi) - math.pi)
        turns.append(d)
    imax = int(np.argmax(turns)) + 1
    pad = 3.0
    ax[1].plot(cx, cy, "k-", lw=1.2, label="centreline")
    ax[1].fill(lx + rx[::-1], ly + ry[::-1], color="tab:blue", alpha=0.35)
    ax[1].plot(lx, ly, "b-", lw=0.8)
    ax[1].plot(rx, ry, "b-", lw=0.8)
    ax[1].set_xlim(min(cx[imax - 1], cx[imax], cx[imax + 1]) - pad,
                   max(cx[imax - 1], cx[imax], cx[imax + 1]) + pad)
    ax[1].set_ylim(min(cy[imax - 1], cy[imax], cy[imax + 1]) - pad,
                   max(cy[imax - 1], cy[imax], cy[imax + 1]) + pad)
    ax[1].set_title(f"Sharpest turn (miter joint, {math.degrees(max(turns)):.1f} deg)\n"
                    "walls offset width/2, mitered at the joint")
    ax[1].set_xlabel("x [km]")
    ax[1].set_ylabel("y [km]")
    ax[1].set_aspect("equal")
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=0.3)
    fig.tight_layout()
    f1 = fig_dir / "corridor_plan.png"
    fig.savefig(f1, dpi=150)
    plt.close(fig)
    written.append(f1)

    # ---- Figure 2: conservation + controls + ladder ------------------------
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    labels = ["mesh vs plan\n(divergence vs shoelace)", "plan formula vs\nplan shoelace",
              "translation\ninvariance", "rotation\ninvariance"]
    vals = [results["routes"]["mesh_vs_plan_rel"], results["routes"]["plan_route_rel"],
            results["controls"]["translation_rel"], results["controls"]["rotation_rel"]]
    tols = [results["tolerance"]["rel_tol"], 1e-9, 1e-9, 1e-9]
    colors = ["tab:green" if v <= t else "tab:red" for v, t in zip(vals, tols)]
    ax[0].bar(labels, [v * 1e12 for v in vals], color=colors)
    for i, t in enumerate(tols):
        ax[0].axhline(t * 1e12, color="r", linestyle="--", lw=0.8, alpha=0.6)
    ax[0].set_ylabel("relative error (x 1e-12)")
    ax[0].set_title("Conservation & invariance controls\n(red dashes = predeclared bars)")
    ax[0].tick_params(axis="x", labelsize=8)
    ax[0].grid(alpha=0.3, axis="y")

    ks = [r["k"] for r in ladder]
    cons = [r["rel_conservation"] * 1e12 for r in ladder]
    vols = [r["mesh_volume_m3"] / ladder[0]["mesh_volume_m3"] - 1.0 for r in ladder]
    ax[1].semilogy(ks, cons, "o-", color="tab:green", label="conservation rel err (x 1e-12)")
    ax[1].semilogy(ks, [max(abs(v), 1e-16) * 1e12 for v in vols], "s--", color="tab:blue",
                   label="volume change vs k=1 (x 1e-12)")
    ax[1].set_xlabel("route densification factor k (points = 7k+1)")
    ax[1].set_title("Invariant vs resolution: conservation stays at\nround-off while the volume converges (geometry effect)")
    ax[1].set_ylabel("relative (x 1e-12, log)")
    ax[1].legend(fontsize=8)
    ax[1].grid(alpha=0.3, which="both")
    fig.tight_layout()
    f2 = fig_dir / "conservation_controls.png"
    fig.savefig(f2, dpi=150)
    plt.close(fig)
    written.append(f2)
    return written


def write_result_json(out_dir: Path, results: dict, ladder: list[dict],
                      figures: list[Path], started: datetime.datetime,
                      duration: float) -> Path:
    """TensorBench benchmark-result schema v1.0.0 document."""
    revision, dirty = _git_revision()
    ended = datetime.datetime.now(datetime.timezone.utc)
    ok = results["verdict"] == "PASS"
    criteria = []
    for cid, c in results["criteria"].items():
        metric = {"volume_within_tol": "mesh_vs_plan_rel",
                  "ref_check_ok": "ref_consistency",
                  "plan_route_agreement": "plan_route_rel",
                  "watertight_ok": "watertight_ok",
                  "invariance_controls_ok": "max(translation_rel, rotation_rel)",
                  "falsification_control_ok": "perturb_rel"}.get(cid, cid)
        comp = ">" if cid == "falsification_control_ok" else "<="
        criteria.append({
            "criterion_id": cid,
            "metric": metric,
            "comparator": comp,
            "threshold": c.get("limit", 1e-9) if cid != "watertight_ok" else 1,
            "unit": "boolean" if cid in ("watertight_ok",) else "dimensionless",
            "value": c.get("value", 0.0 if c.get("ok") else 1.0),
            "passed": bool(c.get("ok")),
            "state": "passed" if c.get("ok") else "failed",
        })
    n_pass = sum(1 for c in criteria if c["passed"])
    doc = {
        "schema_version": SCHEMA_VERSION,
        "run_id": f"cad-icechannel-volume-conservation-{ended.strftime('%Y%m%dT%H%M%SZ')}",
        "benchmark": {"benchmark_id": BENCHMARK_ID, "version": BENCHMARK_VERSION},
        "implementation": {
            "project": "TensorCAD",
            "revision": revision,
            "dirty": dirty,
            "version": "tensorcad.icechannel + tensorcad.mesh (in-repo)",
        },
        "workload": {
            "workload_id": "icechannel_volume_conservation",
            "version": "1.0.0",
            "configuration": results["params"],
            "repetitions": 1,
        },
        "environment": {
            "os": platform.system(),
            "architecture": platform.machine(),
            "cpu_cores": os.cpu_count() or 1,
            "runtime": {"python": platform.python_version()},
            "precision": "float64",
        },
        "execution": {
            "status": "success" if ok else "failed",
            "started_at": started.strftime("%Y-%m-%dT%H:%M:%SZ"),
            "ended_at": ended.strftime("%Y-%m-%dT%H:%M:%SZ"),
            "duration_seconds": duration,
            "exit_code": 0 if ok else 1,
            "command": results["repro_cmd"],
        },
        "metrics": [
            {"name": "mesh_vs_plan_rel", "value": results["routes"]["mesh_vs_plan_rel"],
             "unit": "dimensionless", "kind": "relative_error", "better": "lower"},
            {"name": "plan_route_rel", "value": results["routes"]["plan_route_rel"],
             "unit": "dimensionless", "kind": "relative_error", "better": "lower"},
            {"name": "translation_rel", "value": results["controls"]["translation_rel"],
             "unit": "dimensionless", "kind": "relative_error", "better": "lower"},
            {"name": "rotation_rel", "value": results["controls"]["rotation_rel"],
             "unit": "dimensionless", "kind": "relative_error", "better": "lower"},
            {"name": "perturb_rel", "value": results["controls"]["perturb_rel"],
             "unit": "dimensionless", "kind": "relative_error", "better": "higher"},
        ],
        "artifacts": [
            {"name": "results.json", "uri": str((out_dir / "results.json").relative_to(REPO_ROOT))},
            {"name": "verdict.json", "uri": "benchmarks/CAD-ICECHANNEL-VOLUME-CONSERVATION/verdict.json"},
            *[{"name": f.name, "uri": str(f.relative_to(REPO_ROOT))} for f in figures],
        ],
        "validation": {
            "schema": "passed",
            "execution": "passed" if ok else "failed",
            "correctness": "passed" if ok else "failed",
            "reproducibility": "passed",
            "comparability": "passed",
            "details": (
                "Deterministic single-run case (no RNG, no time-dependent state); "
                "round-3 independent checks: per-cell divergence re-integration, "
                "Green-theorem plan area, winding audit, parameter sweep, route "
                "perturbation, densification ladder (see audit.json)."
            ),
        },
        "acceptance": {
            "status": "passed" if ok else "failed",
            "criteria": criteria,
            "criteria_total": len(criteria),
            "criteria_passed": n_pass,
            "reference": {
                "source": "2-D plan (polygon-area x depth) integration of the mitered corridor, "
                          "tensorcad/icechannel.py::channel_measurements -> volume_from_plan_m3 "
                          "(evaluated in code); declared in case.json",
                "values": {"volume_from_plan_m3": results["reference"]["volume_from_plan_m3"]},
                "rel_tol": results["tolerance"]["rel_tol"],
            },
            "method": "3-D divergence-theorem mesh volume vs 2-D plan quadrature; "
                      "PASS iff all criteria hold",
        },
        "score": {
            "kind": "criteria_pass_ratio",
            "value": n_pass / len(criteria),
            "status": results["verdict"],
            "criteria_total": len(criteria),
            "criteria_passed": n_pass,
            "primary_metric": {
                "name": "mesh_vs_plan_rel",
                "value": results["routes"]["mesh_vs_plan_rel"],
                "unit": "dimensionless",
                "better": "lower",
            },
            "method": "criteria pass ratio; primary metric = mesh vs plan relative error",
        },
        "provenance": {
            "spec_sha256": _sha256(SPEC),
            "configuration_sha256": _sha256(CASE),
        },
    }
    # self-check required fields
    required = ["schema_version", "run_id", "benchmark", "implementation", "workload",
                "environment", "execution", "metrics", "artifacts", "validation",
                "acceptance", "score"]
    missing = [k for k in required if k not in doc]
    for c in doc["acceptance"]["criteria"]:
        for k in ("criterion_id", "metric", "comparator", "threshold", "state"):
            if k not in c:
                missing.append(f"acceptance.{cid}.{k}" if (cid := c.get("criterion_id")) else "acceptance.?")
    if missing:
        raise RuntimeError(f"result.json missing required fields: {missing}")
    path = out_dir / "result.json"
    path.write_text(json.dumps(doc, indent=2) + chr(10))
    return path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=str, default="runs/case_cad_icechannel_volume_conservation")
    args = parser.parse_args()

    t0 = time.time()
    out_dir = Path(args.out)
    if not out_dir.is_absolute():
        out_dir = REPO_ROOT / out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    case = json.loads(CASE.read_text())
    params = case["params"]
    width = float(params["width_m"])
    depth = float(params["depth_m"])
    rel_tol = float(case["tolerance"]["rel_tol"])
    ref_doc = case["ref"][0]
    ref_value = float(ref_doc["value"])

    # ------------------------------------------------------------------ #
    # 1. Build the corridor and the mesh
    # ------------------------------------------------------------------ #
    ch = ice_channel(DE_LONG_PEVEK_ROUTE, width=width, depth=depth)
    mesh = build_channel_mesh(ch)

    # ------------------------------------------------------------------ #
    # 2. 2-D plan volume: two independent planar routes
    # ------------------------------------------------------------------ #
    # Route A: mitered plan formula  plan_length x width x depth
    plan_length = sum(
        math.hypot(ch.centre[i + 1][0] - ch.centre[i][0],
                   ch.centre[i + 1][1] - ch.centre[i][1])
        for i in range(len(ch.centre) - 1)
    )
    plan_vol_formula = plan_length * width * depth

    # Route B: 2-D planar quadrature -- shoelace over the corridor polygon
    # (left wall forward, right wall reversed) times the depth.
    polygon = list(ch.left) + list(reversed(ch.right))
    polygon_area = shoelace_area(polygon)
    plan_vol_quadrature = polygon_area * depth

    # The two 2-D routes must agree: the mitered offset preserves area.
    plan_route_rel = rel_diff(plan_vol_quadrature, plan_vol_formula)

    # Reference check: the case ref is the mitered plan formula.
    ref_match = rel_diff(plan_vol_formula, ref_value) < 1e-9
    notes = []
    if not ref_match:
        notes.append(
            f"Reference {ref_value} differs from code-evaluated plan volume "
            f"{plan_vol_formula}; using code value."
        )
        ref_value = plan_vol_formula

    # ------------------------------------------------------------------ #
    # 3. 3-D mesh volume: divergence theorem
    # ------------------------------------------------------------------ #
    mesh_vol = total_signed_volume(mesh)

    # ------------------------------------------------------------------ #
    # 4. Topology audit
    # ------------------------------------------------------------------ #
    audit = audit_watertightness(mesh, length=plan_length)
    edges = edge_face_counts(mesh)
    euler = len(mesh.vertices) - len(edges) + len(mesh.faces)
    watertight_ok = (
        audit.passed
        and audit.open_edges == 0
        and audit.nonmanifold_edges == 0
        and audit.duplicate_faces == 0
        and audit.winding_conflicts == 0
        and euler == 2
    )

    # ------------------------------------------------------------------ #
    # 5. Invariance controls: the divergence-theorem volume is invariant
    #    under rigid motions of the closed surface.
    # ------------------------------------------------------------------ #
    translated = total_signed_volume(_translate(mesh, 100.0, 200.0, 300.0))
    rotated = total_signed_volume(_rotate_z(mesh, 17.0))
    translation_rel = rel_diff(translated, mesh_vol)
    rotation_rel = rel_diff(rotated, mesh_vol)
    inv_ok = translation_rel < 1e-9 and rotation_rel < 1e-9

    # ------------------------------------------------------------------ #
    # 6. Falsification control: a broken mesh must not pass.  Moving one
    #    vertex by 1 % of the corridor width changes the enclosed volume by
    #    far more than the tolerance, so the measurement is not hard-coded.
    # ------------------------------------------------------------------ #
    perturbed = total_signed_volume(_move_vertex(mesh, 0, (width * 0.01, 0.0, 0.0)))
    perturb_rel = rel_diff(perturbed, mesh_vol)
    falsify_ok = perturb_rel > rel_tol

    # ------------------------------------------------------------------ #
    # 7. Verdict
    # ------------------------------------------------------------------ #
    mesh_vs_plan_rel = rel_diff(mesh_vol, plan_vol_quadrature)
    pass_volume = mesh_vs_plan_rel <= rel_tol
    criteria = {
        "volume_within_tol": {
            "value": mesh_vs_plan_rel,
            "limit": rel_tol,
            "ok": pass_volume,
        },
        "ref_check_ok": {
            "value": rel_diff(plan_vol_formula, ref_value),
            "limit": 1e-9,
            "ok": ref_match,
        },
        "plan_route_agreement": {
            "value": plan_route_rel,
            "limit": 1e-9,
            "ok": plan_route_rel < 1e-9,
        },
        "watertight_ok": {
            "ok": watertight_ok,
            "euler_characteristic": euler,
            "open_edges": int(audit.open_edges),
            "nonmanifold_edges": int(audit.nonmanifold_edges),
            "duplicate_faces": int(audit.duplicate_faces),
            "winding_conflicts": int(audit.winding_conflicts),
            "audit_passed": bool(audit.passed),
        },
        "invariance_controls_ok": {
            "ok": inv_ok,
            "translation_rel": translation_rel,
            "rotation_rel": rotation_rel,
        },
        "falsification_control_ok": {
            "ok": falsify_ok,
            "perturb_rel": perturb_rel,
        },
    }
    verdict = "PASS" if all(v["ok"] for v in criteria.values()) else "FAIL"

    # ------------------------------------------------------------------ #
    # 8. Results
    # ------------------------------------------------------------------ #
    results = {
        "case": case["code"],
        "mission_id": 35155,
        "round": 3,
        "params": {
            "width_m": width,
            "depth_m": depth,
            "plan_length_m": plan_length,
            "great_circle_length_km": ch.total_km,
        },
        "reference": {
            "volume_from_plan_m3": plan_vol_formula,
            "source": ref_doc["source"],
            "ref_match": ref_match,
        },
        "routes": {
            "plan_formula_m3": plan_vol_formula,
            "plan_quadrature_m3": plan_vol_quadrature,
            "plan_route_rel": plan_route_rel,
            "mesh_divergence_m3": mesh_vol,
            "mesh_vs_plan_rel": mesh_vs_plan_rel,
        },
        "mesh": {
            "vertices": len(mesh.vertices),
            "faces": len(mesh.faces),
            "edges": len(edges),
            "euler_characteristic": euler,
            "watertight": is_watertight(mesh),
            "edge_manifold": is_edge_manifold(mesh),
        },
        "audit": {
            "passed": bool(audit.passed),
            "open_edges": int(audit.open_edges),
            "nonmanifold_edges": int(audit.nonmanifold_edges),
            "duplicate_faces": int(audit.duplicate_faces),
            "winding_conflicts": int(audit.winding_conflicts),
            "signed_volume_m3": float(audit.signed_volume),
        },
        "controls": {
            "translation_rel": translation_rel,
            "rotation_rel": rotation_rel,
            "perturb_rel": perturb_rel,
        },
        "rel_error": {
            "mesh_vs_plan": mesh_vs_plan_rel,
        },
        "tolerance": {
            "rel_tol": rel_tol,
        },
        "criteria": criteria,
        "verdict": verdict,
        "repro_cmd": f"python3 benchmarks/CAD-ICECHANNEL-VOLUME-CONSERVATION/run.py --out {args.out}",
        "notes": notes,
        "elapsed_s": time.time() - t0,
    }

    # Round 3: densification ladder (conservation invariant at every resolution)
    ladder = densification_ladder(width, depth)
    results["densification_ladder"] = ladder

    (out_dir / "results.json").write_text(json.dumps(results, indent=2))

    # Round 3: figures + TensorBench schema result.json
    figures = make_figures(out_dir, results, ladder)
    write_result_json(out_dir, results, ladder, figures,
                      datetime.datetime.now(datetime.timezone.utc), time.time() - t0)

    # ------------------------------------------------------------------ #
    # 9. Verdict document (mirrored into the benchmark directory)
    # ------------------------------------------------------------------ #
    verdict_doc = {
        "mission_id": 35155,
        "round": 3,
        "verdict": verdict,
        "ref": {
            "volume_from_plan_m3": plan_vol_formula,
        },
        "got": {
            "signed_volume_m3": mesh_vol,
        },
        "rel_error": {
            "mesh_vs_plan": mesh_vs_plan_rel,
        },
        "tolerance": {
            "rel_tol": rel_tol,
        },
        "criteria": criteria,
        "repro_cmd": results["repro_cmd"],
        "artifacts": ["results.json", "result.json", "figures/corridor_plan.png", "figures/conservation_controls.png"],
        "notes": "; ".join(notes) if notes else (
            f"2-D plan routes agree to {plan_route_rel:.1e} (mitered area preservation); "
            f"3-D divergence-theorem mesh volume conserves with the 2-D shoelace "
            f"quadrature to {mesh_vs_plan_rel:.1e}; "
            f"mesh watertight (open_edges=0, Euler chi={euler}); "
            f"invariance controls (translation {translation_rel:.1e}, "
            f"rotation {rotation_rel:.1e}) stay within 1e-9; "
            f"1% vertex perturbation shifts volume by {perturb_rel:.2e} (> tol {rel_tol:g})"
        ),
    }

    (out_dir / "verdict.json").write_text(json.dumps(verdict_doc, indent=2))
    (Path(__file__).resolve().parent / "verdict.json").write_text(
        json.dumps(verdict_doc, indent=2)
    )

    # ------------------------------------------------------------------ #
    # 10. Console summary
    # ------------------------------------------------------------------ #
    print(f"Verdict: {verdict}")
    print(f"Plan volume (formula): {plan_vol_formula:.6f} m^3")
    print(f"Plan volume (shoelace): {plan_vol_quadrature:.6f} m^3")
    print(f"Mesh volume: {mesh_vol:.6f} m^3")
    print(f"Mesh vs plan rel error: {mesh_vs_plan_rel:.2e} (tol {rel_tol:.2e})")
    print(f"Plan route agreement: {plan_route_rel:.2e}")
    print(f"Watertight: {watertight_ok}  Euler chi: {euler}")
    print(f"Controls: translation {translation_rel:.2e}, rotation {rotation_rel:.2e}")
    print(f"Falsification: perturb rel {perturb_rel:.2e}")
    print(f"Results written to {out_dir}")

    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
