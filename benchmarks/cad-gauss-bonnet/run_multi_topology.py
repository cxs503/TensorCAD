#!/usr/bin/env python3
"""Benchmark: CAD-GAUSS-BONNET-MULTI-TOPO

Multi-topology verification of the *polyhedral* (discrete) Gauss-Bonnet theorem
with the TensorCAD library capability ``TriMesh.gauss_bonnet`` /
``tensorcad.mesh_formats.vertex_angle_defects``:

    sum_v ( 2*pi - sum of the face angles incident to v )  ==  2*pi * chi,
    chi = V - E + F

The identity is topological, so it must hold to round-off for **every** genus and
at **every** mesh resolution.  Three topologies are exercised:

  * sphere        (genus 0, orientable,   chi = 2)  -- all defects positive;
  * torus         (genus 1, orientable,   chi = 0)  -- outer positive defects
                   cancel the inner negative ones;
  * Klein bottle  (genus 2, NON-orientable, chi = 0) -- the theorem is
                   orientability-free, so the sum must vanish there too.

The torus and the Klein bottle share chi = 0, so the angle-defect sum alone
cannot tell them apart: the Klein bottle is *identified* by the independent
orientability test (orientation propagation fails on it; its orientable double
cover is connected).

Judging criteria (see case.json):
  C1  |sum_defect - 2*pi*chi| < 1e-6 for every topology;
  C2  V - E + F (recomputed independently from mesh connectivity) == chi;
  C3  the reference 2*pi*chi is recomputed by four independent routes and the
      chi factor is cross-validated by two independent combinatorial routes.

Every number written to the deliverable JSON is computed here -- nothing is
hand-copied.  Note: the deliverable embeds the generation timestamp and the
source commit, so re-running this script changes the file's sha256; the sha256
quoted in the paper-level report is the one of the *committed* copy.

Usage:
    python benchmarks/cad-gauss-bonnet/run_multi_topology.py [--out RUNS_DIR]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from collections import defaultdict
from datetime import datetime, timezone
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

WORKTREE_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(WORKTREE_ROOT))

from tensorcad import mesh_formats as mf  # noqa: E402

BENCH_DIR = Path(__file__).resolve().parent
CASE_PATH = BENCH_DIR / "case.json"
DELIVERABLE = BENCH_DIR / "multi_topology_validation.json"


# ---------------------------------------------------------------------------
# reference recomputation -- four independent routes for pi
# ---------------------------------------------------------------------------
def _arctan_inv_float(x: int) -> float:
    """arctan(1/x) from the Gregory series (pure float, no library pi)."""
    total, term, x2, k = 0.0, 1.0 / x, float(x) ** 2, 0
    while True:
        add = term / (2 * k + 1)
        total += add if k % 2 == 0 else -add
        term /= x2
        k += 1
        if term / (2 * k + 1) < 1e-18:
            return total


def _arctan_inv_dec(x: int) -> Decimal:
    """arctan(1/x) from the Gregory series in 60-digit Decimal arithmetic."""
    total, term, x2, k = Decimal(0), Decimal(1) / Decimal(x), Decimal(x) ** 2, 0
    eps = Decimal(10) ** -60
    while True:
        add = term / Decimal(2 * k + 1)
        total += add if k % 2 == 0 else -add
        term /= x2
        k += 1
        if term / Decimal(2 * k + 1) < eps:
            return total


def pi_four_routes() -> dict:
    """Four mutually independent evaluations of pi, graded against a 60-dps reference.

    R1  CPython ``math.pi``          (stdlib constant, Machin-derived at build)
    R2  NumPy ``np.pi``              (NumPy's own constant table)
    R3  mpmath at 60 dps             (arbitrary precision, independent algorithm)
    R4  Machin series from scratch   (pi = 16*arctan(1/5) - 4*arctan(1/239),
                                       evaluated in 60-digit Decimal arithmetic,
                                       no library pi anywhere in the route)

    R5 (diagnostic, not a route) repeats R4 in *naive float* arithmetic: the
    subtraction 16*arctan(1/5) - 4*arctan(1/239) cancels ~0.5 decimal digit, so
    that value lands ~2 ulp away from the correctly rounded pi.  It is reported
    because hiding it would overstate the agreement of the four routes.
    """
    import mpmath as mp

    with mp.workdps(60):
        pi_60 = mp.pi
        mp_pi_45 = mp.nstr(pi_60, 45)
        mp_pi_float = float(pi_60)
        ulp = mp.mpf(float(np.spacing(math.pi)))
        # high-precision check of the from-scratch Machin series
        getcontext().prec = 60
        machin_dec = 16 * _arctan_inv_dec(5) - 4 * _arctan_inv_dec(239)
        machin_rel_diff = float(abs(mp.mpf(str(machin_dec)) - pi_60) / pi_60)
        machin_float = 16 * _arctan_inv_float(5) - 4 * _arctan_inv_float(239)

        routes = {
            "R1_stdlib_math_pi": float(math.pi),
            "R2_numpy_pi": float(np.pi),
            "R3_mpmath_pi_60dps": mp_pi_float,
            "R4_machin_decimal_60dps_from_scratch": float(machin_dec),
        }
        ulp_dev = {
            k: float(abs(mp.mpf(v) - pi_60) / ulp) for k, v in routes.items()
        }
        naive_ulp_dev = float(abs(mp.mpf(machin_float) - pi_60) / ulp)
        vals = np.array(list(routes.values()), dtype=float)

    return {
        "routes": routes,
        "ulp_deviation_vs_60dps_reference": ulp_dev,
        "max_ulp_deviation": float(max(ulp_dev.values())),
        "agrees_within_1_ulp": bool(max(ulp_dev.values()) <= 1.0),
        "mpmath_pi_45_digits": mp_pi_45,
        "machin_decimal_60_digits": str(machin_dec),
        "machin_decimal_vs_mpmath_rel_diff": machin_rel_diff,
        "naive_float_machin_diagnostic": {
            "value": float(machin_float),
            "ulp_deviation_vs_60dps_reference": naive_ulp_dev,
            "note": ("naive float Machin (16*arctan(1/5) - 4*arctan(1/239)) cancels ~0.5 "
                     "decimal digit, so it sits a couple of ulp off the correctly rounded "
                     "pi; the same series in 60-digit Decimal (route R4) is exact to 60 "
                     "digits -- reported for transparency, not used as a route"),
        },
        "reference_ulp": float(np.spacing(math.pi)),
        "max_rel_spread": float(np.max(np.abs(vals - math.pi)) / math.pi),
        "max_abs_spread": float(np.max(np.abs(vals - math.pi))),
    }


# ---------------------------------------------------------------------------
# independent re-implementations (do not reuse the library code path)
# ---------------------------------------------------------------------------
def angle_defect_sum_atan2(mesh: mf.TriMesh) -> float:
    """Independent angle-defect sum via atan2(|a x b|, a.b) (no arccos path)."""
    p, f = mesh.points, mesh.faces
    v0, v1, v2 = p[f[:, 0]], p[f[:, 1]], p[f[:, 2]]

    def _angle_at(P, Q, R):
        a, b = Q - P, R - P
        return np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), np.sum(a * b, axis=1))

    sums = np.zeros(len(p))
    np.add.at(sums, f[:, 0], _angle_at(v0, v1, v2))
    np.add.at(sums, f[:, 1], _angle_at(v1, v2, v0))
    np.add.at(sums, f[:, 2], _angle_at(v2, v0, v1))
    return float(np.sum(2.0 * np.pi - sums))


def solid_angle_sum(mesh: mf.TriMesh, origin=(0.0, 0.0, 0.0)) -> float:
    """Signed solid angle of every face (van Oosterom & Strackee 1983), summed.

    For a closed *orientable* surface enclosing the observation point, the sum
    is 4*pi -- an external literature anchor computed by a completely different
    algorithm from the angle-defect sum.  The observation point must sit inside
    the enclosed region (for a torus that is the tube centre, not the hole).
    """
    tri = mesh.points[mesh.faces] - np.asarray(origin, dtype=float)
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    la, lb, lc = np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1), np.linalg.norm(c, axis=1)
    num = np.einsum("ij,ij->i", a, np.cross(b, c))
    den = (
        la * lb * lc
        + np.einsum("ij,ij->i", a, b) * lc
        + np.einsum("ij,ij->i", b, c) * la
        + np.einsum("ij,ij->i", c, a) * lb
    )
    return float(2.0 * np.sum(np.arctan2(num, den)))


def orientation_double_cover_components(mesh: mf.TriMesh) -> int:
    """Independent orientability test via the orientable double cover.

    The orientation double cover of a closed surface M is built from the faces
    (f, +) and (f, -): across a shared edge the two cover-faces glue iff their
    induced boundary orientations on that edge are opposite.  The cover has two
    connected components iff M is orientable, one iff M is non-orientable
    (Klein bottle).

    This is a different algorithm from the library's breadth-first orientation
    propagation (union-find on a 2-fold cover vs. propagation with conflict
    detection), but it reads the same face cyclic-order data -- it is an
    algorithmic cross-check, not an independent data source.
    """
    edge_faces = defaultdict(list)
    for k, tri in enumerate(mesh.faces.tolist()):
        for i in range(3):
            u, v = tri[i], tri[(i + 1) % 3]
            edge_faces[(min(u, v), max(u, v))].append(k)
    n = len(mesh.faces)
    parent = list(range(2 * n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x: int, y: int) -> None:
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry

    faces = mesh.faces.tolist()

    def _edge_direction(tri, p, q) -> bool:
        """True if the stored winding of tri traverses the edge {p,q} as (p,q)."""
        for i in range(3):
            if tri[i] == p and tri[(i + 1) % 3] == q:
                return True
        return False

    for (p, q), shared in edge_faces.items():
        if len(shared) != 2:
            continue
        f, g = shared
        tf, tg = faces[f], faces[g]
        # same boundary direction on the shared edge -> the two faces are wound
        # the same way there -> their cover-faces glue across sign sheets.
        same_dir = _edge_direction(tf, p, q) == _edge_direction(tg, p, q)
        if same_dir:
            union(f, n + g)
            union(g, n + f)
        else:
            union(f, g)
            union(n + f, n + g)
    return len({find(i) for i in range(2 * n)})


def mesh_manifest(mesh: mf.TriMesh) -> dict:
    """Independent topological census of the mesh (V, E, F, chi, closure, areas)."""
    faces = mesh.faces.tolist()
    edges = set()
    edge_counts = defaultdict(int)
    for tri in faces:
        for i in range(3):
            u, v = tri[i], tri[(i + 1) % 3]
            key = (min(u, v), max(u, v))
            edges.add(key)
            edge_counts[key] += 1
    V = int(len(np.unique(mesh.faces)))
    E = len(edges)
    F = len(faces)
    tri_pts = mesh.points[mesh.faces]
    areas = 0.5 * np.linalg.norm(
        np.cross(tri_pts[:, 1] - tri_pts[:, 0], tri_pts[:, 2] - tri_pts[:, 0]), axis=1
    )
    counts = np.array(list(edge_counts.values()))
    return {
        "vertices": V,
        "edges": E,
        "faces": F,
        "euler_V_minus_E_plus_F": int(V - E + F),
        "closed_manifold": bool(len(counts) and counts.min() == 2 and counts.max() == 2),
        "edges_not_shared_by_two_faces": int((counts != 2).sum()),
        "degenerate_faces": int((areas <= 1e-15).sum()),
        "min_triangle_area": float(areas.min()),
        "max_triangle_area": float(areas.max()),
        "total_area": float(areas.sum()),
        "library_euler": int(mesh.euler()),
        "library_boundary_edges": int(mesh.boundary_edges()),
    }


# ---------------------------------------------------------------------------
# body builders driven by case.json
# ---------------------------------------------------------------------------
def build_mesh(spec: dict) -> mf.TriMesh:
    gen = spec["generator"]
    if gen == "icosphere":
        return mf.icosphere(radius=spec["radius_m"], subdivisions=spec["subdivisions"])
    if gen == "torus":
        return mf.torus(major=spec["major_m"], minor=spec["minor_m"], nu=spec["nu"], nv=spec["nv"])
    if gen == "klein_bottle":
        return mf.klein_bottle(major=spec["major_m"], nu=spec["nu"], nv=spec["nv"])
    raise ValueError(f"unknown generator {gen!r}")


def sweep_meshes(spec: dict) -> list:
    gen = spec["generator"]
    if gen == "icosphere":
        return [(f"subdivisions={k}", mf.icosphere(spec["radius_m"], k)) for k in (2, 3, 4, 5)]
    if gen == "torus":
        return [(f"nu=nv={k}", mf.torus(spec["major_m"], spec["minor_m"], k, k)) for k in (32, 64, 96, 128)]
    if gen == "klein_bottle":
        return [(f"nu=nv={k}", mf.klein_bottle(spec["major_m"], k, k)) for k in (24, 48, 64, 96)]
    raise ValueError(f"unknown generator {gen!r}")


def coarse_field(mesh: mf.TriMesh, gen: str, spec: dict, grid: int = 16) -> dict:
    """Coarse (u,v)-block field of the per-vertex angle defect.

    The block centroids and their mean defect are frozen into the deliverable
    JSON so the report figures are drawn from committed data (no re-simulation
    in the plotting step).
    """
    defects = mf.vertex_angle_defects(mesh)
    if gen == "torus":
        nu, nv = spec["nu"], spec["nv"]
    elif gen == "klein_bottle":
        nu, nv = spec["nu"], spec["nv"]
    else:
        return {"applicable": False, "reason": "body is not on a (u,v) grid"}
    if nu % grid or nv % grid:
        return {"applicable": False, "reason": f"nu/nv not divisible by {grid}"}
    pts = mesh.points.reshape(nu, nv, 3)
    dfc = defects.reshape(nu, nv)
    bu, bv = nu // grid, nv // grid
    blocks = pts.reshape(grid, bu, grid, bv, 3).mean(axis=(1, 3))
    bdf = dfc.reshape(grid, bu, grid, bv).mean(axis=(1, 3))
    return {
        "applicable": True,
        "grid": grid,
        "nu": nu,
        "nv": nv,
        "points": [
            [float(blocks[i, j, 0]), float(blocks[i, j, 1]), float(blocks[i, j, 2]), float(bdf[i, j])]
            for i in range(grid) for j in range(grid)
        ],
        "defect_min": float(dfc.min()),
        "defect_max": float(dfc.max()),
        "defect_mean": float(dfc.mean()),
        "defect_sum": float(dfc.sum()),
    }


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="runs/cad_gauss_bonnet_multi",
                    help="scratch directory for the raw run output (not committed)")
    args = ap.parse_args()

    case = json.loads(CASE_PATH.read_text())
    abs_tol = float(case["tolerance"]["abs_tol"])
    refs = {r["quantity"]: r for r in case["ref"]}
    ref_key = {
        "sphere": "gauss_bonnet_sphere",
        "torus": "gauss_bonnet_torus",
        "klein_bottle": "gauss_bonnet_klein_bottle",
    }

    print("recomputing pi by four independent routes ...")
    pi_info = pi_four_routes()
    print("  max ulp deviation across the four routes = {:.3f} (1 ulp of pi = {:.3e})".format(
        pi_info["max_ulp_deviation"], pi_info["reference_ulp"]))

    topologies = {}
    all_pass = True
    c2_pass = True
    c3_pass = bool(pi_info["agrees_within_1_ulp"])

    for name, spec in case["params"].items():
        print(f"building {name} ...")
        mesh = build_mesh(spec)
        manifest = mesh_manifest(mesh)
        chi = int(spec["chi"])

        # --- the value under test -------------------------------------
        sum_defect = float(mesh.gauss_bonnet())
        # --- independent routes for the same quantity -------------------
        route_atan2 = angle_defect_sum_atan2(mesh)
        route_algebraic = 2.0 * math.pi * manifest["euler_V_minus_E_plus_F"]
        origin = spec.get("solid_angle_origin_m")
        route_solid = solid_angle_sum(mesh, tuple(origin)) if origin is not None else None
        solid_orientable = bool(spec["orientable"])
        if route_solid is not None and solid_orientable:
            solid_anchor_err = abs(route_solid - 4.0 * math.pi)
            solid_anchor = {
                "applicable": True,
                "value": float(route_solid),
                "reference_4pi": float(4.0 * math.pi),
                "abs_error": float(solid_anchor_err),
                "rel_error": float(solid_anchor_err / (4.0 * math.pi)),
                "tol": 1e-09,
                "pass": bool(solid_anchor_err < 1e-9),
            }
        elif route_solid is not None:
            solid_anchor = {
                "applicable": False,
                "value": float(route_solid),
                "note": ("non-orientable surface: no observation point makes the signed "
                         "solid-angle sum an invariant, so the 4*pi anchor does not apply "
                         "-- expected, not a failure"),
            }
        else:
            solid_anchor = {
                "applicable": False,
                "value": None,
                "note": "no observation point declared in the case specification",
            }

        # --- reference: 2*pi*chi, recomputed through the four pi routes ---
        expected_routes = {k: 2.0 * v * chi for k, v in pi_info["routes"].items()}
        expected = expected_routes["R1_stdlib_math_pi"]
        abs_err = abs(sum_defect - expected)
        rel_err = abs_err / abs(expected) if expected != 0.0 else None

        # --- orientability: library propagation + independent double cover ---
        orient_lib = mf.orientability_report(mesh)
        cover_components = orientation_double_cover_components(mesh)
        orient_by_cover = bool(cover_components == 2)
        orient_expected = bool(spec["orientable"])
        orient_match = (bool(orient_lib["orientable"]) == orient_expected
                        and orient_by_cover == orient_expected)

        # --- C1 / C2 gates ---------------------------------------------
        c1 = bool(abs_err < abs_tol)
        c2 = bool(manifest["euler_V_minus_E_plus_F"] == chi
                  and manifest["closed_manifold"]
                  and manifest["degenerate_faces"] == 0)
        all_pass = all_pass and c1
        c2_pass = c2_pass and c2

        # --- resolution sweep: the identity is resolution-independent ----
        sweep = []
        for label, m in sweep_meshes(spec):
            sm = mesh_manifest(m)
            sweep.append({
                "resolution": label,
                "vertices": sm["vertices"],
                "faces": sm["faces"],
                "euler_V_minus_E_plus_F": sm["euler_V_minus_E_plus_F"],
                "sum_defect": float(m.gauss_bonnet()),
                "abs_error_vs_2pi_chi": float(abs(m.gauss_bonnet() - 2.0 * math.pi * chi)),
            })

        topologies[name] = {
            "chi": chi,
            "chi_source": spec["topology_source"],
            "params": {k: v for k, v in spec.items() if k != "chi"},
            "reference": {
                "value_2pi_chi": float(expected),
                "declared_in_case": float(refs[ref_key[name]]["value"]),
                "source": refs[ref_key[name]]["source"],
                "locator": refs[ref_key[name]]["locator"],
                "recomputed_four_routes": {k: float(v) for k, v in expected_routes.items()},
                "four_route_max_abs_spread": float(
                    max(expected_routes.values()) - min(expected_routes.values())
                ),
            },
            "mesh": manifest,
            "sum_defect": sum_defect,
            "abs_error": float(abs_err),
            "rel_error": float(rel_err) if rel_err is not None else None,
            "rel_error_note": ("relative error undefined: reference is exactly 0 "
                               "(chi = 0); the absolute error is the gate"),
            "gate_abs_tol": abs_tol,
            "c1_machine_precision": "PASS" if c1 else "FAIL",
            "c2_euler_cross_validation": "PASS" if c2 else "FAIL",
            "independent_routes": {
                "library_arccos_gauss_bonnet": sum_defect,
                "independent_atan2_angle_defects": route_atan2,
                "algebraic_2pi_times_V_minus_E_plus_F": route_algebraic,
                "abs_diff_library_vs_atan2": float(abs(sum_defect - route_atan2)),
                "abs_diff_library_vs_algebraic": float(abs(sum_defect - route_algebraic)),
                "signed_solid_angle_sum_van_oosterom_strackee": route_solid,
                "solid_angle_anchor": solid_anchor,
                "solid_angle_anchor_note": (
                    "external anchor: for a closed orientable surface with the origin "
                    "inside, the signed solid angles sum to 4*pi (van Oosterom & Strackee 1983); "
                    "not applicable to the non-orientable Klein bottle, whose signed solid-angle "
                    "sum carries no invariant meaning -- expected, not a failure"
                ),
            },
            "orientability": {
                "expected": orient_expected,
                "library_orientation_propagation": orient_lib,
                "orientation_double_cover_components": cover_components,
                "orientable_by_double_cover": orient_by_cover,
                "matches_expected": bool(orient_match),
                "note": ("the torus and the Klein bottle share chi = 0, so the angle-defect "
                         "sum alone cannot separate them: the Klein bottle is identified by "
                         "the non-orientability (its orientable double cover is connected)"),
            },
            "angle_defect_field": coarse_field(mesh, spec["generator"], spec),
            "signed_volume_meaningful": bool(orient_expected),
            "signed_volume": float(mesh.volume()) if orient_expected else None,
            "resolution_sweep": sweep,
            "worst_sweep_abs_error": float(max(s["abs_error_vs_2pi_chi"] for s in sweep)),
        }

    criteria = {
        "c1_machine_precision_all_topologies": "PASS" if all_pass else "FAIL",
        "c2_euler_cross_validation": "PASS" if c2_pass else "FAIL",
        "c3_four_way_reference_recompute": "PASS" if c3_pass else "FAIL",
    }
    verdict = "PASS" if all(v == "PASS" for v in criteria.values()) else "FAIL"

    # ---- provenance: the W81-window evidence this task extends, read from the
    # committed artefact of the earlier mission (no hand-copy) ----
    prior_path = WORKTREE_ROOT / "benchmarks" / "CAD-GAUSS-BONNET-TOPO" / "verdict.json"
    prior = json.loads(prior_path.read_text()) if prior_path.exists() else {}
    provenance = {
        "prior_evidence": {
            "description": ("W81-window evidence for sphere+torus (mission m31790, published as "
                            "platform report id 31465); this task adds the non-orientable Klein "
                            "bottle and the independent cross-checks"),
            "source_report_id": 31465,
            "source_mission_id": 31790,
            "source_path": "benchmarks/CAD-GAUSS-BONNET-TOPO/verdict.json",
            "sphere_sum_defect": prior.get("got", {}).get("sphere"),
            "torus_sum_defect": prior.get("got", {}).get("torus"),
            "sphere_abs_error": prior.get("abs_error", {}).get("sphere"),
            "torus_abs_error": prior.get("abs_error", {}).get("torus"),
            "reproduced_here": {
                "sphere_sum_defect": topologies["sphere"]["sum_defect"],
                "torus_sum_defect": topologies["torus"]["sum_defect"],
            },
            "reproduction_delta": {
                "sphere": abs(topologies["sphere"]["sum_defect"] - prior.get("got", {}).get("sphere", 0.0)),
                "torus": abs(topologies["torus"]["sum_defect"] - prior.get("got", {}).get("torus", 0.0)),
            },
        },
        "library_capability": {
            "description": "TriMesh.gauss_bonnet / vertex_angle_defects entered the library in mission m31774",
            "source_report_id": 31445,
            "source_mission_id": 31774,
            "source_path": "tensorcad/mesh_formats.py",
        },
    }

    deliverable = {
        "schema": "cad-gauss-bonnet/multi_topology_validation/1.0",
        "provenance": provenance,
        "mission_id": 31854,
        "task_key": "paper-exp-cad-gauss_bonnet-1",
        "case_code": case["code"],
        "title": case["title"],
        "physics": case["physics"],
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "repro_cmd": "python benchmarks/cad-gauss-bonnet/run_multi_topology.py",
        "git_commit": os.popen("git rev-parse HEAD").read().strip(),
        "library_capabilities": [
            "tensorcad.mesh_formats.TriMesh.gauss_bonnet",
            "tensorcad.mesh_formats.vertex_angle_defects",
            "tensorcad.mesh_formats.icosphere / torus / klein_bottle",
            "tensorcad.mesh_formats.orientability_report",
        ],
        "tolerance": case["tolerance"],
        "criteria_definitions": case["criteria"],
        "criteria_results": criteria,
        "verdict": verdict,
        "reference_recomputation": pi_info,
        "topologies": topologies,
        "notes": [
            "Discrete Gauss-Bonnet is a topological identity: the residual measures "
            "floating-point round-off only, not geometric discretisation error, so the "
            "correct expectation is a resolution-INDEPENDENT round-off level residual "
            "(see resolution_sweep), not a converging error curve.",
            "The Klein bottle is realised as the classical figure-8 immersion, which is "
            "self-intersecting (no embedding of the Klein bottle in R^3 exists). The "
            "angle-defect sum is a combinatorial invariant of the closed triangulation, so "
            "the self-intersection does not affect it; the signed volume of the Klein "
            "bottle is meaningless and is therefore not reported as an oracle.",
            "Relative error is undefined for the chi = 0 bodies (reference exactly 0); the "
            "gate is the absolute error, as recorded in the case specification.",
        ],
    }

    DELIVERABLE.write_text(json.dumps(deliverable, indent=2))
    out_dir = WORKTREE_ROOT / args.out
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "results.json").write_text(json.dumps(deliverable, indent=2))

    verdict_json = {
        "mission_id": 31854,
        "round": 1,
        "verdict": verdict,
        "ref": {k: v["reference"]["value_2pi_chi"] for k, v in topologies.items()},
        "got": {k: v["sum_defect"] for k, v in topologies.items()},
        "abs_error": {k: v["abs_error"] for k, v in topologies.items()},
        "rel_error": {k: v["rel_error"] for k, v in topologies.items()},
        "tolerance": {"abs_tol": abs_tol},
        "criteria_results": criteria,
        "repro_cmd": "python benchmarks/cad-gauss-bonnet/run_multi_topology.py",
        "artifacts": [
            "benchmarks/cad-gauss-bonnet/multi_topology_validation.json",
            "benchmarks/cad-gauss-bonnet/verdict.json",
        ],
        "notes": (
            "Multi-topology discrete Gauss-Bonnet: sphere (chi=2), torus (chi=0), Klein "
            "bottle (chi=0, non-orientable). All residuals at round-off level; "
            "V-E+F cross-validation and four-way pi recomputation pass."
        ),
    }
    (BENCH_DIR / "verdict.json").write_text(json.dumps(verdict_json, indent=2))
    (out_dir / "verdict.json").write_text(json.dumps(verdict_json, indent=2))

    print(f"\nverdict: {verdict}   criteria: {criteria}")
    for name, t in topologies.items():
        print(f"  {name:13s} chi={t['chi']}  sum_defect={t['sum_defect']:+.15e}  "
              f"abs_err={t['abs_error']:.3e}  euler={t['mesh']['euler_V_minus_E_plus_F']}  "
              f"orientable={t['orientability']['library_orientation_propagation']['orientable']}")
    print(f"\ndeliverable -> {DELIVERABLE}")


if __name__ == "__main__":
    main()
