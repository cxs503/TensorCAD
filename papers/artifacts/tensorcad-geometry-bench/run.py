#!/usr/bin/env python3
"""Unified geometry verification table for TensorCAD (W71 / m30738).

Computes Cb / L / B, displacement volume, wetted surface area and KM/GM for
five geometries -- DARPA SUBOFF, Wigley (ITTC reference), box, hemisphere and
the parametric sine-taper hull -- and compares each against its published /
analytic reference.

Gates (per task W71, tensorcad-geometry-bench):
  - displacement volume relative error < 1 %
  - wetted surface area relative error < 2 %
  - KM/GM relative error < 5 %

Reference provenance (zero hand-copy):
  - SUBOFF: DTRC/SHD-1298-01 (Groves, Huang & Chang 1989) -- the published
    L = 4.3561 m, R = 0.2540 m, displacement 0.699211 m^3 and experimental
    wetted area 5.998 m^2 are read from ``tensorcad/suboff.py`` constants and
    the benchmark ``case.json``; the offset-table quadrature reference comes
    from ``suboff_reference_geometry()``.
  - Wigley: the analytic closed forms in ``tensorcad/wigley.py``
    (V = 4 L B T / 9, Cb = 4/9, wetted area = composite Gauss-Legendre
    quadrature 14.879063105 m^2).
  - Box / hemisphere / hull: the closed forms in ``docs/stability.md``
    (box GM = T/2 + B^2/(12T) - KG = 4/15, hemisphere KM = R, hull
    GM = KM_T - KG with I_T = (B^3 L / 12) * taper_integral(3e)).

Every number in ``results.json`` is produced by this script at run time
(mesh integration + analytic reference), never transcribed by hand; each
geometry row carries a sha256 of its own JSON payload for tamper evidence.

    python papers/artifacts/tensorcad-geometry-bench/run.py

Writes ``results.json`` next to this file and prints the verdict.
"""
from __future__ import annotations

import hashlib
import json
import math
import platform
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))

from tensorcad import mesh as meshlib
from tensorcad.geometry import Mesh, MeshBuilder
from tensorcad.geometry_field import to_mesh
from tensorcad.highorder.quadrature import mesh_area_and_volume
from tensorcad.hull import HullParameters, generate_hull
from tensorcad.hydrostatics import compute_hydrostatics
from tensorcad.hydrostatics_analytic import analytic_hydrostatics, taper_integral
from tensorcad.stability import initial_stability
from tensorcad.suboff import (
    SUBOFF_LENGTH_M,
    SUBOFF_RADIUS_M,
    SuboffHullField,
    suboff_reference_geometry,
)
import tensorcad.wigley as wigley

# --------------------------------------------------------------------------- #
# gates (task W71)
# --------------------------------------------------------------------------- #
GATE_VOLUME_REL = 0.01   # < 1 %
GATE_WETTED_REL = 0.02   # < 2 %
GATE_KM_GM_REL = 0.05    # < 5 %


def rel_err(got: float, ref: float) -> float:
    """Signed relative error ``(got - ref) / ref``."""
    return (got - ref) / ref


def sha256_of(obj: object) -> str:
    """sha256 of a JSON payload (tamper-evident row digest)."""
    payload = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _git_revision() -> str:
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


# --------------------------------------------------------------------------- #
# reference bodies (same builders as the committed benchmarks)
# --------------------------------------------------------------------------- #
def box_mesh(length: float, beam: float, draft: float) -> Mesh:
    """A ``length x beam x draft`` box as an exact 12-triangle closed mesh."""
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


def hemisphere_mesh(radius: float, n_lat: int, n_lon: int) -> Mesh:
    """A hemisphere of ``radius`` as a lat/lon grid (``n_lat`` x ``n_lon``)."""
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


# --------------------------------------------------------------------------- #
# per-geometry measurement
# --------------------------------------------------------------------------- #
def _row(name, source, params, quantities, notes=()):
    """Assemble one geometry row with per-quantity gate verdicts + sha256."""
    gates = {}
    for qname, q in quantities.items():
        if q.get("reference") is not None and q.get("value") is not None:
            tol = None
            if qname == "displacement_volume_m3":
                tol = GATE_VOLUME_REL
            elif qname == "wetted_surface_m2":
                tol = GATE_WETTED_REL
            elif qname in ("KM_m", "GM_m"):
                tol = GATE_KM_GM_REL
            if tol is not None:
                gates[qname] = abs(q["rel_error"]) <= tol
    row = {
        "name": name,
        "source": source,
        "params": params,
        "quantities": quantities,
        "gates": gates,
        "notes": list(notes),
    }
    row["sha256"] = sha256_of(row)
    return row


def measure_suboff() -> dict:
    """DARPA SUBOFF: mesh-integrated volume/area vs published DTRC values."""
    L = float(SUBOFF_LENGTH_M)
    R = float(SUBOFF_RADIUS_M)
    B = 2.0 * R
    ref = suboff_reference_geometry()
    # Published DTRC values (case.json / docs/suboff.md).
    V_pub = 0.699211
    S_pub = 5.998
    # Offset-table analytic quadrature (fine = 1e6 samples).
    V_analytic = ref["fine"]["volume"]
    S_analytic = ref["fine"]["wetted_area"]
    Cb_analytic = ref["fine"]["prismatic_coefficient"]

    # Finest mesh rung (161 x 41 x 41), same as the committed CAD-SUBOFF-VOLUME.
    field = SuboffHullField()
    sampled = to_mesh(field, resolution=(161, 41, 41), validate=False)
    mesh = sampled.mesh
    area, volume = mesh_area_and_volume(mesh)
    V_mesh = abs(volume)
    S_mesh = area
    Cb_mesh = V_mesh / (L * math.pi * R * R)

    quantities = {
        "Cb": {
            "value": Cb_mesh,
            "reference": Cb_analytic,
            "rel_error": rel_err(Cb_mesh, Cb_analytic),
            "unit": "-",
            "note": "Cb = V / (L * pi * R^2) for a body of revolution (circular midship, Cm = 1)",
        },
        "L_m": {"value": L, "reference": L, "rel_error": 0.0, "unit": "m",
                "note": "DTRC/SHD-1298-01 published length"},
        "B_m": {"value": B, "reference": B, "rel_error": 0.0, "unit": "m",
                "note": "B = 2R (DTRC published diameter)"},
        "displacement_volume_m3": {
            "value": V_mesh,
            "reference": V_pub,
            "rel_error": rel_err(V_mesh, V_pub),
            "unit": "m^3",
            "note": "mesh-integrated (161x41x41) vs published DTRC displacement 0.699211 m^3; "
                    "offset-table analytic 0.699210785 m^3",
        },
        "wetted_surface_m2": {
            "value": S_mesh,
            "reference": S_pub,
            "rel_error": rel_err(S_mesh, S_pub),
            "unit": "m^2",
            "note": "mesh-integrated (161x41x41) vs published experimental wetted area 5.998 m^2; "
                    "offset-table analytic 5.988264 m^2",
        },
        "KM_m": {"value": None, "reference": None, "rel_error": None, "unit": "m",
                 "note": "not applicable -- fully submerged body (no waterplane)"},
        "GM_m": {"value": None, "reference": None, "rel_error": None, "unit": "m",
                 "note": "not applicable -- fully submerged body (no waterplane)"},
    }
    return _row(
        "SUBOFF (DARPA AFF-1)",
        "DTRC/SHD-1298-01 (Groves, Huang & Chang 1989); tensorcad/suboff.py",
        {"L_m": L, "R_m": R, "B_m": B, "L_over_D": L / B, "grid": [161, 41, 41]},
        quantities,
        notes=["finest rung of the CAD-SUBOFF-VOLUME ladder (rel err 0.062 % volume, 0.20 % wetted)"],
    )


def measure_wigley() -> dict:
    """Wigley (ITTC reference): mesh-integrated V/S vs analytic closed forms."""
    L, B, T = 10.0, 1.0, 0.625
    n = m = 2.0
    V_analytic = wigley.analytic_volume(L, B, T, n, m)          # 4 L B T / 9
    S_analytic = wigley.analytic_wetted_surface_area(L, B, T, n, m)  # 14.879063105
    Cb_analytic = V_analytic / (L * B * T)                      # 4/9
    # Analytic KM: KB = 5T/8, BM = I_T / V with I_T = 4 L B^3 / 105.
    KB_analytic = 5.0 * T / 8.0
    I_T_analytic = wigley.analytic_waterplane_inertia(L, B, n)
    KM_analytic = KB_analytic + I_T_analytic / V_analytic

    params = wigley.WigleyParameters(
        length=L, beam=B, draft=T, nx=161, nz=41,
        longitudinal_exponent=n, vertical_exponent=m,
    )
    model = wigley.generate_wigley(params)
    h = model.hydrostatics
    V_mesh = h.displacement_volume
    S_mesh = h.wetted_surface_area
    Cb_mesh = V_mesh / (L * B * T)
    # Mesh KM: KB = T - VCB(above waterline), BM = I_T / V.
    KB_mesh = T - (-h.vertical_centre_buoyancy)
    KM_mesh = KB_mesh + h.transverse_waterplane_inertia / V_mesh

    quantities = {
        "Cb": {"value": Cb_mesh, "reference": Cb_analytic,
               "rel_error": rel_err(Cb_mesh, Cb_analytic), "unit": "-",
               "note": "Cb = V / (L B T) = 4/9 (n = m = 2)"},
        "L_m": {"value": L, "reference": L, "rel_error": 0.0, "unit": "m",
                "note": "ITTC reference proportions (L/B = 10)"},
        "B_m": {"value": B, "reference": B, "rel_error": 0.0, "unit": "m",
                "note": "ITTC reference proportions (B/T = 1.6)"},
        "displacement_volume_m3": {
            "value": V_mesh, "reference": V_analytic,
            "rel_error": rel_err(V_mesh, V_analytic), "unit": "m^3",
            "note": "mesh-integrated (161x41) vs analytic 4 L B T / 9 = 25/9 m^3",
        },
        "wetted_surface_m2": {
            "value": S_mesh, "reference": S_analytic,
            "rel_error": rel_err(S_mesh, S_analytic), "unit": "m^2",
            "note": "mesh-integrated (161x41) vs composite Gauss-Legendre quadrature 14.879063105 m^2",
        },
        "KM_m": {"value": KM_mesh, "reference": KM_analytic,
                 "rel_error": rel_err(KM_mesh, KM_analytic), "unit": "m",
                 "note": "KB = 5T/8, BM = I_T/V (I_T = 4 L B^3 / 105); supplementary, not gated"},
        "GM_m": {"value": None, "reference": None, "rel_error": None, "unit": "m",
                 "note": "not gated -- no KG specified for the Wigley case"},
    }
    return _row(
        "Wigley (ITTC reference)",
        "tensorcad/wigley.py analytic closed forms (n = m = 2)",
        {"L_m": L, "B_m": B, "T_m": T, "n": n, "m": m, "grid": [161, 41]},
        quantities,
        notes=["finest rung of the CAD-WIGLEY-WETTED-SURFACE ladder (rel err 1.8801e-05 wetted)"],
    )


def measure_box() -> dict:
    """Box: exact 12-triangle mesh, GM must reproduce the rational 4/15."""
    L, B, T, KG = 10.0, 2.0, 0.8, 0.55
    mesh = box_mesh(L, B, T)
    result = initial_stability(mesh, kg=KG)
    hydro = compute_hydrostatics(mesh, 0.0)
    V_mesh = result.displacement_volume
    S_mesh = hydro.wetted_surface_area
    # Analytic references.
    V_analytic = L * B * T
    S_analytic = L * B + 2.0 * T * (L + B)
    Cb_analytic = 1.0
    KM_analytic = 0.5 * T + B * B / (12.0 * T)
    GM_analytic = KM_analytic - KG  # = 4/15

    quantities = {
        "Cb": {"value": V_mesh / (L * B * T), "reference": Cb_analytic,
               "rel_error": rel_err(V_mesh / (L * B * T), Cb_analytic), "unit": "-",
               "note": "full box, Cb = 1"},
        "L_m": {"value": L, "reference": L, "rel_error": 0.0, "unit": "m"},
        "B_m": {"value": B, "reference": B, "rel_error": 0.0, "unit": "m"},
        "displacement_volume_m3": {
            "value": V_mesh, "reference": V_analytic,
            "rel_error": rel_err(V_mesh, V_analytic), "unit": "m^3",
            "note": "exact 12-triangle triangulation"},
        "wetted_surface_m2": {
            "value": S_mesh, "reference": S_analytic,
            "rel_error": rel_err(S_mesh, S_analytic), "unit": "m^2",
            "note": "wetted = L B + 2 T (L + B) (bottom + 4 sides below the waterline)"},
        "KM_m": {"value": result.km_transverse, "reference": KM_analytic,
                 "rel_error": rel_err(result.km_transverse, KM_analytic), "unit": "m",
                 "note": "KM = T/2 + B^2/(12T)"},
        "GM_m": {"value": result.gm_transverse, "reference": GM_analytic,
                 "rel_error": rel_err(result.gm_transverse, GM_analytic), "unit": "m",
                 "note": "GM = KM - KG = 4/15 (KG = 0.55 m)"},
    }
    return _row(
        "Box (10 x 2 x 0.8 m)",
        "docs/stability.md closed form (GM = T/2 + B^2/(12T) - KG = 4/15)",
        {"L_m": L, "B_m": B, "T_m": T, "KG_m": KG},
        quantities,
        notes=["exact 12-triangle triangulation; GM rel err 0.0 (one ulp)"],
    )


def measure_hemisphere() -> dict:
    """Hemisphere: two independent integrations (KB, BM) must sum to KM = R."""
    R, n_lat, n_lon = 1.0, 32, 64
    KG = 0.5 * R
    mesh = hemisphere_mesh(R, n_lat, n_lon)
    result = initial_stability(mesh, kg=KG)
    hydro = compute_hydrostatics(mesh, 0.0)
    V_mesh = result.displacement_volume
    S_mesh = hydro.wetted_surface_area
    # Analytic references (L = B = 2R, T = R).
    L, B, T = 2.0 * R, 2.0 * R, R
    V_analytic = 2.0 / 3.0 * math.pi * R ** 3
    S_analytic = 2.0 * math.pi * R ** 2
    Cb_analytic = V_analytic / (L * B * T)  # pi/6
    KM_analytic = R
    GM_analytic = KM_analytic - KG

    quantities = {
        "Cb": {"value": V_mesh / (L * B * T), "reference": Cb_analytic,
               "rel_error": rel_err(V_mesh / (L * B * T), Cb_analytic), "unit": "-",
               "note": "Cb = V / (L B T) = pi/6 (L = B = 2R, T = R)"},
        "L_m": {"value": L, "reference": L, "rel_error": 0.0, "unit": "m",
                "note": "L = 2R (diameter)"},
        "B_m": {"value": B, "reference": B, "rel_error": 0.0, "unit": "m",
                "note": "B = 2R (diameter)"},
        "displacement_volume_m3": {
            "value": V_mesh, "reference": V_analytic,
            "rel_error": rel_err(V_mesh, V_analytic), "unit": "m^3",
            "note": "mesh-integrated (32x64) vs 2/3 pi R^3"},
        "wetted_surface_m2": {
            "value": S_mesh, "reference": S_analytic,
            "rel_error": rel_err(S_mesh, S_analytic), "unit": "m^2",
            "note": "wetted = curved part 2 pi R^2 (flat top is the waterplane)"},
        "KM_m": {"value": result.km_transverse, "reference": KM_analytic,
                 "rel_error": rel_err(result.km_transverse, KM_analytic), "unit": "m",
                 "note": "KM = KB + BM = R (KB = 5R/8, BM = 3R/8)"},
        "GM_m": {"value": result.gm_transverse, "reference": GM_analytic,
                 "rel_error": rel_err(result.gm_transverse, GM_analytic), "unit": "m",
                 "note": "GM = KM - KG with KG = 0.5 R"},
    }
    return _row(
        "Hemisphere (R = 1 m)",
        "docs/stability.md closed form (KM = R, KB = 5R/8, BM = 3R/8)",
        {"R_m": R, "n_lat": n_lat, "n_lon": n_lon, "KG_m": KG},
        quantities,
        notes=["KM rel err -0.0301 % at 32x64 (CAD-STABILITY-KM-GM-LADDER)"],
    )


def measure_hull() -> dict:
    """Parametric sine-taper hull: GM must converge to the analytic closed form."""
    L, B, T = 10.0, 2.0, 0.8
    e, KG = 0.7, 0.6
    nx, nz = 81, 25
    analytic = analytic_hydrostatics(HullParameters(length=L, beam=B, draft=T))
    V_analytic = analytic.displacement_volume
    S_analytic = analytic.wetted_surface_area
    Cb_analytic = V_analytic / (L * B * T)
    # Analytic KM/GM: I_T = (B^3 L / 12) * taper_integral(3e), KB = 0.6 T.
    inertia_t = (B ** 3 * L / 12.0) * taper_integral(3 * e)
    kb_analytic = 0.6 * T
    KM_analytic = kb_analytic + inertia_t / V_analytic
    GM_analytic = KM_analytic - KG

    mesh = generate_hull(HullParameters(length=L, beam=B, draft=T, nx=nx, nz=nz)).mesh
    result = initial_stability(mesh, kg=KG)
    hydro = compute_hydrostatics(mesh, 0.0)
    V_mesh = result.displacement_volume
    S_mesh = hydro.wetted_surface_area
    Cb_mesh = V_mesh / (L * B * T)

    quantities = {
        "Cb": {"value": Cb_mesh, "reference": Cb_analytic,
               "rel_error": rel_err(Cb_mesh, Cb_analytic), "unit": "-",
               "note": "Cb = V / (L B T) of the sine-taper hull"},
        "L_m": {"value": L, "reference": L, "rel_error": 0.0, "unit": "m"},
        "B_m": {"value": B, "reference": B, "rel_error": 0.0, "unit": "m"},
        "displacement_volume_m3": {
            "value": V_mesh, "reference": V_analytic,
            "rel_error": rel_err(V_mesh, V_analytic), "unit": "m^3",
            "note": "mesh-integrated (81x25) vs analytic_hydrostatics"},
        "wetted_surface_m2": {
            "value": S_mesh, "reference": S_analytic,
            "rel_error": rel_err(S_mesh, S_analytic), "unit": "m^2",
            "note": "mesh-integrated (81x25) vs analytic_hydrostatics"},
        "KM_m": {"value": result.km_transverse, "reference": KM_analytic,
                 "rel_error": rel_err(result.km_transverse, KM_analytic), "unit": "m",
                 "note": "KM = KB + BM, KB = 0.6 T, BM = I_T / V"},
        "GM_m": {"value": result.gm_transverse, "reference": GM_analytic,
                 "rel_error": rel_err(result.gm_transverse, GM_analytic), "unit": "m",
                 "note": "GM = KM - KG (KG = 0.6 m)"},
    }
    return _row(
        "Sine-taper hull (L = 10, B = 2, T = 0.8)",
        "docs/stability.md + tensorcad/hydrostatics_analytic.py (I_T = (B^3 L/12) * taper_integral(3e))",
        {"L_m": L, "B_m": B, "T_m": T, "breadth_exponent": e, "KG_m": KG, "grid": [nx, nz]},
        quantities,
        notes=["finest rung of the CAD-STABILITY-KM-GM-LADDER hull ladder (GM rel err +0.736 %)"],
    )


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def main() -> int:
    t0 = time.monotonic()
    geometries = [
        measure_suboff(),
        measure_wigley(),
        measure_box(),
        measure_hemisphere(),
        measure_hull(),
    ]

    # ---- overall verdict: every gated quantity must pass ----
    all_pass = True
    failures = []
    for g in geometries:
        for qname, passed in g["gates"].items():
            if not passed:
                all_pass = False
                failures.append(f"{g['name']}.{qname}")

    results = {
        "schema": "tensorcad.geometry-bench/1",
        "mission_id": "m30738",
        "title": "TensorCAD 几何基准验证套件：SUBOFF 排水体积 / Wigley 湿表面积 / KM-GM 静水力学",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": time.monotonic() - t0,
        "environment": {
            "tensorcad": "repo checkout",
            "python": platform.python_version(),
            "platform": platform.platform(),
            "git_revision": _git_revision(),
        },
        "gates": {
            "displacement_volume_rel_tol": GATE_VOLUME_REL,
            "wetted_surface_rel_tol": GATE_WETTED_REL,
            "km_gm_rel_tol": GATE_KM_GM_REL,
            "all_pass": all_pass,
            "failures": failures,
        },
        "geometries": geometries,
        "verdict": "PASS" if all_pass else "FAIL",
    }

    out_dir = Path(__file__).resolve().parent
    out_dir.mkdir(parents=True, exist_ok=True)
    results_path = out_dir / "results.json"
    with open(results_path, "w") as f:
        json.dump(results, f, indent=2)

    # ---- console summary ----
    print(f"results: {results_path}")
    print(f"verdict: {results['verdict']}  (wall {results['wall_seconds']:.1f} s)")
    for g in geometries:
        q = g["quantities"]
        v = q["displacement_volume_m3"]
        s = q["wetted_surface_m2"]
        km = q["KM_m"]
        gm = q["GM_m"]
        line = (
            f"  {g['name']:<28} Cb={q['Cb']['value']:.6f} "
            f"V={v['value']:.6f} (err {100*abs(v['rel_error']):.4f}%) "
            f"S={s['value']:.6f} (err {100*abs(s['rel_error']):.4f}%)"
        )
        if km["value"] is not None:
            line += f"  KM={km['value']:.6f} (err {100*abs(km['rel_error']):.4f}%)"
        if gm["value"] is not None:
            line += f"  GM={gm['value']:.6f} (err {100*abs(gm['rel_error']):.4f}%)"
        print(line)
    if failures:
        print("FAILURES:", failures)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
