#!/usr/bin/env python3
"""Benchmark CAD-ELLIPTIC-SECTION-GZ (mission 32309, round 1).

Elliptic-section prism righting arm vs the exact closed form: ring-count convergence.

One-click reproduction (from the repo root):

    python benchmarks/CAD-ELLIPTIC-SECTION-GZ/run.py --out runs/case_cad_elliptic_section_gz

What it does
------------
1.  Reference check (independent route): the immersed section at every heel is the
    half of the ellipse below the line through its centre with world-vertical normal
    n = (-sin phi, cos phi).  That region's area and centroid are integrated *directly*
    by Gauss-Legendre quadrature over the smooth arc integrals (no 4/(3 pi) centroid
    theorem, no (a^2 - b^2) factor anywhere), and GZ is rebuilt from first principles
    as GZ = y_B - y_G in the world frame.  The circular limit a = b = R is checked
    against the textbook caisson answer GZ = (R - KG) sin(phi).  If the independent
    numbers disagree with the case refs, the verified values supersede (recorded in
    verdict.notes).
2.  Mesh route: for each ring rung (48, 96, 192) the watertight prism mesh from
    :func:`tensorcad.elliptic_section.elliptic_prism_mesh` is fed to the
    divergence-theorem integrator :func:`tensorcad.righting_arm.righting_arm`;
    GM0 is the central difference of the mesh GZ at +/-0.5 deg.
3.  Verdict: predeclared criteria in case.json (GZ within 2 % at ring 192, GM0 within
    2 % at ring 192, rung-to-rung monotone |rel_err| at both heels, reference check).

Outputs (under --out): results.json, verdict.json, gz_curves.png, convergence.png.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from tensorcad.elliptic_section import (  # noqa: E402
    elliptic_gm0,
    elliptic_prism_mesh,
    elliptic_righting_arm,
)
from tensorcad.righting_arm import righting_arm  # noqa: E402

CASE = Path(__file__).resolve().parent / "case.json"


# ---------------------------------------------------------------------------
# independent numerical reference (direct quadrature, no closed-form factor)
# ---------------------------------------------------------------------------
def _gl_arc_integral(func, theta_lo: float, theta_hi: float, n: int = 200) -> float:
    """Gauss-Legendre integral of a smooth func over [theta_lo, theta_hi]."""
    x, w = np.polynomial.legendre.leggauss(n)
    half = 0.5 * (theta_hi - theta_lo)
    mid = 0.5 * (theta_hi + theta_lo)
    pts = mid + half * x
    return float(half * np.sum(w * np.array([func(t) for t in pts])))


def numeric_gz(a: float, b: float, kg: float, heel_deg: float, n: int = 200) -> dict:
    """GZ from first principles: quadrature of the actual immersed half-ellipse.

    The waterline passes through the ellipse centre (half immersion + central
    symmetry), so the immersed region is the arc of the ellipse on one side of the
    line n . (y, z) = 0 with n = (-sin phi, cos phi).  Parametrising the ellipse by
    (a cos t, b sin t), the line crosses it at t* and t* + pi and the radial
    integrals collapse to 1-D arc integrals of smooth functions:

        Area = (a b / 2) * (arc length in t)
        int y dA = (a^2 b / 3) * int cos t dt   over the immersed arc
        int z dA = (a b^2 / 3) * int sin t dt   over the immersed arc
    """
    phi = math.radians(heel_deg)
    s, c = math.sin(phi), math.cos(phi)
    # line: -a y' s + b z' c = 0 with (y', z') = (cos t, sin t) direction
    t_star = math.atan2(a * s, b * c)
    # immersed side: -a cos t s + b sin t c < 0
    def side(t: float) -> float:
        return -a * math.cos(t) * s + b * math.sin(t) * c

    if side(t_star + math.pi / 2.0) < 0.0:
        lo, hi = t_star, t_star + math.pi
    else:
        lo, hi = t_star + math.pi, t_star + 2.0 * math.pi
    area = 0.5 * a * b * (hi - lo)
    yb = (a * a * b / 3.0) * _gl_arc_integral(math.cos, lo, hi, n) / area
    zb = (a * b * b / 3.0) * _gl_arc_integral(math.sin, lo, hi, n) / area
    # world frame of the heeled body (rotation by -phi about x): y_w = y c + z s
    yb_world = yb * c + zb * s
    y_g_world = (-b + kg) * s  # G at height KG above the keel (keel at z = -b)
    return {"gz": yb_world - y_g_world, "area": area, "yb": yb, "zb": zb}


def _five_point_derivative(func, step_deg: float) -> float:
    """f'(0) by the O(step^4) five-point stencil at +/-step, +/-2*step."""
    d = math.radians(step_deg)
    return (func(-2.0 * step_deg) - 8.0 * func(-step_deg)
            + 8.0 * func(step_deg) - func(2.0 * step_deg)) / (12.0 * d)


def independent_reference(a: float, b: float, kg: float, heels_deg, gm0_step_deg: float) -> dict:
    """Numeric values keyed by the case ref quantity names."""
    out = {}
    for heel in heels_deg:
        out[f"righting_arm_at_{heel:g}_deg"] = numeric_gz(a, b, kg, heel)["gz"]
    out["gm0"] = _five_point_derivative(
        lambda h: numeric_gz(a, b, kg, h)["gz"], gm0_step_deg)
    # circular-limit anchor: a = b = R  ->  GZ = (R - KG) sin(phi) exactly
    r = 1.0
    circ = numeric_gz(r, r, kg, 30.0)["gz"]
    out["circular_limit_check"] = {
        "numeric_gz_30deg": circ,
        "textbook_gz_30deg": (r - kg) * math.sin(math.radians(30.0)),
        "rel_diff": abs(circ - (r - kg) * math.sin(math.radians(30.0)))
        / abs((r - kg) * math.sin(math.radians(30.0))),
    }
    return out


# ---------------------------------------------------------------------------
# mesh route
# ---------------------------------------------------------------------------
def mesh_route(a: float, b: float, length: float, kg: float,
               rings, heels_deg, gm0_step_deg: float) -> dict:
    out = {}
    for ring in rings:
        mesh = elliptic_prism_mesh(a, b, length, ring=ring, waterline_z=0.0)
        rung = {"n_vertices": len(mesh.vertices), "n_faces": len(mesh.faces)}
        for heel in heels_deg:
            ra = righting_arm(mesh, heel_deg=heel, kg=kg, waterline_z=0.0)
            rung[f"righting_arm_at_{heel:g}_deg"] = ra.righting_arm
            rung[f"volume_residual_{heel:g}_deg"] = ra.volume_residual
        rung["gm0"] = _five_point_derivative(
            lambda h: righting_arm(mesh, heel_deg=h, kg=kg, waterline_z=0.0).righting_arm,
            gm0_step_deg)
        out[str(ring)] = rung
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="runs/case_cad_elliptic_section_gz",
                        help="output directory (relative to repo root or absolute)")
    args = parser.parse_args()
    out_dir = Path(args.out)
    if not out_dir.is_absolute():
        out_dir = REPO_ROOT / out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    case = json.loads(CASE.read_text())
    p = case["params"]
    a, b, kg, length = p["a_m"], p["b_m"], p["kg_m"], p["length_m"]
    rings, heels = p["rings"], p["heels_deg"]
    gm0_step = p["gm0_fd_half_step_deg"]
    rel_tol = case["tolerance"]["rel_tol"]
    t0 = time.time()

    # --- 1. reference check -------------------------------------------------
    closed = {
        f"righting_arm_at_{h:g}_deg": elliptic_righting_arm(a, b, h, kg=kg) for h in heels
    }
    closed["gm0"] = elliptic_gm0(a, b, kg=kg)
    case_refs = {r["quantity"]: r["value"] for r in case["ref"]}
    numeric = independent_reference(a, b, kg, heels, gm0_step)
    ref_check = {}
    for key, case_val in case_refs.items():
        num_val = numeric[key]
        ref_check[key] = {
            "case_ref": case_val,
            "closed_form": closed[key],
            "independent_numeric": num_val,
            "numeric_vs_case_rel_diff": abs(num_val - case_val) / abs(case_val),
        }
    ref_ok = all(v["numeric_vs_case_rel_diff"] <= 1e-4 for v in ref_check.values())
    circ = numeric["circular_limit_check"]
    ref_ok = ref_ok and circ["rel_diff"] <= 1e-4
    # verified refs: case refs stand unless the independent route disagrees
    verified_refs = dict(case_refs)
    notes = []
    for key in case_refs:
        if ref_check[key]["numeric_vs_case_rel_diff"] > 1e-4:
            verified_refs[key] = ref_check[key]["independent_numeric"]
            notes.append(
                f"ref {key}: case value {case_refs[key]} superseded by verified "
                f"{verified_refs[key]} (independent quadrature)"
            )

    # --- 2. mesh route -------------------------------------------------------
    mesh_results = mesh_route(a, b, length, kg, rings, heels, gm0_step)

    # --- 3. errors and criteria ---------------------------------------------
    quantities = list(case_refs.keys())
    gz_keys = [f"righting_arm_at_{h:g}_deg" for h in heels]
    rel_error = {str(ring): {} for ring in rings}
    for ring in rings:
        for key in quantities:
            got = mesh_results[str(ring)][key]
            ref = verified_refs[key]
            rel_error[str(ring)][key] = abs(got - ref) / abs(ref)

    last = str(rings[-1])
    max_gz_err_192 = max(rel_error[last][k] for k in gz_keys)
    gm0_err_192 = rel_error[last]["gm0"]
    mono = {}
    for k in gz_keys:
        seq = [rel_error[str(r)][k] for r in rings]
        mono[k] = all(later < earlier for earlier, later in zip(seq, seq[1:]))
    mono_ok = all(mono.values())

    pass_gz = max_gz_err_192 <= rel_tol
    pass_gm0 = gm0_err_192 <= rel_tol
    verdict = "PASS" if (ref_ok and pass_gz and pass_gm0 and mono_ok) else "FAIL"

    results = {
        "case": case["code"],
        "mission_id": case["mission_id"],
        "round": case["round"],
        "params": p,
        "ref_check": ref_check,
        "circular_limit_check": circ,
        "verified_refs": verified_refs,
        "mesh": mesh_results,
        "rel_error": rel_error,
        "monotonicity": mono,
        "criteria": {
            "ref_check_ok": ref_ok,
            "gz_at_ring_192": {"value": max_gz_err_192, "limit": rel_tol, "ok": pass_gz},
            "gm0_at_ring_192": {"value": gm0_err_192, "limit": rel_tol, "ok": pass_gm0},
            "monotonicity_ok": mono_ok,
        },
        "verdict": verdict,
        "wall_time_s": round(time.time() - t0, 2),
    }
    (out_dir / "results.json").write_text(json.dumps(results, indent=2) + "\n")

    # --- 4. figures ----------------------------------------------------------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    dense = np.linspace(0.0, 90.0, 181)
    ladder = list(range(0, 91, 5))  # mesh curve on a coarse ladder (bisection solve per heel)
    gz_exact = [elliptic_righting_arm(a, b, h, kg=kg) for h in dense]
    fig, ax = plt.subplots(figsize=(7.0, 4.6), dpi=140)
    ax.plot(dense, gz_exact, "k-", lw=2.0, label="closed form")
    for ring, style in zip(rings, ("r--", "b-.", "g-")):
        ax.plot(ladder, [righting_arm(
            elliptic_prism_mesh(a, b, length, ring=ring, waterline_z=0.0),
            heel_deg=h, kg=kg, waterline_z=0.0).righting_arm for h in ladder],
            style, lw=1.2, label=f"mesh ring {ring}")
    for h in heels:
        ax.axvline(h, color="0.8", lw=0.8)
    ax.set_xlabel("heel (deg)")
    ax.set_ylabel("GZ (m)")
    ax.set_title(f"Elliptic prism a={a} b={b} KG={kg}: GZ vs heel")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_dir / "gz_curves.png")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4.4), dpi=140)
    for key, marker in zip(quantities, ("o", "s", "^")):
        ax.loglog(rings, [rel_error[str(r)][key] for r in rings],
                  marker, lw=1.2, label=key)
    ax.axhline(rel_tol, color="r", ls=":", lw=1.0, label=f"rel_tol = {rel_tol}")
    ax.set_xlabel("ring count")
    ax.set_ylabel("|relative error|")
    ax.set_title("Convergence to the closed form")
    ax.legend()
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(out_dir / "convergence.png")
    plt.close(fig)

    # --- 5. verdict ----------------------------------------------------------
    got = {key: mesh_results[last][key] for key in quantities}
    verdict_doc = {
        "mission_id": case["mission_id"],
        "round": case["round"],
        "verdict": verdict,
        "ref": {key: verified_refs[key] for key in quantities},
        "got": got,
        "rel_error": {key: rel_error[last][key] for key in quantities},
        "rel_error_by_rung": rel_error,
        "monotonicity": mono,
        "tolerance": case["tolerance"],
        "repro_cmd": "python benchmarks/CAD-ELLIPTIC-SECTION-GZ/run.py --out runs/case_cad_elliptic_section_gz",
        "artifacts": [
            "runs/case_cad_elliptic_section_gz/results.json",
            "runs/case_cad_elliptic_section_gz/gz_curves.png",
            "runs/case_cad_elliptic_section_gz/convergence.png",
        ],
        "notes": "; ".join(notes) if notes else (
            "independent quadrature reference agrees with case refs to "
            + ", ".join(f"{k}: {v['numeric_vs_case_rel_diff']:.1e}" for k, v in ref_check.items())
            + f"; circular limit a=b check rel diff {circ['rel_diff']:.1e}"
        ),
    }
    (out_dir / "verdict.json").write_text(json.dumps(verdict_doc, indent=2) + "\n")
    (Path(__file__).resolve().parent / "verdict.json").write_text(
        json.dumps(verdict_doc, indent=2) + "\n"
    )

    # --- 6. console summary ---------------------------------------------------
    print(f"verdict: {verdict}")
    print(f"ref check ok: {ref_ok} (circular limit rel diff {circ['rel_diff']:.2e})")
    for key in quantities:
        seq = [f"{rel_error[str(r)][key]:.3e}" for r in rings]
        print(f"  {key:24s} rel_err ring 48/96/192 = {seq[0]} / {seq[1]} / {seq[2]}")
    print(f"  max GZ rel err @192 = {max_gz_err_192:.3e} (limit {rel_tol})")
    print(f"  GM0 rel err @192    = {gm0_err_192:.3e} (limit {rel_tol})")
    print(f"  monotone |err| 48->96->192: {mono}")
    print(f"  wall time {results['wall_time_s']} s; artifacts in {out_dir}")
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
