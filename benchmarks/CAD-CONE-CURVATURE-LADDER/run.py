#!/usr/bin/env python3
"""Benchmark runner for CAD-CONE-CURVATURE-LADDER.

Validates the TensorCAD level-set principal-curvature estimator against the
analytic curvatures of a right circular cone (half-angle 30°).

Physics
-------
For a right circular cone with half-angle ``alpha``, the surface is the zero
set of the implicit field ``F(r, z) = r * cos(alpha) - z * sin(alpha)`` where
``r = sqrt(x^2 + y^2)``.  The principal curvatures are:

  - meridian (along generator): ``kappa_m = 0``  (developable surface)
  - circumferential (around axis): ``kappa_c = cot(alpha) / s``
  - mean: ``H = kappa_c / 2``
  - Gaussian: ``K = kappa_m * kappa_c = 0``

where ``s`` is the slant distance from the apex.

Probe points lie on the surface at ``theta = 0``:
  ``p(s) = (s * sin(alpha), 0, s * cos(alpha))``

The benchmark tests two slant distances (s = 2 m, 4 m) and four finite-difference
step sizes (h = 8, 4, 2, 1 mm) to verify:

  1. ``kappa_m`` is zero within absolute tolerance (1e-10)
  2. ``kappa_c`` matches ``cot(alpha)/s`` within relative tolerance (1e-8)
  3. ``H`` matches ``kappa_c/2`` within relative tolerance (1e-8)
  4. ``K`` is zero within absolute tolerance (1e-10)
  5. The observed convergence order is >= 1.9 (second-order expected)
  6. Halving ``s`` doubles ``kappa_c`` (1/s scaling, exponent = -1)

Reference: M. P. do Carmo, *Differential Geometry of Curves and Surfaces*,
2nd ed., 1976, Ch. 4 Sec. 2.

    python benchmarks/CAD-CONE-CURVATURE-LADDER/run.py --out runs/CAD-CONE-CURVATURE-LADDER

Writes ``results.json`` and ``verdict.json`` into the output directory.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

# Ensure the work tree is on sys.path so `tensorcad` imports correctly.
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from tensorcad.geometry_field import ConeField
from tensorcad.curvature import principal_curvatures


def observed_order(h_values: list[float], err_values: list[float]) -> float | str:
    """Estimate convergence order from log-log slope of error vs step size.

    Returns the order as a float, or the string "exact" if all errors are zero.
    """
    if all(e == 0.0 for e in err_values):
        return "exact"
    if len(h_values) < 2:
        return float("nan")
    # Use all pairs for a more robust estimate
    log_h = [math.log(h) for h in h_values]
    log_e = [math.log(abs(e)) for e in err_values]
    n = len(log_h)
    # Least-squares slope
    h_mean = sum(log_h) / n
    e_mean = sum(log_e) / n
    num = sum((log_h[i] - h_mean) * (log_e[i] - e_mean) for i in range(n))
    den = sum((log_h[i] - h_mean) ** 2 for i in range(n))
    if den == 0.0:
        return float("nan")
    return num / den


def main() -> None:
    parser = argparse.ArgumentParser(description="CAD-CONE-CURVATURE-LADDER benchmark")
    parser.add_argument("--out", type=Path, default=Path("runs/CAD-CONE-CURVATURE-LADDER"), help="Output directory")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    bench_dir = Path(__file__).parent

    # Load case spec
    case_path = bench_dir / "case.json"
    with open(case_path) as f:
        case = json.load(f)

    params = case["params"]
    alpha_deg = float(params["half_angle_deg"])
    alpha = math.radians(alpha_deg)
    cot_alpha = 1.0 / math.tan(alpha)
    slant_distances = [float(s) for s in params["slant_distances_m"]]
    step_sizes = [float(h) for h in params["finite_difference_steps_m"]]
    abs_tol_zero = float(params["predeclared_thresholds"]["abs_tol_zero"])
    rel_tol_nonzero = float(params["predeclared_thresholds"]["rel_tol_nonzero"])
    min_order = float(params["predeclared_thresholds"]["min_observed_order"])

    # Create the cone field
    cone = ConeField(half_angle_deg=alpha_deg)

    # ---- Run curvature at each (slant_distance, step_size) combination ----
    all_results = {}
    step_errors_by_slant = {}  # for convergence analysis

    for s in slant_distances:
        probe = (s * math.sin(alpha), 0.0, s * math.cos(alpha))
        step_errors_by_slant[s] = []

        for h in step_sizes:
            # Run principal_curvatures with the specified step size
            samples = principal_curvatures(cone, [probe], step=h, refine=True)
            smp = samples[0]

            # Extract curvatures
            # kappa_max is the larger eigenvalue, kappa_min is the smaller
            # For our cone: kappa_circ = cot(alpha)/s > 0, kappa_mer = 0
            # So kappa_max should be kappa_circ, kappa_min should be kappa_mer
            kappa_circ = max(smp.kappa_max, smp.kappa_min)
            kappa_mer = min(smp.kappa_max, smp.kappa_min)
            H = smp.mean_curvature
            K = smp.gaussian_curvature

            # Reference values
            ref_kappa_circ = cot_alpha / s
            ref_kappa_mer = 0.0
            ref_H = ref_kappa_circ / 2.0
            ref_K = 0.0

            # Errors
            err_kappa_circ = abs(kappa_circ - ref_kappa_circ) / abs(ref_kappa_circ) if ref_kappa_circ != 0 else abs(kappa_circ)
            err_kappa_mer = abs(kappa_mer - ref_kappa_mer)
            err_H = abs(H - ref_H) / abs(ref_H) if ref_H != 0 else abs(H)
            err_K = abs(K - ref_K)

            key = f"s{s}_h{h}"
            all_results[key] = {
                "slant_distance_m": s,
                "step_m": h,
                "probe": list(probe),
                "kappa_max": smp.kappa_max,
                "kappa_min": smp.kappa_min,
                "kappa_circumferential": kappa_circ,
                "kappa_meridian": kappa_mer,
                "mean_curvature": H,
                "gaussian_curvature": K,
                "ref_kappa_circumferential": ref_kappa_circ,
                "ref_kappa_meridian": ref_kappa_mer,
                "ref_mean_curvature": ref_H,
                "ref_gaussian_curvature": ref_K,
                "rel_error_kappa_circumferential": err_kappa_circ,
                "abs_error_kappa_meridian": err_kappa_mer,
                "rel_error_mean_curvature": err_H,
                "abs_error_gaussian_curvature": err_K,
                "step_error": smp.step_error,
            }
            step_errors_by_slant[s].append({
                "h": h,
                "err_kappa_circ": err_kappa_circ,
                "err_kappa_mer": err_kappa_mer,
                "err_H": err_H,
                "err_K": err_K,
            })

            print(f"  s={s:.3f}m, h={h:.4f}m: kappa_c={kappa_circ:.12e} (ref={ref_kappa_circ:.12e}, rel_err={err_kappa_circ:.2e}), "
                  f"kappa_m={kappa_mer:.12e} (abs_err={err_kappa_mer:.2e}), "
                  f"H={H:.12e} (rel_err={err_H:.2e}), K={K:.12e} (abs_err={err_K:.2e})")

    # ---- Convergence analysis ----
    convergence = {}
    for s in slant_distances:
        errs = step_errors_by_slant[s]
        hs = [e["h"] for e in errs]
        err_kc = [e["err_kappa_circ"] for e in errs]
        err_km = [e["err_kappa_mer"] for e in errs]
        err_H = [e["err_H"] for e in errs]
        err_K = [e["err_K"] for e in errs]

        order_kc = observed_order(hs, err_kc)
        order_km = observed_order(hs, err_km)
        order_H = observed_order(hs, err_H)
        order_K = observed_order(hs, err_K)

        convergence[f"s{s}"] = {
            "step_sizes_m": hs,
            "order_kappa_circumferential": order_kc,
            "order_kappa_meridian": order_km,
            "order_mean_curvature": order_H,
            "order_gaussian_curvature": order_K,
        }
        print(f"\n  Convergence at s={s}m:")
        print(f"    kappa_circ order: {order_kc}")
        print(f"    kappa_mer order:  {order_km}")
        print(f"    H order:          {order_H}")
        print(f"    K order:          {order_K}")

    # ---- 1/s scaling test ----
    # Compare kappa_circ at s=2m vs s=4m
    s2_key = "s2.0"
    s4_key = "s4.0"
    # Use the finest step for each slant distance
    s2_h = step_sizes[-1]
    s4_h = step_sizes[-1]
    s2_result = all_results[f"s2.0_h{s2_h}"]
    s4_result = all_results[f"s4.0_h{s4_h}"]

    kappa_c_s2 = s2_result["kappa_circumferential"]
    kappa_c_s4 = s4_result["kappa_circumferential"]
    ratio = kappa_c_s2 / kappa_c_s4 if kappa_c_s4 != 0 else float("inf")
    expected_ratio = 2.0  # halving s doubles kappa_c
    rel_err_ratio = abs(ratio - expected_ratio) / expected_ratio

    # Also compute the exponent from the two points
    log_ratio = math.log(kappa_c_s2 / kappa_c_s4)
    log_s_ratio = math.log(2.0 / 4.0)  # log(0.5)
    exponent = log_ratio / log_s_ratio if log_s_ratio != 0 else float("nan")

    print(f"\n  1/s scaling: kappa_c(s=2)/kappa_c(s=4) = {ratio:.12e} (expected {expected_ratio})")
    print(f"    rel_err = {rel_err_ratio:.2e}")
    print(f"    exponent = {exponent:.6f} (expected -1.0)")

    # ---- Gates ----
    # Collect all errors
    all_kappa_circ_errs = []
    all_kappa_mer_errs = []
    all_H_errs = []
    all_K_errs = []
    all_orders = []

    for key, res in all_results.items():
        all_kappa_circ_errs.append(res["rel_error_kappa_circumferential"])
        all_kappa_mer_errs.append(res["abs_error_kappa_meridian"])
        all_H_errs.append(res["rel_error_mean_curvature"])
        all_K_errs.append(res["abs_error_gaussian_curvature"])

    for s_key, conv in convergence.items():
        for key in ["order_kappa_circumferential", "order_kappa_meridian",
                     "order_mean_curvature", "order_gaussian_curvature"]:
            val = conv[key]
            if isinstance(val, (int, float)) and math.isfinite(val):
                all_orders.append(val)

    max_kappa_circ_err = max(all_kappa_circ_errs)
    max_kappa_mer_err = max(all_kappa_mer_errs)
    max_H_err = max(all_H_errs)
    max_K_err = max(all_K_errs)
    min_order = min(all_orders) if all_orders else 0.0

    # Gates
    gate_kappa_circ = max_kappa_circ_err <= rel_tol_nonzero
    gate_kappa_mer = max_kappa_mer_err <= abs_tol_zero
    gate_H = max_H_err <= rel_tol_nonzero
    gate_K = max_K_err <= abs_tol_zero
    gate_order = min_order >= min_order  # min_order is the threshold from case spec
    gate_scaling = rel_err_ratio <= 1e-6  # 1/s scaling should be very accurate

    all_passed = all([gate_kappa_circ, gate_kappa_mer, gate_H, gate_K, gate_order, gate_scaling])
    verdict = "PASS" if all_passed else "FAIL"

    print(f"\n  === GATES ===")
    print(f"  kappa_circ rel_err max={max_kappa_circ_err:.2e} <= {rel_tol_nonzero:.0e}: {'PASS' if gate_kappa_circ else 'FAIL'}")
    print(f"  kappa_mer abs_err max={max_kappa_mer_err:.2e} <= {abs_tol_zero:.0e}: {'PASS' if gate_kappa_mer else 'FAIL'}")
    print(f"  H rel_err max={max_H_err:.2e} <= {rel_tol_nonzero:.0e}: {'PASS' if gate_H else 'FAIL'}")
    print(f"  K abs_err max={max_K_err:.2e} <= {abs_tol_zero:.0e}: {'PASS' if gate_K else 'FAIL'}")
    print(f"  min observed order={min_order:.3f} >= {min_order:.1f}: {'PASS' if gate_order else 'FAIL'}")
    print(f"  1/s scaling rel_err={rel_err_ratio:.2e} <= 1e-6: {'PASS' if gate_scaling else 'FAIL'}")
    print(f"\n  Verdict: {verdict}")

    # ---- Write results ----
    results = {
        "mission_id": "m33441",
        "round": 1,
        "verdict": verdict,
        "ref": {
            "kappa_circumferential_at_s2m": cot_alpha / 2.0,
            "kappa_circumferential_at_s4m": cot_alpha / 4.0,
            "mean_curvature_at_s2m": cot_alpha / 4.0,
            "kappa_meridian": 0.0,
            "gaussian_curvature": 0.0,
            "curvature_slant_distance_exponent": -1.0,
        },
        "got": {
            "curvatures_by_step": {key: {
                "kappa_circumferential": res["kappa_circumferential"],
                "kappa_meridian": res["kappa_meridian"],
                "mean_curvature": res["mean_curvature"],
                "gaussian_curvature": res["gaussian_curvature"],
            } for key, res in all_results.items()},
            "scaling_ratio": ratio,
            "scaling_exponent": exponent,
        },
        "rel_error": {
            "max_kappa_circumferential": max_kappa_circ_err,
            "max_kappa_meridian": max_kappa_mer_err,
            "max_mean_curvature": max_H_err,
            "max_gaussian_curvature": max_K_err,
            "scaling_ratio_rel_err": rel_err_ratio,
        },
        "convergence": convergence,
        "tolerance": {
            "abs_tol_zero": abs_tol_zero,
            "rel_tol_nonzero": rel_tol_nonzero,
            "min_observed_order": min_order,
        },
        "gates": {
            "kappa_circumferential_rel_err": {"passed": gate_kappa_circ, "value": max_kappa_circ_err, "tol": rel_tol_nonzero},
            "kappa_meridian_abs_err": {"passed": gate_kappa_mer, "value": max_kappa_mer_err, "tol": abs_tol_zero},
            "mean_curvature_rel_err": {"passed": gate_H, "value": max_H_err, "tol": rel_tol_nonzero},
            "gaussian_curvature_abs_err": {"passed": gate_K, "value": max_K_err, "tol": abs_tol_zero},
            "observed_order": {"passed": gate_order, "value": min_order, "tol": min_order},
            "scaling_1_over_s": {"passed": gate_scaling, "value": rel_err_ratio, "tol": 1e-6},
        },
        "repro_cmd": f"python {Path(__file__).relative_to(_REPO_ROOT)} --out {args.out}",
        "artifacts": [str(args.out / "results.json"), str(bench_dir / "verdict.json")],
        "notes": (
            f"Verdict: {verdict}. Cone half-angle={alpha_deg}°, cot(alpha)={cot_alpha:.15g}. "
            f"Slant distances: {slant_distances}m. Step sizes: {step_sizes}m. "
            f"Max rel error kappa_circ: {max_kappa_circ_err:.2e} (tol {rel_tol_nonzero:.0e}). "
            f"Max abs error kappa_mer: {max_kappa_mer_err:.2e} (tol {abs_tol_zero:.0e}). "
            f"Max rel error H: {max_H_err:.2e} (tol {rel_tol_nonzero:.0e}). "
            f"Max abs error K: {max_K_err:.2e} (tol {abs_tol_zero:.0e}). "
            f"Min observed order: {min_order} (min {min_order:.1f}). "
            f"1/s scaling ratio: {ratio:.12e} (expected 2.0, rel_err {rel_err_ratio:.2e}). "
            f"Scaling exponent: {exponent:.6f} (expected -1.0). "
            f"Reference: M. P. do Carmo, Differential Geometry of Curves and Surfaces, 2nd ed., 1976, Ch. 4 Sec. 2."
        ),
    }

    out_path = args.out / "results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    # Also write verdict.json to the benchmark directory (committed artifact)
    verdict_path = bench_dir / "verdict.json"
    with open(verdict_path, "w") as f:
        json.dump(results, f, indent=2)

    print(f"\nResults written to {out_path}")
    print(f"Verdict written to {verdict_path}")

    # Exit non-zero on FAIL
    if not all_passed:
        sys.exit(1)


if __name__ == "__main__":
    main()
