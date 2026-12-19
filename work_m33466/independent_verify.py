#!/usr/bin/env python3
"""Independent re-verification for BENCH-CAD-CONE-CURVATURE-LADDER (audit m33466).

Independence properties (deliberately different from the subject's run.py):
  1. Reference values are derived HERE from the parametric cone
     p(s,theta) = (s sin a cos t, s sin a sin t, s cos a) via the first and
     second fundamental forms (E,F,G / e,f,g) -- not read from case.json.
  2. Curvatures are computed with a self-contained level-set estimator:
     7-point central-difference Hessian of F (NOT finite differences of the
     analytic gradient as tensorcad.curvature does), own tangent basis, own
     2x2 eigen solve, own Richardson extrapolation.
  3. rel_error is recomputed from the subject's rerun results.json against
     BOTH the case.json refs and the refs derived here.
"""
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
BENCH = REPO / "benchmarks" / "CAD-CONE-CURVATURE-LADDER"
RERUN = REPO / "runs" / "CAD-CONE-CURVATURE-LADDER" / "results.json"

ALPHA_DEG = 30.0
a = math.radians(ALPHA_DEG)
SIN, COS = math.sin(a), math.cos(a)
COT = COS / SIN  # cot(30 deg) = sqrt(3)

# ---------------------------------------------------------------- refs (own)
def ref_bundle(s: float) -> dict:
    """Principal curvatures of the cone at slant distance s, from fundamental forms.

    p_s  = (sin a cos t, sin a sin t, cos a)          -> E = 1
    p_t  = (-s sin a sin t, s sin a cos t, 0)         -> F = 0, G = s^2 sin^2 a
    n    = (-cos a cos t, -cos a sin t, sin a)        (unit, inward)
    e = p_ss.n = 0 ; f = p_st.n = 0 ; g = p_tt.n = s sin a cos a
    principal curvatures (F=f=0): k1 = e/E = 0, k2 = g/G = cos a / (s sin a)
    """
    kc = COT / s
    return {
        "kappa_circumferential": kc,
        "kappa_meridian": 0.0,
        "mean_curvature": 0.5 * kc,
        "gaussian_curvature": 0.0,
    }

# ------------------------------------------- independent level-set estimator
def F(x, y, z):
    return math.sqrt(x * x + y * y) * COS - z * SIN

def grad_F(x, y, z, h):
    """Central-difference gradient (own code)."""
    return (
        (F(x + h, y, z) - F(x - h, y, z)) / (2 * h),
        (F(x, y + h, z) - F(x, y - h, z)) / (2 * h),
        (F(x, y, z + h) - F(x, y, z - h)) / (2 * h),
    )

def hess_F(x, y, z, h):
    """7-point central stencil Hessian (own code; different path than subject)."""
    f0 = F(x, y, z)
    H = [[0.0] * 3 for _ in range(3)]
    for i, (dx, dy, dz) in enumerate(((h, 0, 0), (0, h, 0), (0, 0, h))):
        H[i][i] = (F(x + dx, y + dy, z + dz) - 2 * f0 + F(x - dx, y - dy, z - dz)) / (h * h)
    H[0][1] = (F(x + h, y + h, z) - F(x + h, y - h, z) - F(x - h, y + h, z) + F(x - h, y - h, z)) / (4 * h * h)
    H[1][0] = H[0][1]
    H[0][2] = (F(x + h, y, z + h) - F(x + h, y, z - h) - F(x - h, y, z + h) + F(x - h, y, z - h)) / (4 * h * h)
    H[2][0] = H[0][2]
    H[1][2] = (F(x, y + h, z + h) - F(x, y + h, z - h) - F(x, y - h, z + h) + F(x, y - h, z - h)) / (4 * h * h)
    H[2][1] = H[1][2]
    return H

def _unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return (v[0] / n, v[1] / n, v[2] / n)

def _cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])

def curvatures_at(x, y, z, h):
    """Shape-operator eigenvalues via own tangent basis + 2x2 solve."""
    g = grad_F(x, y, z, h)
    H = hess_F(x, y, z, h)
    n = _unit(g)
    gnorm = math.sqrt(sum(c * c for c in g))
    # tangent basis: pick axis of smallest |n| component
    axis = min(range(3), key=lambda i: abs(n[i]))
    seed = [0.0, 0.0, 0.0]
    seed[axis] = 1.0
    t1 = _unit(_cross(n, seed))
    t2 = _cross(n, t1)

    def q(t):
        return sum(t[i] * H[i][j] * t[j] for i in range(3) for j in range(3)) / gnorm

    m11, m12, m22 = q(t1), sum(t1[i] * H[i][j] * t2[j] for i in range(3) for j in range(3)) / gnorm, q(t2)
    tr = m11 + m22
    det = m11 * m22 - m12 * m12
    disc = max(0.0, 0.25 * tr * tr - det)
    r = math.sqrt(disc)
    return 0.5 * tr + r, 0.5 * tr - r  # (kappa_max, kappa_min)

def estimate(s, h):
    """Richardson-extrapolated principal curvatures at probe (s sin a, 0, s cos a)."""
    x, y, z = s * SIN, 0.0, s * COS
    cmax, cmin = curvatures_at(x, y, z, h)
    fmax, fmin = curvatures_at(x, y, z, 0.5 * h)
    return (4.0 * fmax - cmax) / 3.0, (4.0 * fmin - cmin) / 3.0

# ------------------------------------------------------------------- main
def main():
    case = json.loads((BENCH / "case.json").read_text())
    rerun = json.loads(RERUN.read_text())
    spec_ref = {r["quantity"]: r["value"] for r in case["ref"]}

    out = {"alpha_deg": ALPHA_DEG, "cot_alpha": COT, "checks": {}}

    # 1) case.json refs vs my own derivation
    mine = {
        "kappa_circumferential_at_s2m": ref_bundle(2.0)["kappa_circumferential"],
        "kappa_circumferential_at_s4m": ref_bundle(4.0)["kappa_circumferential"],
        "mean_curvature_at_s2m": ref_bundle(2.0)["mean_curvature"],
        "kappa_meridian": 0.0,
        "gaussian_curvature": 0.0,
        "curvature_slant_distance_exponent": -1.0,
    }
    ref_match = {}
    for k, v in mine.items():
        dv = abs(v - spec_ref[k])
        ref_match[k] = {"case_json": spec_ref[k], "derived": v, "abs_diff": dv,
                        "match_1e-12": dv <= 1e-12}
    out["checks"]["case_json_refs_vs_derived"] = ref_match

    # 2) my independent estimator vs derived refs, all (s, h)
    est = {}
    for s in (2.0, 4.0):
        for h in (0.008, 0.004, 0.002, 0.001):
            kmax, kmin = estimate(s, h)
            kc, km = max(kmax, kmin), min(kmax, kmin)
            ref = ref_bundle(s)
            est[f"s{s}_h{h}"] = {
                "kappa_circumferential": kc,
                "kappa_meridian": km,
                "mean_curvature": 0.5 * (kmax + kmin),
                "gaussian_curvature": kmax * kmin,
                "rel_err_kc": abs(kc - ref["kappa_circumferential"]) / ref["kappa_circumferential"],
                "abs_err_km": abs(km),
                "rel_err_H": abs(0.5 * (kmax + kmin) - ref["mean_curvature"]) / ref["mean_curvature"],
                "abs_err_K": abs(kmax * kmin),
            }
    out["independent_estimate"] = est

    # 3) subject rerun results.json: recompute rel_error vs case.json refs AND vs derived refs
    subj = {}
    for key, row in rerun["got"]["curvatures_by_step"].items():
        s = float(key.split("_h")[0][1:])
        ref = ref_bundle(s)
        subj[key] = {
            "subject_kc": row["kappa_circumferential"],
            "my_kc": est[key]["kappa_circumferential"],
            "kc_abs_diff_subject_vs_mine": abs(row["kappa_circumferential"] - est[key]["kappa_circumferential"]),
            "rel_err_kc_vs_derived": abs(row["kappa_circumferential"] - ref["kappa_circumferential"]) / ref["kappa_circumferential"],
            "abs_err_km": abs(row["kappa_meridian"]),
            "rel_err_H_vs_derived": abs(row["mean_curvature"] - ref["mean_curvature"]) / ref["mean_curvature"],
            "abs_err_K": abs(row["gaussian_curvature"]),
        }
    out["subject_rerun_recheck"] = subj

    # 4) 1/s scaling from subject rerun (finest step)
    k2 = subj["s2.0_h0.001"]["subject_kc"]
    k4 = subj["s4.0_h0.001"]["subject_kc"]
    ratio = k2 / k4
    out["checks"]["scaling"] = {
        "ratio": ratio,
        "rel_err_vs_2": abs(ratio - 2.0) / 2.0,
        "exponent": math.log(k2 / k4) / math.log(2.0 / 4.0),
    }

    # 5) max errors across all 8 (s,h) combos, subject rerun
    allk = [v["rel_err_kc_vs_derived"] for v in subj.values()]
    out["checks"]["max_rel_err_kc_subject"] = max(allk)
    out["checks"]["max_abs_err_km_subject"] = max(v["abs_err_km"] for v in subj.values())
    out["checks"]["max_rel_err_H_subject"] = max(v["rel_err_H_vs_derived"] for v in subj.values())
    out["checks"]["max_abs_err_K_subject"] = max(v["abs_err_K"] for v in subj.values())
    out["checks"]["max_abs_diff_subject_vs_mine"] = max(v["kc_abs_diff_subject_vs_mine"] for v in subj.values())

    # 6) convergence order from my independent estimate (log-log least squares)
    def order(hs, errs):
        if all(e == 0.0 for e in errs):
            return "exact"
        lh = [math.log(h) for h in hs]
        le = [math.log(abs(e)) for e in errs]
        n = len(lh)
        mh, me = sum(lh) / n, sum(le) / n
        return sum((lh[i] - mh) * (le[i] - me) for i in range(n)) / sum((lh[i] - mh) ** 2 for i in range(n))

    hs = [0.008, 0.004, 0.002, 0.001]
    out["checks"]["my_order_kc_s2"] = order(hs, [est[f"s2.0_h{h}"]["rel_err_kc"] for h in hs])
    out["checks"]["my_order_kc_s4"] = order(hs, [est[f"s4.0_h{h}"]["rel_err_kc"] for h in hs])

    # 7) verdict.json (committed) vs rerun results.json numeric equality
    verdict = json.loads((BENCH / "verdict.json").read_text())
    mism = []
    for key, row in verdict["got"]["curvatures_by_step"].items():
        r2 = rerun["got"]["curvatures_by_step"][key]
        for q in ("kappa_circumferential", "kappa_meridian", "mean_curvature", "gaussian_curvature"):
            if row[q] != r2[q]:
                mism.append((key, q, row[q], r2[q]))
    out["checks"]["verdict_vs_rerun_mismatches"] = mism
    out["checks"]["verdict_verdict"] = verdict["verdict"]
    out["checks"]["rerun_verdict"] = rerun["verdict"]

    (Path(__file__).parent / "independent_verify.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out["checks"], indent=2))
    print("max rel err kc (subject, vs derived refs):", out["checks"]["max_rel_err_kc_subject"])
    print("max |subject - mine| on kc:", out["checks"]["max_abs_diff_subject_vs_mine"])
    print("verdict vs rerun mismatches:", len(mism))

if __name__ == "__main__":
    main()
