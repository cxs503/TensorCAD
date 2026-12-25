#!/usr/bin/env python3
"""Independent recompute for CAD-WGS84-CURVATURE-RADII (audit m35137).

This script does NOT import tensorcad.geodesy. It recomputes the WGS84
curvature radii (M, N, parallel) at 45 and 60 deg from the *published*
WGS84 constants, hardcoded here from the public standard (NGS 2011 /
IERS Conventions 2010), and compares against:
  * the ref values printed in case.json
  * the got values printed in verdict.json (the module's output)

Published WGS84 constants (independent of the repo):
  a = 6378137.0 m
  f = 1/298.257223563
  e2 = f(2-f)
"""
import json
import math
from pathlib import Path

# --- Published WGS84 constants (hardcoded from the public standard) ---------
A = 6378137.0
F = 1.0 / 298.257223563
E2 = F * (2.0 - F)
B = A * (1.0 - F)

print("Published WGS84 constants (independent):")
print("  a  = {:.17g} m".format(A))
print("  f  = {:.17g}".format(F))
print("  e2 = {:.17g}".format(E2))
print("  b  = {:.17g} m".format(B))
print()


def M(phi):
    s2 = math.sin(phi) ** 2
    return A * (1.0 - E2) / (1.0 - E2 * s2) ** 1.5


def N(phi):
    s2 = math.sin(phi) ** 2
    return A / math.sqrt(1.0 - E2 * s2)


def par(phi):
    return N(phi) * math.cos(phi)


# --- Load the case.json ref and verdict.json got ----------------------------
HERE = Path(__file__).resolve().parents[1] / "benchmarks" / "CAD-WGS84-CURVATURE-RADII"
case = json.loads((HERE / "case.json").read_text())
verdict = json.loads((HERE / "verdict.json").read_text())

ref_by_qty = {r["quantity"]: r["value"] for r in case["ref"]}

# Map my quantity names to the case.json / verdict.json keys.
# case.json uses "M(45 deg)", "N(45 deg)", "parallel_radius(45 deg)" etc.
# verdict.json uses "M(45 deg)", "N(45 deg)", "parallel(45 deg)" etc.
def case_key(qty, lat):
    if qty == "parallel":
        return "parallel_radius({} deg)".format(lat)
    return "{}({} deg)".format(qty, lat)

def verdict_key(qty, lat):
    return "{}({} deg)".format(qty, lat)

rows = []
for lat in (45, 60):
    phi = math.radians(lat)
    for qty, fn in (("M", M), ("N", N), ("parallel", par)):
        mine = fn(phi)
        ref = ref_by_qty[case_key(qty, lat)]
        got = verdict["got"][verdict_key(qty, lat)]
        rel_ref = abs(mine - ref) / abs(ref)
        rel_got = abs(mine - got) / abs(mine)
        rows.append({
            "quantity": qty,
            "lat_deg": lat,
            "independent_m": mine,
            "case_ref_m": ref,
            "verdict_got_m": got,
            "rel_indep_vs_ref": rel_ref,
            "rel_indep_vs_got": rel_got,
        })

print("Independent recompute (published WGS84 constants, no repo import):")
print("{:<12} {:>6} {:>20} {:>20} {:>20} {:>14} {:>14}".format(
    "qty", "lat", "independent", "case_ref", "verdict_got",
    "rel(indep,ref)", "rel(indep,got)"))
for r in rows:
    print("{:<12} {:>6} {:>20.9f} {:>20.9f} {:>20.9f} {:>14.3e} {:>14.3e}".format(
        r["quantity"], r["lat_deg"], r["independent_m"], r["case_ref_m"],
        r["verdict_got_m"], r["rel_indep_vs_ref"], r["rel_indep_vs_got"]))

max_rel_ref = max(r["rel_indep_vs_ref"] for r in rows)
max_rel_got = max(r["rel_indep_vs_got"] for r in rows)
print()
print("max rel(independent, case_ref)  = {:.3e}".format(max_rel_ref))
print("max rel(independent, verdict_got) = {:.3e}".format(max_rel_got))

# Cross-check against well-known published tabulated values (independent memory
# of standard geodesy tables, e.g. IERS Conventions 2010 / NGS 2011):
#   M(0)  = 6335439.3272 m   (meridional radius at equator = a(1-e2))
#   M(90) = 6399593.6259 m   (prime-vertical at pole = a^2/b)
#   N(0)  = 6378137.0 m
#   N(90) = 6399593.6259 m
print()
print("Identity cross-checks (independent):")
print("  M(0)  = {:.4f}  (expect ~6335439.3272)".format(M(0.0)))
print("  N(0)  = {:.4f}  (expect 6378137.0)".format(N(0.0)))
print("  M(90) = {:.4f}  (expect ~6399593.6259)".format(M(math.pi / 2)))
print("  N(90) = {:.4f}  (expect ~6399593.6259)".format(N(math.pi / 2)))
print("  par(90) = {:.4f}  (expect 0)".format(par(math.pi / 2)))

out = {
    "published_constants": {"a": A, "f": F, "e2": E2, "b": B},
    "rows": rows,
    "max_rel_indep_vs_ref": max_rel_ref,
    "max_rel_indep_vs_got": max_rel_got,
    "identities": {
        "M0": M(0.0), "N0": N(0.0),
        "M90": M(math.pi / 2), "N90": N(math.pi / 2),
        "par90": par(math.pi / 2),
    },
}
out_path = Path(__file__).resolve().parent / "independent_recompute.json"
out_path.write_text(json.dumps(out, indent=2) + "\n")
print()
print("wrote", out_path)
