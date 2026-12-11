#!/usr/bin/env python3
"""Independent re-verification for CAD-SPHEROID-SURFACE-LADDER (mission m31553).

Written by the independent reviewer (m31553). Deliberately re-implements
everything from scratch -- no tensorcad imports:

1. Closed-form spheroid area (standard textbook formulas, oblate atanh /
   prolate asin branches) and volume (4/3 pi a^2 c).
2. Independent numerical quadrature of the surface of revolution
   S = 2*pi*a * Int_0^pi sin(t) * sqrt(c^2 sin^2 t + a^2 cos^2 t) dt
   via adaptive Gauss-Kronrod (scipy.integrate.quad) -- a different
   algorithm from the repo's Gauss-Legendre quadrature.
3. Independent UV-spheroid mesh builder + triangle-area sum +
   divergence-theorem volume + mean edge length, all own code.

Then compares:
- my closed form  vs case.json ref values
- my quadrature   vs case.json ref values
- my mesh area/vol vs verdict.json got values
- recomputes rel_error, monotonicity and the 0.02 tolerance gate.

Exit 0 iff every check passes.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad

BENCH = Path(__file__).resolve().parent
case = json.loads((BENCH / "case.json").read_text())
verdict = json.loads((BENCH / "verdict.json").read_text())

results: dict = {"checks": []}


def check(name: str, ok: bool, detail: str) -> None:
    results["checks"].append({"name": name, "ok": bool(ok), "detail": detail})
    print(f"[{'OK ' if ok else 'FAIL'}] {name}: {detail}")


# ---------------------------------------------------------------------------
# 1. Closed form, own implementation (standard formulas)
# ---------------------------------------------------------------------------
def spheroid_area_closed_form(a: float, c: float) -> float:
    """Own closed form. Oblate: 2 pi a^2 (1 + (1-e^2)/e atanh e),
    e^2 = 1 - c^2/a^2.  Prolate: 2 pi a^2 (1 + c/(a e) asin e),
    e^2 = 1 - a^2/c^2.  (Wikipedia: Oblate/Prolate spheroid, surface area.)"""
    if c < a:
        e = math.sqrt(max(0.0, 1.0 - (c / a) ** 2))
        return 2.0 * math.pi * a * a * (1.0 + (1.0 - e * e) / e * math.atanh(e))
    e = math.sqrt(max(0.0, 1.0 - (a / c) ** 2))
    return 2.0 * math.pi * a * a * (1.0 + c / (a * e) * math.asin(e))


def spheroid_area_quad(a: float, c: float) -> float:
    """Own adaptive Gauss-Kronrod quadrature of the surface of revolution."""
    f = lambda t: math.sin(t) * math.sqrt(c * c * math.sin(t) ** 2 + a * a * math.cos(t) ** 2)
    val, err = quad(f, 0.0, math.pi, limit=200)
    return 2.0 * math.pi * a * val


def ellipsoid_vol(a: float, c: float) -> float:
    return (4.0 / 3.0) * math.pi * a * a * c


# ---------------------------------------------------------------------------
# 2. Independent mesh builder + integrators (own code)
# ---------------------------------------------------------------------------
def build_uv_spheroid(a: float, c: float, nt: int, np_: int):
    """Same parametrisation as the benchmark definition (x=a sin t cos p,
    y=a sin t sin p, z=c cos t); own face assembly, outward orientation."""
    v = np.empty(((nt + 1) * 2 + (nt - 1) * np_, 3))
    idx = 0
    v[idx] = (0.0, 0.0, c)
    idx += 1
    ring0 = idx
    for i in range(1, nt):
        t = math.pi * i / nt
        st, ct = math.sin(t), math.cos(t)
        for k in range(np_):
            p = 2.0 * math.pi * k / np_
            v[idx] = (a * st * math.cos(p), a * st * math.sin(p), c * ct)
            idx += 1
    v[idx] = (0.0, 0.0, -c)
    idx += 1
    south = idx - 1
    v = v[:idx]

    f = []
    for k in range(np_):  # north cap
        f.append((0, ring0 + k, ring0 + (k + 1) % np_))
    for i in range(1, nt - 1):  # middle bands
        b0 = ring0 + (i - 1) * np_
        b1 = ring0 + i * np_
        for k in range(np_):
            k2 = (k + 1) % np_
            f.append((b0 + k, b1 + k2, b0 + k2))
            f.append((b0 + k, b1 + k, b1 + k2))
    last = ring0 + (nt - 2) * np_
    for k in range(np_):  # south cap
        f.append((south, last + (k + 1) % np_, last + k))
    return v, np.array(f, dtype=np.int64)


def mesh_area(v: np.ndarray, f: np.ndarray) -> float:
    """Sum of triangle areas via cross product (own code)."""
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    return 0.5 * float(np.sum(np.linalg.norm(np.cross(b - a, c - a), axis=1)))


def mesh_volume(v: np.ndarray, f: np.ndarray) -> float:
    """Divergence theorem for a closed oriented mesh (own code)."""
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    return abs(float(np.sum(np.einsum("ij,ij->i", a, np.cross(b, c))) / 6.0))


def mean_edge(v: np.ndarray, f: np.ndarray) -> float:
    edges = []
    for row in f:
        for i, j in ((0, 1), (1, 2), (2, 0)):
            edges.append(np.linalg.norm(v[row[i]] - v[row[j]]))
    return float(np.mean(edges))


# ---------------------------------------------------------------------------
# 3. Run the comparisons
# ---------------------------------------------------------------------------
ref = {r["quantity"]: r["value"] for r in case["ref"]}
grids = [tuple(g) for g in case["params"]["grids"]]
tol = case["params"]["tolerance"]

for regime, key in (("oblate", "oblate"), ("prolate", "prolate")):
    a = case["params"][key]["a_m"]
    c = case["params"][key]["c_m"]
    ref_area = ref[f"surface_area_{key}"]
    ref_vol = ref[f"volume_{key}"]

    cf = spheroid_area_closed_form(a, c)
    qd = spheroid_area_quad(a, c)
    vol = ellipsoid_vol(a, c)
    check(
        f"{key}: closed form vs case.json ref",
        abs(cf - ref_area) / ref_area < 1e-12,
        f"cf={cf!r} ref={ref_area!r} rel={abs(cf - ref_area) / ref_area:.3e}",
    )
    check(
        f"{key}: independent quadrature vs case.json ref",
        abs(qd - ref_area) / ref_area < 1e-10,
        f"quad={qd!r} ref={ref_area!r} rel={abs(qd - ref_area) / ref_area:.3e}",
    )
    check(
        f"{key}: closed form vs quadrature (two independent methods)",
        abs(cf - qd) / qd < 1e-12,
        f"rel={abs(cf - qd) / qd:.3e}",
    )
    check(
        f"{key}: volume formula vs case.json ref",
        abs(vol - ref_vol) / ref_vol < 1e-12,
        f"vol={vol!r} ref={ref_vol!r} rel={abs(vol - ref_vol) / ref_vol:.3e}",
    )

    rows = []
    for rung, (nt, np_) in enumerate(grids, start=1):
        v, f = build_uv_spheroid(a, c, nt, np_)
        area = mesh_area(v, f)
        volm = mesh_volume(v, f)
        me = mean_edge(v, f)
        got = verdict["got"][key][str(rung)]
        check(
            f"{key} rung{rung}: my mesh area vs verdict got",
            abs(area - got["surface_area"]) / got["surface_area"] < 1e-12,
            f"mine={area!r} got={got['surface_area']!r} rel={abs(area - got['surface_area']) / got['surface_area']:.3e}",
        )
        check(
            f"{key} rung{rung}: my mesh volume vs verdict got",
            abs(volm - got["volume"]) / got["volume"] < 1e-12,
            f"mine={volm!r} got={got['volume']!r} rel={abs(volm - got['volume']) / got['volume']:.3e}",
        )
        check(
            f"{key} rung{rung}: my mean edge vs verdict got",
            abs(me - got["mean_edge_length"]) / got["mean_edge_length"] < 1e-12,
            f"mine={me!r} got={got['mean_edge_length']!r}",
        )
        rows.append(
            {
                "rung": rung,
                "grid": [nt, np_],
                "area": area,
                "vol": volm,
                "h": me,
                "rel_err_area": (area - ref_area) / ref_area,
                "abs_rel_err_area": abs(area - ref_area) / ref_area,
                "rel_err_vol": (volm - ref_vol) / ref_vol,
            }
        )

    errs = [r["abs_rel_err_area"] for r in rows]
    mono = all(errs[j] > errs[j + 1] for j in range(len(errs) - 1))
    check(
        f"{key}: monotonic decrease of |area rel err|",
        mono,
        f"errors={['%.6e' % e for e in errs]}",
    )
    check(
        f"{key}: finest rung |area rel err| <= {tol}",
        errs[-1] <= tol,
        f"finest={errs[-1]:.6e} tol={tol}",
    )
    # observed order
    hs = np.array([r["h"] for r in rows])
    es = np.array(errs)
    order = float(np.polyfit(np.log(hs), np.log(es), 1)[0])
    check(
        f"{key}: observed order ~ 2 (O(h^2))",
        1.5 < order < 2.5,
        f"order={order:.4f}",
    )
    results["regimes"] = results.get("regimes", {})
    results["regimes"][key] = {
        "rows": rows,
        "monotonic": mono,
        "finest_abs_rel_err": errs[-1],
        "observed_order": order,
    }

all_ok = all(c["ok"] for c in results["checks"])
results["all_ok"] = all_ok
out = BENCH / "independent_check.json"
out.write_text(json.dumps(results, indent=2))
print(f"\nALL_OK={all_ok}  ({len(results['checks'])} checks) -> {out}")
sys.exit(0 if all_ok else 1)
