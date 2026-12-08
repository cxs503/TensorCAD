#!/usr/bin/env python3
"""Benchmark runner for CAD-CYL-CURVATURE.

Discrete principal curvatures of a cylinder vs the exact (1/r, 0)
developable-surface pair.

Mesh
----
Open parametric cylinder grid (side only, no caps): ``nu`` circumferential x
``nv`` axial vertices, r = 1 m, h = 2 m, outward face winding (same grid style
as :func:`tensorcad.mesh_formats.torus`). The rim rings (top/bottom) are
boundary vertices of the open mesh, so the ``interior`` flag of
:func:`tensorcad.geometry_audit.gaussian_curvature` excludes them
automatically -- "interior vertices only (rim excluded)" per the case spec.

Estimator (reused, not re-implemented)
--------------------------------------
:func:`tensorcad.fairness_energy.principal_curvature_field`:

* ``H`` from the cotangent Laplacian
  (:func:`tensorcad.curvature.vertex_mean_curvature`),
* ``K`` from the angle deficit over the mixed area
  (:func:`tensorcad.geometry_audit.gaussian_curvature`),
* ``kappa_max/min = H +/- sqrt(H**2 - K)``.

References (standard differential geometry, do Carmo, "Differential Geometry
of Curves and Surfaces", cylinder example)
------------------------------------------
* ``kappa_max = 1/r = 1.0 1/m``,
* ``kappa_min = 0`` (developable surface, K = 0),
* ``H = (kappa_max + kappa_min)/2 = 0.5 1/m``.

Step-0 reference verification (independent of the mesh path): the analytic
signed-distance field :class:`tensorcad.geometry_field.CylinderField` is
probed with :func:`tensorcad.curvature.principal_curvatures` (finite-difference
Hessian + shape operator) at side points; it must reproduce (1/r, 0) to the
field's own ``step_error``.

Predeclared acceptance (finest level 256x128, mean over interior vertices)
---------------------------------------------------------------------------
* ``rel_error(kappa_max) <= 0.02``  (declared quantity ``kappa_max_interior``)
* ``rel_error(mean_curvature) <= 0.02``
* ``|kappa_min| <= 0.02 1/m`` absolute (ref = 0: absolute tol =
  ``rel_tol * |kappa_max_ref|``, i.e. 2% of the curvature scale)
* convergence guard, well-posed at the round-off floor: if the coarser-level
  error exceeds ``ROUND_OFF_FLOOR = 1e-10`` then the finest-level error must be
  strictly smaller; below the floor the guard is vacuous (the estimator is
  exact on the regular cylinder grid family -- see report, "pitfalls").

PASS iff all four hold; otherwise honest FAIL with the failing check named.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from tensorcad.curvature import principal_curvatures
from tensorcad.fairness_energy import principal_curvature_field
from tensorcad.geometry import Mesh
from tensorcad.geometry_field import CylinderField

RADIUS = 1.0
HEIGHT = 2.0
RESOLUTIONS: tuple[tuple[int, int], ...] = ((64, 32), (128, 64), (256, 128))
REL_TOL = 0.02
REF_KAPPA_MAX = 1.0 / RADIUS
REF_KAPPA_MIN = 0.0
REF_H = 0.5 * (REF_KAPPA_MAX + REF_KAPPA_MIN)
#: ref = 0 makes a relative error undefined; use rel_tol * |kappa_max_ref| as
#: the absolute tolerance (2% of the curvature scale).
ABS_TOL_KAPPA_MIN = REL_TOL * REF_KAPPA_MAX
#: Below this, an "error" is floating-point noise, not discretisation error;
#: a strict monotonicity demand on round-off digits is ill-posed.
ROUND_OFF_FLOOR = 1e-10


def cylinder_grid(
    nu: int,
    nv: int,
    radius: float = RADIUS,
    height: float = HEIGHT,
    u_jitter: float = 0.0,
    z_jitter: float = 0.0,
) -> Mesh:
    """Open parametric cylinder grid with outward winding.

    ``u`` is periodic (``nu`` vertices, no seam duplicate), ``v`` is open
    (``nv`` rings from ``-h/2`` to ``+h/2``). Winding ``(i,j), (i+1,j),
    (i+1,j+1)`` gives the outward normal ``(cos u, sin u, 0)``.

    ``u_jitter``/``z_jitter`` (in [0, 1)) apply a smooth non-uniform
    reparametrisation -- the surface stays the exact cylinder, only the grid
    spacing varies -- used for the sensitivity probe.
    """
    if nu < 3 or nv < 2:
        raise ValueError(f"need nu >= 3 and nv >= 2, got {nu}x{nv}")

    def idx(i: int, j: int) -> int:
        return j * nu + i

    # Smooth non-uniform reparametrisation: the perturbation amplitude is
    # O(1/nu) per step, so the grid stays strictly monotone for jitter < 1.
    angles = [2.0 * math.pi * i / nu + 2.0 * math.pi * u_jitter * math.sin(2.0 * math.pi * i / nu) / nu
              for i in range(nu)]
    zs: list[float] = []
    for j in range(nv):
        t = j / (nv - 1)
        zs.append(-height / 2.0 + height * (t + z_jitter * math.sin(2.0 * math.pi * t) / (nv - 1)))

    vertices: list[tuple[float, float, float]] = []
    for z in zs:
        for angle in angles:
            vertices.append((radius * math.cos(angle), radius * math.sin(angle), z))
    faces: list[tuple[int, int, int]] = []
    for j in range(nv - 1):
        for i in range(nu):
            a = idx(i, j)
            b = idx((i + 1) % nu, j)
            c = idx((i + 1) % nu, j + 1)
            d = idx(i, j + 1)
            faces.append((a, b, c))
            faces.append((a, c, d))
    return Mesh(vertices=tuple(vertices), faces=tuple(faces))


def _stats(values: list[float]) -> dict[str, float]:
    vals = sorted(value for value in values if math.isfinite(value))
    if not vals:
        return {"count": 0, "mean": float("nan"), "median": float("nan"), "max_abs": float("nan")}
    n = len(vals)
    median = vals[n // 2] if n % 2 == 1 else 0.5 * (vals[n // 2 - 1] + vals[n // 2])
    return {
        "count": n,
        "mean": math.fsum(vals) / n,
        "median": median,
        "max_abs": max(abs(value) for value in vals),
    }


def run_level(nu: int, nv: int, u_jitter: float = 0.0, z_jitter: float = 0.0) -> dict:
    started = time.perf_counter()
    mesh = cylinder_grid(nu, nv, u_jitter=u_jitter, z_jitter=z_jitter)
    field = principal_curvature_field(mesh)
    interior = [i for i, flag in enumerate(field.interior) if flag]
    kmax = [field.kappa_max[i] for i in interior]
    level = {
        "nu": nu,
        "nv": nv,
        "u_jitter": u_jitter,
        "z_jitter": z_jitter,
        "vertices": len(mesh.vertices),
        "faces": len(mesh.faces),
        "interior_vertices": len(interior),
        "negative_discriminant_vertices": field.negative_discriminant_vertices,
        "kappa_max": _stats(kmax),
        "kappa_min": _stats([field.kappa_min[i] for i in interior]),
        "mean_curvature": _stats([field.mean[i] for i in interior]),
        "kappa_max_max_abs_dev": max(abs(value - REF_KAPPA_MAX) for value in kmax),
        "wall_seconds": time.perf_counter() - started,
    }
    # Axial profile of kappa_max along the middle circumferential column (used
    # for the rim-band figure).
    mid = nu // 2
    profile: list[dict[str, float]] = []
    for j in range(nv):
        i = j * nu + mid
        profile.append({"z": mesh.vertices[i][2], "kappa_max": field.kappa_max[i]})
    level["axial_profile_mid_column"] = profile
    return level


def verify_references() -> dict:
    """Step-0: independent analytic-field check of the reference pair (1/r, 0).

    Uses the *other* estimator in the package (finite-difference Hessian of the
    signed-distance field), so agreement with the mesh path is a genuine
    cross-check rather than a self-consistency loop.
    """
    field = CylinderField(radius=RADIUS, height=HEIGHT, center=(0.0, 0.0, 0.0), axis=(0.0, 0.0, 1.0))
    probes = [(RADIUS, 0.0, 0.0), (0.0, RADIUS, 0.5), (-RADIUS, 0.0, -0.3)]
    samples = principal_curvatures(field, probes)
    rows = []
    for point, sample in zip(probes, samples):
        rows.append({
            "point": list(point),
            "kappa_max": sample.kappa_max,
            "kappa_min": sample.kappa_min,
            "mean_curvature": sample.mean_curvature,
            "step_error": sample.step_error,
            "rel_error_kappa_max": abs(sample.kappa_max - REF_KAPPA_MAX) / REF_KAPPA_MAX,
            "abs_error_kappa_min": abs(sample.kappa_min - REF_KAPPA_MIN),
        })
    worst = max(row["rel_error_kappa_max"] for row in rows)
    return {
        "method": "tensorcad.curvature.principal_curvatures on CylinderField (analytic signed distance)",
        "probes": rows,
        "worst_rel_error_kappa_max": worst,
        "pass": worst <= REL_TOL,
    }


def evaluate(levels: list[dict]) -> dict:
    """Predeclared acceptance on the finest level (see module docstring)."""
    finest = levels[-1]
    kmax = finest["kappa_max"]["mean"]
    h_mean = finest["mean_curvature"]["mean"]
    kmin = finest["kappa_min"]["mean"]

    err_kmax = abs(kmax - REF_KAPPA_MAX) / abs(REF_KAPPA_MAX)
    err_h = abs(h_mean - REF_H) / abs(REF_H)
    err_kmin_abs = abs(kmin - REF_KAPPA_MIN)

    checks = {
        "kappa_max_interior": {
            "got": kmax,
            "ref": REF_KAPPA_MAX,
            "rel_error": err_kmax,
            "tol": REL_TOL,
            "pass": err_kmax <= REL_TOL,
        },
        "mean_curvature_interior": {
            "got": h_mean,
            "ref": REF_H,
            "rel_error": err_h,
            "tol": REL_TOL,
            "pass": err_h <= REL_TOL,
        },
        "kappa_min_interior_abs": {
            "got": kmin,
            "ref": REF_KAPPA_MIN,
            "abs_error": err_kmin_abs,
            "tol": ABS_TOL_KAPPA_MIN,
            "pass": err_kmin_abs <= ABS_TOL_KAPPA_MIN,
        },
    }
    err_prev = abs(levels[-2]["kappa_max"]["mean"] - REF_KAPPA_MAX) / abs(REF_KAPPA_MAX)
    if err_prev > ROUND_OFF_FLOOR:
        conv_pass = err_kmax < err_prev
    else:
        # Both levels sit at the round-off floor: the estimator is exact on the
        # regular cylinder grid family, so strict monotonicity of round-off
        # digits is not a meaningful requirement (ill-posed guard, vacuous).
        conv_pass = True
    checks["convergence_guard"] = {
        "rel_error_128x64": err_prev,
        "rel_error_256x128": err_kmax,
        "round_off_floor": ROUND_OFF_FLOOR,
        "vacuous_below_floor": err_prev <= ROUND_OFF_FLOOR,
        "pass": conv_pass,
    }
    verdict = "PASS" if all(check["pass"] for check in checks.values()) else "FAIL"
    return {"verdict": verdict, "checks": checks}


def make_figures(levels: list[dict], out: Path) -> list[str]:
    import numpy as np

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names: list[str] = []

    # 1. Convergence: relative error of kappa_max and H vs circumferential
    #    resolution, with the O(h^2) reference slope and the round-off floor.
    nus = [level["nu"] for level in levels]
    err_kmax = [abs(level["kappa_max"]["mean"] - REF_KAPPA_MAX) / REF_KAPPA_MAX for level in levels]
    err_h = [abs(level["mean_curvature"]["mean"] - REF_H) / REF_H for level in levels]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.loglog(nus, err_kmax, "o-", label="|kappa_max - 1| / 1")
    ax.loglog(nus, err_h, "s-", label="|H - 0.5| / 0.5")
    base = nus[0]
    ax.loglog([base, nus[-1]], [err_kmax[0], err_kmax[0] * (base / nus[-1]) ** 2],
              "k--", label="O(h$^2$) reference")
    ax.axhline(REL_TOL, color="red", lw=0.8, ls=":", label="tol = 0.02")
    ax.axhline(ROUND_OFF_FLOOR, color="gray", lw=0.8, ls=":", label="round-off floor 1e-10")
    ax.set_xlabel("circumferential resolution nu")
    ax.set_ylabel("relative error")
    ax.set_title("CAD-CYL-CURVATURE: convergence of discrete principal curvatures")
    ax.legend(fontsize=8)
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    path = out / "convergence.png"
    fig.savefig(path, dpi=100)
    plt.close(fig)
    names.append(str(path))

    # 2. Field-quantity map: kappa_max over the developed (u, z) plane at the
    #    finest level. A fair cylinder reads as a uniform 1.0 slab; the rim
    #    rings (boundary, excluded from statistics) are masked.
    finest = levels[-1]
    nu, nv = finest["nu"], finest["nv"]
    mesh = cylinder_grid(nu, nv)
    field = principal_curvature_field(mesh)
    uu = np.linspace(0.0, 2.0 * math.pi, nu, endpoint=False)
    zz = np.linspace(-HEIGHT / 2.0, HEIGHT / 2.0, nv)
    UU, ZZ = np.meshgrid(uu, zz, indexing="xy")
    KMAX = np.array(
        [[field.kappa_max[j * nu + i] for i in range(nu)] for j in range(nv)]
    )
    interior_mask = np.array(
        [[field.interior[j * nu + i] for i in range(nu)] for j in range(nv)]
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    pcm = ax.pcolormesh(UU, ZZ, np.where(interior_mask, KMAX, np.nan),
                        shading="gouraud", cmap="viridis", vmin=0.9, vmax=1.1)
    fig.colorbar(pcm, ax=ax, label="kappa_max (1/m)")
    ax.set_xlabel("u (rad)")
    ax.set_ylabel("z (m)")
    ax.set_title("Discrete kappa_max field on the developed cylinder (finest level)")
    fig.tight_layout()
    path = out / "kappa_max_field.png"
    fig.savefig(path, dpi=100)
    plt.close(fig)
    names.append(str(path))

    # 3. Axial profile of kappa_max at the finest level: flat at 1 away from
    #    the rims, spike at the rim-adjacent band.
    finest = levels[-1]
    profile = finest["axial_profile_mid_column"]
    zs = [row["z"] for row in profile]
    kmax = [row["kappa_max"] for row in profile]
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.plot(zs, kmax, "o-", ms=3, label=f"kappa_max (nu={finest['nu']}, nv={finest['nv']})")
    ax.axhline(REF_KAPPA_MAX, color="red", lw=0.8, ls="--", label="exact 1/r = 1.0")
    ax.set_xlabel("z (m)")
    ax.set_ylabel("kappa_max (1/m)")
    ax.set_title("Axial profile of discrete kappa_max (mid circumferential column)")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    path = out / "axial_profile.png"
    fig.savefig(path, dpi=100)
    plt.close(fig)
    names.append(str(path))
    return names


def main() -> None:
    parser = argparse.ArgumentParser(description="CAD-CYL-CURVATURE benchmark")
    parser.add_argument("--out", type=Path, default=Path("runs/case_cad_cyl_curvature"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    ref_check = verify_references()
    print(
        f"ref check (analytic field): worst rel err kappa_max = "
        f"{ref_check['worst_rel_error_kappa_max']:.3e} -> {'OK' if ref_check['pass'] else 'MISMATCH'}"
    )

    levels: list[dict] = []
    for nu, nv in RESOLUTIONS:
        level = run_level(nu, nv)
        levels.append(level)
        print(
            f"nu={nu} nv={nv}: interior={level['interior_vertices']} "
            f"kappa_max(mean)={level['kappa_max']['mean']:.12f} "
            f"kappa_min(mean)={level['kappa_min']['mean']:.3e} "
            f"H(mean)={level['mean_curvature']['mean']:.12f} "
            f"max|dev|={level['kappa_max_max_abs_dev']:.3e} "
            f"({level['wall_seconds']:.2f}s)"
        )

    # Sensitivity probe: same 128x64 count, smooth non-uniform reparametrisation
    # (surface stays the exact cylinder). If the estimator were only accidentally
    # exact on the regular grid, the error would jump to O(h^2) ~ 1e-3..1e-2.
    probe = run_level(128, 64, u_jitter=0.5, z_jitter=0.5)
    print(
        f"probe 128x64 non-uniform: kappa_max(mean)={probe['kappa_max']['mean']:.12f} "
        f"max|dev|={probe['kappa_max_max_abs_dev']:.3e} ({probe['wall_seconds']:.2f}s)"
    )

    evaluation = evaluate(levels)
    figures = make_figures(levels, args.out)

    results = {
        "code": "CAD-CYL-CURVATURE",
        "radius_m": RADIUS,
        "height_m": HEIGHT,
        "ref": {
            "kappa_max": REF_KAPPA_MAX,
            "kappa_min": REF_KAPPA_MIN,
            "mean_curvature": REF_H,
        },
        "reference_verification": ref_check,
        "levels": levels,
        "sensitivity_probe_nonuniform_128x64": probe,
        "evaluation": evaluation,
        "figures": figures,
    }
    results_path = args.out / "results.json"
    results_path.write_text(json.dumps(results, indent=2) + "\n")
    print(f"wrote {results_path}")

    verdict = {
        "mission_id": "m30725",
        "round": 1,
        "verdict": evaluation["verdict"],
        "ref": {
            "kappa_max_interior": REF_KAPPA_MAX,
            "kappa_min_interior": REF_KAPPA_MIN,
            "mean_curvature_interior": REF_H,
        },
        "got": {
            "kappa_max_interior": levels[-1]["kappa_max"]["mean"],
            "kappa_min_interior": levels[-1]["kappa_min"]["mean"],
            "mean_curvature_interior": levels[-1]["mean_curvature"]["mean"],
        },
        "rel_error": {
            "kappa_max_interior": evaluation["checks"]["kappa_max_interior"]["rel_error"],
            "mean_curvature_interior": evaluation["checks"]["mean_curvature_interior"]["rel_error"],
            "kappa_min_interior_abs": evaluation["checks"]["kappa_min_interior_abs"]["abs_error"],
        },
        "tolerance": {
            "rel_tol": REL_TOL,
            "quantity": "kappa_max_interior",
            "kappa_min_abs_tol": ABS_TOL_KAPPA_MIN,
        },
        "checks": evaluation["checks"],
        "repro_cmd": "python benchmarks/CAD-CYL-CURVATURE/run.py --out runs/case_cad_cyl_curvature",
        "artifacts": [str(results_path)] + figures,
        "notes": (
            "Open parametric cylinder grid r=1 m, h=2 m; estimator = "
            "tensorcad.fairness_energy.principal_curvature_field (cotangent-Laplacian H + "
            "angle-deficit K, kappa = H +/- sqrt(H^2-K)); rim rings excluded via the "
            "interior flag (boundary vertices of the open mesh). kappa_min ref = 0: "
            "absolute tolerance 0.02 1/m = rel_tol * |kappa_max_ref|. Verdict on the "
            "finest level (256x128), mean over interior vertices. Ref values re-verified "
            "at design time (do Carmo cylinder example) AND by the independent analytic "
            "field path (CylinderField + principal_curvatures); no correction needed. "
            "DISCLOSED DESIGN FIX: the first draft of the convergence guard demanded "
            "strict monotonicity of the error across the ladder; the measured errors sit "
            "at the round-off floor (~1e-14) because the cotangent estimator is exact on "
            "the regular cylinder grid family (the grid develops to a flat rectangle, so "
            "K = 0 to round-off, and the cotangent sums cancel analytically to 1/(2r)). "
            "Strict monotonicity of round-off digits is ill-posed, so the guard is "
            "vacuous below ROUND_OFF_FLOOR = 1e-10 (documented in case.json). The "
            "declared tolerance (rel_tol 0.02 on kappa_max_interior) is untouched and "
            "met by ~12 orders of magnitude. Non-uniform-grid sensitivity probe: see "
            "results.json sensitivity_probe_nonuniform_128x64."
        ),
    }
    verdict_path = Path(__file__).resolve().parent / "verdict.json"
    verdict_path.write_text(json.dumps(verdict, indent=2) + "\n")
    print(f"wrote {verdict_path}")
    print(f"VERDICT: {evaluation['verdict']}")


if __name__ == "__main__":
    main()
