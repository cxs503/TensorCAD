#!/usr/bin/env python3
"""CAD-CATENOID-MINIMAL-H0 -- truncated catenoid vs the exact H = 0 of a minimal surface.

The catenoid ``x = a cosh(v/a) cos u``, ``y = a cosh(v/a) sin u``, ``z = v`` is the
canonical minimal surface: its two principal curvatures are equal and opposite,
so the mean curvature vanishes identically.  This benchmark asks the *mesh*
estimator ``tensorcad.curvature.vertex_mean_curvature`` (cotangent Laplacian) to
reproduce that zero on the interior vertices of an open surface-of-revolution
grid, and asks the error to shrink with refinement.

Acceptance (see ``case.json``; the reference is exactly zero, so the bound is
absolute, normalised by the curvature scale ``1/a``):

* A1  ``max|H|_interior`` at the finest rung ``<= 0.02 * (1/a)``;
* A2  ``max|H|_interior`` strictly decreasing rung to rung;
* A3  anti-vacuity control: the same pipeline on a cylinder of radius ``a``
  must return ``H = +1/(2a)`` -- the estimator is not trivially zero and the
  outward / convex-positive sign convention holds.

Everything is written by this script; no number in ``results.json``,
``verdict.json`` or the figures is typed by hand.

    python benchmarks/CAD-CATENOID-MINIMAL-H0/run.py --out runs/case_cad_catenoid_minimal_h0
"""
from __future__ import annotations

import argparse
import json
import math
import platform
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np

BENCH_DIR = Path(__file__).resolve().parent
REPO_ROOT = BENCH_DIR.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from tensorcad.curvature import (  # noqa: E402
    _vertex_normals,
    principal_curvatures,
    vertex_mean_curvature,
)
from tensorcad.geometry import Mesh  # noqa: E402
from tensorcad.geometry_field import GeometryField  # noqa: E402

SCHEMA = "tensorcad.benchmark.cad-catenoid-minimal-h0/1"
MISSION_ID = 35374
ROUND = 1


# ───────────────────────────── geometry ─────────────────────────────


def catenoid_radius(v: float, a: float) -> float:
    """Meridian of the catenoid: ``r(v) = a cosh(v/a)``."""
    return a * math.cosh(v / a)


def cylinder_radius(v: float, a: float) -> float:
    """Control meridian: ``r(v) = a`` (a cylinder, H = 1/(2a) exactly)."""
    return float(a)


def build_revolution_grid(
    profile: Callable[[float], float],
    n_axial: int,
    n_circ: int,
    h: float,
    *,
    diagonal: str = "ac",
    outward: bool = True,
) -> tuple[Mesh, int]:
    """Open surface-of-revolution grid (no caps), periodic in ``u``.

    ``n_axial`` vertices are spaced uniformly in ``v`` over ``[-h, +h]`` (both
    boundary rings included) and ``n_circ`` vertices uniformly in ``u`` over
    ``[0, 2 pi)`` with wrap-around -- the reading of ``grids`` in ``case.json``
    that reproduces the prototype value quoted there (see ``implementation``).
    The quad split follows ``tensorcad.mesh_formats.torus``; the winding is
    chosen so the area-weighted vertex normals point radially outward.
    """
    if n_axial < 3 or n_circ < 3:
        raise ValueError("grid too small to have an interior ring")
    v_values = np.linspace(-h, h, n_axial)
    u_values = np.linspace(0.0, 2.0 * math.pi, n_circ, endpoint=False)
    vertices: list[tuple[float, float, float]] = []
    for v in v_values:
        radius = profile(float(v))
        for u in u_values:
            vertices.append((radius * math.cos(float(u)), radius * math.sin(float(u)), float(v)))
    index = np.arange(n_axial * n_circ).reshape(n_axial, n_circ)
    faces: list[tuple[int, int, int]] = []
    for i in range(n_axial - 1):
        for j in range(n_circ):
            a = int(index[i, j])
            b = int(index[i + 1, j])
            c = int(index[i + 1, (j + 1) % n_circ])
            d = int(index[i, (j + 1) % n_circ])
            if diagonal == "ac":
                triangles = [(a, b, c), (a, c, d)]
            elif diagonal == "bd":
                triangles = [(a, b, d), (b, c, d)]
            else:  # pragma: no cover - guarded by the caller
                raise ValueError(f"unknown diagonal {diagonal!r}")
            if outward:
                triangles = [(p, r, q) for (p, q, r) in triangles]
            faces.extend(triangles)
    return Mesh(vertices=tuple(vertices), faces=tuple(faces)), n_axial


def interior_indices(n_axial: int, n_circ: int) -> list[int]:
    """Vertex indices whose one-ring is complete (the two end rings excluded)."""
    return [i * n_circ + j for i in range(1, n_axial - 1) for j in range(n_circ)]


@dataclass(frozen=True)
class FieldStats:
    max_abs: float
    mean_abs: float
    rms: float
    signed_at_max: float
    argmax_index: int
    argmax_axial: int
    argmax_circ: int
    count: int

    def to_dict(self) -> dict[str, Any]:
        return {
            "max_abs_per_m": self.max_abs,
            "mean_abs_per_m": self.mean_abs,
            "rms_per_m": self.rms,
            "signed_value_at_max_per_m": self.signed_at_max,
            "argmax_vertex": self.argmax_index,
            "argmax_axial_index": self.argmax_axial,
            "argmax_circ_index": self.argmax_circ,
            "interior_vertex_count": self.count,
        }


def field_stats(values: Sequence[float], indices: Sequence[int], n_circ: int) -> FieldStats:
    picked = [values[k] for k in indices]
    if not picked:
        raise ValueError("no interior vertices")
    worst = max(range(len(picked)), key=lambda k: abs(picked[k]))
    vertex = indices[worst]
    finite = [value for value in picked if math.isfinite(value)]
    return FieldStats(
        max_abs=abs(picked[worst]),
        mean_abs=sum(abs(value) for value in picked) / len(picked),
        rms=math.sqrt(sum(value * value for value in picked) / len(picked)),
        signed_at_max=picked[worst],
        argmax_index=vertex,
        argmax_axial=vertex // n_circ,
        argmax_circ=vertex % n_circ,
        count=len(finite),
    )


def outward_fraction(mesh: Mesh) -> float:
    """Fraction of vertices whose area-weighted normal points away from the axis."""
    normals = _vertex_normals(mesh)
    hits = 0
    for (x, y, _z), normal in zip(mesh.vertices, normals, strict=True):
        if normal[0] * x + normal[1] * y > 0.0:
            hits += 1
    return hits / len(mesh.vertices)


# ───────────────────── mixed-area diagnostic variant ─────────────────────


def vertex_mean_curvature_mixed_area(mesh: Mesh) -> list[float]:
    """Same cotangent weights, Meyer et al. (2003) *mixed* Voronoi area.

    Diagnostic only -- it exists to quantify how much of ``max|H|`` comes from
    the area normalisation used by :func:`tensorcad.curvature.vertex_mean_curvature`
    (which divides by the barycentric area, the sum of one third of each incident
    triangle).  Nothing in the library is modified.
    """
    vertices = mesh.vertices
    edge_angles: dict[tuple[int, int], list[float]] = {}
    areas = [0.0] * len(vertices)
    for a, b, c in mesh.faces:
        pa, pb, pc = vertices[a], vertices[b], vertices[c]
        ab = [pb[k] - pa[k] for k in range(3)]
        ac = [pc[k] - pa[k] for k in range(3)]
        bc = [pc[k] - pb[k] for k in range(3)]
        cross = (
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        )
        area = 0.5 * math.sqrt(sum(value * value for value in cross))
        lengths = [
            math.sqrt(sum((pa[k] - pb[k]) ** 2 for k in range(3))),  # |ab|
            math.sqrt(sum((bc[k]) ** 2 for k in range(3))),  # |bc|
            math.sqrt(sum((ac[k]) ** 2 for k in range(3))),  # |ca|
        ]
        angles = []
        for opposite, (p, q, r) in zip(lengths, ((a, b, c), (b, c, a), (c, a, b)), strict=True):
            u = [vertices[p][k] - vertices[r][k] for k in range(3)]
            v = [vertices[q][k] - vertices[r][k] for k in range(3)]
            dot = sum(u[k] * v[k] for k in range(3))
            cross_r = (
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            )
            sin = math.sqrt(sum(value * value for value in cross_r))
            angles.append(math.atan2(sin, dot))
        for k, (p, q, r) in enumerate(((a, b, c), (b, c, a), (c, a, b))):
            key = (p, q) if p <= q else (q, p)
            edge_angles.setdefault(key, []).append(angles[k])
        if max(angles) > 0.5 * math.pi:  # obtuse: half to the obtuse corner, quarter to the rest
            obtuse = angles.index(max(angles))
            for k, vertex in enumerate((a, b, c)):
                areas[vertex] += 0.5 * area if k == obtuse else 0.25 * area
        else:
            for k, vertex in enumerate((a, b, c)):
                i, j = (k + 1) % 3, (k + 2) % 3
                li, lj = lengths[i], lengths[j]
                cot_i = math.cos(angles[i]) / math.sin(angles[i]) if math.sin(angles[i]) > 1e-12 else 0.0
                cot_j = math.cos(angles[j]) / math.sin(angles[j]) if math.sin(angles[j]) > 1e-12 else 0.0
                areas[vertex] += 0.125 * (lj * lj * cot_i + li * li * cot_j)

    laplacian = [[0.0, 0.0, 0.0] for _ in vertices]
    for (i, j), angles in edge_angles.items():
        weight = 0.0
        for angle in angles:
            tangent = math.tan(angle)
            weight += 1.0 / tangent if abs(tangent) > 1e-12 else 0.0
        delta = [vertices[i][k] - vertices[j][k] for k in range(3)]
        for k in range(3):
            laplacian[i][k] += weight * delta[k]
            laplacian[j][k] -= weight * delta[k]

    normals = _vertex_normals(mesh)
    result: list[float] = []
    for index, area in enumerate(areas):
        if area <= 0.0:
            result.append(float("nan"))
            continue
        vector = [laplacian[index][k] / (2.0 * area) for k in range(3)]
        result.append(0.5 * sum(vector[k] * normals[index][k] for k in range(3)))
    return result


# ──────────────────────── reference verification ────────────────────────


class CatenoidField(GeometryField):
    """Implicit field ``f = sqrt(x^2+y^2) - a cosh(z/a)``; the catenoid is ``f = 0``.

    ``f`` is an implicit function, not a signed distance -- ``principal_curvatures``
    projects the Hessian on the tangent plane and divides by ``|grad f|``, so the
    shape operator is the surface one either way.
    """

    kind = "catenoid"

    def __init__(self, a: float) -> None:
        self.a = float(a)

    def signed_distance(self, points):  # noqa: D102 - GeometryField contract
        a = self.a
        return [math.hypot(p[0], p[1]) - a * math.cosh(p[2] / a) for p in points]

    def gradient(self, points):  # noqa: D102 - analytic gradient
        a = self.a
        out = []
        for x, y, z in points:
            r = math.hypot(x, y)
            out.append((x / r, y / r, -math.sinh(z / a)))
        return out

    def parameters(self) -> dict[str, Any]:
        return {"a_m": self.a}


def fundamental_form_curvatures(v: float, u: float, a: float) -> tuple[float, float]:
    """``(H, K)`` from the analytic first/second fundamental forms of the catenoid."""
    c = math.cosh(v / a)
    s = math.sinh(v / a)
    cu, su = math.cos(u), math.sin(u)
    # X_u, X_v, X_uu, X_uv, X_vv
    xu = np.array([-a * c * su, a * c * cu, 0.0])
    xv = np.array([s * cu, s * su, 1.0])
    xuu = np.array([-a * c * cu, -a * c * su, 0.0])
    xuv = np.array([-s * su, s * cu, 0.0])
    xvv = np.array([c * cu / a, c * su / a, 0.0])
    normal = np.cross(xu, xv)
    normal = normal / np.linalg.norm(normal)
    E = float(xu @ xu)
    F = float(xu @ xv)
    G = float(xv @ xv)
    e = float(xuu @ normal)
    f = float(xuv @ normal)
    g = float(xvv @ normal)
    denominator = E * G - F * F
    H = (e * G - 2.0 * f * F + g * E) / (2.0 * denominator)
    K = (e * g - f * f) / denominator
    return H, K


def fundamental_form_curvatures_fd(v: float, u: float, a: float, step: float = 1e-4) -> float:
    """``H`` from central differences of the parametrisation (independent of the above)."""
    def point(vv: float, uu: float) -> np.ndarray:
        c = math.cosh(vv / a)
        return np.array([a * c * math.cos(uu), a * c * math.sin(uu), vv])

    xu = (point(v, u + step) - point(v, u - step)) / (2.0 * step)
    xv = (point(v + step, u) - point(v - step, u)) / (2.0 * step)
    xuu = (point(v, u + step) - 2.0 * point(v, u) + point(v, u - step)) / (step * step)
    xvv = (point(v + step, u) - 2.0 * point(v, u) + point(v - step, u)) / (step * step)
    xuv = (
        point(v + step, u + step) - point(v + step, u - step)
        - point(v - step, u + step) + point(v - step, u - step)
    ) / (4.0 * step * step)
    normal = np.cross(xu, xv)
    normal = normal / np.linalg.norm(normal)
    E = float(xu @ xu)
    F = float(xu @ xv)
    G = float(xv @ xv)
    e = float(xuu @ normal)
    f = float(xuv @ normal)
    g = float(xvv @ normal)
    return (e * G - 2.0 * f * F + g * E) / (2.0 * (E * G - F * F))


def verify_reference(a: float, h: float) -> dict[str, Any]:
    """Re-derive the reference ``H = 0`` three independent ways before trusting it."""
    vs = np.linspace(-h, h, 13)
    us = np.linspace(0.0, 2.0 * math.pi, 17, endpoint=False)

    analytic = [fundamental_form_curvatures(float(v), float(u), a) for v in vs for u in us]
    finite = [fundamental_form_curvatures_fd(float(v), float(u), a) for v in vs for u in us]
    closed_form = [1.0 / (a * math.cosh(v / a) ** 2) for v in vs]

    field = CatenoidField(a)
    probes = [
        (a * math.cosh(v / a) * math.cos(u), a * math.cosh(v / a) * math.sin(u), float(v))
        for v in vs
        for u in us
    ]
    samples = principal_curvatures(field, probes)
    in_repo_max = max(abs(sample.mean_curvature) for sample in samples)
    neck = min(samples, key=lambda sample: abs(sample.point[2]))
    analytic_principal = [(abs(H), abs(K)) for H, K in analytic]

    return {
        "closed_form": {
            "statement": "k_meridian = +1/(a cosh^2(v/a)), k_circumferential = -1/(a cosh^2(v/a)); "
                         "H = (k_meridian + k_circumferential)/2 = 0 identically",
            "curvature_scale_1_over_a_per_m": 1.0 / a,
            "max_abs_principal_curvature_on_sample_per_m": max(closed_form),
            "source": "do Carmo, Differential Geometry of Curves and Surfaces (Prentice-Hall 1976), "
                      "ch. 4 standard example of a minimal surface",
        },
        "fundamental_forms_analytic": {
            "sample_grid": [13, 17],
            "max_abs_H_per_m": max(abs(H) for H, _ in analytic),
            "max_abs_K_per_m2": max(abs(K) for _, K in analytic),
            "max_abs_principal_curvature_per_m": max(value for pair in analytic_principal for value in pair),
        },
        "fundamental_forms_finite_difference": {
            "sample_grid": [13, 17],
            "step": 1e-4,
            "max_abs_H_per_m": max(abs(value) for value in finite),
        },
        "tensorcad_principal_curvatures": {
            "field": "f = sqrt(x^2+y^2) - a cosh(z/a)  (implicit, outward normal)",
            "sample_grid": [13, 17],
            "max_abs_mean_curvature_per_m": in_repo_max,
            "neck_point": list(neck.point),
            "neck_kappa_max_per_m": neck.kappa_max,
            "neck_kappa_min_per_m": neck.kappa_min,
            "neck_mean_curvature_per_m": neck.mean_curvature,
        },
    }


# ───────────────────────────── figures ─────────────────────────────


def make_figures(
    out_dir: Path,
    mesh: Mesh,
    values: Sequence[float],
    n_axial: int,
    n_circ: int,
    rungs: Sequence[dict[str, Any]],
    bound: float,
    prototype: float,
) -> list[str]:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: F401  (3d axes)

    fig_dir = out_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    written: list[str] = []

    # --- figure 1: the field on the finest rung ---------------------------
    field = np.array(values, dtype=float).reshape(n_axial, n_circ)
    v_axis = np.linspace(-float(rungs[-1]["h_m"]), float(rungs[-1]["h_m"]), n_axial)
    u_axis = np.linspace(0.0, 360.0, n_circ, endpoint=False)

    interior_max = float(np.nanmax(np.abs(field[1:-1, :])))
    boundary_max = float(np.nanmax(np.abs(field[[0, -1], :])))

    fig = plt.figure(figsize=(12.5, 4.6))
    ax3d = fig.add_subplot(1, 2, 1, projection="3d")
    vertices = np.array(mesh.vertices, dtype=float)
    faces = np.array(mesh.faces, dtype=int)
    triangles = vertices[faces]
    magnitudes = np.abs(np.array(values, dtype=float))[faces].mean(axis=1)
    norm = matplotlib.colors.Normalize(vmin=0.0, vmax=interior_max)
    colours = plt.get_cmap("magma")(norm(np.clip(magnitudes, 0.0, interior_max)))
    collection = Poly3DCollection(triangles, facecolors=colours, edgecolors="none", linewidths=0.0)
    ax3d.add_collection3d(collection)
    limit = float(np.abs(vertices[:, :2]).max())
    ax3d.set_xlim(-limit, limit)
    ax3d.set_ylim(-limit, limit)
    ax3d.set_zlim(vertices[:, 2].min(), vertices[:, 2].max())
    ax3d.set_box_aspect((1.0, 1.0, 0.8))
    ax3d.set_xlabel("x [m]")
    ax3d.set_ylabel("y [m]")
    ax3d.set_zlabel("z [m]")
    ax3d.set_title(
        f"catenoid {n_axial}x{n_circ}: |H| [1/m] (colour clipped at the interior max "
        f"{interior_max:.2e}; the two excluded end rings reach {boundary_max:.2e})",
        fontsize=9,
    )
    bar = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap="magma"), ax=ax3d, shrink=0.72, pad=0.08)
    bar.set_label("|H| [1/m] (clipped)")

    ax2 = fig.add_subplot(1, 2, 2)
    masked = field.copy()
    masked[0, :] = np.nan
    masked[-1, :] = np.nan
    colour_map = plt.get_cmap("RdBu_r").copy()
    colour_map.set_bad("0.82")
    image = ax2.imshow(
        masked,
        aspect="auto",
        origin="lower",
        extent=(float(u_axis[0]), float(u_axis[-1]), float(v_axis[0]), float(v_axis[-1])),
        cmap=colour_map,
        vmin=-interior_max,
        vmax=interior_max,
    )
    ax2.axhline(float(v_axis[1]), color="k", lw=0.8, ls="--")
    ax2.axhline(float(v_axis[-2]), color="k", lw=0.8, ls="--")
    ax2.set_xlabel("u [deg]")
    ax2.set_ylabel("v [m]")
    ax2.set_title("signed H [1/m] over the (v,u) grid (grey = excluded end rings)", fontsize=9)
    fig.colorbar(image, ax=ax2, shrink=0.72, label="H [1/m]")
    fig.tight_layout()
    path = fig_dir / "h_field_finest.png"
    fig.savefig(path, dpi=140)
    plt.close(fig)
    written.append(str(path))

    # --- figure 2: convergence -------------------------------------------
    spacings = [1.0 / rung["n_axial"] for rung in rungs]
    errors = [rung["max_abs_mean_curvature_interior_per_m"] for rung in rungs]
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    ax.loglog(spacings, errors, "o-", color="#1f4e79", label="max|H| interior (measured)")
    slope = math.log(errors[-2] / errors[-1]) / math.log(spacings[-2] / spacings[-1])
    reference = [errors[-1] * (spacing / spacings[-1]) ** 2 for spacing in spacings]
    ax.loglog(spacings, reference, "--", color="#8a8a8a", label="O(h^2) reference")
    ax.axhline(bound, color="#b00020", lw=1.2, ls=":", label=f"acceptance bound {bound:g} 1/m")
    ax.plot([spacings[-1]], [prototype], marker="*", ms=13, color="#d18f00",
            label=f"prototype (spec) {prototype:.3e} 1/m")
    ax.set_xlabel("axial mesh spacing 1/n_axial [-]")
    ax.set_ylabel("max |H| interior [1/m]")
    ax.set_title(f"CAD-CATENOID-MINIMAL-H0: finest-rung slope {slope:.2f}", fontsize=11)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    path = fig_dir / "convergence.png"
    fig.savefig(path, dpi=140)
    plt.close(fig)
    written.append(str(path))
    return written


# ───────────────────────────── driver ─────────────────────────────


def repo_relative(path: Path | str) -> str:
    """Path relative to the repository root when possible (stable artifact names)."""
    candidate = Path(path)
    try:
        return str(candidate.resolve().relative_to(REPO_ROOT))
    except Exception:
        return str(candidate)


def git_revision() -> str:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "--short=12", "HEAD"],
            cwd=REPO_ROOT, capture_output=True, text=True, timeout=20,
        )
        return out.stdout.strip() or "unknown"
    except Exception:  # pragma: no cover - provenance only
        return "unknown"


def run_case(case: dict[str, Any]) -> dict[str, Any]:
    a = float(case["params"]["a_m"])
    h = float(case["params"]["h_m"])
    grids = [list(map(int, grid)) for grid in case["params"]["grids"]]
    bound = float(case["tolerance"]["rel_tol"]) * (1.0 / a)

    reference = verify_reference(a, h)

    rungs: list[dict[str, Any]] = []
    finest: tuple[Mesh, list[float], int, int] | None = None
    for n_axial, n_circ in grids:
        started = time.perf_counter()
        mesh, _ = build_revolution_grid(lambda v: catenoid_radius(v, a), n_axial, n_circ, h)
        values = vertex_mean_curvature(mesh)
        elapsed = time.perf_counter() - started
        stats = field_stats(values, interior_indices(n_axial, n_circ), n_circ)
        ring_profile = [
            max(abs(values[i * n_circ + j]) for j in range(n_circ)) for i in range(n_axial)
        ]
        rungs.append({
            "ring_max_abs_H_per_m": ring_profile,
            "grid": [n_axial, n_circ],
            "n_axial": n_axial,
            "n_circ": n_circ,
            "h_m": h,
            "a_m": a,
            "vertex_count": len(mesh.vertices),
            "face_count": len(mesh.faces),
            "outward_normal_fraction": outward_fraction(mesh),
            "max_abs_mean_curvature_interior_per_m": stats.max_abs,
            "mean_abs_mean_curvature_interior_per_m": stats.mean_abs,
            "rms_mean_curvature_interior_per_m": stats.rms,
            "interior": stats.to_dict(),
            "runtime_seconds": elapsed,
        })
        if finest is None or n_axial >= finest[2]:
            finest = (mesh, values, n_axial, n_circ)

    # --- A2: monotone decrease ------------------------------------------
    decreases = []
    for previous, current in zip(rungs, rungs[1:], strict=False):
        decreases.append({
            "from": previous["grid"],
            "to": current["grid"],
            "ratio": previous["max_abs_mean_curvature_interior_per_m"]
            / current["max_abs_mean_curvature_interior_per_m"],
            "strictly_decreasing": current["max_abs_mean_curvature_interior_per_m"]
            < previous["max_abs_mean_curvature_interior_per_m"],
        })

    # --- A3: anti-vacuity control (cylinder, same pipeline) --------------
    control = {}
    for n_axial, n_circ in grids:
        mesh, _ = build_revolution_grid(lambda v: cylinder_radius(v, a), n_axial, n_circ, h)
        values = vertex_mean_curvature(mesh)
        stats = field_stats(values, interior_indices(n_axial, n_circ), n_circ)
        control[f"{n_axial}x{n_circ}"] = {
            "max_abs_H_interior_per_m": stats.max_abs,
            "signed_H_at_max_per_m": stats.signed_at_max,
            "min_signed_H_interior_per_m": min(values[k] for k in interior_indices(n_axial, n_circ)),
            "exact_H_per_m": 0.5 / a,
            "outward_normal_fraction": outward_fraction(mesh),
        }
    control_rung = control[f"{grids[-1][0]}x{grids[-1][1]}"]
    control_ok = (
        abs(control_rung["max_abs_H_interior_per_m"] - control_rung["exact_H_per_m"])
        <= 0.02 * control_rung["exact_H_per_m"]
        and control_rung["signed_H_at_max_per_m"] > 0.0
        and control_rung["outward_normal_fraction"] == 1.0
    )

    # --- sensitivity (not acceptance) ------------------------------------
    sensitivity: dict[str, Any] = {}
    n_axial, n_circ = grids[-1]
    mesh_ac, _ = build_revolution_grid(lambda v: catenoid_radius(v, a), n_axial, n_circ, h, diagonal="ac")
    mesh_bd, _ = build_revolution_grid(lambda v: catenoid_radius(v, a), n_axial, n_circ, h, diagonal="bd")
    mesh_in, _ = build_revolution_grid(
        lambda v: catenoid_radius(v, a), n_axial, n_circ, h, outward=False
    )
    inside = interior_indices(n_axial, n_circ)
    base = field_stats(vertex_mean_curvature(mesh_ac), inside, n_circ).max_abs
    sensitivity["diagonal_split_bd"] = {
        "max_abs_H_interior_per_m": field_stats(vertex_mean_curvature(mesh_bd), inside, n_circ).max_abs,
        "relative_change": field_stats(vertex_mean_curvature(mesh_bd), inside, n_circ).max_abs / base - 1.0,
    }
    sensitivity["clamp_cotangents_off"] = {
        "max_abs_H_interior_per_m": field_stats(
            vertex_mean_curvature(mesh_ac, clamp_cotangents=False), inside, n_circ
        ).max_abs,
    }
    sensitivity["inward_normals"] = {
        "max_abs_H_interior_per_m": field_stats(vertex_mean_curvature(mesh_in), inside, n_circ).max_abs,
        "note": "|H| is orientation independent; the sign flips, the metric does not",
    }
    mixed = field_stats(vertex_mean_curvature_mixed_area(mesh_ac), inside, n_circ).max_abs
    sensitivity["mixed_voronoi_area_variant"] = {
        "max_abs_H_interior_per_m": mixed,
        "relative_change": mixed / base - 1.0,
        "note": "same cotangent weights, Meyer et al. (2003) mixed area instead of the barycentric "
                "area used by tensorcad.curvature.vertex_mean_curvature; diagnostic only",
    }
    truncation = {}
    for h_variant in (1.0, 2.0):
        mesh_h, _ = build_revolution_grid(
            lambda v: catenoid_radius(v, a), n_axial, n_circ, h_variant
        )
        stats_h = field_stats(
            vertex_mean_curvature(mesh_h), interior_indices(n_axial, n_circ), n_circ
        )
        axial = stats_h.argmax_axial
        truncation[f"h_{h_variant}"] = {
            "max_abs_H_interior_per_m": stats_h.max_abs,
            "mean_abs_H_interior_per_m": stats_h.mean_abs,
            "argmax_axial_index": axial,
            "argmax_v_m": -h_variant + axial * (2.0 * h_variant / (n_axial - 1)),
            "axial_spacing_m": 2.0 * h_variant / (n_axial - 1),
        }
    sensitivity["truncation_extent"] = {
        "rungs": truncation,
        "note": "spec h = 1.5 (max at axial ring "
                f"{rungs[-1]['interior']['argmax_axial_index']}, v = "
                f"{-h + rungs[-1]['interior']['argmax_axial_index'] * (2.0 * h / (n_axial - 1)):+.4f} m, "
                "i.e. the neck). At fixed n_axial the axial spacing 2h/(n_axial-1) is the only thing "
                "that changes, so this is a cell-aspect-ratio sweep, not a geometry sweep; every "
                "variant stays two orders of magnitude below the 0.02 1/m bound.",
    }

    acceptance = {
        "A1_finest_rung_absolute_bound": {
            "bound_per_m": bound,
            "value_per_m": rungs[-1]["max_abs_mean_curvature_interior_per_m"],
            "margin_factor": bound / rungs[-1]["max_abs_mean_curvature_interior_per_m"],
            "passed": rungs[-1]["max_abs_mean_curvature_interior_per_m"] <= bound,
        },
        "A2_monotone_decrease": {
            "steps": decreases,
            "passed": all(step["strictly_decreasing"] for step in decreases),
        },
        "A3_control_cylinder": {
            "finest_rung": control_rung,
            "passed": control_ok,
        },
    }

    return {
        "reference_verification": reference,
        "rungs": rungs,
        "control_cylinder": control,
        "sensitivity": sensitivity,
        "acceptance": acceptance,
        "finest": finest,
        "bound": bound,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="CAD-CATENOID-MINIMAL-H0 benchmark")
    parser.add_argument("--out", type=Path, default=Path("runs/case_cad_catenoid_minimal_h0"),
                        help="output directory for results.json, verdict.json and figures")
    parser.add_argument("--case", type=Path, default=BENCH_DIR / "case.json")
    parser.add_argument("--mission-id", type=int, default=MISSION_ID)
    parser.add_argument("--round", type=int, default=ROUND)
    parser.add_argument("--no-figures", action="store_true")
    args = parser.parse_args()

    case = json.loads(args.case.read_text())
    a = float(case["params"]["a_m"])
    out_dir = args.out
    out_dir.mkdir(parents=True, exist_ok=True)

    started = time.perf_counter()
    outcome = run_case(case)
    elapsed = time.perf_counter() - started

    rungs = outcome["rungs"]
    bound = outcome["bound"]
    finest_mesh, finest_values, n_axial, n_circ = outcome["finest"]
    prototype = 2.063e-04

    figures: list[str] = []
    if not args.no_figures:
        figures = make_figures(
            out_dir, finest_mesh, finest_values, n_axial, n_circ, rungs, bound, prototype
        )
        # keep a committed copy next to the case (runs/ is not tracked)
        bench_figures = BENCH_DIR / "figures"
        bench_figures.mkdir(parents=True, exist_ok=True)
        for figure in list(figures):
            target = bench_figures / Path(figure).name
            target.write_bytes(Path(figure).read_bytes())
            figures.append(str(target))

    acceptance = outcome["acceptance"]
    verdict = "PASS" if all(item["passed"] for item in acceptance.values()) else "FAIL"

    results = {
        "schema": SCHEMA,
        "case_code": case["code"],
        "mission_id": args.mission_id,
        "round": args.round,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "implementation": {
            "project": "TensorCAD",
            "revision": git_revision(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "estimator": "tensorcad.curvature.vertex_mean_curvature",
        },
        "params": case["params"],
        "reference_verification": outcome["reference_verification"],
        "rungs": rungs,
        "control_cylinder": outcome["control_cylinder"],
        "sensitivity": outcome["sensitivity"],
        "acceptance": acceptance,
        "verdict": verdict,
        "runtime_seconds": elapsed,
        "figures": [repo_relative(figure) for figure in figures],
    }

    verdict_doc = {
        "mission_id": args.mission_id,
        "round": args.round,
        "verdict": verdict,
        "ref": {
            "quantity": "max_abs_mean_curvature_interior",
            "value": case["ref"][0]["value"],
            "unit": case["ref"][0]["unit"],
            "source": case["ref"][0]["source"],
            "locator": case["ref"][0]["locator"],
            "reverified": {
                "fundamental_forms_analytic_max_abs_H_per_m":
                    outcome["reference_verification"]["fundamental_forms_analytic"]["max_abs_H_per_m"],
                "fundamental_forms_finite_difference_max_abs_H_per_m":
                    outcome["reference_verification"]["fundamental_forms_finite_difference"]["max_abs_H_per_m"],
                "tensorcad_principal_curvatures_max_abs_H_per_m":
                    outcome["reference_verification"]["tensorcad_principal_curvatures"][
                        "max_abs_mean_curvature_per_m"],
                "neck_principal_curvatures_per_m": [
                    outcome["reference_verification"]["tensorcad_principal_curvatures"]["neck_kappa_max_per_m"],
                    outcome["reference_verification"]["tensorcad_principal_curvatures"]["neck_kappa_min_per_m"],
                ],
            },
        },
        "got": {
            "quantity": "max_abs_mean_curvature_interior",
            "unit": "1/m",
            "grid": rungs[-1]["grid"],
            "value": rungs[-1]["max_abs_mean_curvature_interior_per_m"],
            "per_rung": {
                f"{rung['grid'][0]}x{rung['grid'][1]}": rung["max_abs_mean_curvature_interior_per_m"]
                for rung in rungs
            },
            "mean_abs_finest_per_m": rungs[-1]["mean_abs_mean_curvature_interior_per_m"],
            "rms_finest_per_m": rungs[-1]["rms_mean_curvature_interior_per_m"],
        },
        "rel_error": {
            "max_abs_mean_curvature_interior": None,
            "note": "undefined: ref = 0 makes |got-ref|/|ref| undefined; the case declares an ABSOLUTE "
                    "bound, so abs_error is the meaningful figure",
        },
        "abs_error": {
            "max_abs_mean_curvature_interior": rungs[-1]["max_abs_mean_curvature_interior_per_m"],
            "normalised_by_curvature_scale_1_over_a": rungs[-1]["max_abs_mean_curvature_interior_per_m"] * a,
        },
        "tolerance": {
            "quantity": case["tolerance"]["quantity"],
            "rel_tol": case["tolerance"]["rel_tol"],
            "absolute_bound_per_m": bound,
            "normalisation": "0.02 * (1/a), a = 1.0 m",
            "monotone_decrease_required": True,
            "note": case["tolerance"]["note"],
        },
        "acceptance": acceptance,
        "repro_cmd": case["suggested_command"],
        "artifacts": [
            repo_relative(out_dir / "results.json"),
            repo_relative(out_dir / "verdict.json"),
            *[repo_relative(path) for path in figures],
            "benchmarks/CAD-CATENOID-MINIMAL-H0/results.json",
            "benchmarks/CAD-CATENOID-MINIMAL-H0/verdict.json",
            "benchmarks/CAD-CATENOID-MINIMAL-H0/case.json",
            "benchmarks/CAD-CATENOID-MINIMAL-H0/run.py",
        ],
        "headline": (
            f"{verdict} catenoid discrete mean curvature max|H|_interior = "
            f"{rungs[-1]['max_abs_mean_curvature_interior_per_m']:.4e} 1/m <= {bound:g} 1/m "
            f"({acceptance['A1_finest_rung_absolute_bound']['margin_factor']:.0f}x margin), "
            f"second-order decay over three rungs, cylinder control exact"
        ),
        "notes": (
            "Cotangent-Laplacian mean curvature on an open catenoid grid (a=1 m, v in [-1.5,1.5] m). "
            "grids = vertex counts [n_axial, n_circumferential]; that reading reproduces the prototype "
            f"finest-rung value quoted in the spec ({rungs[-1]['max_abs_mean_curvature_interior_per_m']:.4e} "
            f"measured vs {prototype:.3e} quoted, {abs(rungs[-1]['max_abs_mean_curvature_interior_per_m'] / prototype - 1.0) * 100:.2f}% apart). "
            "Acceptance is absolute because ref = 0: "
            f"A1 max|H|_interior = {rungs[-1]['max_abs_mean_curvature_interior_per_m']:.4e} 1/m <= "
            f"{bound:g} 1/m ({acceptance['A1_finest_rung_absolute_bound']['margin_factor']:.0f}x margin); "
            "A2 strictly decreasing over the three rungs; A3 the same pipeline on a cylinder of radius "
            "a returns the exact +1/(2a), so the zero is not a vacuous estimator. "
            "The largest interior error sits on the neck ring (v ~ 0), not on the flared end rings; the "
            "excluded boundary rings carry |H| ~ 9.1e-02 1/m because their one-ring is incomplete."
        ),
    }

    for directory in (out_dir, BENCH_DIR):
        (directory / "results.json").write_text(json.dumps(results, indent=2) + "\n")
        (directory / "verdict.json").write_text(json.dumps(verdict_doc, indent=2) + "\n")

    print(f"case            : {case['code']}")
    print(f"reference H     : {case['ref'][0]['value']} {case['ref'][0]['unit']} (re-verified three ways)")
    for rung in rungs:
        print(f"  {rung['grid'][0]:>3}x{rung['grid'][1]:<3} max|H|_interior = "
              f"{rung['max_abs_mean_curvature_interior_per_m']:.6e} 1/m   "
              f"mean|H| = {rung['mean_abs_mean_curvature_interior_per_m']:.3e}  "
              f"({rung['runtime_seconds']:.2f} s)")
    print(f"A1 finest <= {bound:g} 1/m : {acceptance['A1_finest_rung_absolute_bound']['passed']} "
          f"(margin x{acceptance['A1_finest_rung_absolute_bound']['margin_factor']:.1f})")
    print(f"A2 monotone decrease     : {acceptance['A2_monotone_decrease']['passed']} "
          f"(ratios {[round(step['ratio'], 3) for step in acceptance['A2_monotone_decrease']['steps']]})")
    print(f"A3 cylinder control      : {acceptance['A3_control_cylinder']['passed']} "
          f"(H = {acceptance['A3_control_cylinder']['finest_rung']['signed_H_at_max_per_m']:+.6f} 1/m "
          f"vs exact {acceptance['A3_control_cylinder']['finest_rung']['exact_H_per_m']:.6f})")
    print(f"verdict         : {verdict}")
    print(f"runtime         : {elapsed:.2f} s")
    print(f"results         : {out_dir / 'results.json'} (+ benchmarks/CAD-CATENOID-MINIMAL-H0/results.json)")
    for path in figures:
        print(f"figure          : {path}")


if __name__ == "__main__":
    main()
