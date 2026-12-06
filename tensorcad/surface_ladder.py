"""Surface-area convergence ladder across four analytic solids.

Why this module exists
----------------------
A mesh that "looks round" proves nothing about a surface-area functional.  The
question a CAD kernel has to answer before a wetted-area table, a coating
estimate or a heat-transfer input is trusted is narrower and harder than
"does the mesh close": *does the surface area computed from the triangles
converge to the analytic area, at the rate the discretisation predicts, and
where does it not?*

One geometry cannot answer that question.  A sphere is smooth everywhere and
its triangles are uniformly sized, so it can only ever exercise the easy path.
The four solids gathered here are the smallest set that separates the
behaviours a caller has to know about:

======================  =============================================
solid                   what it exercises
======================  =============================================
sphere (``4 pi r^2``)   smooth, uniformly sized triangles: the clean
                        second-order case, and the only one where a
                        *global* mean edge length is a fair ``h``.
torus (``Pappus``)      a smooth surface of revolution with two
                        independent directions, so the ladder can show
                        that the area error is driven by the coarser of
                        the two, not by the face count.
cylinder (``2 pi r L``)  a *developable* lateral surface (flat facets) plus
                        flat caps: the error comes from the rim polygon
                        alone, and the cap fans carry edges of length
                        ``r`` that do not refine.
cone (``pi r l``)       the apex: a genuine geometric singularity where
                        the surface pinches.  The area deficit is *not*
                        at the apex -- it is at the base rim -- while the
                        apex-to-rim edges stay ``O(l)`` forever, so every
                        global mesh statistic degenerates.  This is the
                        row that separates "the area converges" from "the
                        mesh statistics converge".
======================  =============================================

What the module guarantees
--------------------------
* Every measured area is compared against a reference that is **evaluated in
  code**, never transcribed, and every reference is recomputed by four
  independent routes (:func:`reference_routes`): closed form, independent
  Gauss-Legendre quadrature of the exact area element, exact symbolic
  integration (SymPy, optional) and 50-digit extended precision (mpmath,
  optional).  The routes share no code with one another; the spread between
  them is reported, not assumed.
* The observed order is **measured**, never assumed: it is the slope of
  ``log |error|`` against ``log h`` over the ladder.  Where a global ``h`` is
  not a fair refinement measure (the cone), the module says so in the row
  itself instead of quietly reporting a meaningless number.
* The area is split into *total* (closed body) and *lateral* (the curved
  part) so that a caller who wants the wetted area of a hull section and a
  caller who wants the area of a bare cylinder are both served by the same
  table, each against its own closed form.

What the module does **not** claim
----------------------------------
* It does not claim a coarse mesh already has the analytic area.  It reports
  the deficit and the order; the caller decides what level is good enough.
* It does not claim the cone's mesh is well shaped.  The apex edges are
  reported, and the consequence (degenerate global ``h``) is part of the
  result, not a footnote.
* It does not extend beyond triangles on a closed surface.  Curved facets,
  exact NURBS area and trimmed patches are out of scope here.

Examples
--------
>>> from tensorcad.surface_ladder import surface_ladder
>>> ladder = surface_ladder(("sphere",))
>>> ladder.summaries[0].geometry
'sphere'
"""
from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from .mesh import surface_area as _geometry_surface_area
from .mesh_volume import as_geometry_mesh, mean_edge_length, triangle_area
from .mesh_xval import TriMesh, cone as _cone_mesh, cylinder as _cylinder_mesh
from .mesh_xval import icosphere as _icosphere_mesh, torus as _torus_mesh

__all__ = [
    "SURFACE_GEOMETRIES",
    "GeometrySummary",
    "LadderLevel",
    "LadderSpec",
    "SurfaceLadder",
    "SurfaceLadderRow",
    "build_mesh",
    "distance_to_surface",
    "lateral_face_mask",
    "ladder_specs",
    "observed_order",
    "reference_areas",
    "reference_routes",
    "surface_ladder",
]

#: The four solids of the ladder, in the order they appear in the table.
SURFACE_GEOMETRIES: tuple[str, ...] = ("sphere", "torus", "cylinder", "cone")

#: Tolerance of the four-route reference cross-check (relative).
REFERENCE_ROUTE_TOLERANCE = 1.0e-12


# ---------------------------------------------------------------------------
# specifications
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class LadderLevel:
    """One rung of a ladder: a mesh recipe plus the ``h`` that goes with it.

    ``h_model`` is the *characteristic refinement length* of the rung, in
    metres: the length scale the area error actually follows.  It is not
    always the mean edge length, and the difference is the point -- see
    :func:`ladder_specs`.
    """

    index: int
    label: str
    refinement: int
    h_model: float
    kwargs: Mapping[str, int]
    asymptotic: bool = True
    note: str = ""


@dataclass(frozen=True)
class LadderSpec:
    """The full recipe for one solid's ladder."""

    geometry: str
    params: Mapping[str, float]
    levels: tuple[LadderLevel, ...]
    smooth: bool
    anchor_formula: str
    anchor_scope: str
    note: str = ""

    @property
    def name(self) -> str:
        return self.geometry


def _sphere_levels() -> tuple[LadderLevel, ...]:
    # The icosphere is uniform, so the mean edge length *is* the local h and
    # halves with every subdivision.  Subdivision 0 is the 20-triangle
    # icosahedron: its area deficit is 23.8 %, two orders of magnitude
    # outside the asymptotic window, so it is kept in the table (it carries a
    # closed-form check of its own) but excluded from the order fit.
    levels = []
    for sub in range(6):
        levels.append(
            LadderLevel(
                index=sub,
                label=f"icosphere_sub{sub}",
                refinement=2**sub,
                h_model=float("nan"),  # filled in from the measured mean edge length
                kwargs={"subdivisions": sub},
                asymptotic=sub >= 1,
                note=(
                    "20-triangle icosahedron: closed-form area 5*sqrt(3)*a^2 available; "
                    "deficit far outside the asymptotic window, excluded from the order fit"
                    if sub == 0
                    else ""
                ),
            )
        )
    return tuple(levels)


def _torus_levels() -> tuple[LadderLevel, ...]:
    # The torus has two independent directions.  With nu == nv the major
    # circle is the coarser one (its chord is 2(R+r) sin(pi/nu) against the
    # tube chord 2 r sin(pi/nv)), so h_model is the *major* chord: the area
    # deficit is driven by the coarser direction, and using the mean edge
    # length would flatter the order.
    levels = []
    for n in (16, 32, 64, 128, 256):
        levels.append(
            LadderLevel(
                index=len(levels),
                label=f"torus_{n}x{n}",
                refinement=n,
                h_model=2.0 * (2.0 + 0.5) * math.sin(math.pi / n),
                kwargs={"nu": n, "nv": n},
            )
        )
    return tuple(levels)


def _cylinder_levels() -> tuple[LadderLevel, ...]:
    # The lateral surface is developable, so the *only* area deficit comes
    # from the rim polygon; the axial subdivision does not enter the area at
    # all.  h_model is therefore the rim chord.  The cap fans carry edges of
    # length r that never refine, which contaminates the global mean edge
    # length but -- unlike the cone -- not its scaling.
    levels = []
    for n in (16, 32, 64, 128, 256):
        n_axial = max(1, int(round(n * 2.0 / (2.0 * math.pi * 1.0))))
        levels.append(
            LadderLevel(
                index=len(levels),
                label=f"cylinder_nr{n}_na{n_axial}",
                refinement=n,
                h_model=2.0 * 1.0 * math.sin(math.pi / n),
                kwargs={"n_radial": n, "n_axial": n_axial},
            )
        )
    return tuple(levels)


def _cone_levels() -> tuple[LadderLevel, ...]:
    # The apex pinches the surface to a point, so the singular patch carries
    # no area deficit; the deficit lives in the base rim polygon.  h_model
    # is therefore the rim chord, and the global mean edge length is
    # degenerate here (it is dominated by the apex-to-rim edges, which stay
    # O(l) for every level).
    levels = []
    for n in (16, 32, 64, 128, 256):
        levels.append(
            LadderLevel(
                index=len(levels),
                label=f"cone_nr{n}",
                refinement=n,
                h_model=2.0 * 1.0 * math.sin(math.pi / n),
                kwargs={"n_radial": n},
            )
        )
    return tuple(levels)


def ladder_specs() -> tuple[LadderSpec, ...]:
    """The four ladder recipes, with their parameters and closed-form anchors."""
    return (
        LadderSpec(
            geometry="sphere",
            params={"r": 1.0},
            levels=_sphere_levels(),
            smooth=True,
            anchor_formula="4*pi*r**2",
            anchor_scope="total",
            note="inscribed icosphere; all vertices on the sphere, area strictly below the analytic value",
        ),
        LadderSpec(
            geometry="torus",
            params={"R": 2.0, "r": 0.5},
            levels=_torus_levels(),
            smooth=True,
            anchor_formula="4*pi**2*R*r",
            anchor_scope="total",
            note=(
                "Pappus first theorem: perimeter of the generating circle (2*pi*r) times the "
                "distance its centroid travels (2*pi*R)"
            ),
        ),
        LadderSpec(
            geometry="cylinder",
            params={"r": 1.0, "h": 2.0},
            levels=_cylinder_levels(),
            smooth=True,
            anchor_formula="2*pi*r*h",
            anchor_scope="lateral",
            note="lateral anchor 2*pi*r*h; total adds the two flat caps 2*pi*r**2",
        ),
        LadderSpec(
            geometry="cone",
            params={"r": 1.0, "h": 2.0},
            levels=_cone_levels(),
            smooth=False,
            anchor_formula="pi*r*l",
            anchor_scope="lateral",
            note=(
                "lateral anchor pi*r*l with l = sqrt(r**2+h**2); total adds the base pi*r**2; "
                "apex is a true geometric singularity (the surface pinches)"
            ),
        ),
    )


# ---------------------------------------------------------------------------
# references: four independent routes per solid
# ---------------------------------------------------------------------------
def _gauss_legendre_integrate(func, a: float, b: float, order: int = 96) -> float:
    """One-dimensional Gauss-Legendre integral on ``[a, b]``.

    ``func`` is vectorised: it receives an array of abscissae and returns an
    array of the same shape.
    """
    nodes, weights = np.polynomial.legendre.leggauss(order)
    mid, half = 0.5 * (a + b), 0.5 * (b - a)
    points = mid + half * nodes
    return float(half * float(np.sum(weights * np.asarray(func(points), dtype=np.float64))))


def _gauss_legendre_integrate2(
    func, a0: float, b0: float, a1: float, b1: float, order: int = 96
) -> float:
    """Tensor-product Gauss-Legendre integral over ``[a0, b0] x [a1, b1]``.

    ``func(x, y)`` is evaluated on the outer product of the two abscissa sets
    and must return an array of that shape.
    """
    nodes, weights = np.polynomial.legendre.leggauss(order)
    mid0, half0 = 0.5 * (a0 + b0), 0.5 * (b0 - a0)
    mid1, half1 = 0.5 * (a1 + b1), 0.5 * (b1 - a1)
    p0 = mid0 + half0 * nodes
    p1 = mid1 + half1 * nodes
    grid = np.asarray(func(p0[:, None], p1[None, :]), dtype=np.float64)
    return float(half0 * half1 * float(np.sum(weights[:, None] * weights[None, :] * grid)))


def _quadrature_routes(
    geometry: str, params: Mapping[str, float], order: int = 96
) -> dict[str, float]:
    """Independent numerical integration of the exact parametric area element.

    This route shares no code with the closed forms: it integrates the area
    element of the *exact* surface with a tensor-product Gauss-Legendre rule,
    which converges geometrically for all four solids (the cone's apex is a
    singularity of the parametrisation, not of the area element, because the
    element carries a factor ``s`` that vanishes there).
    """
    if geometry == "sphere":
        r = float(params["r"])
        polar = _gauss_legendre_integrate(np.sin, 0.0, math.pi, order)
        azimuth = _gauss_legendre_integrate(
            lambda t: np.ones_like(t), 0.0, 2.0 * math.pi, order
        )
        return {"lateral": r * r * polar * azimuth, "total": r * r * polar * azimuth}
    if geometry == "torus":
        R, r = float(params["R"]), float(params["r"])
        area = _gauss_legendre_integrate2(
            lambda u, v: r * (R + r * np.cos(v)),
            0.0,
            2.0 * math.pi,
            0.0,
            2.0 * math.pi,
            order,
        )
        return {"lateral": area, "total": area}
    if geometry == "cylinder":
        r, h = float(params["r"]), float(params["h"])
        lateral = _gauss_legendre_integrate2(
            lambda th, z: np.full(np.broadcast(th, z).shape, r),
            0.0,
            2.0 * math.pi,
            -h / 2.0,
            h / 2.0,
            order,
        )
        cap = _gauss_legendre_integrate2(
            lambda th, rho: np.broadcast_to(rho, np.broadcast(th, rho).shape),
            0.0,
            2.0 * math.pi,
            0.0,
            r,
            order,
        )
        return {"lateral": lateral, "total": lateral + 2.0 * cap}
    if geometry == "cone":
        r, h = float(params["r"]), float(params["h"])
        slant = math.sqrt(r * r + h * h)
        lateral = _gauss_legendre_integrate2(
            lambda th, u: u * r * slant, 0.0, 2.0 * math.pi, 0.0, 1.0, order
        )
        base = _gauss_legendre_integrate2(
            lambda th, rho: np.broadcast_to(rho, np.broadcast(th, rho).shape),
            0.0,
            2.0 * math.pi,
            0.0,
            r,
            order,
        )
        return {"lateral": lateral, "total": lateral + base}
    raise ValueError(f"unknown geometry {geometry!r}")


def _symbolic_routes(geometry: str, params: Mapping[str, float]) -> dict[str, float] | None:
    """Exact symbolic integration (SymPy) of the same area elements.

    The route is optional: when SymPy is absent the caller is told so rather
    than handed a silent gap.  The integration is done with symbols and the
    numbers substituted afterwards, so the route never borrows a decimal.
    """
    try:
        import sympy as sp
    except Exception:  # pragma: no cover - optional dependency
        return None

    theta, phi, s, rho = sp.symbols("theta phi s rho", positive=True)
    if geometry == "sphere":
        r = float(params["r"])
        value = sp.integrate(r**2 * sp.sin(theta), (theta, 0, sp.pi)) * sp.integrate(
            1, (phi, 0, 2 * sp.pi)
        )
        lateral = total = value
    elif geometry == "torus":
        R, r = float(params["R"]), float(params["r"])
        value = sp.integrate(
            r * (R + r * sp.cos(phi)), (theta, 0, 2 * sp.pi), (phi, 0, 2 * sp.pi)
        )
        lateral = total = value
    elif geometry == "cylinder":
        r, h = float(params["r"]), float(params["h"])
        lateral = sp.integrate(r, (theta, 0, 2 * sp.pi), (phi, 0, h))
        cap = sp.integrate(rho, (theta, 0, 2 * sp.pi), (rho, 0, r))
        total = lateral + 2 * cap
    elif geometry == "cone":
        r, h = float(params["r"]), float(params["h"])
        slant = sp.sqrt(r**2 + h**2)
        lateral = sp.integrate(s * r * slant, (theta, 0, 2 * sp.pi), (s, 0, 1))
        base = sp.integrate(rho, (theta, 0, 2 * sp.pi), (rho, 0, r))
        total = lateral + base
    else:
        raise ValueError(f"unknown geometry {geometry!r}")
    return {
        "lateral": float(sp.N(lateral, 30)),
        "total": float(sp.N(total, 30)),
    }


def _extended_precision_routes(geometry: str, params: Mapping[str, float]) -> dict[str, float] | None:
    """The closed forms re-evaluated with mpmath at 50 decimal digits.

    This is the machine-precision route: it says how close the float64
    reference is to the correctly-rounded value of the exact expression.
    """
    try:
        import mpmath as mp
    except Exception:  # pragma: no cover - optional dependency
        return None
    with mp.workdps(50):
        if geometry == "sphere":
            r = mp.mpf(params["r"])
            area = 4 * mp.pi * r**2
        elif geometry == "torus":
            R, r = mp.mpf(params["R"]), mp.mpf(params["r"])
            area = 4 * mp.pi**2 * R * r
        elif geometry == "cylinder":
            r, h = mp.mpf(params["r"]), mp.mpf(params["h"])
            lateral = 2 * mp.pi * r * h
            area = lateral + 2 * mp.pi * r**2
        elif geometry == "cone":
            r, h = mp.mpf(params["r"]), mp.mpf(params["h"])
            lateral = mp.pi * r * mp.sqrt(r**2 + h**2)
            area = lateral + mp.pi * r**2
        else:
            raise ValueError(f"unknown geometry {geometry!r}")
        value = float(area)
        if geometry in ("cylinder", "cone"):
            if geometry == "cylinder":
                r, h = mp.mpf(params["r"]), mp.mpf(params["h"])
                lateral = float(2 * mp.pi * r * h)
            else:
                r, h = mp.mpf(params["r"]), mp.mpf(params["h"])
                lateral = float(mp.pi * r * mp.sqrt(r**2 + h**2))
            return {"lateral": lateral, "total": value}
        return {"lateral": value, "total": value}


def reference_areas(geometry: str, params: Mapping[str, float]) -> dict[str, float]:
    """Closed-form reference areas (total and lateral) in float64.

    Evaluated from the elementary closed forms; no decimal is transcribed.
    """
    if geometry == "sphere":
        r = float(params["r"])
        area = 4.0 * math.pi * r * r
        return {"total": area, "lateral": area}
    if geometry == "torus":
        R, r = float(params["R"]), float(params["r"])
        area = 4.0 * math.pi**2 * R * r
        return {"total": area, "lateral": area}
    if geometry == "cylinder":
        r, h = float(params["r"]), float(params["h"])
        lateral = 2.0 * math.pi * r * h
        return {"total": lateral + 2.0 * math.pi * r * r, "lateral": lateral}
    if geometry == "cone":
        r, h = float(params["r"]), float(params["h"])
        lateral = math.pi * r * math.sqrt(r * r + h * h)
        return {"total": lateral + math.pi * r * r, "lateral": lateral}
    raise ValueError(f"unknown geometry {geometry!r}")


def reference_routes(geometry: str, params: Mapping[str, float]) -> dict[str, Any]:
    """Recompute the reference areas by four independent routes.

    Returns a mapping with one entry per route and the pairwise spread.  A
    route that needs an optional dependency that is not installed is reported
    as ``available: False`` with the reason -- never as a silently missing
    number.
    """
    closed = reference_areas(geometry, params)
    quadrature = _quadrature_routes(geometry, params)
    symbolic = _symbolic_routes(geometry, params)
    extended = _extended_precision_routes(geometry, params)

    routes: list[dict[str, Any]] = [
        {
            "route": "closed_form",
            "available": True,
            "description": "elementary closed form evaluated in float64",
            "total": closed["total"],
            "lateral": closed["lateral"],
        },
        {
            "route": "independent_quadrature",
            "available": True,
            "description": "tensor-product Gauss-Legendre quadrature of the exact parametric area element",
            "total": quadrature["total"],
            "lateral": quadrature["lateral"],
        },
    ]
    if symbolic is None:
        routes.append(
            {
                "route": "symbolic_exact",
                "available": False,
                "description": "SymPy exact symbolic integration (optional dependency not importable)",
            }
        )
    else:
        routes.append(
            {
                "route": "symbolic_exact",
                "available": True,
                "description": "SymPy exact symbolic integration evaluated at 30 digits",
                "total": symbolic["total"],
                "lateral": symbolic["lateral"],
            }
        )
    if extended is None:
        routes.append(
            {
                "route": "extended_precision_50digit",
                "available": False,
                "description": "mpmath 50-digit evaluation of the closed form (optional dependency not importable)",
            }
        )
    else:
        routes.append(
            {
                "route": "extended_precision_50digit",
                "available": True,
                "description": "mpmath 50-digit evaluation of the closed form",
                "total": extended["total"],
                "lateral": extended["lateral"],
            }
        )

    # The quadrature route has to be converged in its own right, otherwise it
    # agrees with the closed form by accident of the rule rather than by
    # convergence: halve the rule and report how far the answer moves.
    coarse = _quadrature_routes(geometry, params, order=48)
    fine = _quadrature_routes(geometry, params, order=96)
    self_check = {
        key: abs(fine[key] - coarse[key]) / abs(fine[key]) for key in ("total", "lateral")
    }

    available = [route for route in routes if route["available"]]
    spread = 0.0
    for key in ("total", "lateral"):
        values = [float(route[key]) for route in available]
        base = max(abs(v) for v in values)
        for value in values:
            spread = max(spread, abs(value - values[0]) / base)
    return {
        "geometry": geometry,
        "params": {key: float(value) for key, value in params.items()},
        "routes": routes,
        "routes_available": len(available),
        "max_pairwise_rel_diff": spread,
        "within_tolerance": bool(spread <= REFERENCE_ROUTE_TOLERANCE),
        "tolerance": REFERENCE_ROUTE_TOLERANCE,
        "quadrature_order_doubling_rel_change": self_check,
    }


# ---------------------------------------------------------------------------
# meshes and face classification
# ---------------------------------------------------------------------------
def build_mesh(geometry: str, level: LadderLevel, params: Mapping[str, float]) -> TriMesh:
    """Build the mesh of one rung."""
    if geometry == "sphere":
        return _icosphere_mesh(float(params["r"]), int(level.kwargs["subdivisions"]))
    if geometry == "torus":
        return _torus_mesh(
            float(params["R"]),
            float(params["r"]),
            nu=int(level.kwargs["nu"]),
            nv=int(level.kwargs["nv"]),
        )
    if geometry == "cylinder":
        return _cylinder_mesh(
            float(params["r"]),
            float(params["h"]),
            n_radial=int(level.kwargs["n_radial"]),
            n_axial=int(level.kwargs["n_axial"]),
        )
    if geometry == "cone":
        return _cone_mesh(
            float(params["r"]), float(params["h"]), n_radial=int(level.kwargs["n_radial"])
        )
    raise ValueError(f"unknown geometry {geometry!r}")


def lateral_face_mask(geometry: str, mesh: TriMesh, params: Mapping[str, float]) -> np.ndarray:
    """Boolean mask: ``True`` for the faces that lie on the curved lateral surface.

    The classification is geometric, not index-based, so it survives a change
    of mesh generator:

    * cylinder -- a cap face has all three vertices on one end plane, a
      lateral face does not;
    * cone -- a lateral face contains the apex, the unique vertex of maximum
      height;
    * sphere and torus -- every face is lateral.
    """
    faces = mesh.faces
    if geometry in ("sphere", "torus"):
        return np.ones(len(faces), dtype=bool)
    if geometry == "cylinder":
        z = mesh.points[:, 2]
        spread = z[faces].max(axis=1) - z[faces].min(axis=1)
        return spread > 1.0e-12 * max(1.0, abs(float(params["h"])))
    if geometry == "cone":
        apex = int(np.argmax(mesh.points[:, 2]))
        return np.isin(faces, apex).any(axis=1)
    raise ValueError(f"unknown geometry {geometry!r}")


def distance_to_surface(
    geometry: str, points: np.ndarray, params: Mapping[str, float]
) -> np.ndarray:
    """Exact Euclidean distance from each point to the analytic surface.

    Used for the discretisation field: the sagitta of a flat facet against
    the true surface.  For the torus the nearest point lies in the half-plane
    through the axis and the point (symmetry), so the distance is the
    distance to the generating circle; for the cone it is the distance to the
    generatrix segment in that half-plane, capped by the base disc.
    """
    points = np.asarray(points, dtype=np.float64)
    if geometry == "sphere":
        r = float(params["r"])
        return np.abs(np.linalg.norm(points, axis=1) - r)
    if geometry == "torus":
        R, r = float(params["R"]), float(params["r"])
        rho = np.hypot(points[:, 0], points[:, 1])
        z = points[:, 2]
        return np.abs(np.hypot(rho - R, z) - r)
    if geometry == "cylinder":
        r, h = float(params["r"]), float(params["h"])
        rho = np.hypot(points[:, 0], points[:, 1])
        z = points[:, 2]
        return np.minimum(r - rho, h / 2.0 - np.abs(z))
    if geometry == "cone":
        r, h = float(params["r"]), float(params["h"])
        rho = np.hypot(points[:, 0], points[:, 1])
        z = points[:, 2]
        # generatrix from the apex (0, h/2) to the rim (r, -h/2)
        d = np.array([r, -h])
        w = np.stack([rho, z - h / 2.0], axis=1)
        t = np.clip((w @ d) / float(d @ d), 0.0, 1.0)
        closest = t[:, None] * d[None, :]
        lateral = np.linalg.norm(w - closest, axis=1)
        base = z + h / 2.0
        return np.minimum(lateral, base)
    raise ValueError(f"unknown geometry {geometry!r}")


# ---------------------------------------------------------------------------
# the ladder
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class SurfaceLadderRow:
    """One row of the unified table: one solid at one refinement level."""

    geometry: str
    level: int
    label: str
    refinement: int
    h_model: float
    mean_edge_length: float
    faces: int
    vertices: int
    area_total: float
    area_total_reference: float
    area_total_rel_error: float
    area_lateral: float
    area_lateral_reference: float
    area_lateral_rel_error: float
    area_total_numpy_route: float
    summation_route_rel_diff: float
    observed_order_prev: float
    observed_order_next: float
    in_order_fit: bool
    note: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "geometry": self.geometry,
            "level": self.level,
            "label": self.label,
            "refinement_parameter": self.refinement,
            "h_model_m": self.h_model,
            "mean_edge_length_m": self.mean_edge_length,
            "faces": self.faces,
            "vertices": self.vertices,
            "area_total_m2": self.area_total,
            "area_total_reference_m2": self.area_total_reference,
            "area_total_rel_error": self.area_total_rel_error,
            "area_lateral_m2": self.area_lateral,
            "area_lateral_reference_m2": self.area_lateral_reference,
            "area_lateral_rel_error": self.area_lateral_rel_error,
            "area_total_second_route_m2": self.area_total_numpy_route,
            "summation_route_rel_diff": self.summation_route_rel_diff,
            "observed_order_vs_previous": self.observed_order_prev,
            "observed_order_vs_next": self.observed_order_next,
            "in_order_fit": self.in_order_fit,
            "note": self.note,
        }


@dataclass(frozen=True)
class GeometrySummary:
    """Per-solid roll-up of the ladder."""

    geometry: str
    levels: int
    smooth: bool
    observed_order: float
    observed_order_global_h: float
    global_h_degenerate: bool
    finest_area_total_rel_error: float
    finest_area_lateral_rel_error: float
    monotonic: bool
    reference_spread: float
    notes: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        return {
            "geometry": self.geometry,
            "levels": self.levels,
            "smooth": self.smooth,
            "observed_order": self.observed_order,
            "observed_order_global_mean_h": self.observed_order_global_h,
            "global_mean_h_degenerate": self.global_h_degenerate,
            "finest_area_total_rel_error": self.finest_area_total_rel_error,
            "finest_area_lateral_rel_error": self.finest_area_lateral_rel_error,
            "monotonic": self.monotonic,
            "reference_route_spread": self.reference_spread,
            "notes": list(self.notes),
        }


@dataclass(frozen=True)
class SurfaceLadder:
    """The unified table plus its per-solid summaries."""

    rows: tuple[SurfaceLadderRow, ...]
    summaries: tuple[GeometrySummary, ...]
    specs: tuple[LadderSpec, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "geometries": [spec.geometry for spec in self.specs],
            "rows": [row.to_dict() for row in self.rows],
            "summaries": [summary.to_dict() for summary in self.summaries],
        }

    def rows_for(self, geometry: str) -> tuple[SurfaceLadderRow, ...]:
        return tuple(row for row in self.rows if row.geometry == geometry)


def _pair_order(err_a: float, err_b: float, h_a: float, h_b: float) -> float:
    """Order between two rungs: ``log(e_b/e_a) / log(h_b/h_a)``."""
    if not (math.isfinite(err_a) and math.isfinite(err_b)):
        return float("nan")
    if err_a == 0.0 or err_b == 0.0 or h_a == h_b:
        return float("nan")
    return math.log(abs(err_b) / abs(err_a)) / math.log(abs(h_b) / abs(h_a))


def observed_order(hs: Sequence[float], errors: Sequence[float]) -> float:
    """Least-squares slope of ``log|error|`` against ``log h``.

    The slope is returned with the sign convention "error falls as ``h``
    falls", i.e. a second-order method gives ``+2``.
    """
    hs = [float(h) for h in hs]
    errors = [float(e) for e in errors]
    pairs = [(h, e) for h, e in zip(hs, errors) if math.isfinite(h) and math.isfinite(e) and e != 0.0 and h > 0.0]
    if len(pairs) < 2:
        return float("nan")
    h = np.log(np.array([p[0] for p in pairs]))
    e = np.log(np.abs(np.array([p[1] for p in pairs])))
    denominator = float(((h - h.mean()) ** 2).sum())
    if denominator == 0.0:
        return float("nan")
    return float(((h - h.mean()) * (e - e.mean())).sum() / denominator)


def surface_ladder(
    geometries: Sequence[str] = SURFACE_GEOMETRIES,
) -> SurfaceLadder:
    """Build the unified surface-area ladder.

    Parameters
    ----------
    geometries:
        Any subset of :data:`SURFACE_GEOMETRIES`, in the order wanted.

    Returns
    -------
    SurfaceLadder
        The rows (one per solid and level) and the per-solid summaries.
    """
    specs = {spec.geometry: spec for spec in ladder_specs()}
    rows: list[SurfaceLadderRow] = []
    summaries: list[GeometrySummary] = []

    for geometry in geometries:
        if geometry not in specs:
            raise ValueError(f"unknown geometry {geometry!r}")
        spec = specs[geometry]
        reference = reference_areas(geometry, spec.params)
        routes = reference_routes(geometry, spec.params)

        geometry_rows: list[SurfaceLadderRow] = []
        for level in spec.levels:
            mesh = build_mesh(geometry, level, spec.params)
            area_total = float(_geometry_surface_area(as_geometry_mesh(mesh)))
            area_total_numpy = float(triangle_area(mesh))
            mask = lateral_face_mask(geometry, mesh, spec.params)
            area_lateral = float(_geometry_surface_area(as_geometry_mesh(_subset_mesh(mesh, mask))))
            h_mean = float(mean_edge_length(mesh))
            h_model = h_mean if math.isnan(level.h_model) else float(level.h_model)
            err_total = (area_total - reference["total"]) / reference["total"]
            err_lateral = (area_lateral - reference["lateral"]) / reference["lateral"]
            route_diff = (
                abs(area_total - area_total_numpy) / abs(area_total) if area_total else float("nan")
            )
            geometry_rows.append(
                SurfaceLadderRow(
                    geometry=geometry,
                    level=level.index,
                    label=level.label,
                    refinement=level.refinement,
                    h_model=h_model,
                    mean_edge_length=h_mean,
                    faces=int(len(mesh.faces)),
                    vertices=int(len(mesh.points)),
                    area_total=area_total,
                    area_total_reference=reference["total"],
                    area_total_rel_error=err_total,
                    area_lateral=area_lateral,
                    area_lateral_reference=reference["lateral"],
                    area_lateral_rel_error=err_lateral,
                    area_total_numpy_route=area_total_numpy,
                    summation_route_rel_diff=route_diff,
                    observed_order_prev=float("nan"),
                    observed_order_next=float("nan"),
                    in_order_fit=bool(level.asymptotic),
                    note=level.note,
                )
            )

        # pairwise orders, then the fit over the asymptotic window
        orders_prev: list[float] = []
        orders_next: list[float] = []
        for index in range(len(geometry_rows)):
            row = geometry_rows[index]
            if index > 0:
                previous = geometry_rows[index - 1]
                orders_prev.append(
                    _pair_order(
                        previous.area_total_rel_error,
                        row.area_total_rel_error,
                        previous.h_model,
                        row.h_model,
                    )
                )
            else:
                orders_prev.append(float("nan"))
            if index < len(geometry_rows) - 1:
                following = geometry_rows[index + 1]
                orders_next.append(
                    _pair_order(
                        row.area_total_rel_error,
                        following.area_total_rel_error,
                        row.h_model,
                        following.h_model,
                    )
                )
            else:
                orders_next.append(float("nan"))
        geometry_rows = [
            SurfaceLadderRow(
                **{
                    **row.__dict__,
                    "observed_order_prev": orders_prev[index],
                    "observed_order_next": orders_next[index],
                }
            )
            for index, row in enumerate(geometry_rows)
        ]

        fit_rows = [row for row in geometry_rows if row.in_order_fit]
        order_fit = observed_order(
            [row.h_model for row in fit_rows], [row.area_total_rel_error for row in fit_rows]
        )
        order_global = observed_order(
            [row.mean_edge_length for row in geometry_rows],
            [row.area_total_rel_error for row in geometry_rows],
        )
        # A global mean edge length is a fair h only if it actually refines.
        # Two independent symptoms are checked: the global h barely moves
        # while the mesh refines, and the order read off the global h is not
        # the order read off the model h.
        hs = [row.mean_edge_length for row in geometry_rows]
        hms = [row.h_model for row in geometry_rows]
        global_ratio = hs[-1] / hs[0] if len(hs) >= 2 and hs[0] > 0 else float("nan")
        model_ratio = hms[-1] / hms[0] if len(hms) >= 2 and hms[0] > 0 else float("nan")
        order_gap = (
            abs(order_global - order_fit)
            if math.isfinite(order_global) and math.isfinite(order_fit)
            else float("nan")
        )
        degenerate = bool(
            (math.isfinite(order_gap) and order_gap > 0.5)
            or (
                math.isfinite(model_ratio)
                and math.isfinite(global_ratio)
                and model_ratio <= 0.25
                and global_ratio > 0.5
            )
        )
        errors = [abs(row.area_total_rel_error) for row in geometry_rows]
        monotonic = bool(all(errors[i + 1] < errors[i] for i in range(len(errors) - 1)))

        notes = [spec.note]
        if degenerate:
            notes.append(
                "global mean edge length is degenerate for this solid: it moved by a "
                f"factor {global_ratio:.4f} while the model h moved by {model_ratio:.4f}, "
                f"so the global-h regression returns {order_global:.4f} instead of the "
                f"order {order_fit:.4f} read off the model h. The order quoted for this "
                "solid is the model-h one; the global-h number is reported so the "
                "degeneracy is visible rather than hidden"
            )
        summaries.append(
            GeometrySummary(
                geometry=geometry,
                levels=len(geometry_rows),
                smooth=spec.smooth,
                observed_order=order_fit,
                observed_order_global_h=order_global,
                global_h_degenerate=degenerate,
                finest_area_total_rel_error=geometry_rows[-1].area_total_rel_error,
                finest_area_lateral_rel_error=geometry_rows[-1].area_lateral_rel_error,
                monotonic=monotonic,
                reference_spread=float(routes["max_pairwise_rel_diff"]),
                notes=tuple(notes),
            )
        )
        rows.extend(geometry_rows)

    return SurfaceLadder(rows=tuple(rows), summaries=tuple(summaries), specs=tuple(specs[g] for g in geometries))


def _subset_mesh(mesh: TriMesh, mask: np.ndarray) -> TriMesh:
    """A copy of ``mesh`` keeping only the faces selected by ``mask``."""
    faces = mesh.faces[mask]
    used = np.unique(faces)
    remap = np.full(len(mesh.points), -1, dtype=np.int64)
    remap[used] = np.arange(len(used), dtype=np.int64)
    return TriMesh(mesh.points[used], remap[faces], mesh.name + "/subset")
