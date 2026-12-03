"""Closed-form hydrostatic references for the parametric hull.

:mod:`tensorcad.hydrostatics` integrates hydrostatics *of a mesh*, so every number
it reports carries the mesh's discretisation error. Until now the only independent
reference in the tree was the displaced volume (``tensorcad.hull.analytic_volume``);
the coefficients (``Cb``, ``Cp``, ``Cw``), the centres (``LCB``, ``LCF``, ``VCB``)
and the wetted area had no reference at all, only inequalities in the tests
(``block_coefficient < 0.5 < prismatic_coefficient``). A change that shifted ``Cb``
by one percent would have gone unnoticed.

This module supplies the missing reference, from the surface the generator samples::

    b(x, zeta) = (B/2) * sin(pi*x/L)**e * zeta**(1/2),   zeta = (z + T)/T in [0, 1]
    z          = -T + T*zeta                            (keel at z = -T, waterline z = 0)

The breadth taper and the vertical profile are separated, so almost everything
collapses to a closed form -- not a numerical approximation of one:

===================================  ==========================================
quantity                             exact value for the sampled surface
===================================  ==========================================
displaced volume                     ``B*L*T*I*2/3``
waterplane area                      ``B*L*I``
block coefficient ``Cb``             ``2*I/3``
prismatic coefficient ``Cp``         ``I``
midship coefficient ``Cm``           ``2/3``
waterplane coefficient ``Cw``        ``I``
maximum section area                 ``2*B*T/3``, at ``x = L/2``
``LCB``, ``LCF``                     ``L/2`` (the form is fore-aft symmetric)
``VCB``                              ``-0.4*T`` (``0.6*T`` above the keel)
===================================  ==========================================

with ``I = int_0^1 sin(pi*x)**e dx = sqrt(pi)*Gamma((e+1)/2) / (pi*Gamma((e+2)/2))``,
which is :data:`tensorcad.hull.TAPER_INTEGRAL` for ``e = 0.7`` derived from the
gamma function instead of from the volume identity -- a genuinely independent
derivation, cross-checked in ``tests/test_hydrostatics_analytic.py``.

Every ``*`` above is exact arithmetic on the four inputs; only the wetted surface
area needs quadrature, and it needs one that survives two integrable endpoint
singularities: ``b_zeta ~ zeta**(-1/2)`` at the keel (breadth falls to zero with a
square-root profile) and ``b_x ~ xi**(e-1) = xi**(-0.3)`` at the stem and the stern.
:func:`tanh_sinh_quadrature` is double exponential, so those are exactly the cases
it converges exponentially on; :class:`AnalyticHydrostatics` carries its own
self-convergence evidence rather than asking to be believed.

What this is *not*: a hull-form office. The reference describes this one analytic
surface. ``LCB = LCF = L/2`` holds because the form is fore-aft symmetric, so those
two rows verify the mesh integrator and say nothing about a real hull's trim.

Only the Python standard library is required.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import lru_cache
from typing import Any, overload

#: Longitudinal taper exponent used by :mod:`tensorcad.hull`.
BREADTH_EXPONENT = 0.7

#: Vertical profile exponent (``b ~ zeta**0.5``): the keel-side square root.
VERTICAL_EXPONENT = 0.5

#: Upper limit for the tanh-sinh variable ``t``. ``tanh(pi/2*sinh(6.5))`` rounds to
#: 1.0 in float64, so every node beyond it carries a zero weight.
_T_MAX = 6.5


def taper_integral(exponent: float = BREADTH_EXPONENT) -> float:
    """``int_0^1 sin(pi*x)**exponent dx`` in closed form.

    ``int_0^pi sin(t)**e dt = sqrt(pi)*Gamma((e+1)/2)/Gamma((e+2)/2)``, and the
    substitution ``t = pi*x`` contributes the ``1/pi``. Evaluated through
    :func:`math.gamma`, so it is exact to a few ulp and needs no quadrature.
    """
    if not math.isfinite(exponent) or exponent <= -1.0:
        raise ValueError(f"taper exponent must be finite and > -1, got {exponent!r}")
    return (
        math.sqrt(math.pi) / math.pi * math.gamma(0.5 * (exponent + 1.0)) / math.gamma(0.5 * (exponent + 2.0))
    )


def tanh_sinh_quadrature(
    function: Callable[[float], float],
    a: float,
    b: float,
    *,
    levels: int = 6,
    tolerance: float = 0.0,
) -> float:
    """Double-exponential (tanh-sinh) integral of ``function`` over ``[a, b]``.

    ``x = (a+b)/2 + (b-a)/2 * tanh(pi/2 * sinh(t))`` maps ``t in R`` onto ``(a, b)``
    so that the endpoints are approached doubly exponentially; an integrand that
    behaves like ``(x-a)**(-1/2)`` -- the keel edge of a square-root section, the
    stem edge of a pointed bow -- is the case this rule is built for.

    ``levels`` sets the step ``h = 2**-levels``; higher is more accurate and four
    times slower per level (the node count doubles and the range grows). The
    returned value is the ``levels``-th refinement, not an extrapolation: pass the
    one below it to :func:`quadrature_evidence` if you want the error estimate.
    """
    if not (b > a):
        raise ValueError(f"integration interval must be increasing, got [{a!r}, {b!r}]")
    if levels < 1:
        raise ValueError(f"levels must be at least 1, got {levels!r}")
    mid = 0.5 * (a + b)
    half = 0.5 * (b - a)
    h = 2.0 ** (-levels)
    span = math.ceil(_T_MAX / h)
    terms: list[float] = []
    half_pi = 0.5 * math.pi
    for index in range(-span, span + 1):
        t = index * h
        u = half_pi * math.sinh(t)
        # tanh(u) saturates at +-1 for |u| > ~20, and the weight is 1 - tanh(u)**2;
        # computing it that way keeps the tail from overflowing cosh(t)**2.
        s = math.tanh(u)
        weight = half_pi * math.cosh(t) * (1.0 - s * s)
        if weight == 0.0:
            continue
        x = mid + half * s
        if (tolerance and x <= a) or (tolerance and x >= b):
            continue
        terms.append(function(x) * weight)
    return half * h * math.fsum(terms)


def quadrature_evidence(
    function: Callable[[float], float], a: float, b: float, *, levels: int = 6
) -> dict[str, Any]:
    """Run :func:`tanh_sinh_quadrature` twice and report the difference.

    A quadrature result with no error estimate is a claim; the difference between
    two successive refinements is evidence. Double-exponential convergence is
    faster than quadratic, so the last difference over-states the error of the
    returned value -- conveniently, in the safe direction.
    """
    coarse = tanh_sinh_quadrature(function, a, b, levels=max(1, levels - 1))
    fine = tanh_sinh_quadrature(function, a, b, levels=levels)
    scale = abs(fine) if fine else 1.0
    return {
        "value": fine,
        "value_at_previous_level": coarse,
        "levels": levels,
        "absolute_difference": abs(fine - coarse),
        "relative_difference": abs(fine - coarse) / scale,
    }


@dataclass(frozen=True)
class AnalyticHydrostatics:
    """Exact hydrostatics of the analytic surface the sampled hull approximates.

    Field names match :class:`tensorcad.hydrostatics.Hydrostatics` where the two
    report the same quantity, so :meth:`compare` is a one-to-one subtraction.
    """

    length: float
    beam: float
    draft: float
    water_density: float
    breadth_exponent: float
    taper_integral: float
    displacement_volume: float
    displacement_mass: float
    waterplane_area: float
    wetted_surface_area: float
    maximum_section_area: float
    station_of_maximum_section: float
    longitudinal_centre_buoyancy: float
    longitudinal_centre_flotation: float
    vertical_centre_buoyancy: float
    block_coefficient: float
    prismatic_coefficient: float
    midship_coefficient: float
    waterplane_coefficient: float
    quadrature: dict[str, Any]
    aft_breadth_exponent: float | None = None

    def as_dict(self) -> dict[str, Any]:
        """JSON-ready payload; key names follow the mesh hydrostatics ones."""
        return {
            "schema": "tensorcad.hydrostatics.analytic/1",
            "units": "m",
            "inputs": {
                "length_m": self.length,
                "beam_m": self.beam,
                "draft_m": self.draft,
                "water_density_kg_per_m3": self.water_density,
                "breadth_exponent": self.breadth_exponent,
                **({"aft_breadth_exponent": self.aft_breadth_exponent}
                   if self.aft_breadth_exponent not in (None, self.breadth_exponent) else {}),
            },
            "taper_integral": self.taper_integral,
            "displacement_volume_m3": self.displacement_volume,
            "displacement_mass_kg": self.displacement_mass,
            "waterplane_area_m2": self.waterplane_area,
            "wetted_surface_area_m2": self.wetted_surface_area,
            "maximum_section_area_m2": self.maximum_section_area,
            "station_of_maximum_section_m": self.station_of_maximum_section,
            "longitudinal_centre_buoyancy_m": self.longitudinal_centre_buoyancy,
            "longitudinal_centre_flotation_m": self.longitudinal_centre_flotation,
            "vertical_centre_buoyancy_m": self.vertical_centre_buoyancy,
            "block_coefficient": self.block_coefficient,
            "prismatic_coefficient": self.prismatic_coefficient,
            "midship_coefficient": self.midship_coefficient,
            "waterplane_coefficient": self.waterplane_coefficient,
            "wetted_area_quadrature": self.quadrature,
        }

    def compare(self, measured: Any, *, quantities: Sequence[str] | None = None) -> dict[str, Any]:
        """Relative error of a mesh :class:`Hydrostatics` against this reference.

        ``measured`` is anything exposing the mesh field names -- normally a
        ``Hydrostatics`` or ``model.hydrostatics``. Each row reports the measured
        value, the reference and ``measured/reference - 1``, so the sign says
        whether the mesh under- or over-integrates. A row whose reference is zero
        (there is none on this surface) would report ``nan`` rather than divide.
        """
        pairs = {
            "displacement_volume": "displacement_volume",
            "displacement_mass": "displacement_mass",
            "waterplane_area": "waterplane_area",
            "wetted_surface_area": "wetted_surface_area",
            "maximum_section_area": "maximum_section_area",
            "longitudinal_centre_buoyancy": "longitudinal_centre_buoyancy",
            "longitudinal_centre_flotation": "longitudinal_centre_flotation",
            "vertical_centre_buoyancy": "vertical_centre_buoyancy",
            "block_coefficient": "block_coefficient",
            "prismatic_coefficient": "prismatic_coefficient",
        }
        selected = list(quantities) if quantities is not None else list(pairs)
        rows: dict[str, Any] = {}
        for name in selected:
            if name not in pairs:
                raise ValueError(f"unknown hydrostatic quantity {name!r}")
            reference = float(getattr(self, pairs[name]))
            value = float(getattr(measured, pairs[name]))
            relative = float("nan") if reference == 0.0 else value / reference - 1.0
            rows[name] = {
                "measured": value,
                "reference": reference,
                "absolute_error": value - reference,
                "relative_error": relative,
                "relative_error_percent": 100.0 * relative,
            }
        finite = [abs(row["relative_error"]) for row in rows.values() if math.isfinite(row["relative_error"])]
        return {
            "rows": rows,
            "worst_quantity": max(
                (row for row in rows.values() if math.isfinite(row["relative_error"])),
                key=lambda row: abs(row["relative_error"]),
                default={"relative_error": float("nan")},
            ),
            "worst_relative_error": max(finite) if finite else float("nan"),
        }

    def within(self, measured: Any, tolerance: float = 0.03) -> bool:
        """True when every comparable quantity is within ``tolerance`` (relative)."""
        worst: float = self.compare(measured)["worst_relative_error"]
        return worst <= tolerance


def _waterplane_exponent(length: float, beam: float, taper: float | None, breadth_exponent: float | None) -> float:
    if not all(math.isfinite(x) and x > 0.0 for x in (length, beam)):
        raise ValueError("length and beam must be positive and finite")
    if taper is not None and breadth_exponent is not None:
        raise ValueError("supply only one taper exponent")
    if taper is None:
        taper = BREADTH_EXPONENT if breadth_exponent is None else breadth_exponent
    if not math.isfinite(taper) or taper <= -1.0:
        raise ValueError("taper must be finite and greater than -1")
    return taper


@overload
def waterplane_inertia_longitudinal(length: float, beam: float, taper: float, *,
                                    quadrature_levels: int = 8) -> float: ...


@overload
def waterplane_inertia_longitudinal(length: float, beam: float, *, breadth_exponent: float | None = None,
                                    quadrature_levels: int = 8) -> tuple[float, float]: ...


def waterplane_inertia_longitudinal(length: float, beam: float, taper: float | None = None, *,
                                    breadth_exponent: float | None = None,
                                    quadrature_levels: int = 8) -> float | tuple[float, float]:
    """Integrate full breadth times squared distance from midship, in m⁴.

    The explicit taper API returns the moment. The original breadth_exponent
    API returns the moment and absolute change on quadrature refinement.
    """
    exponent = _waterplane_exponent(length, beam, taper, breadth_exponent)
    if quadrature_levels < 2:
        raise ValueError("quadrature_levels must be at least two")

    def section(u: float) -> float:
        return float((u - 0.5)**2 * math.sin(math.pi * u)**exponent)

    scale = beam * length**3
    moment = scale * tanh_sinh_quadrature(section, 0., 1., levels=quadrature_levels)
    if taper is not None:
        return moment
    coarse = scale * tanh_sinh_quadrature(section, 0., 1., levels=quadrature_levels - 1)
    return moment, abs(moment - coarse)


def waterplane_inertia_transverse(length: float, beam: float, taper: float | None = None, *,
                                  breadth_exponent: float | None = None) -> float:
    """Integrate the cube of full waterline breadth divided by twelve, in m⁴."""
    exponent = _waterplane_exponent(length, beam, taper, breadth_exponent)
    return beam**3 * length / 12.0 * taper_integral(3.0 * exponent)


def _resolve_parameters(parameters: Any) -> tuple[float, float, float, float]:
    """Accept ``HullParameters``, a ``(L, B, T)`` triple, or ``None`` for defaults."""
    if parameters is None:
        from .hull import HullParameters

        parameters = HullParameters()
    if hasattr(parameters, "length") and hasattr(parameters, "beam") and hasattr(parameters, "draft"):
        density = float(getattr(parameters, "water_density", 1025.0))
        return (
            float(parameters.length),
            float(parameters.beam),
            float(parameters.draft),
            density,
        )
    if isinstance(parameters, (tuple, list)) and len(parameters) == 3:
        return (float(parameters[0]), float(parameters[1]), float(parameters[2]), 1025.0)
    raise TypeError(
        "analytic_hydrostatics takes HullParameters, an (L, B, T) triple or None, "
        f"got {type(parameters).__name__}"
    )


def _check_positive(name: str, value: float) -> float:
    if not math.isfinite(value) or value <= 0.0:
        raise ValueError(f"{name} must be a finite positive number, got {value!r}")
    return float(value)


@lru_cache(maxsize=64)
def _wetted_area(
    length: float, beam: float, draft: float, exponent: float, levels: int
) -> tuple[float, float]:
    """Wetted surface of the half-body, doubled, plus its self-convergence error.

    Parametrise the flank as ``r(x, zeta) = (x, b(x, zeta), -T + T*zeta)``; the area
    element is ``sqrt(T**2*(1 + b_x**2) + b_zeta**2) dx dzeta``. Substituting
    ``zeta = u**2`` -- which removes the ``zeta**(-1/2)`` keel singularity of
    ``b_zeta`` into a smooth integrand -- leaves

        ``int_0^1 sqrt(4*T**2*u**2*(1 + (gamma*u)**2) + beta**2) du``

    with ``beta = (B/2)*sin(pi*x/L)**e`` and ``gamma = d beta / dx``. The outer
    integral over ``x`` still carries the ``xi**(-0.3)`` stem/stern edge, which is
    what the double-exponential rule is for.
    """
    half_beam = 0.5 * beam
    inner_levels = max(1, levels - 2)

    def flank(x: float) -> float:
        s = math.sin(math.pi * x / length)
        if s <= 0.0:  # only reachable at the endpoints, which tanh-sinh never hits
            return 0.0
        beta = half_beam * s**exponent
        gamma = (
            half_beam * (math.pi * exponent / length) * math.cos(math.pi * x / length) * s ** (exponent - 1.0)
        )
        four_t_squared = 4.0 * draft * draft
        beta_squared = beta * beta

        def inner(u: float) -> float:
            slope = gamma * u
            return math.sqrt(four_t_squared * u * u * (1.0 + slope * slope) + beta_squared)

        return tanh_sinh_quadrature(inner, 0.0, 1.0, levels=inner_levels)

    coarse = 2.0 * tanh_sinh_quadrature(flank, 0.0, length, levels=max(1, levels - 1))
    fine = 2.0 * tanh_sinh_quadrature(flank, 0.0, length, levels=levels)
    return fine, abs(fine - coarse)


def analytic_hydrostatics(
    length: Any = None,
    beam: float | None = None,
    draft: float | None = None,
    water_density: float | None = None,
    *,
    parameters: Any = None,
    fore_exponent: float | None = None,
    aft_exponent: float | None = None,
    breadth_exponent: float | None = None,
    quadrature_levels: int = 6,
) -> AnalyticHydrostatics:
    """Integrate the analytic sine-family hull at the specified physical dimensions.

    Supply three dimensions, a HullParameters instance, a dimension triple or
    no dimensions for the default hull. Each half uses its own taper exponent.
    """
    from .hull import analytic_longitudinal_centre

    if parameters is not None:
        if length is not None or beam is not None or draft is not None:
            raise TypeError("choose dimensions or HullParameters")
        length = parameters
    if beam is None and draft is None:
        params = length
        length, beam, draft, density = _resolve_parameters(params)
    elif length is None or beam is None or draft is None:
        raise TypeError("supply length, beam and draft together")
    else:
        params, density = None, 1025.0
    length = _check_positive("length", length)
    beam = _check_positive("beam", beam)
    draft = _check_positive("draft", draft)
    water_density = _check_positive("water_density", density if water_density is None else water_density)
    if breadth_exponent is not None:
        if fore_exponent is not None or aft_exponent is not None:
            raise ValueError("choose a common exponent or separate fore and aft exponents")
        fore_exponent = aft_exponent = breadth_exponent
    if fore_exponent is None:
        fore_exponent = getattr(params, "fore_exponent", BREADTH_EXPONENT)
    if aft_exponent is None:
        aft_exponent = getattr(params, "aft_exponent", BREADTH_EXPONENT)
    centre = analytic_longitudinal_centre(length, fore_exponent=fore_exponent, aft_exponent=aft_exponent)
    if quadrature_levels < 2:
        raise ValueError("quadrature_levels must be at least two")
    taper = 0.5 * (taper_integral(fore_exponent) + taper_integral(aft_exponent))
    waterplane = beam * length * taper
    volume = waterplane * draft * (2.0 / 3.0)
    fore_wet, fore_delta = _wetted_area(length, beam, draft, fore_exponent, quadrature_levels)
    aft_wet, aft_delta = _wetted_area(length, beam, draft, aft_exponent, quadrature_levels)
    wetted_area = 0.5 * (fore_wet + aft_wet)
    delta = 0.5 * (fore_delta + aft_delta)
    max_section = 2.0 * beam * draft / 3.0
    return AnalyticHydrostatics(
        length=length,
        beam=beam,
        draft=draft,
        water_density=water_density,
        breadth_exponent=fore_exponent,
        taper_integral=taper,
        displacement_volume=volume,
        displacement_mass=volume * water_density,
        waterplane_area=waterplane,
        wetted_surface_area=wetted_area,
        maximum_section_area=max_section,
        station_of_maximum_section=length / 2.0,
        longitudinal_centre_buoyancy=centre,
        longitudinal_centre_flotation=centre,
        vertical_centre_buoyancy=-0.4 * draft,
        block_coefficient=volume / (length * beam * draft),
        prismatic_coefficient=taper,
        midship_coefficient=max_section / (beam * draft),
        waterplane_coefficient=waterplane / (length * beam),
        quadrature={
            "wetted_area_levels": quadrature_levels,
            "wetted_area_absolute_difference": delta,
            "wetted_area_relative_difference": delta / wetted_area,
            "method": "tanh-sinh, nested (zeta = u**2 substitution for the keel edge)",
        },
        aft_breadth_exponent=aft_exponent,
    )


def analytic_hydrostatics_from_params(params: Any) -> AnalyticHydrostatics:
    """Wrapper for :func:`analytic_hydrostatics` that accepts a :class:`HullParameters`-like object."""
    return analytic_hydrostatics(
        length=params.length,
        beam=params.beam,
        draft=params.draft,
        water_density=params.water_density,
        fore_exponent=params.fore_exponent,
        aft_exponent=params.aft_exponent,
    )
