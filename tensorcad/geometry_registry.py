"""Discover candidate geometry backends without importing optional runtimes.

Discovery is not execution or verification. Callers must explicitly opt in
to experimental candidates; no backend is certified by this module.
"""
from __future__ import annotations

from dataclasses import dataclass

from .geometry_capabilities import Backend, Capability, Gradient, Operation


@dataclass(frozen=True)
class Candidate:
    backend: Backend
    module: str
    dependency: str
    evidence_status: str = "unverified"


_DEVICES = frozenset({"cpu", "cuda"})
_FLOATS = frozenset({"float32", "float64"})
_GRADIENTS = frozenset({Gradient.QUERY_COORDINATES, Gradient.SHAPE_PARAMETERS})

CANDIDATES = (
    Candidate(
        Backend("torch_sphere", (
            Capability(Operation.SIGNED_DISTANCE, _DEVICES, _FLOATS, _GRADIENTS,
                       "Sphere only; gradient undefined at center"),
            Capability(Operation.SEGMENT_INTERSECTION, _DEVICES, _FLOATS,
                       frozenset({Gradient.SHAPE_PARAMETERS}),
                       "Sphere only; fixed transverse root away from endpoints"),
        )),
        "tensorcad.neural.tensor_sphere_reference", "torch",
    ),
    Candidate(
        Backend("warp_mesh", (
            Capability(Operation.UNSIGNED_DISTANCE, _DEVICES, frozenset({"float32"}),
                       frozenset(), "Triangle surface; bounded search; no gradient claim"),
        )),
        "tensorcad.adapters.warp_queries", "warp",
    ),
    Candidate(
        Backend("diff_nurbs", (
            Capability(Operation.PARAMETRIC_SURFACE, _DEVICES, _FLOATS,
                       frozenset(), "Candidate upstream API; gradients not yet verified"),
            Capability(Operation.SURFACE_NORMAL, _DEVICES, _FLOATS,
                       frozenset(), "Parametric samples only; not spatial closest points"),
        )),
        "tensorcad.adapters.diff_nurbs", "diff_nurbs",
    ),
)


def discover(
    operation: Operation, device: str, dtype: str,
    gradient: Gradient = Gradient.NONE, *, allow_unverified: bool = False,
) -> tuple[Candidate, ...]:
    """Return matching declarations, never silently substitute a backend."""
    return tuple(
        candidate for candidate in CANDIDATES
        if (allow_unverified or candidate.evidence_status == "verified")
        and any(
            cap.operation == operation and cap.supports(device, dtype, gradient)
            for cap in candidate.backend.capabilities
        )
    )
