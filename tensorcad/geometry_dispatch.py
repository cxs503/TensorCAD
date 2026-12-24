"""Resolve experimental geometry operations without silent fallback."""
from __future__ import annotations

from collections.abc import Callable
from importlib import import_module
from typing import Any

from .geometry_capabilities import Gradient, Operation
from .geometry_registry import discover

_ENTRYPOINTS = {
    ("torch_sphere", Operation.SIGNED_DISTANCE): "sphere_field",
    ("torch_sphere", Operation.SEGMENT_INTERSECTION): "sphere_segment",
    ("warp_mesh", Operation.UNSIGNED_DISTANCE): "unsigned_distance",
    ("diff_nurbs", Operation.PARAMETRIC_SURFACE): "evaluate_surface",
    ("diff_nurbs", Operation.SURFACE_NORMAL): "evaluate_surface",
}


def resolve(
    backend: str,
    operation: Operation,
    device: str,
    dtype: str,
    gradient: Gradient = Gradient.NONE,
    *,
    allow_unverified: bool = False,
) -> Callable[..., Any]:
    """Resolve a declared callable; caller validates actual inputs and outputs.

    Device and dtype are requested capabilities, not runtime tensor validation.
    Optional dependency import failures propagate. No alternate backend is tried.
    """
    for candidate in discover(operation, device, dtype, gradient, allow_unverified=allow_unverified):
        if candidate.backend.name == backend:
            name = _ENTRYPOINTS[(backend, operation)]
            function: Callable[..., Any] = getattr(import_module(candidate.module), name)
            return function
    raise NotImplementedError(f"No eligible backend: {backend}/{operation.value}/{device}/{dtype}")
