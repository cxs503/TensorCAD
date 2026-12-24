"""Explicit geometry backend capabilities; declarations are not verification."""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class Operation(str, Enum):
    UNSIGNED_DISTANCE = "unsigned_distance"
    SIGNED_DISTANCE = "signed_distance"
    IMPLICIT_VALUE = "implicit_value"
    SEGMENT_INTERSECTION = "segment_intersection"
    PARAMETRIC_SURFACE = "parametric_surface"
    SURFACE_NORMAL = "surface_normal"


class Gradient(str, Enum):
    NONE = "none"
    QUERY_COORDINATES = "query_coordinates"
    SHAPE_PARAMETERS = "shape_parameters"


@dataclass(frozen=True)
class Capability:
    operation: Operation
    devices: frozenset[str]
    dtypes: frozenset[str]
    gradients: frozenset[Gradient]
    limitations: str

    def supports(self, device: str, dtype: str, gradient: Gradient = Gradient.NONE) -> bool:
        """Check declared support, not runtime availability or scientific acceptance."""
        return (
            device in self.devices
            and dtype in self.dtypes
            and (gradient == Gradient.NONE or gradient in self.gradients)
        )


@dataclass(frozen=True)
class Backend:
    name: str
    capabilities: tuple[Capability, ...]

    def require(
        self, operation: Operation, device: str, dtype: str, gradient: Gradient = Gradient.NONE
    ) -> Capability:
        """Reject unsupported requests instead of silently switching algorithms."""
        for capability in self.capabilities:
            if capability.operation == operation and capability.supports(device, dtype, gradient):
                return capability
        raise NotImplementedError(
            f"{self.name}: {operation.value}/{device}/{dtype}/{gradient.value} not declared"
        )
