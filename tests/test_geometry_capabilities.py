"""Capability checks must never silently substitute another operation."""
import pytest

from tensorcad.geometry_capabilities import Backend, Capability, Gradient, Operation


def test_capability_gate():
    capability = Capability(
        Operation.UNSIGNED_DISTANCE,
        frozenset({"cpu", "cuda"}),
        frozenset({"float32"}),
        frozenset(),
        "triangulated surface; no gradients declared",
    )
    backend = Backend("candidate", (capability,))
    assert backend.require(Operation.UNSIGNED_DISTANCE, "cpu", "float32") == capability
    for operation, device, dtype, gradient in (
        (Operation.SIGNED_DISTANCE, "cpu", "float32", Gradient.NONE),
        (Operation.UNSIGNED_DISTANCE, "cpu", "float64", Gradient.NONE),
        (Operation.UNSIGNED_DISTANCE, "other", "float32", Gradient.NONE),
        (Operation.UNSIGNED_DISTANCE, "cuda", "float32", Gradient.SHAPE_PARAMETERS),
    ):
        with pytest.raises(NotImplementedError):
            backend.require(operation, device, dtype, gradient)
