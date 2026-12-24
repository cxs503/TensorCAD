from tensorcad.geometry_capabilities import Gradient, Operation
from tensorcad.geometry_registry import discover


def test_unverified_requires_explicit_opt_in():
    assert not discover(Operation.UNSIGNED_DISTANCE, "cpu", "float32")
    candidates = discover(Operation.UNSIGNED_DISTANCE, "cpu", "float32", allow_unverified=True)
    assert [candidate.backend.name for candidate in candidates] == ["warp_mesh"]
    assert all(candidate.evidence_status == "unverified" for candidate in candidates)


def test_no_silent_capability_substitution():
    assert not discover(Operation.UNSIGNED_DISTANCE, "cpu", "float64", allow_unverified=True)
    assert not discover(
        Operation.UNSIGNED_DISTANCE, "cuda", "float32",
        Gradient.SHAPE_PARAMETERS, allow_unverified=True,
    )
    assert not discover(
        Operation.PARAMETRIC_SURFACE, "cpu", "float64",
        Gradient.SHAPE_PARAMETERS, allow_unverified=True,
    )
    candidates = discover(Operation.SEGMENT_INTERSECTION, "cpu", "float64", allow_unverified=True)
    assert [candidate.backend.name for candidate in candidates] == ["torch_sphere"]
