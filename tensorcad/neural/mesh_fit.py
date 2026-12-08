"""Fit one closed mesh to a canonical learned field, preserving failed evidence.

The reference mesh is an oracle for training labels and held-out validation only.
A reloaded bundle evaluates its weights; it never needs or dispatches to the mesh.
The saved validation is a sampled field gate, not approval for a downstream solver.
"""
from __future__ import annotations

import math
import tempfile
import time
from collections import defaultdict
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import numpy.typing as npt
import torch

from ..geometry import Mesh
from ..mesh_field import MeshSDFField
from ..neural_geometry import (
    COMMITTED,
    ISOTROPIC_ARCHITECTURE_ID,
    STATE_FILE,
    TRAINING_FILE,
    VALIDATION_FILE,
    WEIGHTS_FILE,
    IsotropicNormalization,
    Lineage,
    ObjectStore,
    PayloadRef,
    TransactionRecord,
    build_manifest,
    dumps_canonical,
    sha256_bytes,
)
from ..validation import inspect_geometry
from .field import ConditionalTSDF, FieldConfig, environment, save_weights, set_threads
from .objects import NeuralObjectError, _physical_callables

Array = npt.NDArray[Any]


@dataclass(frozen=True)
class MeshFitTolerances:
    """Sampled field gates, in physical metres; not a mesh or solver certificate."""

    field_mae_m: float = 0.03
    normal_error_p95_m: float = 0.02
    normal_error_max_m: float = 0.05
    normal_coverage: float = 0.99

    def __post_init__(self) -> None:
        for name in ("field_mae_m", "normal_error_p95_m", "normal_error_max_m"):
            _positive(name, getattr(self, name))
        if (
            isinstance(self.normal_coverage, bool)
            or not math.isfinite(self.normal_coverage)
            or not 0.0 < self.normal_coverage <= 1.0
        ):
            raise ValueError("normal_coverage must lie in (0, 1]")


@dataclass(frozen=True)
class MeshFitResult:
    bundle: Path
    model: ConditionalTSDF
    normalization: IsotropicNormalization
    weights_sha256: str
    source_sha256: str
    metrics: dict[str, Any]
    checks: tuple[dict[str, Any], ...]
    passed: bool
    elapsed_seconds: float


def _positive(name: str, value: float) -> float:
    if (
        isinstance(value, bool) or not isinstance(value, (int, float))
        or not math.isfinite(value) or value <= 0
    ):
        raise ValueError(f"{name} must be finite and positive")
    return float(value)


def _count(name: str, value: int, minimum: int = 1) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return value


def _validated_mesh(mesh: Mesh, coordinate_frame: str | None) -> Mesh:
    if mesh.units != "m":
        raise ValueError("mesh fitting requires explicit SI metres; convert units before fitting")
    frame = mesh.coordinate_frame if coordinate_frame is None else coordinate_frame
    if not isinstance(frame, str) or not frame.strip():
        raise ValueError("coordinate_frame must be a non-empty string")
    if not mesh.vertices or not mesh.faces:
        raise ValueError("mesh must contain vertices and triangles")
    for point in mesh.vertices:
        if len(point) != 3 or any(
            isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v)
            for v in point
        ):
            raise ValueError("mesh vertices require three finite numbers")
    for face in mesh.faces:
        if len(face) != 3 or any(
            isinstance(i, bool) or not isinstance(i, int) or not 0 <= i < len(mesh.vertices)
            for i in face
        ):
            raise ValueError("mesh triangles require integer indices in range")
    # All failed checks, including warning-level pinch vertices, are promoted.
    # Genus is unconstrained: a connected closed torus is also a valid oracle.
    failed = [
        check.name for check in inspect_geometry(mesh)
        if not check.passed and check.name != "euler_characteristic_genus_zero"
    ]
    edges: dict[tuple[int, int], list[tuple[int, int]]] = defaultdict(list)
    neighbours: dict[int, set[int]] = defaultdict(set)
    for a, b, c in mesh.faces:
        for i, j in ((a, b), (b, c), (c, a)):
            edges[min(i, j), max(i, j)].append((i, j))
            neighbours[i].add(j)
            neighbours[j].add(i)
    if any(len(v) != 2 or v[0] != tuple(reversed(v[1])) for v in edges.values()):
        failed.append("consistent_edge_winding")
    seen: set[int] = set()
    pending = [next(iter(neighbours))]
    while pending:
        current = pending.pop()
        if current not in seen:
            seen.add(current)
            pending.extend(neighbours[current] - seen)
    if len(seen) != len(mesh.vertices):
        failed.append("single_component_without_unused_vertices")
    if failed:
        raise ValueError("reference mesh failed: " + ", ".join(failed))
    return Mesh(mesh.vertices, mesh.faces, units="m", coordinate_frame=frame)


def _surface_samples(mesh: Mesh, count: int, rng: np.random.Generator) -> tuple[Array, Array]:
    vertices = np.asarray(mesh.vertices, dtype=np.float64)
    triangles = vertices[np.asarray(mesh.faces, dtype=np.int64)]
    cross = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    twice_area = np.linalg.norm(cross, axis=1)
    indices = rng.choice(len(triangles), size=count, p=twice_area / twice_area.sum())
    triangle = triangles[indices]
    root = np.sqrt(rng.random(count))
    split = rng.random(count)
    points = (
        (1.0 - root[:, None]) * triangle[:, 0]
        + (root * (1.0 - split))[:, None] * triangle[:, 1]
        + (root * split)[:, None] * triangle[:, 2]
    )
    normals = cross[indices] / twice_area[indices, None]
    return points, normals


def _samples(
    mesh: Mesh,
    oracle: MeshSDFField,
    count: int,
    rng: np.random.Generator,
    low: Array,
    high: Array,
    truncation_m: float,
) -> tuple[Array, Array, Array]:
    surface_count = count // 3
    near_count = count // 3
    surface, _ = _surface_samples(mesh, surface_count, rng)
    near, _ = _surface_samples(mesh, near_count, rng)
    near += rng.normal(0.0, truncation_m * 0.5, size=near.shape)
    near = np.clip(near, low, high)
    volume = rng.uniform(low, high, size=(count - surface_count - near_count, 3))
    labelled = np.concatenate((near, volume), axis=0)
    distances = np.asarray(oracle.signed_distance(labelled), dtype=np.float64)
    points = np.concatenate((surface, labelled), axis=0)
    labels = np.concatenate((np.zeros(surface_count), np.clip(distances, -truncation_m, truncation_m)))
    weights = np.ones(count, dtype=np.float32)
    weights[:surface_count] = 4.0
    return points, labels, weights


def measure_normal_roots(
    evaluate: Callable[[Array], Array],
    points: Array,
    normals: Array,
    search_distance_m: float,
) -> dict[str, Any]:
    """Sample normal segments, require one oriented crossing, then bisect it.

    Missing, multiple and reversed roots do not disappear from the denominator.
    This is a one-direction sampled drift measure, not a Hausdorff bound.
    """
    _positive("search_distance_m", search_distance_m)
    if (
        points.ndim != 2 or points.shape[1] != 3 or len(points) == 0
        or normals.shape != points.shape
        or not np.isfinite(points).all() or not np.isfinite(normals).all()
        or not np.allclose(np.linalg.norm(normals, axis=1), 1.0, atol=1e-7)
    ):
        raise ValueError("normal root probes need finite (N, 3) points and unit normals")
    offsets = np.linspace(-search_distance_m, search_distance_m, 33)
    probes = points[:, None, :] + normals[:, None, :] * offsets[None, :, None]
    values = np.asarray(evaluate(probes.reshape(-1, 3))).reshape(len(points), len(offsets))
    finite = np.isfinite(values).all(axis=1)
    crossings = (values[:, :-1] < 0.0) != (values[:, 1:] < 0.0)
    counts = crossings.sum(axis=1)
    valid = finite & (counts == 1) & (values[:, 0] < 0.0) & (values[:, -1] > 0.0)
    indices = np.flatnonzero(valid)
    errors: Array = np.empty(0, dtype=np.float64)
    if len(indices):
        first = np.argmax(crossings[indices], axis=1)
        lower, upper = offsets[first].copy(), offsets[first + 1].copy()
        finite_bisection = np.ones(len(indices), dtype=bool)
        for _ in range(18):
            middle = (lower + upper) * 0.5
            query = points[indices] + normals[indices] * middle[:, None]
            signed = np.asarray(evaluate(query))
            finite_bisection &= np.isfinite(signed)
            lower = np.where(signed < 0.0, middle, lower)
            upper = np.where(signed >= 0.0, middle, upper)
        finite[indices[~finite_bisection]] = False
        errors = np.abs((lower[finite_bisection] + upper[finite_bisection]) * 0.5)
        indices = indices[finite_bisection]
    return {
        "normal_samples": len(points),
        "normal_roots_found": int(len(indices)),
        "normal_missing_roots": int(np.count_nonzero(counts == 0)),
        "normal_multiple_roots": int(np.count_nonzero(counts > 1)),
        "normal_nonfinite_segments": int(np.count_nonzero(~finite)),
        "normal_reversed_segments": int(np.count_nonzero(
            finite & (counts == 1) & ~((values[:, 0] < 0.0) & (values[:, -1] > 0.0))
        )),
        "normal_coverage": float(len(indices) / len(points)),
        "normal_error_mean_m": float(np.mean(errors)) if len(errors) else None,
        "normal_error_p95_m": float(np.quantile(errors, 0.95)) if len(errors) else None,
        "normal_error_max_m": float(np.max(errors)) if len(errors) else None,
    }


def _gate(name: str, measured: Any, limit: float, minimum: bool = False) -> dict[str, Any]:
    finite = isinstance(measured, (int, float)) and math.isfinite(measured)
    passed = finite and (measured >= limit if minimum else measured <= limit)
    return {
        "name": name, "measured": measured if finite else None, "limit": limit,
        "comparison": ">=" if minimum else "<=", "passed": bool(passed),
    }


def fit_mesh(
    output: str | Path,
    mesh: Mesh,
    *,
    steps: int = 2500,
    seed: int = 503,
    training_samples: int = 16384,
    validation_samples: int = 2048,
    surface_samples: int = 1024,
    batch: int = 1024,
    truncation_m: float = 0.30,
    search_distance_m: float = 0.15,
    tolerance: MeshFitTolerances | None = None,
    config: FieldConfig | None = None,
    coordinate_frame: str | None = None,
    command: Sequence[str] | None = None,
    log: Callable[[str], None] | None = None,
) -> MeshFitResult:
    """Train and save a fixed-instance candidate, including unsuccessful fits.

    The independent sample gate is recorded as passed/failed and scope is explicit.
    Callers must check result.passed AND their own extracted-mesh/solver gates.
    No existing bundle or nonempty directory is overwritten. The model is CPU-only.
    """
    target = Path(output)
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise NeuralObjectError(f"{target} is nonempty; fit_mesh requires a new candidate directory")
    _count("steps", steps)
    _count("seed", seed, 0)
    _count("training_samples", training_samples, 64)
    _count("validation_samples", validation_samples, 32)
    _count("surface_samples", surface_samples, 16)
    _count("batch", batch)
    _positive("truncation_m", truncation_m)
    _positive("search_distance_m", search_distance_m)
    reference = _validated_mesh(mesh, coordinate_frame)
    config = config or FieldConfig()
    if config.state_dim != 1 or min(config.width, config.layers, config.bands) < 1:
        raise ValueError("mesh fit requires state_dim=1 and positive width/layers/bands")
    gates = tolerance or MeshFitTolerances()
    started = time.perf_counter()
    bounds = reference.bounding_box()
    extent = max(bounds.sizes)
    padding = max(2.0 * truncation_m, 2.0 * search_distance_m, 0.02 * extent)
    low = np.asarray(bounds.minimum) - padding
    high = np.asarray(bounds.maximum) + padding
    center = (low + high) * 0.5
    normalization = IsotropicNormalization(
        (float(center[0]), float(center[1]), float(center[2])),
        float(max(high - low) / 1.6),
    )
    coordinates = {
        "dimension": 3, "frame": reference.coordinate_frame, "units": "m",
        "bounds": {"min": low.tolist(), "max": high.tolist()},
        "normalization": normalization.to_dict(),
    }
    source = {
        "vertices": reference.vertices, "faces": reference.faces,
        "units": reference.units, "coordinate_frame": reference.coordinate_frame,
    }
    source_sha = sha256_bytes(dumps_canonical(source).encode("utf-8"))
    oracle = MeshSDFField(reference, closed=True, band=truncation_m)
    # Independent random streams; labels are computed once, not inside SGD.
    streams = np.random.SeedSequence(seed).spawn(3)
    rng_train, rng_holdout, rng_surface = (np.random.default_rng(s) for s in streams)
    train, labels, weights = _samples(
        reference, oracle, training_samples, rng_train, low, high, truncation_m
    )
    holdout, expected, _ = _samples(
        reference, oracle, validation_samples, rng_holdout, low, high, truncation_m
    )
    if log:
        log(f"labelled {training_samples} training and {validation_samples} independent holdout points")
    torch.manual_seed(seed)
    set_threads()
    model = ConditionalTSDF(config)
    optimizer = torch.optim.Adam(model.parameters(), lr=1e-3)
    # Lists avoid dependence on the NumPy ABI of the installed torch wheel.
    x = torch.tensor(((train - center) / normalization.scale_m).tolist(), dtype=torch.float32)
    y = torch.tensor((labels / normalization.scale_m).tolist(), dtype=torch.float32)
    w = torch.tensor(weights.tolist(), dtype=torch.float32)
    state = torch.zeros(batch, dtype=torch.float32)
    final_loss = float("nan")
    model.train()
    for step in range(steps):
        indices = torch.randint(training_samples, (batch,))
        prediction = model(x[indices], state)
        loss = torch.mean(w[indices] * (prediction - y[indices]) ** 2)
        optimizer.zero_grad(set_to_none=True)
        loss.backward()
        optimizer.step()
        final_loss = float(loss.detach())
        if step == 3 * steps // 4:
            for group in optimizer.param_groups:
                group["lr"] = 1e-4
        if log and (step % 100 == 0 or step == steps - 1):
            log(f"step {step + 1}/{steps}: normalized weighted MSE {final_loss:.8g}")
        if not math.isfinite(final_loss):
            break
    model.eval()
    evaluate, _gradient = _physical_callables(model, 0.0, coordinates, ISOTROPIC_ARCHITECTURE_ID)
    actual = np.asarray(evaluate(holdout), dtype=np.float64)
    # Output is intentionally not clamped. TSDF is the label target, not a promise.
    field_error = np.abs(actual - expected)
    surface, normals = _surface_samples(reference, surface_samples, rng_surface)
    roots = measure_normal_roots(evaluate, surface, normals, search_distance_m)
    metrics: dict[str, Any] = {
        "field_mae_m": float(np.mean(field_error)) if np.isfinite(field_error).all() else None,
        "holdout_samples": validation_samples,
        "final_weighted_mse_normalized": final_loss if math.isfinite(final_loss) else None,
        **roots,
    }
    checks = tuple(
        _gate(name, metrics[name], limit, minimum=name == "normal_coverage")
        for name, limit in asdict(gates).items()
    )
    passed = all(check["passed"] for check in checks)
    with tempfile.TemporaryDirectory(prefix="tensorcad-mesh-fit-") as temporary:
        weights_path = Path(temporary) / WEIGHTS_FILE
        digest, _ = save_weights(model, weights_path)
        payload = weights_path.read_bytes()
    elapsed = time.perf_counter() - started
    now = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    training = {
        "schema_version": "mesh_fit.v1", "method": "supervised_mesh_tsdf",
        "optimizer": "Adam", "learning_rate_initial": 1e-3, "learning_rate_final": 1e-4,
        "steps_requested": steps, "steps_completed": step + 1, "seed": seed, "batch": batch,
        "training_samples": training_samples, "validation_samples": validation_samples,
        "surface_samples": surface_samples, "truncation_m": truncation_m,
        "normal_search_distance_m": search_distance_m, "source_sha256": source_sha,
        "elapsed_seconds": elapsed, "final_weighted_mse_normalized": metrics["final_weighted_mse_normalized"],
        "sampling": "independent SeedSequence streams; 1/3 surface, 1/3 near, 1/3 volume",
        "source_role": "training and independent-sample validation oracle; never a runtime fallback",
        "surface_loss_weight": 4.0,
        "environment": {**environment(), "device": "cpu"},
    }
    validation = {
        "schema_version": "mesh_fit.v1", "revision": 1, "weights_sha256": digest,
        "status": "passed" if passed else "failed",
        "scope": "sampled_field_fit_only", "solver_ready": False,
        "metrics": metrics, "checks": list(checks), "tolerances": asdict(gates),
        "failed_checks": [check["name"] for check in checks if not check["passed"]],
        "limitations": [
            "No global signed-distance, surface coverage, or self-intersection guarantee.",
            "Fourier field is valid only in declared bounds; querying outside can repeat geometry.",
            "Normal-ray errors are sampled in one direction; validate extracted mesh in both directions.",
            "Full topology, volume, numerical convergence and downstream physics gates remain required.",
            "Fixed instance only; no learned ship-family generation or exposed conditioned edits.",
        ],
    }
    state_document = {"schema_version": "0.2.0", "field_state": {"value": 0.0}, "controls": {}}
    manifest = build_manifest(
        object_id=f"urn:tensorcad:mesh-fit:{source_sha}", revision=1,
        weights=PayloadRef(WEIGHTS_FILE, digest, len(payload)), architecture_config=config.to_dict(),
        architecture_id=ISOTROPIC_ARCHITECTURE_ID,
        field_spec={
            "quantity": "truncated_signed_distance", "inside_sign": "negative",
            "surface_isovalue": 0.0, "length_unit": "m", "truncation_distance": truncation_m,
            "distance_calibration": "learned TSDF target; output and distance error are not globally bounded",
        },
        coordinates=coordinates, state=state_document, training=training, validation=validation,
        lineage=Lineage(parent_revision=None, root_revision=1, operation="fit_mesh_candidate"),
        provenance={
            "producer": "TensorCAD", "created_utc": now, "source_sha256": source_sha,
            "command": list(command or []), "purpose": "fixed-instance neural geometry experiment",
        },
    )
    ObjectStore(target).publish(
        files={
            WEIGHTS_FILE: payload, STATE_FILE: dumps_canonical(state_document),
            TRAINING_FILE: dumps_canonical(training), VALIDATION_FILE: dumps_canonical(validation),
        },
        manifest=manifest, expected_parent=None,
        record=TransactionRecord(
            revision=1, parent_revision=None, status=COMMITTED, operation="fit_mesh_candidate",
            weights_sha256=digest, metrics={"field_gate_passed": passed, **metrics},
            recorded_utc=now, elapsed_seconds=elapsed, command=list(command or []),
        ),
    )
    return MeshFitResult(
        target, model, normalization, digest, source_sha, metrics, checks, passed, elapsed
    )


__all__ = ["MeshFitResult", "MeshFitTolerances", "fit_mesh", "measure_normal_roots"]
