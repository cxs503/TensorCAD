"""Optional Warp mesh queries; no implicit device fallback or gradient claim.

The unsigned distance is to the triangulated surface, not the source CAD.
A miss within max_distance is represented by NaN and a false validity flag.
"""
from __future__ import annotations

import warp as wp


@wp.kernel
def _closest(
    mesh: wp.uint64,
    points: wp.array(dtype=wp.vec3),
    max_distance: float,
    distances: wp.array(dtype=wp.float32),
    valid: wp.array(dtype=wp.int32),
) -> None:
    i = wp.tid()
    query = wp.mesh_query_point_no_sign(mesh, points[i], max_distance)
    if query.result:
        closest = wp.mesh_eval_position(mesh, query.face, query.u, query.v)
        distances[i] = wp.length(points[i] - closest)
        valid[i] = 1
    else:
        distances[i] = wp.nan
        valid[i] = 0


def unsigned_distance(
    mesh: wp.Mesh, points: wp.array, max_distance: float
) -> tuple[wp.array, wp.array]:
    """Return distances and integer validity mask on the input device."""
    import math

    if not math.isfinite(max_distance) or max_distance <= 0:
        raise ValueError("max_distance must be finite and positive")
    if points.dtype != wp.vec3 or points.ndim != 1:
        raise ValueError("points must be a one-dimensional Warp vec3 array")
    if mesh.points.device != points.device:
        raise ValueError("mesh and query points must share a device")
    distances = wp.empty(len(points), dtype=wp.float32, device=points.device)
    valid = wp.empty(len(points), dtype=wp.int32, device=points.device)
    if len(points):
        wp.launch(
            _closest,
            dim=len(points),
            inputs=[mesh.id, points, max_distance],
            outputs=[distances, valid],
            device=points.device,
        )
    return distances, valid
