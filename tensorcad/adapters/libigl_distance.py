"""Optional CPU triangle surface queries; no sign or gradient claim."""
from __future__ import annotations

from typing import Any


def closest_surface(points: Any, vertices: Any, faces: Any) -> tuple[Any, Any, Any]:
    """Return unsigned distance, closest face index and closest point."""
    import igl
    import numpy as np

    p = np.asarray(points, dtype=np.float64)
    v = np.asarray(vertices, dtype=np.float64)
    f = np.asarray(faces)
    for a in (p, v):
        if a.ndim != 2 or a.shape[1] != 3 or not np.isfinite(a).all():
            raise ValueError("expected finite Nx3 coordinates")
    if f.ndim != 2 or f.shape[1] != 3 or f.dtype.kind not in "iu" or not len(f):
        raise ValueError("expected nonempty integer triangle indices")
    if f.min() < 0 or f.max() >= len(v):
        raise ValueError("invalid face indices")
    squared, index, closest = igl.point_mesh_squared_distance(p, v, f.astype(np.int64))
    if not np.isfinite(squared).all() or (squared < 0).any():
        raise ValueError("invalid distance returned by libigl")
    return np.sqrt(squared), index, closest
