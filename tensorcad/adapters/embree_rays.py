"""Optional Embree ray queries through trimesh's explicit Embree backend."""
from __future__ import annotations

from typing import Any


def first_hits(vertices: Any, faces: Any, origins: Any, directions: Any) -> tuple[Any, Any, Any]:
    """Return hit locations, ray indices, triangle indices; misses are omitted."""
    import numpy as np
    import trimesh
    from trimesh.ray.ray_pyembree import RayMeshIntersector

    v, o, d = (np.asarray(a, dtype=np.float64) for a in (vertices, origins, directions))
    f = np.asarray(faces)
    for a in (v, o, d):
        if a.ndim != 2 or a.shape[1] != 3 or not np.isfinite(a).all():
            raise ValueError("finite Nx3 coordinates required")
    if o.shape != d.shape or (np.linalg.norm(d, axis=1) == 0).any():
        raise ValueError("matching nonzero ray directions required")
    if f.ndim != 2 or f.shape[1] != 3 or f.dtype.kind not in "iu" or not len(f):
        raise ValueError("integer triangle faces required")
    if f.min() < 0 or f.max() >= len(v):
        raise ValueError("invalid face indices")
    mesh = trimesh.Trimesh(vertices=v, faces=f, process=False)
    engine = RayMeshIntersector(mesh)
    return engine.intersects_location(o, d, multiple_hits=False)
