"""Optional Open3D CPU surface reconstruction from oriented samples."""
from __future__ import annotations

from typing import Any


def reconstruct_surface(points: Any, normals: Any, *, depth: int = 8) -> tuple[Any, Any, Any]:
    """Return vertices, triangles and per-vertex density; no watertightness claim."""
    import numpy as np
    import open3d as o3d

    p = np.asarray(points, dtype=np.float64)
    n = np.asarray(normals, dtype=np.float64)
    if p.ndim != 2 or p.shape[1] != 3 or p.shape != n.shape or len(p) < 4:
        raise ValueError("matching oriented Nx3 samples required")
    if not np.isfinite(p).all() or not np.isfinite(n).all():
        raise ValueError("nonfinite samples")
    lengths = np.linalg.norm(n, axis=1)
    if (lengths <= 0).any() or not 4 <= depth <= 10:
        raise ValueError("nonzero normals and depth in [4,10] required")
    cloud = o3d.geometry.PointCloud()
    cloud.points = o3d.utility.Vector3dVector(p)
    cloud.normals = o3d.utility.Vector3dVector(n / lengths[:, None])
    mesh, density = o3d.geometry.TriangleMesh.create_from_point_cloud_poisson(
        cloud, depth=depth, n_threads=1
    )
    v = np.asarray(mesh.vertices).copy()
    f = np.asarray(mesh.triangles).copy()
    d = np.asarray(density).copy()
    if not len(v) or not len(f) or len(d) != len(v) or not np.isfinite(v).all() or not np.isfinite(d).all():
        raise ValueError("invalid reconstruction")
    return v, f, d
