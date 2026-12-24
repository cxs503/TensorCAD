"""Optional robust mesh union via upstream manifold3d."""
from __future__ import annotations


def union_meshes(meshes):
    """Union oriented closed triangle meshes; return vertices and triangle indices."""
    import manifold3d as m
    import numpy as np

    solids = []
    for vertices, faces in meshes:
        v = np.asarray(vertices, dtype=np.float32)
        raw = np.asarray(faces)
        if v.ndim != 2 or v.shape[1] != 3 or not np.isfinite(v).all():
            raise ValueError("expected finite Nx3 vertices")
        if raw.ndim != 2 or raw.shape[1] != 3 or raw.dtype.kind not in "iu":
            raise ValueError("expected integer Mx3 triangle indices")
        if not len(v) or not len(raw) or raw.min() < 0 or raw.max() >= len(v):
            raise ValueError("invalid mesh indices")
        solid = m.Manifold(m.Mesh(vert_properties=v, tri_verts=raw.astype(np.uint32)))
        if solid.status() != m.Error.NoError or solid.is_empty():
            raise ValueError(f"invalid manifold input: {solid.status()}")
        solids.append(solid)
    if not solids:
        raise ValueError("at least one mesh required")
    result = solids[0]
    for solid in solids[1:]:
        result = result + solid
    if result.status() != m.Error.NoError or result.is_empty():
        raise ValueError(f"union failed: {result.status()}")
    mesh = result.to_mesh()
    return mesh.vert_properties[:, :3].copy(), mesh.tri_verts.copy()
