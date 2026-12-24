"""Optional Gmsh Python backend for an existing exterior fluid STEP solid."""
from __future__ import annotations

import math
from pathlib import Path

from .box_boundary_groups import classify_faces


def mesh_exterior_step(
    source: Path, target: Path, lower: tuple[float, float, float],
    upper: tuple[float, float, float], *, max_size: float, tolerance: float, msh_version: str = "4.1",
    output_length_scale: float = 1.0,
) -> dict[str, int]:
    """Generate tagged first-order tetrahedra; bounds and mesh sizes in imported CAD units.

    output_length_scale multiplies node coordinates only, after meshing."""
    import gmsh

    if not math.isfinite(output_length_scale) or output_length_scale <= 0:
        raise ValueError("positive finite output length scale required")
    if msh_version not in {"2.2", "4.1"}:
        raise ValueError("supported MSH versions are 2.2 and 4.1")

    if output_length_scale != 1.0 and msh_version != "2.2":
        raise ValueError("node-only scaling requires MSH 2.2 to avoid stale entity bounds")
    if not source.is_file() or not math.isfinite(max_size) or max_size <= 0:
        raise ValueError("existing STEP and positive mesh size required")
    if gmsh.isInitialized():
        raise RuntimeError("requires exclusive Gmsh session")
    gmsh.initialize()
    try:
        gmsh.model.add("exterior")
        gmsh.model.occ.importShapes(str(source))
        gmsh.model.occ.synchronize()
        volumes = gmsh.model.getEntities(3)
        if len(volumes) != 1:
            raise ValueError("one fluid volume required")
        boundary = gmsh.model.getBoundary(volumes, oriented=False)
        faces = {tag: gmsh.model.getBoundingBox(dim, tag) for dim, tag in boundary if dim == 2}
        groups = classify_faces(faces, lower, upper, tolerance=tolerance)
        ids = {}
        for i, (name, tags) in enumerate(groups.items(), 1):
            ids[name] = gmsh.model.addPhysicalGroup(2, tags, i)
            gmsh.model.setPhysicalName(2, ids[name], "far-field" if name == "farfield" else name)
        ids["fluid"] = gmsh.model.addPhysicalGroup(3, [volumes[0][1]], 5)
        gmsh.model.setPhysicalName(3, ids["fluid"], "fluid")
        gmsh.option.setNumber("Mesh.MeshSizeMax", max_size)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.option.setNumber("Mesh.MshFileVersion", float(msh_version))
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.model.mesh.generate(3)
        types, elements, _ = gmsh.model.mesh.getElements(3)
        if not len(types) or any(t != 4 for t in types) or not sum(map(len, elements)):
            raise RuntimeError("expected nonempty first-order tetrahedral mesh")
        if output_length_scale != 1.0:
            tags, coordinates, _ = gmsh.model.mesh.getNodes()
            for i, tag in enumerate(tags):
                xyz = [float(x)*output_length_scale for x in coordinates[3*i:3*i+3]]
                gmsh.model.mesh.setNode(int(tag), xyz, [])
        gmsh.write(str(target))
        return ids
    finally:
        gmsh.finalize()
