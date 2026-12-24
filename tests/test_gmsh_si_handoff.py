import numpy as np
import pytest

gmsh = pytest.importorskip("gmsh")
pytest.importorskip("OCP")

from OCP.BRepPrimAPI import BRepPrimAPI_MakeSphere  # noqa: E402

from tensorcad.adapters.gmsh_physical import mesh_exterior_step  # noqa: E402
from tensorcad.adapters.ocp import write_brep_step  # noqa: E402
from tensorcad.adapters.ocp_fluid_domain import exterior_box  # noqa: E402


def test_si_handoff(tmp_path):
    source, target = tmp_path / "fluid.step", tmp_path / "fluid.msh"
    write_brep_step(exterior_box(BRepPrimAPI_MakeSphere(1.).Shape(),
                                (-2.,)*3, (2.,)*3), source)
    mesh_exterior_step(source, target, (-2000.,)*3, (2000.,)*3,
                       max_size=400., tolerance=.01, msh_version="2.2",
                       output_length_scale=.001)
    gmsh.initialize()
    try:
        gmsh.open(str(target))
        tags, coords, _ = gmsh.model.mesh.getNodes()
        xyz = np.asarray(coords).reshape(-1, 3)
        np.testing.assert_allclose(xyz.min(axis=0), [-2.]*3, atol=1e-8)
        np.testing.assert_allclose(xyz.max(axis=0), [2.]*3, atol=1e-8)
        index = {int(tag): i for i, tag in enumerate(tags)}
        types, _, nodes = gmsh.model.mesh.getElements(3)
        assert list(types) == [4]
        tet = xyz[np.array([index[int(t)] for t in nodes[0]]).reshape(-1, 4)]
        volumes = np.linalg.det(tet[:, 1:] - tet[:, :1])/6
        assert np.all(volumes > 0)
        assert volumes.sum() == pytest.approx(64-4*np.pi/3, rel=.01)
        assert {gmsh.model.getPhysicalName(d, t) for d, t in gmsh.model.getPhysicalGroups()} == {
            "inlet", "outlet", "far-field", "wall", "fluid"}
    finally:
        gmsh.finalize()
