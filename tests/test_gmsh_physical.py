import pytest

gmsh = pytest.importorskip("gmsh")
pytest.importorskip("OCP")

from OCP.BRepPrimAPI import BRepPrimAPI_MakeSphere  # noqa: E402

from tensorcad.adapters.gmsh_physical import mesh_exterior_step  # noqa: E402
from tensorcad.adapters.ocp import write_brep_step  # noqa: E402
from tensorcad.adapters.ocp_fluid_domain import exterior_box  # noqa: E402


def test_exterior_mesh(tmp_path):
    lower, upper = (-2., -2., -2.), (2., 2., 2.)
    shape = exterior_box(BRepPrimAPI_MakeSphere(1.).Shape(), lower, upper)
    source, target = tmp_path / "fluid.step", tmp_path / "fluid.msh"
    write_brep_step(shape, source)
    ids = mesh_exterior_step(source, target, (-2000.,)*3, (2000.,)*3,
                             max_size=400., tolerance=.01)
    assert ids == {"inlet": 1, "outlet": 2, "farfield": 3, "wall": 4, "fluid": 5}
    gmsh.initialize()
    try:
        gmsh.open(str(target))
        for dim, tag in [(2, i) for i in range(1, 5)] + [(3, 5)]:
            entities = gmsh.model.getEntitiesForPhysicalGroup(dim, tag)
            assert len(entities)
            assert sum(len(block) for entity in entities
                       for block in gmsh.model.mesh.getElements(dim, int(entity))[1]) > 0
    finally:
        gmsh.finalize()
