import math

import numpy as np
import pytest

pytest.importorskip("gmsh")
pytest.importorskip("OCP")
pytest.importorskip("tensorfvm")

from OCP.BRepPrimAPI import BRepPrimAPI_MakeSphere  # noqa: E402
from tensorfvm.unstructured_mesh3d import tet_mesh_from_msh  # noqa: E402

from tensorcad.adapters.gmsh_physical import mesh_exterior_step  # noqa: E402
from tensorcad.adapters.ocp import write_brep_step  # noqa: E402
from tensorcad.adapters.ocp_fluid_domain import exterior_box  # noqa: E402


def test_native_fvm_handoff(tmp_path):
    source, target = tmp_path / "fluid.step", tmp_path / "fluid.msh"
    shape = exterior_box(BRepPrimAPI_MakeSphere(1.).Shape(), (-2.,)*3, (2.,)*3)
    write_brep_step(shape, source)
    mesh_exterior_step(source, target, (-2000.,)*3, (2000.,)*3,
                       max_size=400., tolerance=.01, msh_version="2.2",
                       output_length_scale=.001)
    mesh = tet_mesh_from_msh(path=target)
    assert np.all(mesh.cell_volumes > 0)
    assert mesh.cell_volumes.sum() == pytest.approx(64-4*math.pi/3, rel=.01)
    assert set(mesh.patch_labels[mesh.neighbor < 0]) == {"inlet", "outlet", "far-field", "wall"}
    assert np.all(mesh.patch_labels[mesh.neighbor >= 0] == "internal")
    audit = mesh.audit()
    assert audit["maximum_relative_closure"] <= 1e-10
    assert audit["minimum_face_projection"] > 0
