from pathlib import Path

import pytest

from tensorcad.fleet_baseline import ShipSpec, build_ship
from tensorcad.iges import IgesError, read_iges


FIXTURE = Path(__file__).resolve().parents[1] / "docs/benchmarks/mixed-iges-prism/mixed_prism.igs"


def test_mixed_si_volume_and_explicit_trim_boundary():
    spec = ShipSpec(name="prism", draft=1, length_pp=4, beam=2, published_volume_m3=8,
                    iges_path=str(FIXTURE))
    _, result = build_ship(spec, dx=.1, dz=.1, ring_points=120, samples_per_metre=10)
    assert result["source"]["route"] == "mixed_trimmed_and_free_patches"
    assert result["source"]["patches_used"] == 2
    assert result["source"]["unit_scale_to_metres"] == .001
    assert result["derived"]["volume_m3"] == pytest.approx(8, abs=1e-10)
    assert result["checks"]["watertight"] and result["checks"]["edge_manifold"]


def test_model_space_only_boundary_cannot_be_used_as_uv(tmp_path):
    path = tmp_path / "missing_uv.igs"
    path.write_bytes(FIXTURE.read_bytes().replace(b"1,7,1,1,5;", b"1,7,1,0;  "))
    spec = ShipSpec(name="prism", draft=1, length_pp=4, beam=2, published_volume_m3=8,
                    iges_path=str(path))
    with pytest.raises(ValueError, match="unresolved trimmed patch"):
        build_ship(spec)


def test_wrong_bounded_surface_reference_is_refused(tmp_path):
    path = tmp_path / "wrong_pointer.igs"
    path.write_bytes(FIXTURE.read_bytes().replace(b"143,1,3,1,9;", b"143,1,3,1,5;"))
    with pytest.raises(IgesError, match="not type 141"):
        read_iges(str(path)).trimmed_surfaces()
