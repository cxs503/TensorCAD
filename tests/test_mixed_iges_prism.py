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


def test_selecting_an_independent_face_as_a_bounded_face_fails():
    from tensorcad.fleet_baseline import sample_trimmed_patches

    model = read_iges(str(FIXTURE))
    _, result = sample_trimmed_patches(model, spacing=100., basis_pointers=[3])
    assert [row["surface_de"] for row in result["patches"]] == [3]
    with pytest.raises(ValueError, match="basis DE pointers"):
        sample_trimmed_patches(model, spacing=100., basis_pointers=[1, 3])


def test_depth_on_v_hull_is_independent_of_waterline_beam():
    from tools.baseline_fleet.verify_onrt_bare_shell import dimensions

    points = [(x, side*k/100, k/100) for x in (0, 4) for side in (-1, 1) for k in range(101)]
    result = dimensions(points, 1.0)
    assert result["depth_m"] == 1.0
    assert result["beam_m"] == 2.0
    assert result["depth_at_98_percent_beam_m"] == pytest.approx(.02)


@pytest.mark.parametrize(("waterplane_mm", "depth_m", "accepted"), [(1000., 1., True), (1250., 1.25, False)])
def test_selected_shell_draft_uses_the_full_depth_before_clipping(waterplane_mm, depth_m, accepted):
    spec = ShipSpec(name="prism", draft=1., length_pp=4., beam=2., published_volume_m3=8.,
                    iges_path=str(FIXTURE), waterline_z_file=waterplane_mm, waterline_shell_basis_de=(3,))
    _, report = build_ship(spec, dx=.1, dz=.1, ring_points=120, samples_per_metre=10)
    frame = report["frame_check"]
    assert frame["shell_basis_de"] == [3]
    assert frame["immersed_depth_m"] == pytest.approx(depth_m)
    assert frame["ok"] is accepted


@pytest.mark.parametrize("dx", [.1, .05])
def test_added_free_sheet_has_exact_nodal_volume_on_shared_prism_lattice(dx):
    from tensorcad.fleet_baseline import field_from_points, sample_mixed_sheet, sample_trimmed_patches
    from tools.baseline_fleet.verify_onrt_bare_shell import regional_envelope

    model = read_iges(str(FIXTURE))
    mixed, metadata = sample_mixed_sheet(model, model.surfaces(), 1000*dx)
    bounded, trimmed = sample_trimmed_patches(model, spacing=1000*dx, include_boundaries=True)
    assert trimmed["patches_used"] == metadata["independent_free_surfaces"] == 1

    def fields(points):
        metres = [(x/1000, y/1000, z/1000) for x,y,z in points]
        return tuple(field_from_points(metres, 1., dx=dx, dz=dx, min_x=0., max_x=4.,
                                       fit_bounds=True, fill_longitudinal_gaps=fill) for fill in (True, False))

    budget = regional_envelope(fields(mixed), fields(bounded))
    # The seam at x=2 is already present in the bounded face. With a half
    # weight at x=0, the added ordinates span 2-dx/2 metres in this integral.
    assert budget["field_difference_m3"] == pytest.approx(4.-dx, abs=1.e-10)
    assert sum(budget["quarter_band_m3"][4:]) == pytest.approx(0.,abs=1.e-12)
