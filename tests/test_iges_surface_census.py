"""The surface census: what entity types a hull's geometry actually arrives in.

IGES 5.3 has **one** surface entity family -- 128, the rational B-spline surface --
and type 126 is the rational B-spline *curve*.  The hull archives carry both, and the
curves are trim boundaries, not geometry that was dropped:

| hull   | type 128 (basis surfaces, decoded) | type 126 (trim curves, decoded) |
|--------|-----------------------------------|---------------------------------|
| KCS    | 55                                | 0                               |
| JBC    | 45                                | 172                             |
| KVLCC2 | 19                                | 304                             |
| ONRT   | 132                               | 820                             |

These tests hold the reader to that identity and hold the fleet producer to
attributing a refusal to what the bytes show (how many basis surfaces a trimmed
patch binds), not to a hypothesis about a missing entity type.  Synthetic files
only, so the suite runs offline.
"""

from __future__ import annotations

import pytest

from tensorcad.fleet_baseline import ShipSpec, build_ship
from tensorcad.iges import BSplineCurve, read_iges


def _iges(entities: list[tuple[int, str]]) -> str:
    """A minimal but format-faithful IGES file carrying ``entities``.

    ``entities`` is ``[(entity_type, parameter_payload), ...]``.  Directory and
    parameter sections are emitted in the 80-column fixed layout the reader
    parses: directory pointers in columns 1-8, parameter-line counts in columns
    25-32 of the second directory record, parameter sequence numbers in columns
    74-80.
    """

    def _rec(text: str, letter: str, seq: int) -> str:
        return text[:72].ljust(72) + letter + f"{seq:7d}"

    directory = []
    parameters = []
    para_seq = 1
    for index, (entity_type, payload) in enumerate(entities):
        chunks = [payload[i:i + 64] for i in range(0, len(payload), 64)] or [""]
        pointer = para_seq
        for chunk in chunks:
            parameters.append(_rec(chunk, "P", para_seq))
            para_seq += 1
        de_seq = 2 * index + 1
        first = (f"{entity_type:8d}{pointer:8d}{0:8d}{0:8d}{0:8d}"
                 f"{0:8d}{0:8d}{0:8d}{'00000000':>8s}")
        second = (f"{entity_type:8d}{0:8d}{0:8d}{len(chunks):8d}{0:8d}"
                  f"{0:8d}{0:8d}{0:8d}{'00000000':>8s}")
        directory.append(_rec(first, "D", de_seq))
        directory.append(_rec(second, "D", de_seq + 1))

    start = _rec("S      1", "S", 1)
    global_section = _rec(
        "1H,,1H;,4HTEST,4HT.igs,8Htensorca,8Htensorca,32,38,6,38,15,"
        "4HTEST,1.0,2,2HMM,1000,1.0,13H20261114.1200,1.0E-07,",
        "G",
        1,
    )
    return "\n".join([start, global_section, *directory, *parameters,
                      _rec("S      1", "T", 1)]) + "\n"


def _write(tmp_path, entities, name="synthetic.igs"):
    path = tmp_path / name
    path.write_text(_iges(entities))
    return path


#: One 128 (rational B-spline surface) and one 126 (B-spline surface) entity.
_P128 = ("128,1,1,1,1,0,0,0,0,0,"                              # type, upper u/v, degree u/v, props
         "0,0,1,1,0,0,1,1,"                                      # knots u, knots v
         "0,0,0,1, 1,0,0,1, 0,1,0,1, 1,1,0,1;")                  # 4 points x (x,y,z,w)
_P126 = "126,1,1,0,0,1,0,0.0,0.0,2.0,1.0,1.0,0.0,0.0,0.0,2.0,0.0,0.0,1.0,2.0;"


def test_census_names_126_as_a_curve_and_counts_it_as_decoded(tmp_path):
    path = _write(tmp_path, [(128, _P128), (126, _P126)])
    model = read_iges(str(path))
    census = model.surface_census()
    assert census["surfaces_type128"] == 1
    assert census["curves_type126"] == 1, "126 is the rational B-spline curve"
    assert "unreadable_type126" not in census, "the old key claimed a gap that does not exist"
    assert census["by_type"][126] == 1 and census["by_type"][128] == 1
    assert len(model.surfaces()) == census["surfaces_type128"]
    # And the 126 record is *decoded*, not dropped: it comes back as a curve.
    curve = BSplineCurve.from_parameters(model.parameters(model.of_type(126)[0].sequence))
    assert curve.degree >= 1 and len(curve.control) >= 2


def test_census_counts_every_type_in_the_file(tmp_path):
    path = _write(tmp_path, [(126, _P126), (126, _P126), (126, _P126)])
    census = read_iges(str(path)).surface_census()
    assert census["surfaces_type128"] == 0
    assert census["curves_type126"] == 3
    assert census["basis_surfaces_trimmed"] == 0
    assert census["by_type"] == {126: 3}


def test_census_reports_trimmed_versus_untrimmed_basis_surfaces(tmp_path):
    """The number a volume integrator needs: how many patches carry a trim loop."""
    wrapper = "144,1,1,0,3,0,0;"        # surface DE 3, outer boundary DE 5
    path = _write(tmp_path, [(128, _P128), (128, _P128), (144, wrapper)])
    census = read_iges(str(path)).surface_census()
    assert census["surfaces_type128"] == 2
    assert census["trimmed_patches_type143_144"] == 1
    assert census["basis_surfaces_trimmed"] == 1
    assert census["basis_surfaces_untrimmed"] == 1


def _spec(path) -> ShipSpec:
    return ShipSpec(
        name="SYNTH",
        draft=5.0,
        length_pp=100.0,
        beam=20.0,
        published_volume_m3=None,
        geometry_scale=1.0,
        iges_path=str(path),
    )


def test_refusal_names_the_curve_entities_without_blaming_the_hull(tmp_path):
    """A 126-only file must fail saying what 126 is: curves, not a surface gap."""
    path = _write(tmp_path, [(126, _P126)])
    with pytest.raises(ValueError) as excinfo:
        build_ship(_spec(path))
    message = str(excinfo.value)
    assert "type-126" in message
    assert "1 type-126" in message
    assert "curves" in message
    # and it must not read as a hydrostatic/shape verdict
    assert "waterline slices" not in message


def test_refusal_stays_plain_when_no_surfaces_were_dropped(tmp_path):
    """An empty file is a plain absence -- no 126 excuse is invented for it."""
    path = _write(tmp_path, [(102, "102,0,0,0,0,0;")])
    with pytest.raises(ValueError) as excinfo:
        build_ship(_spec(path))
    assert "type-126" not in str(excinfo.value)

def test_fleet_build_checks_digest_of_parsed_bytes_before_grading(tmp_path):
    import hashlib

    path = _write(tmp_path, [(126, _P126)])
    spec = _spec(path)
    spec.iges_sha256 = hashlib.sha256(path.read_bytes()).hexdigest().upper()
    with pytest.raises(ValueError, match="no type-128"):
        build_ship(spec)
    # A line-ending change leaves the parsed entities intact but changes the source bytes.
    path.write_bytes(path.read_bytes().replace(b"\n", b"\r\n"))
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="IGES SHA-256 mismatch") as exc:
        build_ship(spec)
    assert spec.iges_sha256 in str(exc.value) and actual in str(exc.value)


@pytest.mark.parametrize("dx, dz, rings, density", [(.025, .05, 480, 50), (.3, .3, 120, 15)])
def test_fleet_reports_pinned_mm_prism_with_independent_volume(tmp_path, dx, dz, rings, density):
    import hashlib

    # IGES type 128, linear in u and v, unit weights then four xyz triples.
    # This vertical half-breadth panel represents a 4 m by 2 m by 1 m box.
    panel = ("128,1,1,1,1,0,0,0,0,0,0,0,1,1,0,0,1,1,"
             "1,1,1,1,0,1000,0,4000,1000,0,0,1000,1000,4000,1000,1000,0,1,0,1;")
    path = _write(tmp_path, [(128, panel)])
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    spec = ShipSpec(name="prism", draft=1., length_pp=4., beam=2.,
                    published_volume_m3=8., iges_path=str(path), iges_sha256=digest)
    _, report = build_ship(spec, dx=dx, dz=dz, ring_points=rings, samples_per_metre=density)
    assert report["source"]["iges_sha256"] == digest
    assert report["source"]["patches_total"] == report["source"]["patches_used"] == 1
    assert report["source"]["unit_scale_to_metres"] == pytest.approx(.001)
    assert report["checks"]["watertight"]
    assert report["derived"]["volume_m3"] == pytest.approx(4 * 2 * 1, rel=1.e-12)
    assert report["mesh"]["wetted_surface_area_m2"] == pytest.approx(20., rel=1.e-12)
    assert report["mesh"]["waterplane_cap_area_m2"] == pytest.approx(8., rel=1.e-12)
    assert report["mesh"]["closed_surface_area_m2"] == pytest.approx(28., rel=1.e-12)


@pytest.mark.parametrize("count", [5, 7, 17, 119])
@pytest.mark.parametrize("widths, expected", [([1., 1.], 8.), ([1., 0.], 4.), ([0., 1.], 4.)])
def test_transom_corners_survive_waterline_resampling(count, widths, expected):
    from tensorcad.fleet_baseline import closed_ring, ring_area

    ring = closed_ring([0., 4.], widths, 0., count)
    assert len(ring) == count
    assert ring_area(ring) == pytest.approx(expected, abs=1.e-12)


def test_standard_parameter_directory_pointer_does_not_enter_control_coordinates():
    from pathlib import Path

    model = read_iges(str(Path(__file__).resolve().parents[1] / "docs/benchmarks/transom/prism.igs"))
    assert model.unit_flag == 2
    assert model.surfaces()[0].control == ((0., 1000., 0.), (4000., 1000., 0.),
                                           (0., 1000., 1000.), (4000., 1000., 1000.))


def test_parameter_reader_keeps_nonstandard_numeric_overflow(tmp_path):
    # The exponent starts in column 64 and continues into the overflow field.
    head = "102," + " " * 57 + "2.0"
    assert len(head) == 64
    rows = _iges([(102, "102,0,0,0,0;")]).splitlines()
    i = next(i for i,line in enumerate(rows) if line[72] == "P")
    rows[i] = (head+"D+2,0;").ljust(72) + rows[i][72:]
    path = tmp_path / "overflow.igs"
    path.write_text("\n".join(rows)+"\n")
    model = read_iges(str(path))
    assert model.parameters(model.of_type(102)[0].sequence) == [102., 200., 0.]
