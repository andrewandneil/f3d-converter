"""Decoder tests against the bundled sample (clean-room RE fixtures)."""
import os
import pytest

from f3dconv.decode import decode_f3d

SAMPLE = os.path.join(os.path.dirname(__file__), "..", "samples", "cob_led_assembly.f3d")


@pytest.fixture(scope="module")
def ir():
    return decode_f3d(SAMPLE)


def test_doc_type(ir):
    assert ir.doc_type == ".f3d"


def test_component_name(ir):
    assert ir.component_name == "COB_Brackets_1515"


def test_feature_census(ir):
    assert ir.feature_census == {
        "sketch": 5, "extrude": 9, "chamfer": 4,
        "mirror": 3, "fillet": 1, "work_plane": 1,
    }


def test_parameters(ir):
    assert len(ir.parameters) == 76
    names = {p.name for p in ir.user_parameters}
    assert names == {
        "clip_width", "led_spacer_length",
        "led_end_caps_length", "led_total_length",
    }


def test_all_parameters_have_expressions(ir):
    assert all(p.expression for p in ir.parameters)


def test_user_parameter_expressions(ir):
    by = {p.name: p.expression for p in ir.user_parameters}
    assert by["clip_width"] == "10 mm"
    assert by["led_total_length"] == "140 mm"
    assert by["led_end_caps_length"] == "10 mm"
    assert by["led_spacer_length"] == \
        "led_total_length - ( clip_width * 2 + led_end_caps_length * 2 )"


def test_feature_extents(ir):
    exprs = {e.expression for e in ir.extents}
    assert "led_spacer_length / 2" in exprs
    assert "led_end_caps_length" in exprs
    assert len(ir.extents) >= 7


def test_catalog_and_bodies(ir):
    assert ir.body_count == 13
    assert ir.catalog.get("MSketch", 0) > 100
    assert ir.catalog.get("Geometry", 0) > 100


def test_sketch_geometry_recovered(ir):
    cov = ir.coverage()
    assert cov["line_segments_decoded"] > 50
    assert cov["sketches_with_geometry"] >= 2


def test_line_segments_decoded(ir):
    segs = [s for sk in ir.sketches for s in sk.segments]
    assert len(segs) >= 50
    # decoded line lengths must match recovered dimension values
    import math
    lengths = {round(math.hypot(s.x1 - s.x0, s.y1 - s.y0), 3) for s in segs}
    # decoded line lengths must match recovered dimension values
    for expected in (7.25, 4.2, 2.625, 1.575, 0.6):
        assert any(abs(l - expected) < 0.01 for l in lengths), expected


def test_sketch_planes_decoded(ir):
    planes = {sk.plane_name for sk in ir.sketches}
    # we must separate at least a couple of distinct planes
    assert len(planes) >= 2
    # and at least one non-axis-aligned (rotated) plane was recovered
    assert any(sk.plane_name == "custom" for sk in ir.sketches)
    # frames are orthonormal
    import math
    for sk in ir.sketches:
        for v in (sk.x_dir, sk.y_dir):
            assert abs(math.sqrt(sum(c * c for c in v)) - 1) < 1e-6


def test_unit_systems(ir):
    assert "MMKS" in ir.unit_systems


def test_brep_blobs(ir):
    assert len(ir.brep_files) == 2
