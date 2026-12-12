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


def test_catalog_and_bodies(ir):
    assert ir.body_count == 13
    assert ir.catalog.get("MSketch", 0) > 100
    assert ir.catalog.get("Geometry", 0) > 100


def test_sketch_points_recovered(ir):
    cov = ir.coverage()
    assert cov["sketch_points_recovered"] > 50


def test_unit_systems(ir):
    assert "MMKS" in ir.unit_systems


def test_brep_blobs(ir):
    assert len(ir.brep_files) == 2
