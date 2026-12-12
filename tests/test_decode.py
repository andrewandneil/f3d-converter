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
    assert cov["sketches_with_geometry"] >= 1


def test_line_segments_decoded(ir):
    segs = [s for sk in ir.sketches for s in sk.segments]
    assert len(segs) >= 50
    # decoded line lengths must match recovered dimension values
    import math
    lengths = {round(math.hypot(s.x1 - s.x0, s.y1 - s.y0), 3) for s in segs}
    # decoded line lengths must match recovered dimension values
    for expected in (7.25, 4.2, 2.625, 1.575, 0.6):
        assert any(abs(l - expected) < 0.01 for l in lengths), expected


def test_sketch_on_xy(ir):
    # The model is a 2D cross-section extruded along Z (verified against a STEP
    # export): every decoded sketch lies on the world XY plane.
    import math
    for sk in ir.sketches:
        assert sk.plane_name == "XY"
        for v in (sk.x_dir, sk.y_dir):
            assert abs(math.sqrt(sum(c * c for c in v)) - 1) < 1e-6


def test_construction_flag_recovered(ir):
    segs = [s for sk in ir.sketches for s in sk.segments]
    real = [s for s in segs if not s.construction]
    cons = [s for s in segs if s.construction]
    # both classes are present and the real profile is a meaningful subset
    assert len(real) >= 25
    assert len(cons) >= 20
    # the y=4 line that overshoots the part (x up to 11.05 > 9.95 bound) is
    # construction, not a body edge
    overshoot = [s for s in segs
                 if max(s.x0, s.x1) > 10.5 and abs(s.y0 - 4) < 0.1 and abs(s.y1 - 4) < 0.1]
    assert overshoot and all(s.construction for s in overshoot)
    # a known real body edge is not construction
    bottom = [s for s in segs
              if {(round(s.x0, 2), round(s.y0, 2)), (round(s.x1, 2), round(s.y1, 2))}
              == {(5.95, 0.0), (9.95, 0.0)}]
    assert bottom and not any(s.construction for s in bottom)


def test_geometry_matches_step_crosssection(ir):
    # Edges taken from an independent STEP export of the same part (ground
    # truth). Each must appear in the decoded XY line geometry.
    truth = [
        ((5.95, 0.0), (9.95, 0.0)),      # bottom-right edge, 4.0 mm
        ((9.95, 0.0), (9.95, 7.0)),      # right edge, 7.0 mm
        ((3.95, 13.0), (9.95, 7.0)),     # top chamfer, 8.485 mm
        ((3.15, -3.25), (3.15, 4.0)),    # slot wall, 7.25 mm
        ((5.1, -0.919), (5.1, 4.0)),     # inner wall, 4.919 mm
    ]
    segs = {tuple(sorted(((round(s.x0, 2), round(s.y0, 2)),
                          (round(s.x1, 2), round(s.y1, 2)))))
            for sk in ir.sketches for s in sk.segments}
    for a, b in truth:
        key = tuple(sorted(((round(a[0], 2), round(a[1], 2)),
                            (round(b[0], 2), round(b[1], 2)))))
        assert key in segs, (a, b)


def test_unit_systems(ir):
    assert "MMKS" in ir.unit_systems


def test_brep_blobs(ir):
    assert len(ir.brep_files) == 2


def test_primary_length_selection(ir):
    from f3dconv.emit import _primary_length
    # prefers the overall-length user parameter
    assert _primary_length(ir) == "led_total_length"


def test_build_solid_end_to_end(ir):
    # Full emit: parameters + two cross-section sketches + the five-segment body
    # tree, through SolidCraft. Saved inside the project tree (the SolidCraft
    # session sandboxes writes).
    pytest.importorskip("solidcraft")
    from f3dconv.emit import build_document
    out_dir = os.path.join(os.path.dirname(__file__), "..", "scratch")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.abspath(os.path.join(out_dir, "test_build.sc"))
    report = build_document(ir, out)
    assert report["mode"] == "segmented"
    assert report["parameters_added"] == 4
    # Profile_Plain + Profile_Clip, plus the 3 stacked End-Piece-Wire sections
    assert report["sketches_drawn"] == 5
    # 4 plain/clip segments + 3 wire-section extrudes = 7
    assert report["solids_built"] == 7
    assert os.path.exists(out)


def test_reconstruct_plan_from_parameters(ir):
    # The five-segment layout and its profile assignment come from the recovered
    # parameter algebra and names, not from any external file.
    from f3dconv.reconstruct import plan_from_ir, verify_loops_against_decode
    plan = plan_from_ir(ir)
    assert plan is not None
    assert plan.length_param == "led_total_length"
    names = [s.name for s in plan.segments]
    assert names == ["End Piece Wire", "Clip 1", "Spacer", "Clip 2",
                     "End Piece Blank"]
    # the outer End Piece Wire is a bespoke stacked-section build; the rest are
    # the two prismatic cross-sections
    assert [s.profile for s in plan.segments] == \
        ["wire", "clip", "plain", "clip", "plain"]
    # the clip segments extrude by clip_width, the spacer by led_spacer_length
    assert plan.segments[1].length_expr == "clip_width"
    assert plan.segments[2].length_expr == "led_spacer_length"
    # the wire build has its three stacked sections and a perimeter chamfer
    assert plan.wire is not None
    assert len(plan.wire.sections) == 3
    # most profile vertices are confirmed present in the decoded F3D geometry
    matched, total, _ = verify_loops_against_decode(
        ir, list(plan.profiles.values()))
    assert matched >= 0.85 * total


def test_feature_timeline_decoded(ir):
    # The ordered feature recipe is recovered from the body-recipe region.
    tl = ir.timeline
    assert len(tl) >= 15
    types = [f.type for f in tl]
    assert types.count("extrude") >= 7
    assert types.count("chamfer") == 4
    assert types.count("mirror") == 3
    assert "work_plane" in types
    # the clip prong rounds are chamfers (1 mm, 2 mm), not fillets
    chamfer_d = [f.params.get("Distance") for f in tl if f.type == "chamfer"]
    assert "1 mm" in chamfer_d and "2 mm" in chamfer_d
    assert "0.4 mm" in chamfer_d and "1.2 mm" in chamfer_d
    # the cavity-carving cut extrudes have negative distances
    along = [f.params.get("AlongDistance", "") for f in tl if f.type == "extrude"]
    assert any(v.startswith("-7") for v in along)
    assert any(v.startswith("-4") for v in along)
    assert any(v.startswith("-6") for v in along)
    # at least one extrude names its owning sketch id
    assert any(f.sketch_ref for f in tl if f.type == "extrude")
    # the first extrude's distance references a recovered parameter
    assert any("led_spacer_length" in f.params.get("AlongDistance", "")
               for f in tl if f.type == "extrude")
