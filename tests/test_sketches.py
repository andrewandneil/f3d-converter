"""Fusion sketch entities, constraints and dimensions decoded from the
BulkStream, and their rebuild in SolidCraft (fully constrained where Fusion's
were, dimensions driven by Fusion's expressions under Fusion's names)."""
import collections
import os

import pytest
import solidcraft as sc

from f3dconv import fusion, sketchdb

HERE = os.path.dirname(__file__)
COB = os.path.join(HERE, "..", "samples", "cob_led_assembly.f3d")
LEVER = os.path.join(HERE, "..", "samples", "panasonic-ju-455-lever.f3d")


@pytest.fixture(scope="module")
def cob():
    return fusion.load(COB)


@pytest.fixture(scope="module")
def lever():
    return fusion.load(LEVER)


def _counts(sk):
    return (len(sk.points), sum(c.kind == "line" for c in sk.curves.values()),
            sum(c.kind == "circle" for c in sk.curves.values()),
            sum(c.kind == "arc" for c in sk.curves.values()),
            sum(c.construction for c in sk.curves.values()),
            len(sk.constraints), len(sk.dimensions))


def test_cob_sketch_entities(cob):
    # points, lines, circles, arcs, construction, constraints, dimensions
    assert {sid: _counts(sk) for sid, sk in cob.sketches.items()} == {
        199: (58, 75, 0, 0, 37, 75, 32),
        1216: (42, 36, 0, 2, 0, 2, 0),
        1664: (42, 36, 0, 2, 0, 2, 0),
        2025: (36, 27, 2, 0, 7, 26, 7),
        5373: (14, 10, 0, 1, 0, 2, 0),
    }


def test_lever_sketch_entities(lever):
    sk = lever.sketches[201]
    assert _counts(sk) == (24, 25, 2, 0, 16, 36, 7)
    assert sorted(d.kind for d in sk.dimensions) == ["diameter"] * 2 + ["linear"] * 5
    assert sorted(d.text for d in sk.dimensions if d.kind == "diameter") == ["4.05 mm", "7.5 mm"]


def test_sketch_planes(cob, lever):
    # the lever is drawn on XZ: local y runs along world -Z
    assert sketchdb.normal(lever.sketches[201]) == (0.0, 1.0, 0.0)
    assert sketchdb.to_world(lever.sketches[201], (0.0, 1.0)) == pytest.approx((0, 0, -1))
    assert sketchdb.to_world(cob.sketches[1216], (0, 0))[2] == pytest.approx(10.0)
    assert sketchdb.normal(cob.sketches[2025]) == (0.0, 0.0, -1.0)
    assert sketchdb.to_world(cob.sketches[2025], (0, 0))[2] == pytest.approx(-10.0)


def test_constraint_kinds(cob):
    kinds = collections.Counter(k.kind for k in cob.sketches[199].constraints)
    assert kinds == {"perpendicular": 40, "coincident": 18, "parallel": 8, "equal": 4,
                     "midpoint": 3, "vertical": 1, "horizontal": 1}


def test_dimension_texts_and_names(cob):
    sk = cob.sketches[199]
    texts = [d.text for d in sk.dimensions]
    assert texts.count("( 15 / 2 ) * 1 mm") == 2
    assert [d for d in sk.dimensions if d.kind == "angular"][0].text == "45 deg"
    names = {cob.param_names.get(d.id + 1) for d in sk.dimensions}
    assert len(names) == 32 and "d1" in names and None not in names


def test_projected_flags(cob):
    sk = cob.sketches[2025]
    assert sum(c.projected for c in sk.curves.values()) == 13
    assert {p.id for p in sk.points.values() if p.projected
            and not any(p.id in (c.start, c.end) for c in sk.curves.values())} == {2234, 2244}


def test_feature_parameter_names(cob, lever):
    by = {f.name: f.param_names for f in lever.features}
    assert by["Chamfer1"] == {"Distance 1": "d15", "Distance 2": "d16"}
    assert by["Fillet1"]["Radius"] == "d14"
    assert {f.name: f.param_names.get("AlongDistance") for f in cob.features
            if f.kind == "extrude"}["Extrude1"] == "d32"


@pytest.mark.parametrize("path,dofs,params", [
    (COB, {"Sketch1": 1, "Sketch2": 0, "Sketch3": 0, "Sketch4": 0, "Sketch5": 0},
     {"d1": "13 mm", "d32": None}),
    (LEVER, {"Sketch1": 0}, {"d1": "4.05 mm", "d2": "7.5 mm", "d15": "0.5 mm",
                             "d16": "7.5 mm"}),
])
def test_rebuilt_sketches(path, dofs, params):
    from f3dconv import replay
    out_dir = os.path.join(HERE, "..", "build", "test-out")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.abspath(os.path.join(out_dir, "sk_" + os.path.basename(path)[:-4] + ".sc"))
    rep = replay.build(path, out)
    assert rep["warnings"] == []
    assert {s["name"]: s["dof"] for s in rep["sketches"]} == dofs
    with sc.session() as d:
        d.cmd.doc.open(path=out)
        got = {p["name"]: p["expression"] for p in d.cmd.parameters.list()["parameters"]}
        for name, expr in params.items():
            assert name in got
            if expr is not None:
                assert got[name] == expr


def test_dimension_text_positions(cob):
    # Fusion's label sits between the two dimensioned points (x) of d49
    dm = [d for d in cob.sketches[2025].dimensions if d.id == 2265][0]
    assert dm.text_at == pytest.approx((-4.3, -1.7422), abs=1e-3)


def test_face_projection_survives_upstream_edit():
    """Sketch5 projects a whole face loop: editing Sketch1's d2 must not lose it."""
    from f3dconv import replay
    out_dir = os.path.join(HERE, "..", "build", "test-out")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.abspath(os.path.join(out_dir, "edit_cob.sc"))
    rep = replay.build(COB, out)
    assert {s["name"]: s["faces_linked"] for s in rep["sketches"]}["Sketch5"] == 1
    with sc.session() as d:
        d.cmd.doc.open(path=out)
        r = d.cmd.parameters.change(name="d2", expression="0.9 mm")
        assert not r.get("errors")
