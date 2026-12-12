"""Timeline replay: F3D feature order, names, and rebuilt geometry against the
final bodies Fusion stored in the .smbh (volumes checked against the STEP
exports Fusion produced for the same designs)."""
import os
import pytest

from f3dconv import fusion
from f3dconv.replay import Replay

HERE = os.path.dirname(__file__)
COB = os.path.join(HERE, "..", "samples", "cob_led_assembly.f3d")
LEVER = os.path.join(HERE, "..", "samples", "panasonic-ju-455-lever.f3d")

COB_ORDER = [
    "Sketch1", "Extrude1", "Fillet1", "Sketch3", "Extrude3", "Sketch2", "Extrude2",
    "Sketch4", "Extrude8", "Extrude7", "Mirror3", "Plane1", "Extrude6", "Extrude4",
    "Mirror1", "Mirror2", "Extrude5", "Chamfer2", "Chamfer1", "Sketch5", "Extrude9",
    "Chamfer4", "Chamfer3",
]
COB_BODIES = {  # name: (volume mm3 from the STEP, faces)
    "Clip 1": (1174.8708, 40), "End Piece Wire": (908.3748, 31),
    "Spacer": (12308.2524, 23), "Clip 2": (1174.8708, 40),
    "End Piece Blank": (1181.4351, 21),
}


def _order(path):
    d = fusion.load(path)
    return d, [f.name for f in Replay.order(type("R", (), {"D": d})())]


def test_cob_timeline_order():
    _, names = _order(COB)
    assert names == COB_ORDER


def test_cob_body_names_and_creators():
    d, _ = _order(COB)
    made = {f.name: f.creates for f in d.features if f.creates}
    assert made == {"Extrude1": "Clip 1", "Extrude3": "End Piece Wire",
                    "Extrude2": "Spacer", "Mirror1": "Clip 2",
                    "Mirror2": "End Piece Blank"}


def test_cob_final_bodies_in_cache():
    d = fusion.load(COB)
    assert sorted(len(b.faces) for b in d.cache.finals) == sorted(
        f for _, f in COB_BODIES.values())


def test_lever_timeline():
    d, names = _order(LEVER)
    assert names == ["Sketch1", "Extrude1", "Extrude2", "Fillet1", "Chamfer1"]
    assert d.bodies == {"0c36ca6c-bc54-4680-a792-d33e7d3ebf8c": "ju455-lever"}
    ch = next(f for f in d.features if f.kind == "chamfer")
    assert ch.params["Distance 1"] == "0.5 mm" and ch.params["Distance 2"] == "7.5 mm"


sc = pytest.importorskip("solidcraft")


@pytest.mark.parametrize("path,expected", [
    (COB, COB_BODIES),
    (LEVER, {"ju455-lever": (1054.4532, None)}),
])
def test_replay_geometry(path, expected):
    from f3dconv import replay
    # SolidCraft only writes inside the folders its agent may use: the project
    out_dir = os.path.join(HERE, "..", "build", "test-out")
    os.makedirs(out_dir, exist_ok=True)
    out = os.path.abspath(os.path.join(out_dir, os.path.basename(path)[:-4] + ".sc"))
    rep = replay.build(path, out)
    assert rep["warnings"] == []
    with sc.session() as d:
        d.cmd.doc.open(path=out)
        got = {b["name"]: b["volume_mm3"] for b in d.cmd.inspect.measure()["bodies"]}
        assert set(got) == set(expected)
        for name, (vol, faces) in expected.items():
            assert got[name] == pytest.approx(vol, abs=1e-3)
            if faces is not None:
                assert len(d.cmd.model.faces(body=name)["faces"]) == faces
