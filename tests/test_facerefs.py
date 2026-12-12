import struct

from f3dconv import facerefs as FR


def test_assign_tags_fills_gaps_in_creation_order():
    # a(10) b ? c ? d(20) e ?  -- tools tagged 12, 15, 25
    order = ["a", "b", "c", "d", "e"]
    known = {"a": 10, "d": 20}
    out = FR.assign_tags(order, known, [10, 12, 15, 20, 25])
    assert out == {"a": 10, "b": 12, "c": 15, "d": 20, "e": 25}


def test_assign_tags_leaves_unequal_gaps():
    out = FR.assign_tags(["a", "b", "c", "d"], {"a": 10, "d": 20}, [10, 12, 20])
    assert "b" not in out and "c" not in out


class _R:
    def __init__(self, body):
        self.by_id = {7: [("452", 0, len(body))]}


class _Ix:
    def __init__(self, body):
        self.b = body
        self.R = _R(body)


def _group(pairs):
    out = struct.pack("<I", len(pairs))
    for name, tag in pairs:
        out += struct.pack("<I", len(name)) + name.encode() + struct.pack("<II", 0, 1)
        out += struct.pack("<Q", tag)
    return out


def test_parse_face_recipe():
    groups = [[("9", 595)], [("3", 598)], [("5", 592), ("6", 595)]]
    body = b"\0" * 21 + struct.pack("<3I", 1, 3, len(groups))
    body += b"".join(_group(g) for g in groups)
    body += struct.pack("<I", 24) + b"bounded_face_recipe_data"
    rc = FR.parse_recipe(_Ix(body), 7)
    assert rc.kind == "face"
    assert rc.groups == groups
