"""Feature inputs decoded from the feature's own records (no B-rep cache).

Every timeline feature has a primary record holding its type marker; before
the marker it lists its inputs. For an extrude, the payload starts with a
fixed header (operation, sides, extent, start, direction), and its inputs
reach the profile pick, the target bodies and the parameters. See
docs/F3D_STRUCTURE.md.
"""
from __future__ import annotations

import bisect
import re
import struct
from dataclasses import dataclass, field

from . import profiles as P
from .sketchdb import Records

OPS = {1: "join", 2: "cut", 3: "intersect", 4: "new"}


@dataclass
class ExtrudeSpec:
    operation: str
    symmetric: bool
    extent: str                  # distance | through_all | to_object
    start: str                   # profile | offset | entity
    direction: tuple             # world unit vector
    from_ref: int | None = None
    profiles: list = field(default_factory=list)   # [profiles.Profile]
    sketch: int | None = None    # sketch id from the pick
    targets: list = field(default_factory=list)    # body entity ids (to-object)


class Index:
    """Record lookups shared by the decoders."""

    def __init__(self, bulk: bytes, records: Records | None = None):
        self.b = bulk
        self.R = records or Records(bulk)
        st = sorted((v, e, eid) for eid, rs in self.R.by_id.items() for (_, v, e) in rs[:1])
        self._starts = st
        self._vs = [s[0] for s in st]
        self._profiles = None

    def record_at(self, off):
        """Entity id of the primary record containing byte offset `off`."""
        k = bisect.bisect_right(self._vs, off) - 1
        if k < 0:
            return None
        v, e, eid = self._starts[k]
        return eid if v <= off < e else None

    def refs(self, eid, rec=0):
        rs = self.R.by_id.get(eid) or []
        if rec >= len(rs):
            return []
        _, v, e = rs[rec]
        r = self.b[v:e]
        out = []
        for i in range(19, len(r) - 9):
            if r[i] == 1:
                x = struct.unpack_from("<Q", r, i + 1)[0]
                if x != eid and x in self.R.by_id and x not in out:
                    out.append(x)
        return out

    @property
    def profiles(self):
        """pick id -> parsed profile record (first one)."""
        if self._profiles is None:
            self._profiles = {}
            for eid, rs in self.R.by_id.items():
                _, v, e = rs[0]
                if e - v < 40 or self.b[v + 19:v + 22] != b"\x00\x00\x01":
                    continue
                pp = P.parse_profiles(self.b[v:e])
                if pp:
                    self._profiles.setdefault(pp[0], pp)
        return self._profiles

    def strings(self, eid):
        r = self.R.body(eid) or b""
        return [m.group().decode("utf-16le")
                for m in re.finditer(rb"(?:[\x20-\x7e]\x00){1,}", r)]


def feature_header(b, marker_end):
    """(ordinal, result ref, extra refs, state or None) after a type marker."""
    p = marker_end
    ordinal = struct.unpack_from("<I", b, p)[0]
    ref = struct.unpack_from("<Q", b, p + 20)[0] if b[p + 19] == 1 else None
    extra = []
    st_at = p + 31
    if b[p + 30] == 1:            # one more reference before the state
        extra.append(struct.unpack_from("<Q", b, p + 31)[0])
        st_at = p + 41
    st = struct.unpack_from("<i", b, st_at)[0]
    return ordinal, ref, extra, (None if st < 0 else st)


def extrude_header(r: bytes):
    q = 19
    if r[q:q + 6] != b"\x00\x01\x00\x00\x00\x00":
        return None
    q += 6
    from_ref = None
    if r[q] == 1:
        from_ref = struct.unpack_from("<Q", r, q + 1)[0]
        q += 9
    while q < len(r) and r[q] == 0:
        q += 1
    if q >= len(r) - 40 or r[q] != 1:
        return None
    q += 1
    op, sides, ext = struct.unpack_from("<III", r, q)
    q += 12
    allf = r[q]
    q += 1
    if r[q] != 1:
        return None
    q += 1
    start = r[q]
    q += 4
    v = struct.unpack_from("<ddd", r, q)
    return dict(op=op, sides=sides, extent=ext, all=allf, start=start,
                from_ref=from_ref, v=v)


def decode_extrude(ix: Index, rec: int) -> ExtrudeSpec | None:
    r = ix.R.body(rec)
    h = extrude_header(r) if r else None
    if h is None:
        return None
    if h["extent"] == 2:
        extent = "distance"
    elif h["all"]:
        extent = "through_all"
    else:
        extent = "to_object"
    spec = ExtrudeSpec(
        operation=OPS.get(h["op"], "join"), symmetric=h["sides"] == 3, extent=extent,
        start={0: "profile", 1: "offset", 2: "entity"}.get(h["start"], "profile"),
        direction=h["v"], from_ref=h["from_ref"])
    inputs = ix.refs(rec)
    pick = next((x for x in inputs if x in ix.profiles), None)
    if pick is None:
        # the pick names its feature; find it that way
        for p_id in ix.profiles:
            if rec in ix.refs(p_id):
                pick = p_id
                break
    if pick is not None:
        _, b0, _ = ix.profiles[pick]
        spec.profiles = b0
        nums = [s for s in ix.strings(pick) if s.isdigit()]
        spec.sketch = int(nums[-1]) if nums else None
    # to-object: an input wrapper whose target record names a body entity
    if extent == "to_object":
        for w in inputs:
            for t in ix.refs(w):
                if t == rec:
                    continue
                strs = ix.strings(t)
                if any(s.endswith("$") and len(s) == 37 for s in strs) and t not in ix.profiles \
                        and not any(s.isdigit() for s in strs):
                    # target record: its refs include the body entity
                    for x in ix.refs(t):
                        if x != rec and _is_body(ix, x):
                            spec.targets.append(x)
            if spec.targets:
                break
    return spec


def _is_body(ix: Index, eid) -> bool:
    """A body entity: one GUID string and a back reference to its feature."""
    strs = ix.strings(eid)
    return len(strs) == 1 and len(strs[0]) == 36 and "-" in strs[0]


def component_lists(ix: Index):
    """Reference lists (stride 11, at payload start) of the records that
    list a design's whole timeline: [(record id, [entity ids])]."""
    out = []
    for eid, rs in ix.R.by_id.items():
        for k, (_, v, e) in enumerate(rs):
            if e - v < 19 + 4 + 11 * 8:
                continue
            n = struct.unpack_from("<I", ix.b, v + 19)[0]
            if not 8 <= n <= (e - v) // 11 or ix.b[v + 23] != 1:
                continue
            ok = all(ix.b[v + 23 + 11 * i] == 1 for i in range(n))
            if ok:
                ids = [struct.unpack_from("<Q", ix.b, v + 24 + 11 * i)[0] for i in range(n)]
                out.append((eid, ids))
    return out


def timeline_lists(ix: Index):
    """The timeline: a record whose payload is 00 00 01 [u64 owner] 00 00
    [u32 n] then n x (01 [u64 item] 00 00), the items in timeline order
    (the component's own list, component_lists, is in creation order).
    [(record id, owner, [item ids])]."""
    out = []
    for eid, rs in ix.R.by_id.items():
        for _, v, e in rs:
            p = v + 20
            if e - p < 15 + 11 * 4 or ix.b[p:p + 2] != b"\x00\x01" or ix.b[p + 10:p + 12] != b"\x00\x00":
                continue
            n = struct.unpack_from("<I", ix.b, p + 12)[0]
            q = p + 16
            if not 4 <= n <= (e - q) // 11 or q + 11 * n > e:
                continue
            if all(ix.b[q + 11 * i] == 1 and ix.b[q + 11 * i + 9:q + 11 * i + 11] == b"\x00\x00"
                   for i in range(n)):
                owner = struct.unpack_from("<Q", ix.b, p + 2)[0]
                out.append((eid, owner, [struct.unpack_from("<Q", ix.b, q + 1 + 11 * i)[0]
                                         for i in range(n)]))
    return out


def component_name(ix: Index, comp):
    """A component record's (class 397) name: [u32 n][UTF-16 name] at
    payload offset 593, or None."""
    for c, v, e in ix.R.by_id.get(comp) or []:
        if c != "397" or e - v < 620:
            continue
        n = struct.unpack_from("<I", ix.b, v + 612)[0]
        if 0 < n < 256 and v + 616 + 2 * n <= e:
            try:
                return ix.b[v + 616:v + 616 + 2 * n].decode("utf-16le")
            except UnicodeDecodeError:
                return None
    return None


def owning_component(ix: Index, list_rec):
    """The component (class 397 record) whose feature list is list_rec:
    component -> its class-450 record -> the list. -> (component, is_root)
    or (None, False); the root's 450 record also owns the timeline."""
    cls = {i: {r[0] for r in rs} for i, rs in ix.R.by_id.items() if rs}
    holders = [i for i, c in cls.items() if "450" in c and list_rec in ix.refs(i)]
    for h in holders:
        for i, c in cls.items():
            if "397" in c and any(h in ix.refs(i, k) for k in range(len(ix.R.by_id[i]))):
                roots = {o for _, o, _ in timeline_lists(ix)}
                return i, h in roots
    return None, False
