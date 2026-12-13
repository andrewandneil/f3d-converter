"""Fusion sketch entities, constraints and dimensions from the BulkStream.

Every Neutron object is serialised as one or more records

    [u32 3]["NNN" ascii class code][u32 entity id][body ...]

The class code is a per-file serialisation number (the same class has
different codes in files saved by different Fusion versions), so records are
recognised here by their structure:

* a **sketch** is a record whose id is listed in SketchesRoot. Its first
  record holds the constraint list and the dimension list, and the next one
  lists every member entity.
* a **point** carries a ``pt_tag`` attribute, with x, y, z (sketch-local cm) 19
  bytes after the tag value.
* a **curve** carries ``crv_primary_id`` / ``crv_secondary_id``. Its geometry
  follows the secondary id: a line is start(3) delta(3) dir(3), and an arc or
  circle is centre(3) normal(3) x-dir(3) radius start sweep. Point refs
  follow, and a line's construction flag sits in the u32 before
  ``01 00 00 00 00 01``.
* a **constraint** is ``01 [u32 n] n × (01 u64 id, u16, u32 slot)``, then an
  EntityGenesis attribute, ``u64, 01 u64 sketch, u16 0``, and a u32 type mask.
* a **dimension** lists its operands the same way (the first one is often
  null), then layout doubles, the value text, and a ref to its parameter.
"""
from __future__ import annotations

import math
import re
import struct
from collections import defaultdict
from dataclasses import dataclass, field

REC = re.compile(rb"\x03\x00\x00\x00\d\d\d")
GEN = b"IntrinsicMetaTypeuint64"

# constraint type mask (u32) -> Fusion constraint
CONSTRAINT_TYPES = {
    0x1: "coincident",
    0x2: "collinear",
    0x4: "concentric",
    0x8: "0x8",
    0x800: "equal",
    0x10: "parallel",
    0x20: "perpendicular",
    0x40: "horizontal",
    0x80: "vertical",
    0x100: "tangent",
    0x200: "symmetry",
    0x1000: "midpoint",
    0x2000: "polygon",           # a regular polygon: its corners, then its centre
}


@dataclass
class Point:
    id: int
    xy: tuple                    # sketch-local, mm
    origin: bool = False         # the sketch's projected origin
    projected: bool = False      # projected from the model (fixed in Fusion)


@dataclass
class Curve:
    id: int
    kind: str                    # line | circle | arc
    construction: bool
    projected: bool = False      # reference geometry projected from the model
    start: int | None = None     # point ids
    end: int | None = None
    center: int | None = None
    radius: float = 0.0          # mm
    # arcs: centre, unit x-dir, sweep start/extent (rad), normal z sign
    c: tuple = (0.0, 0.0)
    xdir: tuple = (1.0, 0.0)
    a0: float = 0.0
    sweep: float = 0.0
    nz: float = 1.0
    p0: tuple = (0.0, 0.0)       # line endpoints, mm (as stored)
    p1: tuple = (0.0, 0.0)


@dataclass
class Constraint:
    id: int
    kind: str
    mask: int
    refs: list


@dataclass
class Dimension:
    id: int
    kind: str                    # linear | diameter | radius | angular
    refs: list
    text: str
    param: int | None
    orient: int = 0
    text_at: tuple | None = None  # label position, sketch-local mm
    driven: bool = False          # a reference dimension (measures, drives nothing)
    param_rec: int | None = None  # its parameter's class-308 record (the dN's entity id)


@dataclass
class Sketch:
    id: int
    # sketch-local (mm) -> world (mm): rows of a 3x4 [R | t]
    xform: tuple = ((1.0, 0.0, 0.0, 0.0), (0.0, 1.0, 0.0, 0.0), (0.0, 0.0, 1.0, 0.0))
    points: dict = field(default_factory=dict)
    curves: dict = field(default_factory=dict)
    constraints: list = field(default_factory=list)
    dimensions: list = field(default_factory=list)
    members: list = field(default_factory=list)
    texts: list = field(default_factory=list)


class Records:
    def __init__(self, bulk: bytes):
        self.b = bulk
        offs = [m.start() for m in REC.finditer(bulk)]
        self.by_id = defaultdict(list)
        for k, v in enumerate(offs):
            e = offs[k + 1] if k + 1 < len(offs) else len(bulk)
            eid = struct.unpack_from("<I", bulk, v + 7)[0]
            self.by_id[eid].append((bulk[v + 4:v + 7].decode(), v, e))

    def first(self, eid):
        r = self.by_id.get(eid)
        return r[0] if r else None

    def body(self, eid, k=0):
        rs = self.by_id.get(eid) or []
        if k >= len(rs):
            return None
        _, v, e = rs[k]
        return self.b[v:e]


def _u32(b, i):
    return struct.unpack_from("<I", b, i)[0]


def _u64(b, i):
    return struct.unpack_from("<Q", b, i)[0]


def _d(b, i):
    return struct.unpack_from("<d", b, i)[0]


def _reflist(b, p, stride):
    """[u32 n] n × (01 u64 ...stride) -> (ids, slots, end) or None."""
    if p + 4 > len(b):
        return None
    n = _u32(b, p)
    if not 0 < n < 5000:
        return None
    q = p + 4
    ids, extra = [], []
    for _ in range(n):
        if q + stride > len(b) or b[q] != 1:
            return None
        ids.append(_u64(b, q + 1))
        extra.append(_u32(b, q + 11) if stride >= 15 else None)
        q += stride
    return ids, extra, q


def _attr_u64(r, name):
    i = r.find(name)
    if i < 0:
        return None, -1
    j = r.find(GEN, i) + len(GEN)
    return _u64(r, j), j + 8


def data_record(R, eid, tag, need):
    """(record, payload offset) of an entity's geometry. Usually the record
    carrying the attribute tag; in newer files that record can be a bare
    header, and the payload is the entity's next record, which has no
    attributes and starts its payload at byte 19."""
    for k, (cls, v, e) in enumerate(R.by_id.get(eid) or []):
        r = R.b[v:e]
        if tag in r:
            _, off = _attr_u64(r, tag)
            if off > 0 and len(r) >= off + need:
                return r, off
        elif GEN not in r and len(r) >= 19 + need:
            return r, 19
    return None, -1


def parse_point(eid, r, j=None):
    if j is None:
        v, j = _attr_u64(r, b"pt_tag")
        if v is None:
            return None
    x, y = _d(r, j + 19) * 10, _d(r, j + 27) * 10
    # flags: [j+14] origin, [j+16] fixed, [j+17] projected reference
    return Point(eid, (x, y), origin=r[j + 14:j + 17] == b"\x01\x01\x01",
                 projected=r[j + 17] == 1)


def curve_kind(r, T):
    """line | circle | ellipse | None from the payload's leading doubles."""
    if len(r) < T + 96:
        return None
    ds = [_d(r, T + 8 * k) for k in range(12)]
    if not all(math.isfinite(v) for v in ds[:11]):
        return None
    a, b = ds[3:6], ds[6:9]
    na, nb = math.hypot(*a), math.hypot(*b)
    if abs(nb - 1) < 1e-9 and na > 1e-12 and abs(abs(sum(x * y for x, y in zip(a, b))) - na) < 1e-9 * max(1, na):
        return "line"                  # delta and unit direction
    if abs(na - 1) < 1e-9 and abs(abs(a[2]) - 1) < 1e-9 and abs(nb - 1) < 1e-9 and ds[9] > 0:
        return "circle"                # normal (0,0,+-1), x-dir, radius
    if abs(na - 1) < 1e-9 and abs(nb - 1) < 1e-9 and abs(a[2]) < 1e-9 and abs(b[2]) < 1e-9 \
            and abs(sum(x * y for x, y in zip(a, b))) < 1e-9 and ds[9] > 0 and ds[10] > 0:
        return "ellipse"               # major dir, minor dir, radii
    return None


def parse_curve(eid, r, cls_kind, T=None):
    if T is None:
        _, T = _attr_u64(r, b"crv_secondary_id")
    if T < 0:
        return None
    ds = [_d(r, T + 8 * k) for k in range(12)]
    if cls_kind == "ellipse":
        return _ellipse(eid, r, T, ds)
    refs = []
    q = T + 96
    while q < len(r) - 9 and len(refs) < 3:
        if r[q] == 1:
            refs.append(_u64(r, q + 1))
            q += 9
        else:
            q += 1
            if q > T + 140:
                break
    # flags after the point refs: [+25] 01, [+26] projected, then the u32
    # construction flag just before the anchor 01 00 00 00 00 01
    flags_at = T + 96 + (11 if cls_kind == "line" else 22)
    while flags_at < len(r) and r[flags_at] != 1:
        flags_at += 1
    flags_at += 9                       # past the last point ref
    while flags_at < len(r) and r[flags_at] == 0:
        flags_at += 1
    projected = flags_at + 1 < len(r) and r[flags_at + 1] == 1
    if cls_kind == "line":
        k = r.find(b"\x01\x00\x00\x00\x00\x01", flags_at + 1, flags_at + 20)
        flag = _u32(r, k - 4) if k > 0 else 0
        return _line(eid, ds, refs, flag, projected)
    cx, cy = ds[0] * 10, ds[1] * 10
    nz = ds[5]
    xd = (ds[6], ds[7])
    rad, a0, sw = ds[9] * 10, ds[10], ds[11]
    full = abs(sw - 2 * math.pi) < 1e-9
    c = Curve(eid, "circle" if full else "arc", False, projected, center=refs[0] if refs else None,
              radius=rad, c=(cx, cy), xdir=xd, a0=a0, sweep=sw, nz=nz)
    if not full:
        c.start, c.end = (refs[2], refs[1]) if len(refs) >= 3 else (None, None)
    return c


def _ellipse(eid, r, T, ds):
    """centre(3), major dir(3), minor dir(3), major r, minor r, start, end
    (cm, rad from the major axis); then refs centre, end, start like an arc
    (only a centre on a full ellipse)."""
    st, en = _d(r, T + 88), _d(r, T + 96)
    refs = []
    q = T + 104
    while q < len(r) - 9 and len(refs) < 3:
        if r[q] == 1:
            refs.append(_u64(r, q + 1))
            q += 9
        else:
            q += 1
            if q > T + 140:
                break
    sw = en - st
    full = abs(sw - 2 * math.pi) < 1e-9 or abs(sw) < 1e-12
    k = r.find(b"\x01\x00\x00\x00\x00\x01", q)
    flag = _u32(r, k - 4) if k > 0 else 0
    c = Curve(eid, "ellipse", flag == 1, False, center=refs[0] if refs else None,
              radius=ds[9] * 10, c=(ds[0] * 10, ds[1] * 10), xdir=(ds[3], ds[4]),
              a0=st, sweep=2 * math.pi if full else sw, nz=1.0)
    c.minor = ds[10] * 10
    c.minor_dir = (ds[6], ds[7])
    if not full and len(refs) >= 3:
        c.start, c.end = refs[2], refs[1]
    return c


@dataclass
class Text:
    id: int
    text: str
    font: str
    height: float                 # mm
    origin: tuple                 # sketch-local mm: the text frame's corner
    xdir: tuple                   # the text's baseline direction
    ydir: tuple                   # its up direction (x cross y < 0: mirrored)
    frame: list = field(default_factory=list)   # its box: 4 construction lines
    centre: int = None                          # the box's centre point


def parse_text(eid, r):
    """A sketch text: ... [u32 n][UTF-16 font] 00 [f64 height cm] 01 [u64]
    ... [u32 n][UTF-16 text] ... [u32 400 weight] 5 bytes, then a 4x4
    placement (row-major, cm) whose x and y columns are the text's axes and
    whose translation is the frame corner."""
    try:
        k = r.find(b"\x90\x01\x00\x00")
        if k < 0:
            return None
        m = [_d(r, k + 9 + 8 * j) for j in range(16)]
        if abs(m[15] - 1) > 1e-9:
            return None
        # the font: the UTF-16 run before the height double
        font, height, text = None, None, None
        p = r.find(b"txt_tag_base")
        q = p
        while q < k:
            n = _u32(r, q)
            if 0 < n < 64 and q + 4 + 2 * n <= k:
                try:
                    st = r[q + 4:q + 4 + 2 * n].decode("utf-16le")
                except UnicodeDecodeError:
                    st = None
                if st and st.isprintable() and all(ord(ch) < 0x3000 for ch in st):
                    if font is None:
                        font = st
                        height = _d(r, q + 4 + 2 * n + 1) * 10
                        q += 4 + 2 * n + 9
                        continue
                    text = st
                    break
            q += 1
        if not font or text is None:
            return None
        return Text(eid, text, font, height, (m[3] * 10, m[7] * 10),
                    (m[0], m[4]), (m[1], m[5]))
    except (struct.error, IndexError):
        return None


SPLINE_TOL = bytes.fromhex("95d626e80b2e113e")      # 1e-9, after the degree


def parse_spline(eid, r):
    try:
        return _parse_spline(eid, r)
    except (struct.error, IndexError):
        return None


def _parse_spline(eid, r):
    """A B-spline data record: [u32 degree][f64 1e-9], then three arrays,
    each [u32 n][u32 n][u32 8] + data: knots (n doubles), weights (n
    doubles, n = 0 when not rational), control points (n x (x, y, z), cm).
    The point refs (start, end) lead the payload."""
    i = r.find(SPLINE_TOL)
    if i < 4:
        return None
    deg = _u32(r, i - 4)
    q = i + 8

    def arr(width):
        nonlocal q
        n, n2, _ = struct.unpack_from("<III", r, q)
        if n != n2 or n > 10000:
            raise IndexError
        q += 12
        out = [struct.unpack_from("<" + "d" * width, r, q + 8 * width * k) for k in range(n)]
        q += 8 * width * n
        return out
    knots = [k[0] for k in arr(1)]
    weights = [w[0] for w in arr(1)] or None
    poles = arr(3)
    if not (1 <= deg <= 9) or len(poles) != len(knots) - deg - 1 or len(poles) < 2:
        return None
    if weights is not None and (len(weights) != len(poles) or all(abs(w - 1) < 1e-12 for w in weights)):
        weights = None if weights is None or len(weights) != len(poles) or \
            all(abs(w - 1) < 1e-12 for w in weights) else weights
    pts = [(p[0] * 10, p[1] * 10) for p in poles]
    k = r.find(b"\x01\x00\x00\x00\x00\x01", q)
    flag = _u32(r, k - 4) if k > 0 else 0
    refs = []
    p = 19
    while p < 80 and len(refs) < 4:
        if r[p] == 1 and r[p + 9] == 0:
            refs.append(_u64(r, p + 1))
            p += 9
        else:
            p += 1
    c = Curve(eid, "spline", flag == 1, False)
    c.degree, c.knots, c.poles, c.weights = deg, knots, pts, weights
    c._refs = refs
    c.p0, c.p1 = pts[0], pts[-1]
    return c


def _line(eid, ds, refs, flag, projected=False):
    sx, sy, dx, dy = ds[0], ds[1], ds[3], ds[4]
    c = Curve(eid, "line", flag == 1, projected, p0=(sx * 10, sy * 10),
              p1=((sx + dx) * 10, (sy + dy) * 10))
    c._refs = refs
    return c


def to_world(sk: Sketch, xy):
    """Sketch-local point (mm) to world (mm)."""
    x, y = xy
    return tuple(r[0] * x + r[1] * y + r[3] for r in sk.xform)


def normal(sk: Sketch):
    return tuple(r[2] for r in sk.xform)


def axes(sk: Sketch):
    return tuple(r[0] for r in sk.xform), tuple(r[1] for r in sk.xform)


def arc_point(c: Curve, t):
    """Point on an arc/circle at parameter t (rad from its x-dir)."""
    ux, uy = c.xdir
    vx, vy = -uy * c.nz, ux * c.nz        # n × x  for n = (0, 0, nz)
    return (c.c[0] + c.radius * (math.cos(t) * ux + math.sin(t) * vx),
            c.c[1] + c.radius * (math.cos(t) * uy + math.sin(t) * vy))


def parse_constraint(eid, r):
    if len(r) < 25 or r[19] != 1:
        return None
    lst = _reflist(r, 20, 15)
    if not lst:
        return None
    ids, _, q = lst
    g = r.find(GEN, q)
    if g >= 0:
        t = g + len(GEN)
        if r[t + 8] != 1:
            return None
        mask = _u32(r, t + 19)
    else:
        # newer files leave out the EntityGenesis attribute: the list is
        # followed by 00, the owning sketch ref, two bytes, then the mask
        if q + 16 > len(r) or r[q + 1] != 1:
            return None
        mask = _u32(r, q + 12)
    kind = CONSTRAINT_TYPES.get(mask, f"0x{mask:x}")
    return Constraint(eid, kind, mask, ids)


def parse_dimension(eid, r, kind):
    lst = _reflist(r, 20, 15) if len(r) > 25 and r[19] == 1 else None
    if not lst:
        return None
    ids, slots, q = lst
    # the value text: the first length-prefixed UTF-16 string after the operands
    text = None
    text_at = None
    for m in re.finditer(rb"[\x01-\x40]\x00\x00\x00(?:[\x20-\x7e]\x00){1,64}", r[q:]):
        n = _u32(r, q + m.start())
        s = r[q + m.start() + 4:q + m.start() + 4 + 2 * n]
        try:
            text = s.decode("utf-16le")
        except UnicodeDecodeError:
            continue
        if any(ch.isdigit() for ch in text):
            e = q + m.start() + 4 + 2 * n
            if e + 16 <= len(r):
                text_at = (_d(r, e) * 10, _d(r, e + 8) * 10)
            break
        text = None
    # its parameter: the CommonData ref right after the 0x40 marker near the end
    param = None
    k = r.rfind(b"\x00\x40\x00\x00\x00\x00\x00\x00\x01")
    if k > 0:
        param = _u64(r, k + 9)
    return Dimension(eid, kind, [i for i in ids if i], text or "", param,
                     orient=slots[0] if slots and ids and ids[0] == 0 else 0,
                     text_at=text_at)


def _param_record(R, param, eid):
    """The class-308 record of a dimension's parameter (the entity the
    parameter table names dN): the one beside the dimension's CommonData
    reference that refers to it; else the first 308 record just after the
    dimension's own."""
    if param:
        key = b"\x01" + struct.pack("<Q", param)
        for x in (param + 1, param - 1, param + 2, param - 2):
            rs = R.by_id.get(x)
            if rs and rs[0][0] == "308":
                r = R.body(x)
                if r and r.find(key) >= 0:
                    return x
    for x in range(eid + 1, eid + 4):
        rs = R.by_id.get(x)
        if rs and rs[0][0] == "308":
            return x
    return None


def _param_driven(R, param) -> bool:
    """A dimension parameter's class-308 record (its name, expression and
    'dN'): the u32 six bytes after the expression string is 1 for a driven
    (reference) dimension."""
    if not param:
        return False
    key = b"\x01" + struct.pack("<Q", param)
    for x in (param - 1, param + 1, param - 2, param + 2):
        rs = R.by_id.get(x)
        if not rs or rs[0][0] != "308":
            continue
        r = R.body(x)
        k = r.find(key) if r else -1
        if k < 0:
            continue
        q = k + 9 + 2
        n = _u32(r, q)
        q += 4 + 2 * n + 6
        return q + 4 <= len(r) and _u32(r, q) == 1
    return False


def load_sketches(bulk: bytes, sketch_ids) -> dict:
    R = Records(bulk)
    out = {}
    # recognise kinds by structure
    for sid in sketch_ids:
        recs = R.by_id.get(sid) or []
        if len(recs) < 2:
            continue
        sk = Sketch(sid)
        b0 = R.body(sid, 0)
        lists = []
        p = 20
        while p < len(b0) - 4 and len(lists) < 2:
            got = _reflist(b0, p, 11)
            if got and len(got[0]) and all(R.first(i) for i in got[0]):
                lists.append(got[0])
                p = got[2]
            else:
                p += 1
        cons_ids, dim_ids = (lists + [[], []])[:2]
        b1 = R.body(sid, 1)
        p = 20
        members = []
        while p < len(b1) - 4:
            got = _reflist(b1, p, 11)
            if got and len(got[0]) > len(members) and all(R.first(i) for i in got[0]):
                members = got[0]
                p = got[2]
            else:
                p += 1
        sk.members = members
        # the sketch plane: the first ref of the member record, a 4x4 (cm)
        tid = next((_u64(b1, q + 1) for q in range(11, 60) if b1[q] == 1
                    and R.first(_u64(b1, q + 1))), None)
        tb = R.body(tid) if tid is not None else None
        if tb is not None and len(tb) >= 22 + 128:
            m = [_d(tb, 22 + 8 * k) for k in range(16)]
            if abs(m[15] - 1) < 1e-9 and m[12] == m[13] == m[14] == 0:
                sk.xform = tuple((m[4 * i], m[4 * i + 1], m[4 * i + 2], m[4 * i + 3] * 10)
                                 for i in range(3))
        # each member's data record and kind, by structure
        sk.unknown = []
        for i in members:
            whole = b"".join(R.b[v:e] for _, v, e in R.by_id.get(i) or [])
            if b"pt_tag" in whole:
                r, j = data_record(R, i, b"pt_tag", 35)
                pt = parse_point(i, r, j) if r is not None else None
                if pt:
                    sk.points[i] = pt
                continue
            if b"textex_tag" in whole:
                tx = parse_text(i, whole)
                if tx:
                    sk.texts.append(tx)
                continue
            if b"crv_secondary_id" not in whole:
                continue
            r, T = data_record(R, i, b"crv_secondary_id", 96)
            if r is None:
                sp = None
                for _, v, e in (R.by_id.get(i) or [])[1:]:
                    sp = parse_spline(i, R.b[v:e])
                    if sp:
                        break
                if sp:
                    sp.pid = _attr_u64(whole, b"crv_primary_id")[0]
                    sk.curves[i] = sp
                else:
                    sk.unknown.append(i)
                continue
            k = curve_kind(r, T)
            if k is None:
                sp = parse_spline(i, r)
                if sp:
                    sp.pid = _attr_u64(whole, b"crv_primary_id")[0]
                    sk.curves[i] = sp
                else:
                    sk.unknown.append(i)
                continue
            cv = parse_curve(i, r, k, T)
            if cv:
                cv.pid = _attr_u64(whole, b"crv_primary_id")[0]
                sk.curves[i] = cv
        # resolve line endpoints by position
        for cv in sk.curves.values():
            if cv.kind == "spline":
                for x in getattr(cv, "_refs", []):
                    if x not in sk.points:
                        continue
                    q = sk.points[x].xy
                    if math.dist(q, cv.p0) < 1e-6 and cv.start is None:
                        cv.start = x
                    elif math.dist(q, cv.p1) < 1e-6 and cv.end is None:
                        cv.end = x
            if cv.kind == "line":
                refs = [x for x in getattr(cv, "_refs", []) if x in sk.points]
                for x in refs:
                    q = sk.points[x].xy
                    if math.dist(q, cv.p0) < 1e-6 and cv.start is None:
                        cv.start = x
                    elif math.dist(q, cv.p1) < 1e-6 and cv.end is None:
                        cv.end = x
        texts = {t.id for t in sk.texts}
        for i in cons_ids:
            c = parse_constraint(i, R.body(i))
            if c and texts & set(c.refs):
                # a text's link to its box: [text, 4 frame lines, centre]
                t = next(t for t in sk.texts if t.id in c.refs)
                t.frame = [i for i in c.refs if i in sk.curves]
                t.centre = next((i for i in c.refs if i in sk.points), None)
            elif c:
                sk.constraints.append(c)
        for i in dim_ids:
            r = R.body(i)
            if r is None:
                continue
            ops = (_reflist(r, 20, 15) or ([], [], 0))[0]
            ops = [x for x in ops if x]
            curves = [sk.curves.get(x) for x in ops if x in sk.curves]
            if len(ops) == 1 and curves and curves[0].kind != "line":
                kind = "diameter"
            elif len(ops) == 2 and all(x in sk.curves and sk.curves[x].kind == "line" for x in ops):
                kind = "angular"
            else:
                kind = "linear"
            d = parse_dimension(i, r, kind)
            if d:
                d.driven = _param_driven(R, d.param)
                d.param_rec = _param_record(R, d.param, i)
                sk.dimensions.append(d)
        out[sid] = sk
    return out
