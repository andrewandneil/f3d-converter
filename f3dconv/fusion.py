"""Fusion design-history extraction: features, sketches, bodies and the ASM cache.

This is the data layer for :mod:`f3dconv.replay`. Everything comes from the F3D:

* ``FusionDesignSegmentType1/BulkStream.dat`` gives the feature records (type,
  default-name ordinal, entity id, ASM state number, parameters, referenced
  bodies and sketches) and the named bodies each feature creates.
* ``Breps.BlobParts/*.smb`` is Fusion's per-feature BRep cache. In reverse
  timeline order it holds, for every extrude, the extrude's tool solid, its
  profile (in world coordinates on the sketch plane) and, the first time a
  sketch is used, the sketch's full region set (in sketch coordinates); for
  every mirror, the body it mirrored. Trailing single faces are the model
  faces the design references (sketch planes, mirror planes, extents).
* ``Breps.BlobParts/*.smbh`` holds the final BRep of every body, then the ASM
  history stream.

The ASM state number stored on each feature record orders the features as the
history was computed, which is the timeline order (it is not the order the
records sit in the stream: a design edited out of order stores them by
creation, but recomputes them by timeline).
"""
from __future__ import annotations

import math
import re
import struct
import zipfile
from dataclasses import dataclass, field

from . import sab
from .container import open_f3d

MARKERS = ("Extrude", "Fillet", "Chamfer", "Mirror", "WorkPlane", "Sketch",
           "Revolve", "Hole", "Shell", "Combine", "Split", "Move", "Pattern")
PARAM_TAGS = ("AlongDistance", "Distance", "Distance 1", "Distance 2", "Radius", "Side1Offset", "Side2Offset",
              "ProfileOffset", "TaperAngle", "countU", "mirrorStitchTolerance",
              "TangencyWeight", "Side1Distance", "Side2Distance")
GUID = re.compile(r"^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\$?$")


@dataclass
class Feature:
    kind: str                 # extrude | fillet | chamfer | mirror | work_plane | sketch
    ordinal: int              # the N of Fusion's default name (Extrude3)
    eid: int                  # entity id (creation order)
    state: int | None         # ASM state number (timeline order); None if stateless
    offset: int
    end: int
    params: dict = field(default_factory=dict)
    guids: list = field(default_factory=list)
    creates: str | None = None
    sketch: int | None = None         # sketch entity id (extrudes; sketch itself)
    face_ref: bool = False            # references a model face (mirror plane)
    param_names: dict = field(default_factory=dict)  # role tag -> Fusion name (d32)

    @property
    def name(self):
        base = {"extrude": "Extrude", "fillet": "Fillet", "chamfer": "Chamfer",
                "mirror": "Mirror", "work_plane": "Plane", "sketch": "Sketch"}
        return f"{base.get(self.kind, self.kind.title())}{self.ordinal}"


def _str_at(b, i, hi):
    n = struct.unpack_from("<I", b, i)[0]
    if 1 <= n <= 200 and i + 4 + 2 * n <= hi:
        raw = b[i + 4:i + 4 + 2 * n]
        if all(raw[k + 1] == 0 and 32 <= raw[k] < 127 for k in range(0, len(raw), 2)):
            return raw.decode("utf-16le")
    return None


def _utf16_strings(b, lo, hi):
    out = []
    i = lo
    while i < hi - 6:
        s = _str_at(b, i, hi)
        if s is not None:
            # a short "string" can be the tail of a count (u32 1) followed by the
            # real length prefix ("$" is 36, a GUID's length): prefer the longer
            longer = _str_at(b, i + 4, hi) if len(s) <= 2 else None
            if longer is not None and len(longer) > len(s):
                i += 4
                continue
            out.append((i, s))
            i += 4 + 2 * len(s)
            continue
        i += 1
    return out


def _sketch_ids(bulk):
    """The SketchesRoot membership list: [u32 count][count x (0x01 u64 0x0000)]."""
    lo = bulk.find(b"SketchesRoot")
    while lo >= 0:
        i = lo + len(b"SketchesRoot")
        for k in range(i, i + 40):
            n = struct.unpack_from("<I", bulk, k)[0]
            if 0 < n < 10000 and bulk[k + 4] == 1:
                ok, out = True, []
                for j in range(n):
                    q = k + 4 + 11 * j
                    if bulk[q] != 1 or bulk[q + 9] or bulk[q + 10]:
                        ok = False
                        break
                    out.append(struct.unpack_from("<Q", bulk, q + 1)[0])
                if ok:
                    return sorted(out)
        lo = bulk.find(b"SketchesRoot", lo + 1)
    return []


def parse_features(bulk: bytes):
    """Return (features, sketch_ids, body_guid->name, feature list in stream order)."""
    sketch_ids = _sketch_ids(bulk)
    marks = []
    for m in MARKERS:
        pat = struct.pack("<I", len(m)) + m.encode("utf-16le")
        for hit in re.finditer(re.escape(pat), bulk):
            marks.append((hit.start(), m))
    marks.sort()
    first_feature = bulk.find(b"BodiesRoot")
    # the first sketch marker lists the sketch collection, not a sketch
    marks = [(o, m) for o, m in marks
             if not (m == "Sketch" and o < bulk.find(b"SketchesRoot") + 4000)]
    kinds = {"Extrude": "extrude", "Fillet": "fillet", "Chamfer": "chamfer",
             "Mirror": "mirror", "WorkPlane": "work_plane", "Sketch": "sketch"}
    feats = []
    for k, (off, m) in enumerate(marks):
        s = off + 4 + 2 * len(m)
        ordinal = struct.unpack_from("<I", bulk, s)[0]
        eid = struct.unpack_from("<Q", bulk, s + 20)[0] if bulk[s + 19] == 1 else None
        st = struct.unpack_from("<i", bulk, s + 31)[0]
        end = marks[k + 1][0] if k + 1 < len(marks) else len(bulk)
        feats.append(Feature(kinds.get(m, m.lower()), ordinal, eid,
                             None if st < 0 else st, off, end))

    # strings per feature span: parameters, guids, created body names, sketch refs
    strs = _utf16_strings(bulk, min(f.offset for f in feats) - 20000 if feats else 0,
                          len(bulk))
    bodies = {}
    for j, (o, s) in enumerate(strs):
        if re.fullmatch(r"\d_\d+", s):
            # body record: guid, "1_N", ..., material, name
            guid = next((strs[t][1] for t in range(j - 1, max(j - 4, -1), -1)
                         if GUID.match(strs[t][1])), None)
            for t in range(j + 1, min(j + 8, len(strs))):
                if strs[t][1].startswith("PrismMaterial") and not strs[t][1].endswith("Prism-256"):
                    name = strs[t + 1][1]
                    if guid:
                        bodies[guid.rstrip("$")] = name
                    owner = max((f for f in feats if f.offset < o), default=None,
                                key=lambda f: f.offset)
                    if owner is not None and owner.creates is None:
                        owner.creates = name
                    break
            else:
                # a sketch record: "1_<sketch id>" just before its Sketch marker
                nxt = next((f for f in feats if f.offset > o), None)
                if nxt is not None and nxt.kind == "sketch" and nxt.offset - o < 6000:
                    nxt.sketch = int(s[2:])
    for f in feats:
        span = [(o, s) for o, s in strs if f.offset <= o < f.end]
        for j, (o, s) in enumerate(span):
            if s in PARAM_TAGS and j > 0:
                f.params.setdefault(s, span[j - 1][1])
            if GUID.match(s):
                g = s.rstrip("$")
                if g not in f.guids:
                    f.guids.append(g)
            if s.isdigit() and int(s) in sketch_ids and f.kind != "sketch":
                f.sketch = f.sketch or int(s)
        lo, hi = f.offset, f.end
        f.face_ref = bulk.find(b"face_recipe_data", lo, hi) >= 0
    # the first sketch (on an origin plane) has no record of its own here
    known = {f.sketch for f in feats if f.kind == "sketch"}
    for sid in sketch_ids:
        if sid not in known:
            feats.append(Feature("sketch", 0, sid, None, -1, -1, sketch=sid))
    sk = sorted((f for f in feats if f.kind == "sketch"), key=lambda f: (f.sketch is None, f.sketch or 0))
    for i, f in enumerate(sk, 1):
        f.ordinal = f.ordinal or i
        f.eid = f.eid if f.offset >= 0 else f.sketch
    # an extrude without an explicit sketch uses the latest sketch made before it
    for f in feats:
        if f.kind == "extrude" and f.sketch is None:
            prior = [s for s in sk if (s.eid or 0) < (f.eid or 0)]
            if prior:
                f.sketch = max(prior, key=lambda s: s.eid).sketch
    return feats, sketch_ids, bodies


# ----------------------------------------------------------------------------
# geometry helpers


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def mul(a, k):
    return tuple(x * k for x in a)


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(a):
    return math.sqrt(dot(a, a))


def unit(a):
    n = norm(a)
    return tuple(x / n for x in a) if n else a


def body_points(b: sab.Body):
    pts = []
    for f in b.faces:
        for lp in f.loops:
            for e, _ in lp:
                pts += [e.start, e.end]
                if e.curve and e.curve.kind == "circle" and e.start == e.end:
                    c, r = e.curve.point, e.curve.radius
                    n = unit(e.curve.dir)
                    a = unit(e.curve.major)
                    bb = cross(n, a)
                    for k in range(4):
                        t = k * math.pi / 2
                        pts.append(add(c, add(mul(a, r * math.cos(t)), mul(bb, r * math.sin(t)))))
    return pts


def bbox(points):
    return tuple((min(p[i] for p in points), max(p[i] for p in points)) for i in range(3))


def face_plane(face: sab.Face):
    s = face.surface
    n = unit(s.normal)
    if face.reversed:
        n = mul(n, -1)
    return n, dot(n, s.point)


def arc_points(e: sab.Edge, n=24):
    """Polyline of an edge (lines: its two ends; arcs: sampled)."""
    c = e.curve
    if c is None or c.kind not in ("circle", "ellipse") or c.major is None:
        return [e.start, e.end]           # lines, and splines by their chord
    ax = unit(c.major)
    r = c.radius
    nn = unit(c.dir)
    by = mul(cross(nn, ax), c.ratio)
    t0, t1 = e.params
    if e.sense_reversed:
        pass
    if abs(t1 - t0) < 1e-12:
        t1 = t0 + 2 * math.pi
    out = []
    for k in range(n + 1):
        t = t0 + (t1 - t0) * k / n
        out.append(add(c.point, add(mul(ax, r * math.cos(t)), mul(by, r * math.sin(t)))))
    if e.sense_reversed:
        out.reverse()
    return out


def arc_mid(e: sab.Edge):
    pts = arc_points(e, 2)
    return pts[1]


# ----------------------------------------------------------------------------
# the SMB cache


@dataclass
class ToolEntry:
    tool: sab.Body
    profile: sab.Body | None
    regions: sab.Body | None


@dataclass
class Cache:
    tools: list            # ToolEntry, reverse timeline order
    snapshots: list        # mirror inputs, reverse timeline order
    ref_faces: list        # trailing referenced faces
    finals: list           # final bodies (smbh)


def _coplanar(b: sab.Body):
    if not b.faces:
        return False
    planes = [face_plane(f) for f in b.faces if f.surface.kind == "plane"]
    if len(planes) != len(b.faces):
        return False
    n0, d0 = planes[0]
    return all(abs(abs(dot(n, n0)) - 1) < 1e-9 and abs(d - d0 * dot(n, n0)) < 1e-6
               for n, d in planes)


def _has_attrib(b: sab.Body, name):
    return any(a and a[0] == name for a in b.attribs)


def load_cache(path: str) -> Cache | None:
    z = zipfile.ZipFile(path)
    smb = [n for n in z.namelist() if n.endswith(".smb")]
    smbh = [n for n in z.namelist() if n.endswith(".smbh")]
    if not smb:
        return None
    m = sab.load(z.read(smb[0]))
    tools, snaps, refs = [], [], []
    cur = None
    for b in m.bodies():
        if _coplanar(b):
            if cur is not None and cur.profile is None:
                cur.profile = b
            elif cur is not None and cur.regions is None:
                cur.regions = b
                cur = None
            else:
                refs.append(b)
                cur = None
            continue
        if _has_attrib(b, "Timestamp_attrib_def"):
            snaps.append(b)
            cur = None
        else:
            cur = ToolEntry(b, None, None)
            tools.append(cur)
    finals = []
    if smbh:
        mh = sab.load(z.read(smbh[0]))
        hist = next((r.index for r in mh.records if "History" in r.type), len(mh.records))
        finals = [b for b in mh.bodies() if b.index < hist and b.faces]
    return Cache(tools, snaps, refs, finals)


@dataclass
class Design:
    path: str
    features: list
    sketch_ids: list
    bodies: dict          # guid -> name
    cache: Cache | None
    params: list          # user parameters [(name, expr)]
    sketches: dict = None  # sketch id -> sketchdb.Sketch (entities, constraints, dims)
    param_names: dict = None  # parameter entity id -> name (d1.., user names)


def load(path: str) -> Design:
    from . import neutron as N
    cont = open_f3d(path)
    bulk = cont.design.bulk
    feats, sids, bodies = parse_features(bulk)
    params = [(p.name, p.expression) for p in
              _user_params(bulk)]
    from . import sketchdb
    try:
        sketches = sketchdb.load_sketches(bulk, sids)
    except Exception:  # noqa: BLE001 - sketches then come from the BRep cache
        sketches = {}
    try:
        table = N.find_parameter_table(bulk)[0]
        pnames = {p.entity_id: p.name for p in table}
    except Exception:  # noqa: BLE001
        pnames = {}
    _bind_feature_params(bulk, feats, sketches, pnames)
    return Design(path, feats, sids, bodies, load_cache(path), params, sketches, pnames)


def _bind_feature_params(bulk, feats, sketches, pnames):
    """Each feature parameter (dN) is referenced last from inside its feature's
    record; its role tag (AlongDistance, Radius, ...) is the string before dN."""
    from . import neutron as N
    tags = N.extract_dimension_expressions(bulk)
    dims = {dm.id + 1 for sk in sketches.values() for dm in sk.dimensions}
    spans = [f for f in feats if f.offset >= 0]
    for pid, name in pnames.items():
        if pid in dims or not re.fullmatch(r"d\d+", name):
            continue
        pat = b"\x01" + struct.pack("<Q", pid)
        last = bulk.rfind(pat)
        if last < 0:
            continue
        owner = next((f for f in spans if f.offset <= last < f.end), None)
        tag = (tags.get(name) or {}).get("expression")
        if owner is not None and tag:
            owner.param_names.setdefault(tag, name)


def _user_params(bulk):
    from . import neutron as N

    class P:
        def __init__(self, name, expression):
            self.name, self.expression = name, expression
    return [P(k, v["expression"]) for k, v in N.extract_user_parameters(bulk).items()]
