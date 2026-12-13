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

MARKERS = ("Extrude", "Fillet", "Chamfer", "Mirror", "WorkPlane", "Sketch", "OffsetFaces",
           "Revolve", "Hole", "Shell", "Combine", "Split", "Move", "Pattern")
PARAM_TAGS = ("AlongDistance", "Distance", "Distance 1", "Distance 2", "Radius", "Side1Offset", "Side2Offset",
              "ProfileOffset", "TaperAngle", "countU", "mirrorStitchTolerance",
              "TangencyWeight", "Side1Distance", "Side2Distance", "distance", "RotateAngle")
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
    rec: int | None = None            # primary record (holds the type marker)
    spec: object = None               # features.ExtrudeSpec for extrudes
    suppressed: bool = False
    tpos: int | None = None           # position in the timeline list
    rolled_back: bool = False         # after the timeline marker
    frame: tuple | None = None        # work plane: (origin mm, x_dir, y_dir)
    angle_axis: tuple | None = None   # plane at angle: (sketch id, curve id) it turns about
    face_input: int | None = None     # a plane on a model face (tangent): its class-268 input

    @property
    def name(self):
        base = {"extrude": "Extrude", "fillet": "Fillet", "chamfer": "Chamfer",
                "mirror": "Mirror", "work_plane": "Plane", "sketch": "Sketch",
                "offset_faces": "OffsetFaces"}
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
             "Mirror": "mirror", "WorkPlane": "work_plane", "Sketch": "sketch",
             "OffsetFaces": "offset_faces"}
    feats = []
    for k, (off, m) in enumerate(marks):
        s = off + 4 + 2 * len(m)
        from .features import feature_header
        ordinal, eid, _, st = feature_header(bulk, s)
        end = marks[k + 1][0] if k + 1 < len(marks) else len(bulk)
        feats.append(Feature(kinds.get(m, m.lower()), ordinal, eid, st, off, end))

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
                    if not _plain_name(name):
                        break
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
    if c is not None and c.kind == "spline" and getattr(c, "poles", None):
        return _spline_edge_points(e, max(n, 64))
    if c is None or c.kind not in ("circle", "ellipse") or c.major is None:
        return [e.start, e.end]           # lines (and undecoded curves by their chord)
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


def bspline_point(c, u):
    """De Boor evaluation of a (rational) B-spline curve at u."""
    p, kn, P = c.degree, c.knots, c.poles
    W = c.weights or [1.0] * len(P)
    u = min(max(u, kn[p]), kn[len(P)])
    k = next((i for i in range(p, len(P)) if kn[i] <= u < kn[i + 1]), len(P) - 1)
    d = [tuple(x * W[j] for x in P[j]) + (W[j],) for j in range(k - p, k + 1)]
    for r in range(1, p + 1):
        for j in range(p, r - 1, -1):
            i = j + k - p
            den = kn[i + p - r + 1] - kn[i]
            a = 0.0 if den == 0 else (u - kn[i]) / den
            d[j] = tuple((1 - a) * x + a * y for x, y in zip(d[j - 1], d[j]))
    h = d[p]
    return tuple(x / h[3] for x in h[:3])


def _spline_edge_points(e, n):
    """The part of a spline edge's curve between its vertices, sampled."""
    c = e.curve
    lo, hi = c.knots[c.degree], c.knots[len(c.poles)]
    m = 8 * n
    pts = [bspline_point(c, lo + (hi - lo) * k / m) for k in range(m + 1)]
    ia = min(range(len(pts)), key=lambda i: norm(sub(pts[i], e.start)))
    ib = min(range(len(pts)), key=lambda i: norm(sub(pts[i], e.end)))
    seg = pts[min(ia, ib):max(ia, ib) + 1]
    if ia > ib:
        seg.reverse()
    step = max(1, len(seg) // n)
    out = [e.start] + seg[step:-1:step] + [e.end]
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
    seq: list = field(default_factory=list)   # [(kind, body)]: tool | flat | snap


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


def _component_blobs(bulk: bytes, comp: str, window: int = 60000):
    """The ASM blobs a component's own records name (BREP.<guid>.smb: its
    history; .smbh: its final bodies): those named just after its name."""
    out = {}
    at = bulk.find(comp.encode("utf-16le"))
    if at < 0:
        return out
    pat = re.compile(rb"B\x00R\x00E\x00P\x00\.\x00((?:[0-9a-f-]\x00){36})\.\x00s\x00m\x00b\x00(h\x00)?")
    for m in pat.finditer(bulk, at, at + window):
        ext = ".smbh" if m.group(2) else ".smb"
        out.setdefault(ext, "BREP." + m.group(1).decode("utf-16le") + ext)
    return out


def load_cache(path: str, order: bytes = b"", blobs: dict | None = None) -> Cache | None:
    z = zipfile.ZipFile(path)
    smb = [n for n in z.namelist() if n.endswith(".smb")]
    smbh = [n for n in z.namelist() if n.endswith(".smbh")]
    if blobs is not None:
        # a given component's own blobs
        smb = [n for n in smb if n.rsplit("/", 1)[-1] == blobs.get(".smb")]
        smbh = [n for n in smbh if n.rsplit("/", 1)[-1] == blobs.get(".smbh")]
    if not smb:
        return None
    if order:
        # the design's own blobs: the ones its records name first
        key = lambda n: (order.find(n.rsplit("/", 1)[-1].encode("utf-16le"))  # noqa: E731
                         % (len(order) + 1))
        smb.sort(key=key)
        smbh.sort(key=key)
    m = sab.load(z.read(smb[0]))
    tools, snaps, refs = [], [], []
    cur = None
    seq = []
    for b in m.bodies():
        if b.faces:
            seq.append(("flat" if _coplanar(b) else
                        "snap" if _has_attrib(b, "Timestamp_attrib_def") else "tool", b))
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
    return Cache(tools, snaps, refs, finals, seq)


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
    component: str | None = None  # the component the timeline builds in (None: root)
    marker: int | None = None     # the timeline marker: the last computed item's position
    others: list = None           # the root's other components with a timeline of their own


def load(path: str, component_list=None, marker_at=None) -> Design:
    """The design whose timeline builds the root's first component (or,
    given component_list, the component that list belongs to), with the
    root's other components that have a timeline of their own (others)."""
    from . import neutron as N
    cont = open_f3d(path)
    bulk = cont.design.bulk
    feats, sids, bodies = parse_features(bulk)
    every = list(feats)
    feats, sids, comp = _root_design(bulk, feats, sids, want=component_list,
                                     marker_at=marker_at)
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
    _work_plane_frames(bulk, feats, sketches)
    blobs = _component_blobs(bulk, comp) if component_list is not None and comp else None
    marker = max((f.tpos for f in feats if f.tpos is not None and f.state is not None),
                 default=None) if marker_at is None else marker_at
    D = Design(path, feats, sids, bodies, load_cache(path, bulk, blobs), params, sketches,
               pnames, comp, marker, [])
    if component_list is None:
        for lid in _other_timelines(bulk, every, feats):
            try:
                D.others.append(load(path, component_list=lid, marker_at=marker))
            except Exception:  # noqa: BLE001 - that component is left out
                continue
    return D


def design_material(bulk, feats):
    """The material asset id ("PrismMaterial-018") of the bodies a timeline
    makes: the one its body records (in its features' spans) name most."""
    import collections
    spans = [f for f in feats if f.offset >= 0 and f.end > f.offset]
    if not spans:
        return None
    lo, hi = min(f.offset for f in spans), max(f.end for f in spans)
    seen = collections.Counter()
    for f in spans:
        for _, x in _utf16_strings(bulk, f.offset, f.end):
            if re.fullmatch(r"PrismMaterial-\d+", x):
                seen[x] += 1
    return seen.most_common(1)[0][0] if seen else None


def material_names(path):
    """{asset id ("PrismMaterial-018", "Prism-256"): [its strings]} from the
    design's material assets (.protein ZIPs). Their definition properties
    are length-prefixed strings: the id twice, its category ("Metal",
    "Metal/Steel"), then a description or "Default", then its name ("Steel,
    mill finish", "Steel - satin")."""
    import io
    import struct
    import zipfile
    out = {}
    try:
        z = zipfile.ZipFile(path)
    except Exception:  # noqa: BLE001
        return out
    for n in z.namelist():
        if not n.endswith(".protein"):
            continue
        try:
            zz = zipfile.ZipFile(io.BytesIO(z.read(n)))
        except Exception:  # noqa: BLE001
            continue
        for m in zz.namelist():
            if not m.endswith("DefinitionIteratorProperties.bin"):
                continue
            raw = zz.read(m)
            toks = []
            q = 0
            while q + 4 <= len(raw):
                k = struct.unpack_from("<I", raw, q)[0]
                body = raw[q + 4:q + 4 + k]
                if 2 <= k <= 120 and len(body) == k and all(0x20 <= c < 0x7f for c in body):
                    toks.append(body.decode())
                    q += 4 + k
                else:
                    q += 1
            for t in range(len(toks) - 1):
                a = toks[t]
                if toks[t + 1] == a and re.fullmatch(r"Prism(Material)?-\d+", a) and a not in out:
                    out[a] = toks[t + 2:t + 6]
    return out


def material_name(cands, known):
    """The name in `known` (SolidCraft's materials or appearances) that one of
    an asset's strings names: whole, or up to its first comma."""
    low = {k.lower(): k for k in known}
    for c in cands or []:
        for x in (c, c.split(",")[0], c.split("/")[-1]):
            if x.strip().lower() in low:
                return low[x.strip().lower()]
    return None


def _work_plane_frames(bulk, feats, sketches=None):
    """A work plane's placed frame: its primary record refers to a record
    (class 306) holding a 4x4, row-major, in cm; its columns are the
    plane's x and y directions, normal and origin."""
    import struct
    from .sketchdb import Records
    R = None
    for f in feats:
        if f.kind != "work_plane" or f.rec is None:
            continue
        R = R or Records(bulk)
        body = R.body(f.rec)
        if body is None:
            continue
        for q in range(11, len(body) - 9):
            if body[q] != 1:
                continue
            r = struct.unpack_from("<Q", body, q + 1)[0]
            first = R.first(r)
            if not first or first[0] != "306":
                continue
            tb = R.body(r)
            if tb is None or len(tb) < 66 + 128:
                continue
            m = [struct.unpack_from("<d", tb, 66 + 8 * k)[0] for k in range(16)]
            if m[15] != 1.0 or m[12] != 0 or m[13] != 0 or m[14] != 0:
                continue
            x, y = (m[0], m[4], m[8]), (m[1], m[5], m[9])
            if abs(norm(x) - 1) > 1e-6 or abs(norm(y) - 1) > 1e-6:
                continue
            f.frame = ((m[3] * 10, m[7] * 10, m[11] * 10), x, y)
            break
        f.angle_axis = _plane_axis(R, f.rec, sketches or {})
        if f.angle_axis is None:
            f.face_input = _plane_face_input(R, f.rec)


def _plane_face_input(R, rec):
    """A plane on a model face (Fusion's Tangent Plane): the plane's frame
    record (class 306) refers to a class-268 input holding the face's
    recipe."""
    import struct

    def refs(eid):
        body = R.body(eid) or b""
        out = []
        for q in range(11, len(body) - 9):
            if body[q] == 1:
                r = struct.unpack_from("<Q", body, q + 1)[0]
                if R.first(r):
                    out.append(r)
        return out

    for a in refs(rec):
        if R.first(a)[0] != "306":
            continue
        for c in refs(a):
            if R.first(c)[0] == "268":
                return c
    return None


def _plane_axis(R, rec, sketches):
    """A plane at an angle about a sketch line: the plane's record refers to
    a class-425 record, which refers to a class-314 record holding the
    sketch's id and the line's primary id (u64 each)."""
    import struct

    def refs(eid):
        body = R.body(eid) or b""
        out = []
        for q in range(11, len(body) - 9):
            if body[q] == 1:
                r = struct.unpack_from("<Q", body, q + 1)[0]
                if R.first(r):
                    out.append(r)
        return out

    for a in refs(rec):
        if R.first(a)[0] != "425":
            continue
        for c in refs(a):
            if R.first(c)[0] != "314":
                continue
            body = R.body(c)
            vals = [struct.unpack_from("<Q", body, q)[0] for q in range(11, len(body) - 7)]
            for sid in (v for v in vals if v in sketches):
                by_pid = {cv.pid: i for i, cv in sketches[sid].curves.items()
                          if getattr(cv, "pid", None) and cv.kind == "line"}
                hit = next((by_pid[v] for v in vals if v in by_pid), None)
                if hit is not None:
                    return (sid, hit)
    return None


def _other_timelines(bulk, every, mine):
    """The feature lists of the root's other components that have features
    of their own (a component pasted as a copy keeps its own history), not
    an inserted design's. In timeline order."""
    from . import features as FX
    from . import xref
    ix = FX.Index(bulk)
    own = {f.rec for f in mine if getattr(f, "rec", None)}
    try:
        inserted = {p.name for p in xref.find(bulk)}
    except Exception:  # noqa: BLE001
        inserted = set()
    tl = next(iter(FX.timeline_lists(ix)), None)
    pos = {i: k for k, i in enumerate(tl[2])} if tl else {}
    out = []
    for lid, ids in FX.component_lists(ix):
        ids = set(ids)
        if ids & own:
            continue
        cid, is_root = FX.owning_component(ix, lid)
        if cid is None or is_root or FX.component_name(ix, cid) in inserted:
            continue
        recs = [ix.record_at(f.offset) for f in every if f.offset >= 0]
        n = [r for r in recs if r in ids]
        if len(n) < 2 or not any(r in pos for r in n):
            continue
        out.append((min(pos[r] for r in n if r in pos), lid))
    return [lid for _, lid in sorted(out)]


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


def _root_design(bulk, feats, sids, want=None, marker_at=None):
    """Keep the root design's features when the bulk also holds inserted or
    derived designs. The root component's record lists its whole timeline;
    it is the list that holds the first feature in the stream. Extrudes get
    their decoded inputs (features.ExtrudeSpec); a timeline feature with no
    ASM state was not computed: it is suppressed."""
    from . import features as FX
    ix = FX.Index(bulk)
    for f in feats:
        if f.offset >= 0:
            f.rec = ix.record_at(f.offset)
    placed = [f for f in feats if f.rec is not None]
    best = None
    if placed:
        first = min(placed, key=lambda f: f.offset)
        for lid, ids in FX.component_lists(ix):
            if (lid == want) if want is not None else (first.rec in ids):
                hit = sum(1 for f in placed if f.rec in ids)
                if best is None or hit > best[0]:
                    best = (hit, set(ids), lid)
        if best is not None and best[0] < len(placed):
            keep = best[1]
            feats = [f for f in feats if f.rec in keep or f.offset < 0]
    # a sketch feature's record references its sketch entity
    sset = set(sids)
    for f in feats:
        if f.kind == "sketch" and f.sketch is None and f.rec is not None:
            f.sketch = next((x for x in ix.refs(f.rec) if x in sset), None)
    placed_sk = {f.sketch for f in feats if f.kind == "sketch" and f.offset >= 0}
    feats = [f for f in feats if not (f.offset < 0 and f.sketch in placed_sk)]
    if best is not None and best[0] < len(placed):
        used = placed_sk | {f.sketch for f in feats if f.kind != "sketch"}
        feats = [f for f in feats if f.offset >= 0 or f.sketch in used]
        sids = [s for s in sids if s in used]
    for f in feats:
        if f.kind == "extrude" and f.rec is not None:
            try:
                f.spec = FX.decode_extrude(ix, f.rec)
            except Exception:  # noqa: BLE001
                f.spec = None
            if f.spec is not None and f.spec.sketch is not None and f.sketch is None:
                f.sketch = f.spec.sketch
    # the timeline: a list of the same items in timeline order; the
    # computed features' states rise along it. Uncomputed features after the
    # last computed one are past the timeline marker; before it, suppressed.
    tl = None
    for _, _, ids in FX.timeline_lists(ix):
        pos = {i: k for k, i in enumerate(ids)}
        fs = sorted((f for f in feats if f.rec in pos), key=lambda f: pos[f.rec])
        st = [f.state for f in fs if f.state is not None]
        if len(fs) >= max(2, sum(f.rec is not None for f in feats) // 2) and st == sorted(st) \
                and (tl is None or len(fs) > tl[0]):
            tl = (len(fs), pos)
    if tl is not None:
        for f in feats:
            f.tpos = tl[1].get(f.rec)
    marker = max((f.tpos for f in feats if f.tpos is not None and f.state is not None),
                 default=None) if marker_at is None else marker_at
    for f in feats:
        past = marker is not None and f.tpos is not None and f.tpos > marker
        if f.kind not in ("sketch", "work_plane") and f.state is None and f.rec is not None:
            if past:
                f.rolled_back = True
            else:
                f.suppressed = True
        elif past:
            f.rolled_back = True
    # Fusion stores no default body name: a new body is "Body<N>", N counting
    # the bodies made so far (one per selected profile region set)
    if any(f.spec is not None for f in feats):
        n = 0
        later = sorted((f for f in feats if f.rolled_back and f.tpos is not None),
                       key=lambda f: f.tpos)
        for f in sorted((f for f in feats if f.state is not None and not f.suppressed),
                        key=lambda f: f.state) + later:
            if f.kind == "extrude" and f.spec is not None and f.spec.operation == "new":
                n += 1
                if not f.creates or not _plain_name(f.creates):
                    f.creates = f"Body{n}"
            elif f.creates and not _plain_name(f.creates):
                f.creates = None
    # the component these features belong to (None: the root)
    comp = None
    if best is not None:
        cid, is_root = FX.owning_component(ix, best[2])
        if cid is not None and not is_root:
            comp = FX.component_name(ix, cid)
    return feats, sids, comp


def _plain_name(s):
    """A body name a person gave, not an appearance or material id."""
    return not (GUID.match(s) or "_Post20" in s or s.startswith(("Prism", "Generic")))
