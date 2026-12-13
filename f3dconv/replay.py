"""Replay a Fusion design's timeline into a parametric SolidCraft document.

The emitted document has the F3D's own timeline: the same sketches (with the
curves Fusion's region cache holds for each), the same features in the same
order with Fusion's default names (Sketch1, Extrude1, Fillet1, Plane1,
Mirror1, Chamfer1 ...), the extrude distances as the F3D's parameter
expressions, and the bodies named as in the F3D. Where Fusion picks model
topology (a sketch on a face, an extrude from a face, the edges of a fillet or
chamfer, a mirror plane) the replay picks the same topology in the rebuilt
model:

* sketch planes and extents come from the extrude's cached tool solid and
  profile (:mod:`f3dconv.fusion`), placed on the coplanar model face;
* fillet / chamfer edges are the edges whose rounding / bevel surface exists in
  Fusion's final BRep (a chamfer of distance d on edge e makes one exact plane;
  a fillet of radius r one exact cylinder);
* mirror planes are the planes that map the cached mirror input onto a final
  body (or onto the merged body, for a mirror that joins).
"""
from __future__ import annotations

import math
import os
import re

from . import profiles as PR
from . import facerefs as FREF
from . import fusion as F
from . import sketchdb as SD
from .sketch_emit import SketchEmitter
from .fusion import add, cross, dot, mul, norm, sub, unit

TOL = 1e-4          # mm


# ----------------------------------------------------------------------------
# 2D helpers


def _pip(pt, polys):
    """Even-odd point in polygon set."""
    x, y = pt
    inside = False
    for poly in polys:
        n = len(poly)
        for i in range(n):
            x1, y1 = poly[i]
            x2, y2 = poly[(i + 1) % n]
            if (y1 > y) != (y2 > y):
                xi = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
                if xi > x:
                    inside = not inside
    return inside


def _seg_dist(p, a, b):
    ax, ay = a
    bx, by = b
    px, py = p
    dx, dy = bx - ax, by - ay
    L = dx * dx + dy * dy
    t = 0 if L == 0 else max(0, min(1, ((px - ax) * dx + (py - ay) * dy) / L))
    return math.hypot(px - ax - t * dx, py - ay - t * dy)


def _interior_point(polys):
    """A point well inside the region bounded by polys (even-odd)."""
    xs = [p[0] for poly in polys for p in poly]
    ys = [p[1] for poly in polys for p in poly]
    x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
    best, bd = None, -1
    for n in (24, 60, 140):
        for i in range(1, n):
            for j in range(1, n):
                p = (x0 + (x1 - x0) * i / n, y0 + (y1 - y0) * j / n)
                if not _pip(p, polys):
                    continue
                d = min(_seg_dist(p, poly[k], poly[(k + 1) % len(poly)])
                        for poly in polys for k in range(len(poly)))
                if d > bd:
                    best, bd = p, d
        if best is not None and bd > 0.05:
            break
    return best


# ----------------------------------------------------------------------------
# frames


class Frame:
    def __init__(self, origin, x, y):
        self.o, self.x, self.y = tuple(origin), unit(x), unit(y)
        self.n = cross(self.x, self.y)

    def to2(self, p):
        q = sub(p, self.o)
        return (dot(q, self.x), dot(q, self.y))

    def to3(self, uv):
        return add(self.o, add(mul(self.x, uv[0]), mul(self.y, uv[1])))


def _edge_world_pts(e, n=24):
    return F.arc_points(e, n)


def _arc_eval(e):
    """(start, mid, end, center, radius, full) of an arc edge, in its own coords,
    choosing the parameter sense whose ends match the edge's vertices."""
    c = e.curve
    ax = unit(c.major)
    r = c.radius
    by = cross(unit(c.dir), ax)

    def at(t):
        return add(c.point, add(mul(ax, r * math.cos(t)), mul(by, r * math.sin(t))))
    t0, t1 = e.params
    full = norm(sub(e.start, e.end)) < 1e-9
    if full:
        return e.start, None, e.end, c.point, r, True
    for a, b in ((t0, t1), (-t1, -t0)):
        if norm(sub(at(a), e.start)) < 1e-6 and norm(sub(at(b), e.end)) < 1e-6:
            return e.start, at((a + b) / 2), e.end, c.point, r, False
        if norm(sub(at(a), e.end)) < 1e-6 and norm(sub(at(b), e.start)) < 1e-6:
            return e.start, at((a + b) / 2), e.end, c.point, r, False
    return e.start, at((t0 + t1) / 2), e.end, c.point, r, False


def _joined(picks, ends):
    """Whether any two of the picked edges meet (a chain of rounds)."""
    pts = [p for a, b, m in ends for p in (a, b)]
    return any(norm(sub(pts[i], pts[j])) < 1e-4
               for i in range(len(pts)) for j in range(i + 1, len(pts)) if i // 2 != j // 2)


def _pkey(P):
    return tuple(round(c, 6) for c in P)


def _flip_seg(sg):
    return (sg[0], sg[2], sg[1], sg[3], sg[4], sg[5])


def _seg_normal(sg, P):
    """The wall's outward normal at P of a chain segment."""
    if sg[0] == "line":
        return sg[4]
    (cc, _), nm = sg[5], sg[4]
    m = sg[3]
    ax = unit(cross(sub(m, cc), sub(P, cc))) if norm(cross(sub(m, cc), sub(P, cc))) > 1e-12 \
        else None
    w = sub(P, cc)
    if ax is not None:
        w = sub(w, mul(ax, dot(w, ax)))
    rad = unit(w)
    # outward as at the mid: same sense relative to the radial direction
    mr = unit(sub(m, cc))
    return rad if dot(nm, mr) > 0 else mul(rad, -1)


def _extend_seg(sg, L, at_start):
    """The segment run on by L past its start or end (along its line or
    circle)."""
    kind, a, b, m, nw, cyl = sg
    if kind == "line":
        d = unit(sub(b, a))
        return (kind, sub(a, mul(d, L)), b, m, nw, cyl) if at_start else \
            (kind, a, add(b, mul(d, L)), m, nw, cyl)
    cc, R = cyl
    # rotate the end about the circle's axis by L/R
    u, v = sub(a, cc), sub(b, cc)
    ax = unit(cross(sub(m, cc), sub(b, cc))) if not at_start else unit(cross(sub(a, cc), sub(m, cc)))
    th = min(L / max(R, 1e-9), 0.6)

    def rot(w, ang):
        return add(add(mul(w, math.cos(ang)), mul(cross(ax, w), math.sin(ang))),
                   mul(ax, dot(ax, w) * (1 - math.cos(ang))))
    if at_start:
        na = add(cc, rot(u, -th))
        # a new mid between the new start and the end
        return (kind, na, b, add(cc, rot(u, _ang(u, sub(b, cc), ax) / 2 - th / 2)), nw, cyl)
    nb = add(cc, rot(v, th))
    return (kind, a, nb, add(cc, rot(u, (_ang(u, v, ax) + th) / 2)), nw, cyl)


def _ang(u, v, ax):
    a = math.atan2(dot(cross(u, v), ax), dot(u, v))
    return a if a >= 0 else a + 2 * math.pi


def _joint_dir(X, ends):
    """The direction into the picked edge that goes on from X, if any."""
    for a, b, m in ends:
        for P, Q in ((a, b), (b, a)):
            if norm(sub(P, X)) < 1e-4 and norm(sub(Q, X)) > 1e-4:
                return _edge_tangent(P, Q, m)
    return None


def _edge_tangent(P, Q, m):
    """The unit tangent at P of the edge P..Q (mid m), into the edge."""
    u, v = sub(m, P), sub(Q, P)
    nn = cross(u, v)
    if norm(nn) < 1e-9 * max(1.0, norm(u) * norm(v)):
        return unit(v)
    # the circle through P, m, Q
    uu, vv, uv = dot(u, u), dot(v, v), dot(u, v)
    den = 2 * (uu * vv - uv * uv)
    al = vv * (uu - uv) / den
    be = uu * (vv - uv) / den
    C = add(P, add(mul(u, al), mul(v, be)))
    t = unit(cross(nn, sub(P, C)))
    return t if dot(t, u) > 0 else mul(t, -1)


def _near_round(k, pts, r):
    """Whether a round k (axis point, axis, radius, s0, s1, convex) comes
    within reach of a ball of radius r rolled through pts."""
    a, b = add(k[0], mul(k[1], k[3])), add(k[0], mul(k[1], k[4]))
    return min(_seg_dist3(p, a, b) for p in pts) < k[2] + 2 * r


def _seg_dist3(p, a, b):
    ab = sub(b, a)
    L = dot(ab, ab)
    t = 0.0 if L < 1e-18 else max(0.0, min(1.0, dot(sub(p, a), ab) / L))
    return norm(sub(p, add(a, mul(ab, t))))


def _arc_mid(pts):
    """The point halfway along a polyline, by length."""
    if len(pts) < 2:
        return pts[0]
    segs = [norm(sub(pts[i + 1], pts[i])) for i in range(len(pts) - 1)]
    half = sum(segs) / 2
    for i, d in enumerate(segs):
        if half <= d and d > 0:
            return add(pts[i], mul(sub(pts[i + 1], pts[i]), half / d))
        half -= d
    return pts[-1]


def _face_loops_2d(face, to2, n=24):
    polys = []
    for lp in face.loops:
        segs = [_edge_world_pts(e, n) for e, _ in lp]
        # orient each segment so the loop chains end to start
        for i in range(len(segs)):
            nxt = segs[(i + 1) % len(segs)]
            a = segs[i]
            if len(segs) > 1 and min(norm(sub(a[-1], nxt[0])), norm(sub(a[-1], nxt[-1]))) > \
                    min(norm(sub(a[0], nxt[0])), norm(sub(a[0], nxt[-1]))):
                segs[i] = list(reversed(a))
        pts = []
        for seg in segs:
            if pts and norm(sub(seg[0], pts[-1])) > norm(sub(seg[-1], pts[-1])):
                seg = list(reversed(seg))
            pts.extend(seg if not pts else seg[1:])
        polys.append([to2(p) for p in pts])
    return polys


def _polys_area(polys):
    """Even-odd area of a polygon set (outer loops minus their holes)."""
    def signed(poly):
        return 0.5 * sum(poly[i][0] * poly[(i + 1) % len(poly)][1]
                         - poly[(i + 1) % len(poly)][0] * poly[i][1] for i in range(len(poly)))
    total = 0.0
    for poly in polys:
        if len(poly) < 3:
            continue
        a = abs(signed(poly))
        # depth: how many other loops contain one of this loop's points
        depth = sum(1 for q in polys if q is not poly and len(q) >= 3 and _pip(poly[0], [q]))
        total += a if depth % 2 == 0 else -a
    return total


def _on_curve(p, c, tol=1e-6):
    if c.get("type") == "line" or c.get("center_at") is None:
        a, b = c["start_at"], c["end_at"]
        return _seg_dist(p, a, b) < tol
    o = c["center_at"]
    r = c.get("radius") or math.dist(o, c["start_at"])
    if abs(math.dist(p, o) - r) > tol:
        return False
    if c.get("type") == "circle":
        return True
    return _arc_has(c, math.atan2(p[1] - o[1], p[0] - o[0]))


def _arc_span(c):
    o, a, b = c["center_at"], c["start_at"], c["end_at"]
    t0 = math.atan2(a[1] - o[1], a[0] - o[0])
    t1 = math.atan2(b[1] - o[1], b[0] - o[0])
    while t1 <= t0 + 1e-12:
        t1 += 2 * math.pi
    return t0, t1


def _arc_has(c, t, tol=1e-6):
    t0, t1 = _arc_span(c)
    while t < t0 - tol:
        t += 2 * math.pi
    while t > t0 + 2 * math.pi - tol:
        t -= 2 * math.pi
    return t <= t1 + tol


def _is_round(c):
    return c.get("center_at") is not None and c.get("type") != "line"


def _radius(c):
    return c.get("radius") or math.dist(c["center_at"], c["start_at"])


def _crossings(a, b):
    """Intersections of the full lines / circles carrying two sketch curves."""
    if not _is_round(a) and not _is_round(b):
        (x1, y1), (x2, y2) = a["start_at"], a["end_at"]
        (x3, y3), (x4, y4) = b["start_at"], b["end_at"]
        den = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
        if abs(den) < 1e-15:
            return []
        t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / den
        return [(x1 + t * (x2 - x1), y1 + t * (y2 - y1))]
    if _is_round(a) and not _is_round(b):
        a, b = b, a
    if not _is_round(a):                       # line a, circle b
        p, q = a["start_at"], a["end_at"]
        o, r = b["center_at"], _radius(b)
        dx, dy = q[0] - p[0], q[1] - p[1]
        fx, fy = p[0] - o[0], p[1] - o[1]
        A = dx * dx + dy * dy
        B = 2 * (fx * dx + fy * dy)
        C = fx * fx + fy * fy - r * r
        disc = B * B - 4 * A * C
        if A < 1e-18 or disc < -1e-12:
            return []
        disc = math.sqrt(max(disc, 0.0))
        return [(p[0] + t * dx, p[1] + t * dy) for t in ((-B - disc) / (2 * A), (-B + disc) / (2 * A))]
    o1, r1, o2, r2 = a["center_at"], _radius(a), b["center_at"], _radius(b)
    d = math.dist(o1, o2)
    if d < 1e-12 or d > r1 + r2 + 1e-9 or d < abs(r1 - r2) - 1e-9:
        return []
    m = (d * d + r1 * r1 - r2 * r2) / (2 * d)
    h = math.sqrt(max(r1 * r1 - m * m, 0.0))
    ux, uy = (o2[0] - o1[0]) / d, (o2[1] - o1[1]) / d
    bx, by = o1[0] + m * ux, o1[1] + m * uy
    return [(bx - h * uy, by + h * ux), (bx + h * uy, by - h * ux)]


def _profile_poly(ids, curves, n=64, area=None):
    """A SolidCraft profile loop (curve ids, in loop order) as a 2D polygon.
    A profile may use only part of a curve, so each curve is cut between its
    junctions with its neighbours in the loop; for a piece of a full circle
    the way round is the one that gives the profile's `area`."""
    cs = [curves.get(i) for i in ids]
    if not cs or any(c is None or ("start_at" not in c and c.get("type") != "circle")
                     for c in cs):
        return None
    if len(cs) == 1:
        c = cs[0]
        if not _is_round(c):
            return None
        o, r = c["center_at"], _radius(c)
        return [(o[0] + r * math.cos(2 * math.pi * k / (4 * n)),
                 o[1] + r * math.sin(2 * math.pi * k / (4 * n))) for k in range(4 * n)]
    m = len(cs)
    junction = []
    for i in range(m):
        a, b = cs[i], cs[(i + 1) % m]
        cand = [tuple(c[k]) for c in (a, b) for k in ("start_at", "end_at") if c.get(k)]
        cand += _crossings(a, b)
        cand = [p for p in cand if _on_curve(p, a) and _on_curve(p, b)]
        if not cand:
            return None
        if junction and len(cand) > 1:
            cand.sort(key=lambda p: -math.dist(p, junction[-1]))
        junction.append(cand[0])
    free = [i for i in range(m) if cs[(i + 1) % m].get("type") == "circle"]
    best = None
    for mask in range(1 << min(len(free), 6)):
        pts = []
        for i in range(m):
            c = cs[(i + 1) % m]
            p0, p1 = junction[i], junction[(i + 1) % m]
            if not _is_round(c):
                pts.append(p0)
                continue
            o, r = c["center_at"], _radius(c)
            u0 = math.atan2(p0[1] - o[1], p0[0] - o[0])
            u1 = math.atan2(p1[1] - o[1], p1[0] - o[0])
            ccw = u1 - u0
            while ccw <= 1e-12:
                ccw += 2 * math.pi
            if c.get("type") == "circle":
                k = free.index(i)
                sweep = ccw if not (mask >> k) & 1 else ccw - 2 * math.pi
            else:
                sweep = ccw if _arc_has(c, u0 + ccw / 2) else ccw - 2 * math.pi
            pts += [(o[0] + r * math.cos(u0 + sweep * k / n),
                     o[1] + r * math.sin(u0 + sweep * k / n)) for k in range(n)]
        if area is None or not free:
            return pts
        err = abs(_polys_area([pts]) - area)
        if best is None or err < best[0]:
            best = (err, pts)
    return best[1] if best else None


def _circle3(a, b, c):
    """(centre, unit normal, radius) of the circle through three points."""
    ab, ac = sub(b, a), sub(c, a)
    n = cross(ab, ac)
    nn = dot(n, n)
    if nn < 1e-18:
        return None
    t = add(mul(cross(n, ab), dot(ac, ac)), mul(cross(ac, n), dot(ab, ab)))
    ctr = add(a, mul(t, 1 / (2 * nn)))
    return ctr, unit(n), norm(sub(a, ctr))


def _plane_axes(n):
    """Two unit axes spanning the plane with normal n."""
    a = (1.0, 0.0, 0.0) if abs(n[0]) < 0.9 else (0.0, 1.0, 0.0)
    x = unit(cross(a, n))
    return x, cross(n, x)


class _Face2(list):
    """One planar face's loops in 2D (a profile can be several faces)."""


def _body_polys(body, to2, n=24):
    out = []
    for f in body.faces:
        out.extend(_face_loops_2d(f, to2, n))
    return out


# ----------------------------------------------------------------------------
# the replay


class Replay:
    def __init__(self, design: F.Design, d, report):
        self.D = design
        self.d = d
        self.rep = report
        self.cache = design.cache
        self.sketch_name = {}       # sketch id -> SolidCraft sketch name
        self.sketch_frame = {}      # sketch id -> Frame (SolidCraft sketch coords)
        self.sketch_plane = {}      # sketch id -> (n, d) world plane
        self.sketch_regions = {}    # sketch id -> [(seed_world, polys_world_region)]
        self.work_planes = {}       # feature eid -> plane name
        self.mirror_plane = {}      # mirror eid -> (n, d)
        self.final_tori = []
        self.final_planes, self.final_cyls = self._final_geometry()
        self.param_renames = []     # (solidcraft param, Fusion name)
        self.fusion_sketches = set()  # sketch ids drawn from Fusion's entities
        self.emitters = {}            # sketch id -> SketchEmitter (id maps)
        self._ix = None
        self._faceidx = None

    # -- Fusion face / edge references ----------------------------------------
    def _refs_index(self):
        if self._ix is None:
            import zipfile
            from .container import open_f3d
            from .features import Index
            bulk = open_f3d(self.D.path).design.bulk
            self._ix = Index(bulk)
            # the design's own cache blob: the one its records name first
            smb = [n.rsplit("/", 1)[-1] for n in zipfile.ZipFile(self.D.path).namelist()
                   if n.endswith(".smb")]
            own = min(smb, key=lambda n: bulk.find(n.encode("utf-16le")) % (len(bulk) + 1),
                      default=None)
            self._faceidx = FREF.FaceIndex(self.D.path, own)
        return self._ix, self._faceidx

    def bind_tags(self):
        """Cached tools of extrudes past the marker (or otherwise unbound),
        found by the tag their faces carry."""
        from .features import component_lists
        try:
            ix, fi = self._refs_index()
        except Exception:  # noqa: BLE001
            return
        if not fi.tools:
            return
        byrec = {f.rec: f for f in self.D.features if f.rec}
        lists = component_lists(ix)
        if not lists:
            return
        ids = max(lists, key=lambda x: sum(1 for i in x[1] if i in byrec))[1]
        order = [byrec[i] for i in ids if i in byrec and byrec[i].kind == "extrude"]
        known = {}
        for f in order:
            t = FREF.feature_tags(ix, f.rec)
            if len(t) == 1:
                known[f.eid] = next(iter(t))
        tags = FREF.assign_tags([f.eid for f in order], known, fi.tools)
        bound = []
        for f in order:
            if f.eid in self.tool_bodies or f.eid in self.tool_of or f.eid not in tags:
                continue
            got = fi.tools.get(tags[f.eid])
            if not got:
                continue
            tools = [b for b, _ in got]
            prof = next((p for _, p in reversed(got) if p is not None), None)
            self.tool_bodies[f.eid] = tools
            self.tool_of[f.eid] = F.ToolEntry(tools[0], prof, None)
            bound.append(f.name)
        if bound:
            self.rep["tag_bound"] = bound

    def _recipes(self, f, under=None, skip=()):
        """Fusion's recipes for a feature's picked geometry: those under one
        input (`under`), or all of the feature's except under `skip`."""
        if not f.rec:
            return []
        try:
            ix, _ = self._refs_index()
            if under:
                return FREF.input_recipes(ix, under)
            return FREF.feature_recipes(ix, f.rec, skip=skip)
        except Exception:  # noqa: BLE001
            return []

    @staticmethod
    def _face_point(fc):
        """A point well inside a planar face, and its normal."""
        if fc.surface is None or fc.surface.kind != "plane" or not fc.loops:
            return None
        nn = unit(fc.surface.normal)
        if fc.reversed:
            nn = mul(nn, -1)
        o = fc.loops[0][0][0].start
        fr = Frame(o, *_plane_axes(nn))
        ip = _interior_point(_face_loops_2d(fc, fr.to2, 32))
        return None if ip is None else (fr.to3(ip), nn)

    def _ref_face(self, group):
        """(point, normal) on the model face a recipe group names: a point
        inside Fusion's snapshot of that face, preferring one that lies on
        the model as it is now."""
        _, fi = self._refs_index()
        cands = [p for p in (self._face_point(fc) for fc in fi.faces(group)) if p]
        if not cands:
            return None
        for p in cands:
            if self._on_model(p[0]):
                return p
        return cands[0]

    def _ref_edge(self, rc):
        """A point on the edge an edge recipe names (where its first two
        faces meet), and the two faces' normals."""
        _, fi = self._refs_index()
        if len(rc.groups) < 2:
            return None
        fa, fb = fi.faces(rc.groups[0]), fi.faces(rc.groups[1])
        # an edge of one face's snapshot lying in the other's plane (either
        # face may be the planar one)
        for pl_faces, other, swap in ((fa, fb, False), (fb, fa, True)):
            for a in pl_faces:
                if a.surface is None or a.surface.kind != "plane":
                    continue
                n, dd = F.face_plane(a)
                for b in other:
                    for lp in b.loops:
                        for e, _ in lp:
                            pts = _edge_world_pts(e, 8)
                            if all(abs(dot(n, p) - dd) < 1e-4 for p in pts):
                                mid = self._edge_pieces(_edge_world_pts(e, 128)) or \
                                    _arc_mid(pts)
                                na = self._face_point(a)
                                nb = self._face_point(b) if b.surface and \
                                    b.surface.kind == "plane" else None
                                na, nb = na and na[1], nb and nb[1]
                                return (mid, nb, na) if swap else (mid, na, nb)
        # the snapshots do not meet (taken in another state): the model edge
        # lying in both faces' planes
        pa = next((F.face_plane(a) for a in fa if a.surface and a.surface.kind == "plane"), None)
        pb = next((F.face_plane(b) for b in fb if b.surface and b.surface.kind == "plane"), None)
        if pa is None or pb is None or abs(abs(dot(pa[0], pb[0])) - 1) < 1e-6:
            return None
        hits, pairs = [], set()
        for body in self.bodies():
            for e in self.edges(body):
                pts = [tuple(e[k]) for k in ("start", "mid", "end")]
                if all(abs(dot(pl[0], q) - pl[1]) < 1e-4 for pl in (pa, pb) for q in pts):
                    hits.append(tuple(e["mid"]))
                    pairs.add(frozenset(_strip_index(x).split("#[")[0]
                                        for x in _split_top(_strip_index(e["name"]))))
        # one edge, perhaps split into pieces by later features
        if not hits or len(pairs) != 1:
            return None
        return hits, pa[0], pb[0]

    # -- final geometry ------------------------------------------------------
    def _final_geometry(self):
        """Final BRep planes (with their face outline, for containment tests)
        and cylinders (with their extent along the axis)."""
        planes, cyls = [], []
        for b in self.cache.finals:
            for f in b.faces:
                s = f.surface
                if s.kind == "plane":
                    n, dd = F.face_plane(f)
                    u = unit(sub((1, 0, 0), mul(n, n[0]))) if abs(n[0]) < 0.9 else \
                        unit(sub((0, 1, 0), mul(n, n[1])))
                    fr = Frame(mul(n, dd), u, cross(n, u))
                    planes.append((n, dd, fr, _face_loops_2d(f, fr.to2)))
                elif s.kind == "cone":
                    # a cylinder, or a cone (a fillet surface a later chamfer or
                    # draft has tilted): kept with its radius at both ends
                    ax = unit(s.normal)
                    ts = [dot(sub(p, s.point), ax) for p in F.body_points(
                        type("B", (), {"faces": [f]})())]
                    t0, t1 = min(ts), max(ts)
                    k = s.sin_half / s.cos_half if s.cos_half else 0.0
                    cyls.append((s.point, ax, s.radius, t0, t1,
                                 s.radius + k * t0, s.radius + k * t1))
                elif s.kind == "torus":
                    self.final_tori.append((s.point, unit(s.normal), s.major_r, s.minor_r))
        return planes, cyls

    # -- model queries ---------------------------------------------------------
    def bodies(self):
        """The bodies this replay works on: its own component's, where the
        design holds other components with timelines of their own (a copy
        lies on the original, and Fusion's features act in their own
        component)."""
        try:
            r = self.d.cmd.inspect.measure()
            names = [b["name"] for b in r.get("bodies", [])]
        except Exception:  # noqa: BLE001
            return []
        only = getattr(self, "only_component", None)
        skip = getattr(self, "exclude_components", ())
        if not only and not skip:
            return names
        try:
            own = {c["name"]: set(c.get("bodies") or ())
                   for c in self.d.cmd.component.list()["components"]}
        except Exception:  # noqa: BLE001
            return names
        if only:
            return [n for n in names if n in own.get(only, ())]
        drop = set().union(*(own.get(x, set()) for x in skip))
        return [n for n in names if n not in drop]

    def _scope(self, edges):
        """{body: name} for a fillet or chamfer whose picks could snap to a
        coincident edge of another component's body: the one body of this
        replay's that all the picks lie on."""
        if not getattr(self, "only_component", None) and \
                not getattr(self, "exclude_components", ()):
            return {}
        pts = [list(q) for q in edges]
        hits = []
        for b in self.bodies():
            try:
                res = self.d.cmd.inspect.classify_points(body=b, points=pts)["results"]
            except Exception:  # noqa: BLE001
                continue
            if all(x.get("class") == "on" for x in res):
                hits.append(b)
        return {"body": hits[0]} if len(hits) == 1 else {}

    def _new_body_name(self, name):
        """The name a new body gets here: Fusion's, or (as SolidCraft names
        bodies across the whole design, and Fusion per component) the first
        free 'name (k)'; later references to Fusion's name follow it."""
        alias = getattr(self, "body_alias", None)
        if alias is None or not name:
            return name
        try:
            taken = {b["name"] for b in self.d.cmd.inspect.measure().get("bodies", [])}
        except Exception:  # noqa: BLE001
            taken = set()
        out, k = name, 2
        while out in taken:
            out, k = f"{name} ({k})", k + 1
        alias[name] = out
        return out

    def faces(self, body):
        return self.d.cmd.model.faces(body=body)["faces"]

    def edges(self, body):
        return self.d.cmd.model.edges(body=body)["edges"]

    def coplanar_face(self, n, dd, bodies=None, same_normal=None, with_index=False):
        """A (point, body) on a planar model face lying in plane n.x = dd."""
        for b in bodies or self.bodies():
            for f in self.faces(b):
                if f.get("surface_type") != "plane" or not f.get("plane_normal"):
                    continue
                fn = tuple(f["plane_normal"])
                c = dot(fn, n)
                if abs(abs(c) - 1) > 1e-6:
                    continue
                if same_normal is True and c < 0:
                    continue
                if abs(dot(n, f["point"]) - dd) < TOL:
                    if with_index:
                        return f["point"], b, f["index"]
                    return f["point"], b
        return (None, None, None) if with_index else (None, None)

    # -- planning --------------------------------------------------------------
    def order(self):
        feats = [f for f in self.D.features if not f.suppressed]
        if any(f.tpos is not None for f in feats):
            # Fusion's own timeline order; place only what it does not list
            out = sorted((f for f in feats if f.tpos is not None), key=lambda f: f.tpos)
            loose = [f for f in feats if f.tpos is None]
        else:
            out = sorted((f for f in feats if f.state is not None), key=lambda f: f.state)
            loose = [f for f in feats if f.state is None]
        for f in sorted(loose, key=lambda f: f.eid or 0):
            if f.kind == "sketch":
                users = [i for i, g in enumerate(out)
                         if g.kind == "extrude" and g.sketch == f.sketch]
                pos = users[0] if users else len(out)
            elif f.kind == "work_plane":
                before = [i for i, g in enumerate(out)
                          if g.state is not None and (g.eid or 0) < (f.eid or 0)]
                pos = (max(before, key=lambda i: out[i].state) + 1) if before else 0
                users = [i for i, g in enumerate(out)
                         if g.kind == "mirror" and not g.face_ref]
                if users:
                    pos = min(pos, users[0])
            else:
                continue
            out.insert(pos, f)
        return out

    def _bind_seq(self):
        """Newer caches hold one tool body per selected profile: an extrude
        takes as many tool bodies as it has profiles (one for a face
        extrude), then its profile face and any region/reference faces."""
        ex = sorted((f for f in self.D.features if f.kind == "extrude"
                     and f.state is not None and not f.suppressed),
                    key=lambda f: -f.state)
        if not ex:
            # a component pasted as a copy, never computed here: its blob is
            # the history it was copied with, newest first, as its timeline
            ex = sorted((f for f in self.D.features if f.kind == "extrude"
                         and f.tpos is not None), key=lambda f: -f.tpos)
        seq = self.cache.seq
        i = 0
        self.tool_of, self.tool_bodies = {}, {}
        for f in ex:
            n = max(1, len(f.spec.profiles)) if f.spec else 1
            while i < len(seq) and seq[i][0] != "tool":
                i += 1
            tools = []
            while i < len(seq) and seq[i][0] == "tool" and len(tools) < n:
                tools.append(seq[i][1])
                i += 1
            prof = None
            if not f.spec or f.spec.profiles:
                if i < len(seq) and seq[i][0] == "flat":
                    prof = seq[i][1]
                    i += 1
                while i < len(seq) and seq[i][0] == "flat":
                    i += 1
            if tools:
                self.tool_of[f.eid] = F.ToolEntry(tools[0], prof, None)
                self.tool_bodies[f.eid] = tools
        self.snap_of = {}

    def bind_cache(self):
        """Pair extrudes and mirrors (timeline order) with their cache entries."""
        if any(f.spec is not None for f in self.D.features) and \
                not self.cache.snapshots and len(self.cache.tools) != sum(
                    1 for f in self.D.features if f.kind == "extrude" and f.state is not None):
            self._bind_seq()
            self.seq_bound = True
            return
        self.tool_bodies = {}
        ex = sorted((f for f in self.D.features if f.kind == "extrude" and f.state is not None),
                    key=lambda f: -f.state)
        mi = sorted((f for f in self.D.features if f.kind == "mirror" and f.state is not None),
                    key=lambda f: -f.state)
        self.tool_of = {f.eid: t for f, t in zip(ex, self.cache.tools)}
        self.snap_of = {f.eid: s for f, s in zip(mi, self.cache.snapshots)}
        if len(ex) != len(self.cache.tools):
            self.rep["warnings"].append(
                f"{len(ex)} extrudes but {len(self.cache.tools)} cached tool bodies")
        # sketch planes and region sets from each sketch's first extrude
        for f in sorted(ex, key=lambda f: f.state):
            t = self.tool_of.get(f.eid)
            if t is None or t.profile is None:
                continue
            sid = f.sketch
            if sid not in self.sketch_plane:
                self.sketch_plane[sid] = F.face_plane(t.profile.faces[0])
            if t.regions is not None and sid not in self.sketch_regions:
                self.sketch_regions[sid] = (t.regions, t.profile)
        # mirror planes
        cand = []
        for b in self.cache.ref_faces:
            n, dd = F.face_plane(b.faces[0])
            cand.append((n, dd))
        finals = [F.bbox(F.body_points(b)) for b in self.cache.finals]
        for f in mi:
            snap = self.snap_of.get(f.eid)
            if snap is None:
                continue
            bb = F.bbox(F.body_points(snap))
            for n, dd in cand + [F.face_plane(x) for x in snap.faces if x.surface.kind == "plane"]:
                rb = _reflect_bbox(bb, n, dd)
                tgt = rb if f.creates else _union_bbox(bb, rb)
                if rb == bb:
                    continue
                if any(_bbox_eq(tgt, fb) for fb in finals):
                    self.mirror_plane[f.eid] = (n, dd)
                    break
            else:
                self.rep["warnings"].append(f"{f.name}: mirror plane not found")

    # -- sketches --------------------------------------------------------------
    def _region_frame(self, regions, profile, n, dd):
        """Find the Fusion sketch frame mapping region-set coords to world."""
        o = mul(n, dd)
        prof = _key_points(profile)
        reg = _key_points(regions)
        axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1)]
        for u in axes:
            if abs(dot(u, n)) > 1e-9:
                continue
            for v in (cross(n, u), cross(u, n)):
                fr = Frame(o, u, v)
                world = [fr.to3((p[0], p[1])) for p in reg]
                if all(min(norm(sub(q, w)) for w in world) < 1e-5 for q in prof):
                    return fr
        return None

    def _free_name(self, name):
        """Fusion's name for a feature, taken back from a feature SolidCraft
        named on its own (a sketch a command made)."""
        try:
            got = self.d.cmd.timeline.inspect(feature=name)
        except Exception:  # noqa: BLE001
            return
        try:
            # a feature of that name in another component is its own
            # (feature names repeat across components, as in Fusion)
            here = self.d.cmd.component.list().get("active")
            there = ((got or {}).get("definition") or {}).get("component")
            if here is not None and there is not None and there != here:
                return
        except Exception:  # noqa: BLE001
            pass
        k = 1
        while True:
            alt = f"{name}_auto{'' if k == 1 else k}"
            try:
                self.d.cmd.timeline.inspect(feature=alt)
                k += 1
            except Exception:  # noqa: BLE001
                break
        try:
            self.d.cmd.timeline.rename(feature=name, name=alt)
        except Exception:  # noqa: BLE001
            pass

    def sketch(self, f):
        sid = f.sketch
        fsk = (self.D.sketches or {}).get(sid)
        if fsk is not None and fsk.curves:
            n = SD.normal(fsk)
            dd = dot(n, SD.to_world(fsk, (0.0, 0.0)))
            if sid in self.sketch_plane:
                cn, cd = self.sketch_plane[sid]
                if abs(abs(dot(cn, n)) - 1) > 1e-6 or abs(dot(cn, n) * cd - dd) > TOL:
                    self.rep["warnings"].append(f"{f.name}: sketch plane differs from cache")
            self.sketch_plane[sid] = (n, dd)
        if sid not in self.sketch_plane:
            self.rep["warnings"].append(f"{f.name}: no cached profile; sketch skipped")
            return
        n, dd = self.sketch_plane[sid]
        name = f.name
        self._free_name(name)
        pt, body, idx = self.coplanar_face(n, dd, same_normal=True, with_index=True)
        named = {((0, 0, 1), (1, 0, 0), (0, 1, 0)): "XY", ((0, 1, 0), (1, 0, 0), (0, 0, -1)): "XZ",
                 ((1, 0, 0), (0, 1, 0), (0, 0, 1)): "YZ"}
        if pt is not None:
            self.d.cmd.sketch.create(plane={"face": list(pt), "body": body, "index": idx},
                                     name=name, project_edges=False)
        elif fsk is not None:
            ex, ey = SD.axes(fsk)
            key = (tuple(round(x) for x in n), tuple(round(x) for x in ex),
                   tuple(round(x) for x in ey))
            exact = all(abs(a - round(a)) < 1e-12 for a in n + ex + ey)
            o = SD.to_world(fsk, (0.0, 0.0))
            if exact and key in named and norm(o) < 1e-9:
                self.d.cmd.sketch.create(plane=named[key], name=name)
            else:
                self.d.cmd.sketch.create(plane={"origin": list(o), "x_dir": list(ex),
                                                "y_dir": list(ey)}, name=name)
        elif abs(abs(n[2]) - 1) < 1e-9 and abs(dd) < TOL and n[2] > 0:
            self.d.cmd.sketch.create(plane="XY", name=name)
        else:
            o = mul(n, dd)
            u = (1, 0, 0) if abs(n[0]) < 0.9 else (0, 1, 0)
            u = unit(sub(u, mul(n, dot(u, n))))
            v = cross(n, u)
            self.d.cmd.sketch.create(plane={"origin": list(o), "x_dir": list(u),
                                            "y_dir": list(v)}, name=name)
        pl = self.d.cmd.timeline.inspect(feature=name)["definition"]["plane"]
        if isinstance(pl, dict) and "plane" in pl:
            pl = pl["plane"]
        std = {"XY": ((1, 0, 0), (0, 1, 0)), "XZ": ((1, 0, 0), (0, 0, -1)),
               "YZ": ((0, 1, 0), (0, 0, 1))}
        if isinstance(pl, dict) and "x_dir" in pl:
            fr = Frame(pl.get("origin", (0, 0, 0)), pl["x_dir"], pl["y_dir"])
        elif isinstance(pl, (str, dict)) and str(
                pl.get("name") if isinstance(pl, dict) else pl).upper() in std:
            fr = Frame((0, 0, 0), *std[str(pl.get("name") if isinstance(pl, dict) else pl).upper()])
        else:
            if pl not in (None, "XY"):
                self.rep["warnings"].append(f"{name}: sketch frame {pl!r} not read; XY assumed")
            fr = Frame((0, 0, 0), (1, 0, 0), (0, 1, 0))
        self.sketch_name[sid] = name
        self.sketch_frame[sid] = fr

        # Fusion's region set for this sketch (profile seeds for its extrudes)
        regs = self.sketch_regions.get(sid)
        edges = []
        if regs is not None:
            regions, profile = regs
            rf = self._region_frame(regions, profile, n, dd)
            if rf is None:
                self.rep["warnings"].append(f"{name}: region frame not matched; using profile")
                regs = None
            else:
                xf = lambda p: rf.to3((p[0], p[1]))   # noqa: E731
                for face in regions.faces:
                    for lp in face.loops:
                        for e, _ in lp:
                            edges.append((e, xf))
                self.sketch_regions[sid] = [
                    (face, xf) for face in regions.faces]
        if regs is None:
            t = next((self.tool_of[g.eid] for g in self.D.features
                      if g.kind == "extrude" and g.sketch == sid and g.eid in self.tool_of), None)
            if t is not None and t.profile is not None:
                for face in t.profile.faces:
                    for lp in face.loops:
                        for e, _ in lp:
                            edges.append((e, lambda p: p))
                self.sketch_regions[sid] = [(face, lambda p: p) for face in t.profile.faces]

        if fsk is not None and fsk.curves:
            # Fusion's own sketch: entities, constraints, dimensions
            self.fusion_sketches.add(sid)
            em = SketchEmitter(self.d, fsk, name, fr, self.D.param_names or {}, self.rep)
            res = em.run()
            self.emitters[sid] = em
            self.param_renames += em.renames
            self.rep["sketches"].append(res)
            for w in res["warnings"]:
                self.rep["warnings"].append(f"{name}: {w}")
            return
        seen = set()
        nlines = narcs = 0
        for e, xf in edges:
            if e.curve is not None and e.curve.kind == "circle":
                s, m, t, c, r, full = _arc_eval(e)
                s2, t2, c2 = fr.to2(xf(s)), fr.to2(xf(t)), fr.to2(xf(c))
                if full:
                    key = ("c", round(c2[0], 5), round(c2[1], 5), round(r, 5))
                    if key in seen:
                        continue
                    seen.add(key)
                    self.d.cmd.sketch.circle.center(center=list(c2), radius=r)
                else:
                    m2 = fr.to2(xf(m))
                    key = ("a",) + tuple(sorted([(round(s2[0], 5), round(s2[1], 5)),
                                                 (round(t2[0], 5), round(t2[1], 5))])) + (
                        round(m2[0], 4), round(m2[1], 4))
                    if key in seen:
                        continue
                    seen.add(key)
                    self.d.cmd.sketch.arc.three_point(start=list(s2), through=list(m2),
                                                      end=list(t2))
                narcs += 1
            else:
                a, b = fr.to2(xf(e.start)), fr.to2(xf(e.end))
                key = ("l",) + tuple(sorted([(round(a[0], 5), round(a[1], 5)),
                                             (round(b[0], 5), round(b[1], 5))]))
                if key in seen:
                    continue
                seen.add(key)
                self.d.cmd.sketch.line(points=[list(a), list(b)])
                nlines += 1
        self.d.cmd.sketch.solve()
        self.rep["sketches"].append({"name": name, "lines": nlines, "arcs": narcs})

    def _profile_seeds(self, sketch, prof2, loose=False, as_index=False):
        """Seeds for the SolidCraft profiles that together make Fusion's
        profile: every profile inside it, when their areas add up to it.
        loose: if none add up, every profile inside it (self.loose_area
        then holds the area they make and the area wanted)."""
        try:
            ins = self.d.cmd.sketch.inspect(sketch=sketch)
        except Exception:  # noqa: BLE001
            return None
        curves = {c["id"]: c for c in ins.get("curves", [])}
        # prof2: a body's faces (each its own loops), or one loop set
        faces = prof2 if prof2 and isinstance(prof2[0], _Face2) else [prof2]
        want = sum(_polys_area(fc) for fc in faces)

        def inside(p):
            return any(_pip(p, fc) for fc in faces)
        picked, total = [], 0.0
        shapes = []                          # (profile, polygons or None)
        for pr in ins.get("profiles", []):
            area = pr.get("area_mm2", 0.0)
            poly = _profile_poly(pr.get("curves", []), curves, area=area)
            if poly and not pr.get("holes") and \
                    abs(_polys_area([poly]) - area) > max(5e-3 * area, 1e-4):
                poly = None                  # the curve list is not one clean loop
            polys = [poly] if poly else None
            for h in (pr.get("holes") or []) if polys else []:
                hp = _profile_poly(h if isinstance(h, list) else h.get("curves", []), curves)
                if hp:
                    polys.append(hp)
            shapes.append((pr, polys))
        cands = []
        valid = [(pr, polys) for pr, polys in shapes if polys and abs(
            _polys_area(polys) - pr.get("area_mm2", 0.0)) <= max(5e-3 * pr.get("area_mm2", 0.0), 1e-4)]
        for pr, polys in shapes:
            c = pr.get("centroid_sketch")
            area = pr.get("area_mm2", 0.0)
            ip = None
            good = any(pr is q for q, _ in valid)
            if good:
                ip = tuple(c) if c and _pip(c, polys) else _interior_point(polys)
            if (ip is None or not inside(ip)) and c is not None:
                # a centroid stands in, unless it is plainly another profile's
                if any(q is not pr and _pip(tuple(c), qp) for q, qp in valid):
                    continue
                ip = tuple(c)
            if ip is not None and inside(ip):
                cands.append((pr["index"] if as_index else list(ip), area))
        # the profiles whose areas add up to Fusion's: the largest are kept,
        # the rest searched (a bent region's centroid can sit in another)
        tol = max(2e-3 * want, 2e-3)
        cands = [c for c in cands if c[1] <= want + tol]
        cands.sort(key=lambda x: -x[1])
        k = min(len(cands), 16)
        fixed, free = cands[:len(cands) - k], cands[len(cands) - k:]
        base = sum(a for _, a in fixed)
        best = None
        for mask in range(1 << k):
            tot = base + sum(free[i][1] for i in range(k) if mask >> i & 1)
            err = abs(tot - want)
            if err <= tol and (best is None or err < best[0] - 1e-9):
                best = (err, mask)
        if best is None:
            if loose and cands:
                self.loose_area = (sum(a for _, a in cands), want)
                return [p for p, _ in cands]
            return None
        picked = [p for p, _ in fixed] + [free[i][0] for i in range(k) if best[1] >> i & 1]
        return picked or None

    # -- extrude ---------------------------------------------------------------
    def extrude(self, f):
        """An extrude, with the inputs Fusion keeps as parameters even when
        they change nothing (a 0° taper, a 0 mm offset) as SolidCraft
        parameters too, so each of Fusion's dN has its place."""
        solid = self.d.cmd.solid
        plain = solid.extrude
        extra = {}
        if f.params.get("TaperAngle"):
            extra["taper"] = _signed(f.params["TaperAngle"])
        if f.params.get("Side1Offset"):
            extra["to_offset"] = _signed(f.params["Side1Offset"])
        if f.params.get("ProfileOffset") and _num(f.params["ProfileOffset"]) == 0:
            extra["start_offset"] = _signed(f.params["ProfileOffset"])

        def extrude(**kw):
            if kw.get("name") != f.name or not extra:
                return plain(**kw)
            add = {k: v for k, v in extra.items() if k not in kw and
                   (k != "to_offset" or "to" in kw) and
                   (k != "taper" or not kw.get("thin"))}
            if not add:
                return plain(**kw)
            try:
                return plain(**kw, **add)
            except Exception:  # noqa: BLE001 - as it was, without them
                return plain(**kw)

        solid.extrude = extrude
        try:
            return self._extrude(f)
        finally:
            solid.extrude = plain

    def _extrude(self, f):
        if f.spec is not None and f.name in self.rep.get("tag_bound", []):
            # tools found by tag: if they do not fit the sketch as it is now,
            # build as with nothing cached
            why = []
            try:
                ok = self._extrude_spec(f, why)
            except Exception as e:  # noqa: BLE001
                ok, why = False, [str(e)[:120]]
            if not ok:
                self.tool_bodies.pop(f.eid, None)
                self.tool_of.pop(f.eid, None)
                self.rep["tag_bound"].remove(f.name)
                if self._extrude_spec(f, []):
                    self.rep["warnings"].append(f"{f.name}: Fusion's cached tool did not fit "
                                                f"({'; '.join(why)[:100]}); built without it")
                    return
                self.rep["warnings"].append(f"{f.name}: not built ({'; '.join(why)[:120]})")
                return
            if f.spec.operation == "cut":
                self._fix_empty_cut(f)
            return
        if f.spec is not None and getattr(self, "seq_bound", False):
            why = []
            if self._extrude_spec(f, why):
                return
            self.rep["warnings"].append(f"{f.name}: decoded extrude not used ({'; '.join(why) or '?'})")
        t = self.tool_of.get(f.eid)
        sid = f.sketch
        if t is None or sid not in self.sketch_frame:
            self.rep["warnings"].append(f"{f.name}: no tool/sketch; skipped")
            return
        n, dd = self.sketch_plane[sid]
        fr = self.sketch_frame[sid]
        # extents along the sketch normal
        s = [dot(n, p) - dd for p in F.body_points(t.tool)]
        s0, s1 = min(s), max(s)
        if abs(s1) >= abs(s0):
            direction, near, far = "positive", s0, s1
        else:
            direction, near, far = "negative", s1, s0
        # profile regions -> seed points in sketch coords
        prof2 = _body_polys(t.profile, fr.to2)
        seeds = []
        for face, xf in self.sketch_regions.get(sid, []):
            polys = _face_loops_2d(face, lambda p: fr.to2(xf(p)))
            ip = _interior_point(polys)
            if ip is not None and _pip(ip, prof2):
                seeds.append(list(ip))
        if not seeds:
            ip = _interior_point(prof2)
            seeds = [list(ip)] if ip else []
        if sid in self.fusion_sketches:
            better = self._profile_seeds(self.sketch_name[sid], prof2)
            if better:
                seeds = better
        kw = {"sketch": self.sketch_name[sid], "profiles": [{"point": p} for p in seeds],
              "direction": direction, "name": f.name}
        expr = f.params.get("AlongDistance")
        span = abs(far - near)
        if abs(near) > TOL:
            fn = mul(n, 1)
            pt, body = self.coplanar_face(fn, dd + near)
            if pt is not None:
                kw["from_"] = list(pt)
            else:
                kw["start_offset"] = f"{near:.6g} mm"
        parts = [(getattr(self, "body_alias", None) or {}).get(self.D.bodies[g], self.D.bodies[g])
                 for g in f.guids if g in self.D.bodies and self.D.bodies[g] != f.creates]
        if f.creates:
            kw["operation"] = "new"
            kw["body_name"] = self._new_body_name(f.creates)
            kw["distance"] = _mag(expr) if expr else f"{span:.6g} mm"
        else:
            # cut or join: is the tool's interior inside existing material?
            seed3 = fr.to3(seeds[0]) if seeds else None
            cls_in = []
            if seed3 is not None:
                probe = add(seed3, mul(n, near + (far - near) * 0.37))
                for b in (parts or self.bodies()):
                    try:
                        r = self.d.cmd.inspect.classify_points(body=b, points=[list(probe)])
                        if r["results"][0]["class"] == "inside":
                            cls_in.append(b)
                    except Exception:  # noqa: BLE001
                        pass
            op = "cut" if cls_in else "join"
            kw["operation"] = op
            if not parts:
                parts = cls_in if cls_in else self._touching(t.tool)
            if parts:
                kw["participants"] = parts
            if expr:
                kw["distance"] = _mag(expr)
            elif op == "cut":
                kw["through_all"] = True
            else:
                kw["distance"] = f"{span:.6g} mm"
        self.d.cmd.solid.extrude(**kw)
        self.rep["features"].append(f.name)

    def _spec_profiles(self, f, sid, regions=True):
        """Fusion's selected regions as SolidCraft curve loops, or None when
        a curve they name is gone from the sketch (edited since)."""
        em = self.emitters.get(sid)
        fsk = (self.D.sketches or {}).get(sid)
        if em is None or fsk is None:
            return None
        by_pid = {getattr(c, "pid", None): c for c in fsk.curves.values()}
        out = []
        for top in f.spec.profiles:
            for rg in ((top.regions if regions else None) or [top]):
                loops = []
                for lp in rg.loops:
                    ids = []
                    for lc in lp.curves:
                        c = by_pid.get(lc.pid)
                        cid = em.cv.get(c.id) if c is not None else None
                        if cid is None:
                            return None
                        if cid not in ids:
                            ids.append(cid)
                    loops.append({"curves": ids, "outer": lp.outer})
                out.append({"loops": loops})
        return out

    def _extrude_spec(self, f, why=None):
        """Drive an extrude from its decoded record: profiles, operation,
        extent, direction and start. Returns False to fall back."""
        sp = f.spec
        sid = self._spec_sketch(f)
        tools = self.tool_bodies.get(f.eid, [])
        expr = f.params.get("AlongDistance")
        val = _num(expr) if expr else None
        why = why if why is not None else []
        if not sp.profiles:
            ok = self._extrude_face(f, tools, expr)
            if not ok:
                why.append("face extrude: no start face found")
            return ok
        if sid not in self.sketch_frame:
            why.append(f"sketch {sid} not built")
            return False
        fr = self.sketch_frame[sid]
        # with nothing cached to check them against, only the selected
        # profiles' own boundaries (their stored sub-regions do not always
        # add up to them)
        profs = self._spec_profiles(f, sid, regions=bool(tools))
        if profs is None and tools:
            seeds = self._cached_seeds(f, sid, fr)
            if not seeds:
                why.append("profile curves missing, cached profile not matched")
                return False
            profs = [{"point": p} for p in seeds]
            self.rep["warnings"].append(f"{f.name}: profile names edited curves; "
                                        "picked by Fusion's cached profile")
        if profs is None and not tools:
            profs = self._region_seeds(f, sid)
            if not profs:
                why.append("profile curves missing and nothing cached")
                return False
        if profs and isinstance(profs[0], dict) and "loops" in profs[0]:
            seeds = self._check_loops(f, sid, fr, profs)
            if seeds:
                profs = [{"point": p} for p in seeds]
        sv = self._tool_side(f, sid, tools)
        if sv is None:
            sv = 1 if dot(sp.direction, fr.n) >= 0 else -1
            sv *= 1 if (val or 0) >= 0 else -1
            if sp.operation == "cut":
                # Fusion's cuts run into the material, against the sketch
                # normal (so every cached cut does); checked once built
                sv = -sv
        kw = {"sketch": self.sketch_name[sid], "profiles": profs, "name": f.name}
        if sp.extent == "distance":
            if val is None:
                why.append("no distance")
                return False
            if sp.symmetric:
                kw["direction"] = "symmetric"
                tot = self._tool_span(tools, sp.direction)
                kw["convention"] = ("legacy_per_side" if tot is not None
                                    and abs(tot - 2 * abs(val)) < 1e-3 else "total_distance")
            else:
                kw["direction"] = "positive" if sv > 0 else "negative"
            kw["distance"] = _mag(expr)
        elif sp.extent == "through_all":
            kw["direction"] = "positive" if sv > 0 else "negative"
            kw["through_all"] = True
        else:
            kw["direction"] = "positive" if sv > 0 else "negative"
            # to an object: the face Fusion's cached tool ends on
            far = self._tool_far(f, sid, tools, sv)
            if far is not None:
                kw["to"] = list(far[0])
            else:
                # nothing cached: the face Fusion's reference names
                ref = None
                for rc in self._recipes(f, skip={sp.from_ref} if sp.from_ref else ()):
                    if rc.kind == "face":
                        ref = self._ref_face(rc.groups[0])
                        if ref:
                            break
                if ref:
                    kw["to"] = list(ref[0])
                else:
                    kw["to_next"] = True
            off = f.params.get("Side1Offset")
            if off and abs(_num(off)) > 1e-12:
                kw["to_offset"] = off
        if sp.start == "offset" and f.params.get("ProfileOffset"):
            off = f.params["ProfileOffset"]
            sk = (self.D.sketches or {}).get(sid)
            if sk is not None and dot(SD.normal(sk), fr.n) < 0:
                off = f"-({off})"
            kw["start_offset"] = off
        elif sp.start == "entity":
            ref = None
            for rc in self._recipes(f, under=sp.from_ref):
                if rc.kind == "face":
                    ref = self._ref_face(rc.groups[0])
                    if ref:
                        break
            if not ref:
                why.append("starts from an entity: its face was not found")
                return False
            kw["from_"] = list(ref[0])
            off = f.params.get("ProfileOffset")
            if off and abs(_num(off)) > 1e-12:
                kw["start_offset"] = off
        if sp.operation == "new":
            kw["operation"] = "new"
            if f.creates:
                kw["body_name"] = self._new_body_name(f.creates)
        else:
            kw["operation"] = sp.operation
        try:
            try:
                self.d.cmd.solid.extrude(**kw)
            except Exception:  # noqa: BLE001
                if "to" not in kw:
                    raise
                # no model face there: Fusion's object was a face it made
                # itself, so give the length the tool shows
                far = self._tool_far(f, sid, tools, sv)
                kw.pop("to")
                kw["distance"] = f"{far[1]:.9g} mm"
                self.d.cmd.solid.extrude(**kw)
                self.rep["warnings"].append(f"{f.name}: to-object face not found; "
                                            "extruded the cached tool's length")
        except Exception as e:  # noqa: BLE001
            if "point" in str(profs[0]) or "profile" not in str(e):
                raise
            if not tools:
                # nothing cached (the feature is past the marker): the
                # regions Fusion stored, drawn from the sketch as it is now
                idx = self._region_seeds(f, sid)
                if not idx:
                    raise
                kw["profiles"] = idx
                self.d.cmd.solid.extrude(**kw)
                self.rep["warnings"].append(f"{f.name}: stored regions re-found in the "
                                            f"edited sketch ({str(e)[:80]})")
                self.rep["features"].append(f.name)
                return True
            # Fusion's stored regions no longer cut this sketch the way it
            # draws now, or name more than one profile: pick by Fusion's
            # cached profile face instead
            idx = self._region_indices(f, sid, fr, profs) if "are bounded" in str(e) else None
            seeds = None if idx else self._cached_seeds(f, sid, fr)
            if not idx and not seeds and f.state is None:
                # past the marker, sketch edited since: the regions inside
                # the profile Fusion last cached
                seeds = self._cached_seeds(f, sid, fr, loose=True)
            if not seeds and not idx:
                raise
            kw["profiles"] = idx or [{"point": p} for p in seeds]
            self.d.cmd.solid.extrude(**kw)
            self.rep["warnings"].append(f"{f.name}: regions picked by Fusion's cached profile "
                                        f"({str(e)[:90]})")
        if sp.operation == "cut" and not tools and f.state is None:
            self._fix_empty_cut(f)
        self.rep["features"].append(f.name)
        return True

    def _fix_empty_cut(self, f):
        """A cut built with nothing cached to show its side that takes no
        material is turned the other way (Fusion refuses a cut that misses)."""
        try:
            w = self.d.cmd.timeline.inspect(feature=f.name).get("warning") or ""
            if "removes no material" not in w:
                return
            ext = self.d.cmd.timeline.inspect(feature=f.name)["definition"].get("extent", {})
            cur = ext.get("direction", "positive")
            other = {"positive": "negative", "negative": "positive"}.get(cur)
            if other is None:
                return
            self.d.cmd.timeline.edit(feature=f.name, set={"extent": {"direction": other}})
            w2 = self.d.cmd.timeline.inspect(feature=f.name).get("warning") or ""
            if "removes no material" in w2:
                self.d.cmd.timeline.edit(feature=f.name, set={"extent": {"direction": cur}})
                self.rep["warnings"].append(f"{f.name}: the cut removes no material either way")
            else:
                self.rep["warnings"].append(f"{f.name}: cut turned to the side it removes "
                                            "material on (nothing cached shows its side)")
        except Exception:  # noqa: BLE001
            pass

    def _spec_sketch(self, f):
        """The sketch an extrude's profile lies in: of the decoded ids, the
        one whose plane holds Fusion's cached profile face (any sketch's
        plane that does, if neither)."""
        sks = self.D.sketches or {}
        cands = [i for i in (f.spec.sketch, f.sketch) if i in sks]
        t = self.tool_of.get(f.eid)
        fc = None
        if t is not None and t.profile is not None:
            fc = next((x for x in t.profile.faces
                       if x.surface is not None and x.surface.kind == "plane"), None)
        if fc is None:
            return cands[0] if cands else f.sketch
        n = unit(fc.surface.normal)
        h = dot(n, fc.loops[0][0][0].start)

        def holds(i):
            sk = sks[i]
            sn = SD.normal(sk)
            return (abs(abs(dot(sn, n)) - 1) < 1e-6
                    and abs(dot(sn, n) * dot(sn, SD.to_world(sk, (0.0, 0.0))) - h) < 1e-3)
        for i in cands:
            if holds(i):
                return i
        other = [i for i in sks if holds(i) and i in self.sketch_frame]
        if other:
            self.rep["warnings"].append(f"{f.name}: profile lies in sketch {other[0]}, "
                                        f"not the decoded {cands}")
            return other[0]
        return cands[0] if cands else f.sketch

    def _region_indices(self, f, sid, fr, profs):
        """Where a stored region's curves bound several SolidCraft profiles:
        one of them per region, the set whose areas add up to Fusion's
        cached profile, as profile indices."""
        t = self.tool_of.get(f.eid)
        if t is None or t.profile is None:
            return None
        want = sum(_polys_area(_face_loops_2d(fc, fr.to2, 128)) for fc in t.profile.faces)
        try:
            ins = self.d.cmd.sketch.inspect(sketch=self.sketch_name[sid])
        except Exception:  # noqa: BLE001
            return None
        by_set = {}
        for pr in ins.get("profiles", []):
            ids = set(pr.get("curves", []))
            for h in pr.get("holes") or []:
                ids |= set(h if isinstance(h, list) else h.get("curves", []))
            by_set.setdefault(frozenset(ids), []).append((pr["index"], pr.get("area_mm2", 0.0)))
        choices = []
        for pf in profs:
            c = by_set.get(frozenset(x for lp in pf["loops"] for x in lp["curves"]))
            if not c:
                return None
            choices.append(c)
        best = None

        def walk(i, used, tot):
            nonlocal best
            if i == len(choices):
                err = abs(tot - want)
                if best is None or err < best[0]:
                    best = (err, list(used))
                return
            for k, a in choices[i]:
                if k not in used:
                    used.append(k)
                    walk(i + 1, used, tot + a)
                    used.pop()
        n = 1
        for c in choices:
            n *= len(c)
        if n > 20000:
            return None
        walk(0, [], 0.0)
        if best is None or best[0] > max(2e-3 * want, 2e-3):
            return None
        return best[1]

    def _check_loops(self, f, sid, fr, profs):
        """Fusion's stored regions can be older than its sketch. If the
        profiles they name here do not add up to the area of Fusion's
        cached profile face, the seeds that do are returned instead."""
        t = self.tool_of.get(f.eid)
        if t is None or t.profile is None:
            return None
        want = sum(_polys_area(_face_loops_2d(fc, fr.to2, 128)) for fc in t.profile.faces)
        try:
            ins = self.d.cmd.sketch.inspect(sketch=self.sketch_name[sid])
        except Exception:  # noqa: BLE001
            return None
        by_set = {}
        for pr in ins.get("profiles", []):
            ids = set(pr.get("curves", []))
            for h in pr.get("holes") or []:
                ids |= set(h if isinstance(h, list) else h.get("curves", []))
            by_set.setdefault(frozenset(ids), []).append(pr.get("area_mm2", 0.0))
        got = 0.0
        for pf in profs:
            ids = frozenset(c for lp in pf["loops"] for c in lp["curves"])
            areas = by_set.get(ids)
            if not areas or len(areas) > 1:
                return None               # SolidCraft will say what is wrong
            got += areas[0]
        if abs(got - want) <= max(2e-3 * want, 2e-3):
            return None
        seeds = self._cached_seeds(f, sid, fr)
        if seeds:
            self.rep["warnings"].append(
                f"{f.name}: Fusion's stored regions add up to {got:.3f} mm2, its "
                f"profile is {want:.3f} mm2; picked by the cached profile")
        return seeds

    def _region_seeds(self, f, sid):
        """Seeds for the SolidCraft profiles that fill the regions Fusion
        stored, drawn from the sketch's curves as they are now (as Fusion
        re-finds a profile after the sketch is edited)."""
        fsk = (self.D.sketches or {}).get(sid)
        em = self.emitters.get(sid)
        if fsk is None or em is None:
            return None
        by_pid = {getattr(c, "pid", None): c for c in fsk.curves.values()}
        faces, seen = [], []
        for top in f.spec.profiles:
            pp = PR.profile_polys(top, by_pid)
            if pp is None:
                return None
            fc = _Face2([[tuple(em.xy(q)) for q in poly] for poly, _ in pp])
            # the same region selected twice counts once
            key = (round(_polys_area(fc), 3), tuple(round(v, 2) for v in fc[0][0]))
            if any(abs(key[0] - k[0]) < 1e-3 and _pip(fc[0][0], g) or k == key
                   for k, g in seen):
                continue
            seen.append((key, fc))
            faces.append(fc)
        if not faces:
            return None
        self.loose_area = None
        seeds = self._profile_seeds(self.sketch_name[sid], faces, loose=True, as_index=True)
        if seeds and self.loose_area:
            got, want = self.loose_area
            self.rep["warnings"].append(
                f"{f.name}: the sketch changed after this feature; its stored regions "
                f"({want:.2f} mm2) re-found only approximately ({got:.2f} mm2)")
        return seeds

    def _cached_seeds(self, f, sid, fr, loose=False):
        t = self.tool_of.get(f.eid)
        if t is None or t.profile is None:
            return None
        faces = [_Face2(_face_loops_2d(fc, fr.to2, 128)) for fc in t.profile.faces]
        self.loose_area = None
        seeds = self._profile_seeds(self.sketch_name[sid], faces, loose=loose)
        if seeds and loose and self.loose_area:
            got, want = self.loose_area
            if abs(got - want) > max(2e-3 * want, 2e-3):
                self.rep["warnings"].append(
                    f"{f.name}: the sketch changed after Fusion cached this feature; the "
                    f"profiles inside its cached profile ({want:.2f} mm2) make {got:.2f} mm2")
        return seeds

    def _tool_far(self, f, sid, tools, sv):
        """(point on the far face, length) of Fusion's cached tool: the
        centre of its planar face furthest along the extrude."""
        if not tools or sid not in self.sketch_frame:
            return None
        fr = self.sketch_frame[sid]
        n = mul(fr.n, sv)
        best = None
        for t in tools:
            for fc in t.faces:
                if fc.surface is None or fc.surface.kind != "plane":
                    continue
                if abs(abs(dot(unit(fc.surface.normal), n)) - 1) > 1e-6:
                    continue
                pts = [p for lp in fc.loops for e, _ in lp for p in (e.start, e.end)]
                if not pts:
                    continue
                h = dot(n, pts[0])
                if best is None or h > best[0] + TOL:
                    c = tuple(sum(p[k] for p in pts) / len(pts) for k in range(3))
                    best = (h, c, fc)
        if best is None:
            return None
        h0 = min(dot(n, p) for t in tools for p in F.body_points(t))
        fc = best[2]
        polys = _face_loops_2d(fc, Frame(best[1], fr.x, fr.y).to2, 32)
        ip = _interior_point(polys)
        pt = Frame(best[1], fr.x, fr.y).to3(ip) if ip else best[1]
        return pt, best[0] - h0

    def _tool_side(self, f, sid, tools):
        """+1 / -1: the side of the start plane (the sketch plane moved by
        its offset) Fusion's cached tool lies on, along SolidCraft's sketch
        normal; None if it straddles the plane or there is no tool."""
        if not tools or sid not in self.sketch_frame:
            return None
        fr = self.sketch_frame[sid]
        d0 = dot(fr.n, fr.o)
        off = f.params.get("ProfileOffset") if f.spec.start == "offset" else None
        sk = (self.D.sketches or {}).get(sid)
        if off and sk is not None:
            # Fusion's offset runs along its own sketch normal
            d0 += _num(off) * (1 if dot(SD.normal(sk), fr.n) >= 0 else -1)
        s = [dot(fr.n, p) - d0 for t in tools for p in F.body_points(t)]
        lo, hi = min(s), max(s)
        if lo > -TOL and hi > TOL:
            return 1
        if hi < TOL and lo < -TOL:
            return -1
        return None

    def _tool_span(self, tools, v):
        if not tools:
            return None
        s = [dot(v, p) for t in tools for p in F.body_points(t)]
        return max(s) - min(s)

    def _extrude_face(self, f, tools, expr):
        """An extrude of a model face (no sketch profile). Fusion's cached
        tool starts on that face: of its two caps across the extrude, the
        one lying on the model. If neither does here, the face is drawn in a
        sketch of its own and that is extruded, so the feature stays."""
        if not tools and expr:
            return self._extrude_ref_face(f, expr)
        if not tools or not expr:
            return False
        v = unit(f.spec.direction)
        picks, fallback = [], []
        for t in tools:
            caps = []
            for fc in t.faces:
                if fc.surface is None or fc.surface.kind != "plane":
                    continue
                nn = unit(fc.surface.normal)
                if abs(abs(dot(nn, v)) - 1) > 1e-6:
                    continue
                o = fc.loops[0][0][0].start
                fr = Frame(o, *_plane_axes(nn))
                ip = _interior_point(_face_loops_2d(fc, fr.to2, 32))
                if ip is None:
                    continue
                caps.append((fc, fr, fr.to3(ip), dot(v, o)))
            if len(caps) < 2:
                return False
            caps.sort(key=lambda c: c[3])
            on = [c for c in caps if self._on_model(c[2])]
            if len(on) == 1:
                picks.append(list(on[0][2]))
            else:
                # the cap the tool grows away from: Fusion's v points along it
                fallback.append((caps[0], caps[-1][3] - caps[0][3]))
        if fallback and not picks:
            return self._extrude_face_sketch(f, fallback, expr)
        if not picks:
            return False
        kw = {"faces": picks, "distance": _mag(expr), "name": f.name,
              "operation": f.spec.operation}
        r = self.d.cmd.solid.extrude(**kw)
        self._name_face_sketch(f, r)
        self.rep["features"].append(f.name)
        return True

    def _name_face_sketch(self, f, r):
        """A face extrude in SolidCraft draws the face in a sketch of its own,
        which takes the next free SketchN: a name Fusion gives a sketch of its
        own later on. Named after the extrude instead (Fusion has no sketch
        there)."""
        try:
            fid = (r or {}).get("feature")
            sk = (self.d.cmd.timeline.inspect(feature=fid).get("definition") or {}).get("sketch")
            if sk is None:
                return
            name = f"{f.name} face"
            self._free_name(name)
            self.d.cmd.timeline.rename(feature=sk, name=name)
        except Exception:  # noqa: BLE001
            pass

    def _extrude_ref_face(self, f, expr):
        """A face extrude with nothing cached: the face Fusion's reference
        names. Fusion's direction is the face's outward normal; a negative
        distance runs into the body."""
        sp = f.spec
        ref = None
        for rc in self._recipes(f, under=sp.from_ref) if sp.from_ref else []:
            if rc.kind == "face":
                ref = self._ref_face(rc.groups[0])
                if ref:
                    break
        if not ref:
            return False
        val = _num(expr)
        out = dot(unit(sp.direction), ref[1]) >= 0
        pos = (val >= 0) == out
        if sp.operation == "cut":
            pos = False          # into the body
        r = self.d.cmd.solid.extrude(faces=[list(ref[0])], distance=_mag(expr),
                                     direction="positive" if pos else "negative",
                                     name=f.name, operation=sp.operation)
        self._name_face_sketch(f, r)
        if sp.operation == "cut":
            self._fix_empty_cut(f)
        self.rep["features"].append(f.name)
        return True

    def _on_model(self, p):
        for b in self.bodies():
            try:
                r = self.d.cmd.inspect.classify_points(body=b, points=[list(p)])
                if r["results"][0]["class"] == "on":
                    return True
            except Exception:  # noqa: BLE001
                pass
        return False

    def _extrude_face_sketch(self, f, caps, expr):
        (fc, fr, ip, _), span = caps[0]
        name = f"{f.name} face"
        self._free_name(name)
        self.d.cmd.sketch.create(plane={"origin": list(fr.o), "x_dir": list(fr.x),
                                        "y_dir": list(fr.y)}, name=name)
        self._draw_face(fc, fr)
        self.d.cmd.sketch.finish()
        side = "positive" if dot(unit(f.spec.direction), fr.n) >= 0 else "negative"
        self.d.cmd.solid.extrude(sketch=name, profiles=[{"point": list(fr.to2(ip))}],
                                 distance=_mag(expr), direction=side, name=f.name,
                                 operation=f.spec.operation)
        self.rep["features"].append(f.name)
        self.rep["warnings"].append(f"{f.name}: its model face is not on the model here; "
                                    "extruded Fusion's face from a sketch")
        return True

    def _draw_face(self, fc, fr):
        cmd = self.d.cmd.sketch
        for lp in fc.loops:
            for e, _ in lp:
                c = e.curve
                a, b = list(fr.to2(e.start)), list(fr.to2(e.end))
                if c is not None and c.kind in ("circle", "ellipse") and c.major is not None:
                    pts = F.arc_points(e, 4)
                    if norm(sub(e.start, e.end)) < 1e-9:
                        o = fr.to2(c.point)
                        cmd.circle.center(center=list(o), radius=c.radius)
                    else:
                        cmd.arc.three_point(start=a, through=list(fr.to2(pts[2])), end=b)
                elif c is not None and c.kind == "spline":
                    pts = F.arc_points(e, 48)
                    cmd.spline.control_point(points=[list(fr.to2(p)) for p in pts], degree=1)
                else:
                    cmd.line(points=[a, b])

    def _touching(self, tool):
        bb = F.bbox(F.body_points(tool))
        out = []
        for b in self.bodies():
            try:
                m = self.d.cmd.inspect.measure(bodies=[b])
                mb = m["bodies"][0]["bbox"]
                lo, hi = mb["min"], mb["max"]
            except Exception:  # noqa: BLE001
                continue
            if all(lo[i] <= bb[i][1] + TOL and hi[i] >= bb[i][0] - TOL for i in range(3)):
                out.append(b)
        return out

    # -- fillet / chamfer --------------------------------------------------------
    def _edge_candidates(self, bodies=None):
        for b in bodies or self.bodies():
            faces = {f["name"]: f for f in self.faces(b)}
            for e in self.edges(b):
                a, c, m = e["start"], e["end"], e["mid"]
                if norm(sub(mul(add(a, c), 0.5), m)) > 1e-6 or norm(sub(a, c)) < 1e-9:
                    continue          # not a straight edge
                names = [_strip_index(x) for x in _split_top(e["name"])]
                if len(names) != 2 or names[0] not in faces or names[1] not in faces:
                    continue
                f1, f2 = faces[names[0]], faces[names[1]]
                if not f1.get("plane_normal") or not f2.get("plane_normal"):
                    continue
                yield b, e, f1, f2

    def _circle_candidates(self, bodies=None):
        """Circular edges where a planar face meets a cylinder (coaxial with the
        plane's normal): (body, edge, plane face, cylinder face)."""
        for b in bodies or self.bodies():
            faces = {f["name"]: f for f in self.faces(b)}
            for e in self.edges(b):
                names = [_strip_index(x) for x in _split_top(e["name"])]
                if len(names) != 2 or names[0] not in faces or names[1] not in faces:
                    continue
                fa, fb = faces[names[0]], faces[names[1]]
                if fa.get("surface_type") == "cylinder" and fb.get("plane_normal"):
                    fa, fb = fb, fa
                if not (fa.get("plane_normal") and fb.get("surface_type") == "cylinder"):
                    continue
                cyl = fb.get("cylinder") or {}
                ax = unit(tuple(cyl.get("axis", (0, 0, 0))))
                if norm(ax) < 0.5 or abs(abs(dot(ax, tuple(fa["plane_normal"]))) - 1) > 1e-7:
                    continue
                yield b, e, fa, fb, tuple(cyl["origin"]), ax, cyl["radius"]

    def _match_cone(self, origin, ax, level, r_at_level, level2, r_at_level2):
        """Is there a final cone on this axis through (level, r) and (level2, r2)?"""
        for p, cax, rr, t0, t1, r0, r1 in self.final_cyls:
            if abs(r0 - r1) < TOL or abs(abs(dot(cax, ax)) - 1) > 1e-7:
                continue
            q = sub(origin, p)
            if norm(sub(q, mul(cax, dot(q, cax)))) > TOL:
                continue
            # radius as a function of the position along cax
            k = (r1 - r0) / (t1 - t0) if t1 != t0 else 0.0

            def rad(t):
                return r0 + k * (t - t0)
            a = dot(sub(add(origin, mul(ax, level)), p), cax)
            c = dot(sub(add(origin, mul(ax, level2)), p), cax)
            if abs(rad(a) - r_at_level) < TOL and abs(rad(c) - r_at_level2) < TOL:
                return True
        return False

    def _match_plane(self, m, off, probes=()):
        """Is plane (m, off) a final face plane whose face contains a probe?"""
        for fn, fd, fr, polys in self.final_planes:
            c = dot(fn, m)
            if abs(abs(c) - 1) < 1e-7 and abs(off * (1 if c > 0 else -1) - fd) < TOL:
                if not probes or any(_pip(fr.to2(q), polys) for q in probes):
                    return True
        return False

    def chamfer(self, f):
        """Pick the edges whose bevel plane is in the final BRep. Equal-distance
        chamfers use `Distance`; two-distance ones `Distance 1` / `Distance 2`
        (setback on the first / second face, tried both ways round)."""
        if "Distance" in f.params:
            pairs = [(_num(f.params["Distance"]),) * 2]
        else:
            a, b = _num(f.params.get("Distance 1")), _num(f.params.get("Distance 2"))
            pairs = [(a, b), (b, a)]
        picks, flips = [], []
        parts = [self.D.bodies[g] for g in f.guids if g in self.D.bodies]
        for b, e, f1, f2 in self._edge_candidates(parts or None):
            u = unit(sub(e["end"], e["start"]))
            n1, n2 = tuple(f1["plane_normal"]), tuple(f2["plane_normal"])
            if abs(abs(dot(n1, n2)) - 1) < 1e-9:
                continue
            m0 = tuple(e["mid"])
            t1 = unit(cross(n1, u))
            t2 = unit(cross(n2, u))
            hit = None
            for k, (d1, d2) in enumerate(pairs):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        p1 = add(m0, mul(t1, s1 * d1))
                        p2 = add(m0, mul(t2, s2 * d2))
                        mm = unit(cross(sub(p2, p1), u))
                        if norm(mm) < 0.5:
                            continue
                        off = dot(mm, p1)
                        if abs(abs(dot(mm, n1)) - 1) < 1e-7 or abs(abs(dot(mm, n2)) - 1) < 1e-7:
                            continue
                        a, c2 = tuple(e["start"]), tuple(e["end"])
                        probes = [add(mul(add(p1, p2), 0.5), mul(sub(c2, a), q))
                                  for q in (-0.4, -0.2, 0.0, 0.2, 0.4)]
                        if self._match_plane(mm, off, probes) and \
                                not self._plane_in_model(mm, off, b):
                            hit = k
            if hit is not None:
                picks.append(list(m0))
                flips.append(hit)
        # circular edges (a plane meeting a cylinder): the bevel is a cone
        for b, e, fp, fc, org, ax, R in self._circle_candidates(parts or None):
            m0 = tuple(e["mid"])
            level = dot(sub(m0, org), ax)
            # which way along the axis the cylinder runs from this edge
            side = dot(sub(tuple(fc["point"]), org), ax) - level
            sgn = 1 if side > 0 else -1
            hit = None
            for k, (d1, d2) in enumerate(pairs):
                # d_plane: radial setback on the plane, d_cyl: axial on the cylinder
                for d_plane, d_cyl in ((d1, d2), (d2, d1)):
                    for rs in (-1, 1):
                        if self._match_cone(org, ax, level, R + rs * d_plane,
                                            level + sgn * d_cyl, R):
                            hit = k
            if hit is not None and list(m0) not in picks:
                picks.append(list(m0))
                flips.append(hit)
        if not picks:
            if self._chamfer_refs(f):
                return
            self.rep["warnings"].append(f"{f.name}: no edges matched")
            return
        kw = {"edges": picks, "name": f.name}
        if "Distance" in f.params:
            kw["distance"] = _mag(f.params["Distance"])
        else:
            kw["distance"] = _mag(f.params["Distance 1"])
            kw["distance2"] = _mag(f.params["Distance 2"])
            if flips and all(x == 1 for x in flips):
                kw["flip"] = True
        self.d.cmd.solid.chamfer(**kw, **({} if "body" in kw else self._scope(kw.get("edges", []))))
        self.rep["features"].append(f.name)
        self.rep.setdefault("edges", {})[f.name] = [[round(c, 4) for c in q] for q in picks]

    def _edge_pieces(self, poly, tol=0.02):
        """Midpoints of the model edges lying along a Fusion edge (sampled
        as `poly`): SolidCraft may split one Fusion edge into several."""
        def dist(p):
            return min(_seg_dist3(p, poly[i], poly[i + 1]) for i in range(len(poly) - 1))
        out = []
        for body in self.bodies():
            try:
                edges = self.edges(body)
            except Exception:  # noqa: BLE001
                continue
            for e in edges:
                if all(dist(tuple(e[k])) < tol for k in ("start", "mid", "end")):
                    out.append(tuple(e["mid"]))
        return out or None

    def _recipe_edges(self, f):
        """[(point, first face faces up less)] on the edges Fusion's edge
        recipes name (an edge split by later features: every piece)."""
        out = []
        for rc in self._recipes(f):
            if rc.kind != "edge":
                continue
            hit = self._ref_edge(rc)
            if hit is None:
                self.rep["warnings"].append(f"{f.name}: edge {rc.groups[:2]} not found")
                continue
            mid, na, nb = hit
            fl = (na[2] < nb[2] - 1e-9) if na and nb else None
            for q in (mid if isinstance(mid, list) else [mid]):
                out.append(([round(c, 9) for c in q], fl))
        return out

    def _chamfer_refs(self, f):
        """Chamfer the edges Fusion's edge recipes name; where SolidCraft
        refuses (the bevel's contact line runs off a short face, which
        Fusion's runs past), the edges it accepts natively and the rest as
        Fusion's bevel, a triangle cut along each edge."""
        try:
            return self._chamfer_refs_native(f)
        except Exception as e:  # noqa: BLE001
            if "not supported" not in str(e) and "SMLib" not in str(e):
                raise
            return self._chamfer_emulate(f, e)

    def _chamfer_emulate(self, f, err):
        rec = self._recipe_edges(f)
        picks = [q for q, _ in rec]
        fl_of = {tuple(q): fl for q, fl in rec}
        two = "Distance" not in f.params
        d1 = _num(f.params["Distance 1"] if two else f.params["Distance"])
        d2 = _num(f.params["Distance 2"]) if two else d1
        base = {"distance": _mag(f.params["Distance 1"] if two else f.params["Distance"]),
                "tangent_chain": False}
        if two:
            base["distance2"] = _mag(f.params["Distance 2"])
        ok = []
        for q in picks:
            for flip in ((False, True) if two else (False,)):
                if self._dry("solid.chamfer", {"edges": [q], **base, "flip": flip}):
                    ok.append((q, flip))
                    break
        # one flip for every edge SolidCraft takes: the commonest
        if ok:
            fl = sum(1 for _, x in ok if x) * 2 > len(ok)
            ok = [q for q, x in ok if x == fl]
            while ok and not self._dry("solid.chamfer", {"edges": ok, **base, "flip": fl}):
                ok.pop()
        rest = [q for q in picks if q not in ok]
        ends = self._edge_ends(picks)
        plans = [(q, self._chamfer_shape(q, d1, d2, fl_of.get(tuple(q)), ends)) for q in rest]
        if not all(pl for _, pl in plans) and not ok:
            raise err
        if ok:
            self.d.cmd.solid.chamfer(edges=ok, name=f.name, **base, flip=fl, **self._scope(ok))
        k, left = 0, []
        for i, (q, pl) in enumerate(plans):
            if not pl:
                left.append(q)
                continue
            nm = f.name if not ok and k == 0 else f"{f.name} ({k + (2 if ok else 1)})"
            cp = self.d.cmd.edit.checkpoint()["checkpoint"]
            try:
                self._chamfer_by_profile(nm, pl)
                k += 1
            except Exception as e2:  # noqa: BLE001
                self.d.cmd.edit.restore_checkpoint(checkpoint=cp)
                left.append(q)
                self.rep["warnings"].append(f"{f.name}: Fusion's bevel of the edge at "
                                            f"{[round(c, 3) for c in q]} not built "
                                            f"({str(e2)[:160]})")
        if k:
            self.rep["warnings"].append(
                f"{f.name}: {k} edge(s) SolidCraft cannot chamfer (the bevel runs past a short "
                f"face) built as Fusion's bevel, a triangle cut along the edge")
        if left:
            self.rep["warnings"].append(f"{f.name}: {len(left)} of {len(picks)} edges left "
                                        f"sharp: {[[round(c, 3) for c in q] for q in left]}")
        self.rep["features"].append(f.name)
        self.rep.setdefault("edges", {})[f.name] = ok + [q for q, pl in plans if pl]
        return True

    def _chamfer_shape(self, q, d1, d2, first_lower, ends):
        """Fusion's bevel of the straight edge at q between two planes:
        (mid, along, T1, T2, body, start plane, end plane), T1 on Fusion's
        first face (the one facing up less when first_lower)."""
        es, body = self._chain_edges([q])
        if not es:
            return None
        e, fa, fb = es[0]
        if not (fa.get("plane_normal") and fb.get("plane_normal")):
            return None
        a, b, m = tuple(e["start"]), tuple(e["end"]), tuple(e["mid"])
        u = unit(sub(b, a))
        if norm(cross(sub(m, a), u)) > 1e-6:
            return None
        na, nb = unit(tuple(fa["plane_normal"])), unit(tuple(fb["plane_normal"]))
        if first_lower is not None and (na[2] < nb[2] - 1e-9) != first_lower:
            fa, fb, na, nb = fb, fa, nb, na
        ws = []
        for n in (na, nb):
            w = unit(cross(n, u))
            if not self._inside(body, sub(add(m, mul(w, 0.05)), mul(n, 0.01))):
                w = mul(w, -1)
            ws.append(w)
        # a convex edge only: the bevel takes material away
        if not self._inside(body, add(m, mul(add(ws[0], ws[1]), 0.01))):
            return None
        T1, T2 = add(m, mul(ws[0], d1)), add(m, mul(ws[1], d2))
        others = [x for x in ends if norm(sub(x[2], m)) > 1e-3]
        pa = self._round_end(body, a, mul(u, -1), others, (fa, fb))
        pb = self._round_end(body, b, u, others, (fa, fb))
        return (m, u, T1, T2, body, pa, pb)

    def _chamfer_by_profile(self, name, pl):
        m, u, T1, T2, body, pa, pb = pl
        xd = unit(sub(T1, m))
        yd = cross(u, xd)

        def to2(w):
            q = sub(w, m)
            return [round(dot(q, xd), 9), round(dot(q, yd), 9)]
        sk = f"{name} profile"
        self._free_name(sk)
        cmd = self.d.cmd.sketch
        cmd.create(plane={"origin": list(m), "x_dir": list(xd), "y_dir": list(yd)}, name=sk)
        l1 = cmd.line(points=[to2(T1), to2(m)], infer=False, connect=False)["created"]["curves"][0]
        l2 = cmd.line(points=[f"{l1}.end", to2(T2)], infer=False, connect=False)["created"]["curves"][0]
        cmd.line(points=[f"{l2}.end", f"{l1}.start"], infer=False, connect=False)
        cmd.finish()
        seed = mul(add(add(sub(T1, m), sub(T2, m)), (0, 0, 0)), 1 / 3)
        ext = {"from_": {"plane": {"origin": list(pa[0]), "normal": list(pa[1])}},
               "to": {"plane": {"origin": list(pb[0]), "normal": list(pb[1])}}}
        self.d.cmd.solid.extrude(sketch=sk, profiles=[{"point": to2(add(m, seed))}], **ext,
                                 operation="cut", name=name)
        w = str(self.d.cmd.timeline.inspect(feature=name).get("warning") or "")
        if "no material" in w:
            raise RuntimeError("it removes no material")
        self.rep["features"].append(name)

    def _chamfer_refs_native(self, f):
        """Chamfer the edges Fusion's edge recipes name. Fusion's first
        distance runs along the recipe's first face; SolidCraft's along the
        face that faces up most unless flipped."""
        picks, flips = [], []
        for q, fl in self._recipe_edges(f):
            picks.append(q)
            if fl is not None:
                flips.append(fl)
        if not picks:
            return False
        kw = {"edges": picks, "name": f.name, "tangent_chain": False}
        if "Distance" in f.params:
            kw["distance"] = _mag(f.params["Distance"])
        else:
            kw["distance"] = _mag(f.params["Distance 1"])
            kw["distance2"] = _mag(f.params["Distance 2"])
            # Fusion's first face is the recipe's first; try that way round
            # first, then the other (one flip serves every edge)
            first = bool(flips) and sum(flips) * 2 > len(flips)
            for flip in (first, not first):
                kw["flip"] = flip
                try:
                    self.d.cmd.solid.chamfer(**kw, **({} if "body" in kw else self._scope(kw.get("edges", []))))
                    break
                except Exception:  # noqa: BLE001
                    if flip != first:
                        raise
            if flip != first or (flips and any(flips) and not all(flips)):
                self.rep["warnings"].append(f"{f.name}: distances set the other way round "
                                            "from the recipe's first face")
            self.rep["features"].append(f.name)
            self.rep.setdefault("edges", {})[f.name] = picks
            return True
        self.d.cmd.solid.chamfer(**kw, **({} if "body" in kw else self._scope(kw.get("edges", []))))
        self.rep["features"].append(f.name)
        self.rep.setdefault("edges", {})[f.name] = picks
        return True

    def _plane_in_model(self, m, off, body):
        for x in self.faces(body):
            if x.get("surface_type") != "plane" or not x.get("plane_normal"):
                continue
            c = dot(tuple(x["plane_normal"]), m)
            if abs(abs(c) - 1) < 1e-7 and abs(dot(m, x["point"]) - off) < TOL:
                return True
        return False

    def fillet(self, f):
        r = _num(f.params.get("Radius"))
        picks = []
        for b, e, f1, f2 in self._edge_candidates():
            u = unit(sub(e["end"], e["start"]))
            n1, n2 = tuple(f1["plane_normal"]), tuple(f2["plane_normal"])
            c = dot(n1, n2)
            m0 = tuple(e["mid"])
            hit = False
            for s1 in (1, -1):
                for s2 in (1, -1):
                    den = 1 + s1 * s2 * c
                    if abs(den) < 1e-9:
                        continue
                    ctr = sub(m0, mul(add(mul(n1, s1), mul(n2, s2)), r / den))
                    for p, ax, rr, t0, t1, r0, r1 in self.final_cyls:
                        if abs(abs(dot(ax, u)) - 1) > 1e-7:
                            continue
                        q = sub(ctr, p)
                        tq = dot(q, ax)
                        if norm(sub(q, mul(ax, tq))) > TOL:
                            continue
                        if abs(r0 - r1) < TOL:            # cylinder
                            if abs(rr - r) < TOL and t0 - TOL <= tq <= t1 + TOL:
                                hit = True
                        elif abs(r0 - r) < TOL or abs(r1 - r) < TOL:   # tilted later
                            hit = True
            if hit:
                picks.append(list(m0))
        for q in self._round_edges(r):
            if all(norm(sub(q, x)) > 1e-6 for x in picks):
                picks.append(q)
        if not picks:
            # nothing in the final B-rep shows it: the edges Fusion's
            # recipes name
            picks = [q for q, _ in self._recipe_edges(f)]
            if picks:
                self.rep["warnings"].append(f"{f.name}: edges taken from Fusion's edge "
                                            "references (no trace in the final B-rep)")
        if not picks:
            self.rep["warnings"].append(f"{f.name}: no edges matched")
            return
        rad = _mag(f.params["Radius"])
        try:
            runouts = self._runout_plans(f.name, picks, _num(rad))
        except Exception as e:  # noqa: BLE001
            runouts = []
            self.rep["warnings"].append(f"{f.name}: its run-outs not worked out ({str(e)[:120]})")
        try:
            self.d.cmd.solid.fillet(edges=picks, radius=rad, name=f.name, **self._scope(picks))
            for i, pl in enumerate(runouts):
                nm = f"{f.name} (run-out {i + 1})"
                cp = self.d.cmd.edit.checkpoint()["checkpoint"]
                try:
                    self._fillet_by_profile(nm, pl, rad, cut_only=True)
                except Exception as e3:  # noqa: BLE001
                    self.d.cmd.edit.restore_checkpoint(checkpoint=cp)
                    self.rep["warnings"].append(f"{f.name}: its run-out past "
                                                f"{[round(c, 3) for c in pl[11]]} not built "
                                                f"({str(e3)[:160]})")
            if runouts:
                self.rep["warnings"].append(
                    f"{f.name}: Fusion's ball runs on past {len(runouts)} free end(s) along "
                    f"the tangent of its path; built as the round's corner along that line")
        except Exception as e:  # noqa: BLE001
            if "not supported" not in str(e) and "SMLib" not in str(e):
                raise
            # keep the edges SolidCraft can round; name the rest
            # Fusion's references name every edge of the round: no tangent
            # propagation here, so one refused edge does not take the rest
            one = {"radius": rad, "tangent_chain": False}
            ends0 = self._edge_ends(picks)
            if _joined(picks, ends0) and self._fillet_past_ends(f.name, picks, rad):
                self.rep["features"].append(f.name)
                self.rep.setdefault("edges", {})[f.name] = [[round(c, 4) for c in q]
                                                            for q in picks]
                return
            ok = [p for p in picks if self._dry("solid.fillet", {"edges": [p], **one})]
            while ok and not self._dry("solid.fillet", {"edges": ok, **one}):
                ok.pop()
            rest = [p for p in picks if p not in ok]
            # Fusion's round of each refused edge, cut (or added) exactly as
            # its final B-rep has it
            ends = self._edge_ends(picks)
            plans = [(p, self._fillet_shape(p, r, ends) or self._fillet_arc_shape(p, r, ends))
                     for p in rest]
            # a round SolidCraft makes beside one it refuses ends square on a
            # cap of its own, leaving a wedge where Fusion's two meet on their
            # mitre: those neighbours are built the same way as the refused
            # ones, so each pair meets on the mitre plane
            def ends_of(q):
                return next((e[:2] for e in ends if norm(sub(e[2], tuple(q))) < 1e-3), ())
            near = [q for q in ok if any(norm(sub(A, B)) < 1e-4 for p in rest
                                         for A in ends_of(q) for B in ends_of(p))]
            moved = []
            for q in near:
                # (straight ones only: turned tools meeting on a mitre do not
                # survive SolidCraft's booleans)
                pl = self._fillet_shape(q, r, ends)
                if pl and all(x for _, x in plans):
                    plans.append((q, pl))
                    ok.remove(q)
                    moved.append(q)
            # the turned rounds SolidCraft makes beside a refused one: their
            # shape, for the sliver between the cap SolidCraft ends them on and
            # Fusion's mitre
            caps = []
            pairs = []
            k = 0
            pre_done = False
            for q in ok:
                if any(norm(sub(A, B)) < 1e-4 for p in rest
                       for A in ends_of(q) for B in ends_of(p)):
                    pl = self._fillet_arc_shape(q, r, ends)
                    if pl:
                        caps.append((q, pl))
                        prt = [p for p, x in plans if x and x[0] == "arc" and any(
                            norm(sub(A, B)) < 1e-4 for A in ends_of(q) for B in ends_of(p))]
                        if len(prt) == 1:
                            pairs.append((q, prt[0]))
            # two turned rounds meeting on a mitre: one corner profile swept
            # along both edges, mitred where they meet
            for q, p in pairs:
                if q not in ok or len(ok) < 2:
                    continue
                cp0 = self.d.cmd.edit.checkpoint()["checkpoint"]
                okq = [x for x in ok if x != q]
                try:
                    self.d.cmd.solid.fillet(edges=okq, radius=rad, tangent_chain=False,
                                            name=f.name, **self._scope(okq))
                except Exception:  # noqa: BLE001
                    self.d.cmd.edit.restore_checkpoint(checkpoint=cp0)
                    continue
                if self._round_chain(f"{f.name} (2)", [q, p], ends, rad):
                    ok = okq
                    plans = [(x, pl) for x, pl in plans if x != p]
                    caps = [(x, pl) for x, pl in caps if x != q]
                    k += 2
                    pre_done = True
                else:
                    self.d.cmd.edit.restore_checkpoint(checkpoint=cp0)
            if not ok and not all(pl for _, pl in plans):
                raise
            names = iter(([] if pre_done else [f.name]) +
                         [f"{f.name} ({i})" for i in range(3 if pre_done else 2, 99)])
            # every edge Fusion rounds as SolidCraft cannot: all of them as one
            # tool, each piece ending on the mitre with the next, so the rounds
            # meet as Fusion's do
            whole = [(p, self._fillet_shape(p, r, ends) or self._fillet_arc_shape(p, r, ends))
                     for p in picks] if ok and _joined(picks, ends) else plans
            if ok and whole is not plans and all(pl for _, pl in whole) and \
                    (self._round_chain(f.name, picks, ends, rad) or
                     self._round_all(f.name, whole, rad)):
                ok, plans, k = [], [], len(whole)
                self.rep["warnings"].append(
                    f"{f.name}: SolidCraft cannot round {len(rest)} of its {len(picks)} edges "
                    f"(Fusion's ball rolls past a short face); all built as Fusion's exact "
                    f"round, profiles cut along the edges")
            if ok and not pre_done:
                self.d.cmd.solid.fillet(edges=ok, radius=rad, tangent_chain=False,
                                        name=next(names), **self._scope(ok))
            for p, pl in sorted(plans, key=lambda x: bool(x[1]) and x[1][0] == "arc"):
                if not pl:
                    continue
                nm = next(names)
                cp = self.d.cmd.edit.checkpoint()["checkpoint"]
                try:
                    if pl[0] == "arc":
                        self._fillet_by_revolve(nm, pl, rad)
                    else:
                        self._fillet_by_profile(nm, pl, rad)
                    k += 1
                except Exception as e2:  # noqa: BLE001
                    self.d.cmd.edit.restore_checkpoint(checkpoint=cp)
                    if p in moved:
                        cp2 = self.d.cmd.edit.checkpoint()["checkpoint"]
                        try:    # SolidCraft's own round of it, as before
                            self.d.cmd.solid.fillet(edges=[p], radius=rad,
                                                    tangent_chain=False, name=nm,
                                                    **self._scope([p]))
                            k += 1
                            continue
                        except Exception:  # noqa: BLE001
                            self.d.cmd.edit.restore_checkpoint(checkpoint=cp2)
                    plans = [(q, None if q == p else x) for q, x in plans]
                    self.rep["warnings"].append(f"{f.name}: Fusion's round of the edge at "
                                                f"{[round(c, 3) for c in p]} not built "
                                                f"({str(e2)[:160]})")
            for q, pl in caps:
                built = [p for p, x in plans if x]
                for X, Y in ((pl[6], pl[7]), (pl[7], pl[6])):
                    if not any(norm(sub(X, B)) < 1e-4 for p in built for B in ends_of(p)):
                        continue
                    m = next((e[2] for e in ends if norm(sub(e[2], tuple(q))) < 1e-3), None)
                    if m is None:
                        continue
                    d = mul(_edge_tangent(X, Y, m), -1)
                    nm = pl[9] if X == pl[6] else pl[10]
                    if norm(sub(nm[0], X)) > 1e-6 or abs(dot(unit(nm[1]), d)) > 1 - 1e-9:
                        continue    # its end is not a mitre: no sliver
                    self._round_sliver(next(names), pl, X, d, nm[1], rad)
            left = [[round(c, 3) for c in p] for p, pl in plans if pl is None]
            if k:
                self.rep["warnings"].append(
                    f"{f.name}: {k} edge(s) SolidCraft cannot round (Fusion's ball rolls past "
                    f"a short face) built as Fusion's exact round, a profile cut along the edge")
            if left:
                self.rep["warnings"].append(f"{f.name}: {len(left)} of {len(picks)} edges left "
                                            f"sharp, SolidCraft cannot round them: {left} "
                                            f"({str(e)[:100]})")
            picks = ok + [p for p, pl in plans if pl]
        self.rep["features"].append(f.name)
        self.rep.setdefault("edges", {})[f.name] = [[round(c, 4) for c in q] for q in picks]

    def _model_edge(self, p):
        """The model edge whose midpoint is nearest p: (start, end)."""
        best = None
        for b in self.bodies():
            for e in self.edges(b):
                d = norm(sub(tuple(e["mid"]), tuple(p)))
                if best is None or d < best[0]:
                    best = (d, tuple(e["start"]), tuple(e["end"]))
        return None if best is None or best[0] > 1e-3 else best[1:]

    def _fillet_shape(self, p, r, ends=()):
        """Fusion's round of the straight edge at p between two planes, as
        its rolling ball makes it: (axis point, axis, u1, u2, convex, s0, s1)
        - the cylinder, the unit directions from its axis to the two lines
        where it touches the planes, whether it takes material away, and its
        run along the axis (the edge's). Checked against a cylinder of
        Fusion's final B-rep where one is left."""
        best = None
        for bname, e, f1, f2 in self._edge_candidates():
            dd = norm(sub(tuple(e["mid"]), tuple(p)))
            if dd < 1e-3 and (best is None or dd < best[0]):
                best = (dd, e, f1, f2, bname)
        if best is None:
            return None
        _, e, f1, f2, body = best
        a, b = tuple(e["start"]), tuple(e["end"])
        ax = unit(sub(b, a))
        n1, n2 = unit(tuple(f1["plane_normal"])), unit(tuple(f2["plane_normal"]))
        c = dot(n1, n2)
        if abs(1 + c) < 1e-9 or abs(1 - c) < 1e-9:
            return None
        m = tuple(e["mid"])

        def off(w):
            return norm(sub(w, mul(ax, dot(w, ax))))
        # Fusion's own cylinder: where the ball rolls past a short face it
        # touches a plane beyond the edge's own faces
        fusion = None
        for q, cax, rr, t0, t1, r0, r1 in self.final_cyls:
            if abs(abs(dot(cax, ax)) - 1) > 1e-6 or abs(rr - r) > 1e-6 or abs(r0 - r1) > 1e-6:
                continue
            w = sub(q, m)
            o = sub(q, mul(ax, dot(w, ax)))
            d = off(sub(o, m))
            if d < 2 * r + 1e-6 and (fusion is None or d < fusion[0]):
                fusion = (d, o)
        if fusion is None:        # the rolling ball on the edge's own faces
            # convex where the other face falls away below each plane
            sgn = 1 if dot(sub(tuple(f2["centroid"]), m), n1) < 0 else -1
            o = sub(m, mul(add(n1, n2), sgn * r / (1 + c)))
            planes = [(n1, tuple(f1["centroid"])), (n2, tuple(f2["centroid"]))]
        else:
            o = fusion[1]
            planes = []
            for b2 in self.bodies():
                for fc in self.faces(b2):
                    n = fc.get("plane_normal")
                    if not n or abs(dot(unit(tuple(n)), ax)) > 1e-6:
                        continue
                    n = unit(tuple(n))
                    # Fusion's ball touches to within a micron or so
                    if abs(abs(dot(sub(o, tuple(fc["centroid"])), n)) - r) < 2e-3:
                        planes.append((n, tuple(fc["centroid"])))
            # the edge's own faces first, then the nearest others
            own = [x for x in planes if any(norm(sub(x[0], nn)) < 1e-6 for nn in (n1, n2))]
            rest = sorted((x for x in planes if x not in own),
                          key=lambda x: norm(sub(x[1], m)))
            planes = own + rest
            uniq = []
            for x in planes:
                if all(norm(sub(x[0], y[0])) > 1e-6 for y in uniq):
                    uniq.append(x)
            planes = uniq[:2]
            if len(planes) < 2:
                return None
        us, convex = [], []
        for n, ctr in planes:
            h = dot(sub(o, ctr), n)          # -r: axis in the material
            convex.append(h < 0)
            us.append(mul(n, 1 if h < 0 else -1))
        if convex[0] != convex[1]:
            return None
        lo, hi = dot(sub(a, o), ax), dot(sub(b, o), ax)
        if lo > hi:
            a, b, lo, hi = b, a, hi, lo
        others = [x for x in ends if norm(sub(x[2], tuple(e["mid"]))) > 1e-6]
        span = (lo, hi)
        pa = self._round_end(body, a, mul(ax, -1), others, (f1, f2))
        pb = self._round_end(body, b, ax, others, (f1, f2))
        return (o, ax, us[0], us[1], convex[0], lo, hi, body, span, pa, pb)

    def _round_end(self, body, X, d, others, own):
        """The plane a round ends on at its edge's end X (d: out of the edge):
        where another picked edge goes on, the mitre between the two walls;
        else the face the edge ends on, if it is flat; else square to d.
        (point, outward normal)."""
        g = _joint_dir(X, others)
        if g is not None:
            m = add(d, g)
            if norm(m) < 1e-9:
                return (X, d)
            return (X, unit(m))
        names = {own[0]["name"], own[1]["name"]}
        faces = {f["name"]: f for f in self.faces(body)}
        # the faces the edge ends on: one with material behind it (the edge
        # runs on into it) stops the round on its plane; failing that, a
        # face whose plane the edge runs into material through; failing
        # that, the face it ends on with air beyond
        adj = []
        for e in self.edges(body):
            if norm(sub(tuple(e["start"]), X)) > 1e-4 and norm(sub(tuple(e["end"]), X)) > 1e-4:
                continue
            for nm in (_strip_index(x) for x in _split_top(e["name"])):
                fc = faces.get(nm)
                if not fc or fc["name"] in names or not fc.get("plane_normal"):
                    continue
                n = unit(tuple(fc["plane_normal"]))
                if abs(dot(sub(tuple(fc["centroid"]), X), n)) <= 1e-4:
                    adj.append(n)
        into = [n for n in adj if dot(n, d) < -0.2]
        if into:
            n = min(into, key=lambda n: dot(n, d))
            return (X, mul(n, -1))
        if any(self._inside(body, add(X, mul(d, h))) for h in (0.02, 0.3, 1.0)):
            far = None
            for fc in faces.values():
                if fc["name"] in names or not fc.get("plane_normal"):
                    continue
                n = unit(tuple(fc["plane_normal"]))
                if abs(dot(sub(tuple(fc["centroid"]), X), n)) > 1e-4 or dot(n, d) > -0.2:
                    continue
                if far is None or dot(n, d) < dot(far, d):
                    far = n
            if far is not None:
                # where an earlier round of that face's edge runs below it,
                # Fusion's ball goes on down to that round: the tool runs on
                # and keeps only the material the face's feature had there
                cyl = self._tangent_round(X, far)
                if cyl is not None:
                    L = 4 * max(cyl[2], 1.0) + 2
                    E = add(X, mul(d, L))
                    self._end_keeps = getattr(self, "_end_keeps", {})
                    self._end_keeps[_pkey(E)] = (X, far, cyl)
                    return (E, d)
                return (X, mul(far, -1))
        out = [n for n in adj if dot(n, d) > 0.2]
        best = max(out, key=lambda n: dot(n, d)) if out else None
        return (X, best or d)

    def _tangent_round(self, X, m):
        """Fusion's round (a final cylinder) whose surface meets the plane
        through X (outward normal m) tangentially, its axis along the plane,
        passing under X: (axis point, axis, radius)."""
        best = None
        for p, cax, rr, *_ in self.final_cyls:
            cax = unit(cax)
            if abs(dot(cax, m)) > 1e-6:
                continue
            q = add(p, mul(cax, dot(sub(X, p), cax)))     # the axis under X
            if abs(dot(sub(X, q), m) - rr) > 2e-3:
                continue
            w = sub(sub(X, q), mul(m, dot(sub(X, q), m)))
            if norm(w) > rr:
                continue
            if best is None or norm(w) < best[0]:
                best = (norm(w), (q, cax, rr))
        return best[1] if best else None

    def _plate_keep(self, name, tool, X, m, cyl):
        """Cut from the tool what the face's own feature had near X: below
        the face beyond the round's axis, below the axis, and inside the
        round."""
        q, cax, rr = cyl
        w = sub(sub(X, q), mul(m, dot(sub(X, q), m)))
        w = unit(w) if norm(w) > 1e-9 else unit(cross(cax, m))
        big = 8 * rr + 20
        self.d.cmd.solid.cylinder(base=list(sub(q, mul(cax, big))), axis=list(cax),
                                  radius=f"{rr:.9g} mm", height=f"{2 * big:.9g} mm",
                                  operation="new_body", body_name=f"{name} keep round",
                                  name=f"{name} (keep round)")
        self.d.cmd.solid.combine(target=tool, tools=[f"{name} keep round"], operation="cut",
                                 name=f"{name} (trim round)")
        # below the axis
        self._trim_beyond(f"{name} (keep below)", tool, q, mul(m, -1), big)
        # below the face, on the far side of the axis from the round's corner
        top = add(q, mul(m, dot(sub(X, q), m)))
        xd, yd = mul(w, -1), cax
        if dot(cross(xd, yd), m) > 0:
            yd = mul(yd, -1)
        sk = f"{name} keep face"
        self._free_name(sk)
        cmd = self.d.cmd.sketch
        cmd.create(plane={"origin": list(top), "x_dir": list(xd), "y_dir": list(yd)}, name=sk)
        pts = [[0, -big], [big, -big], [big, big], [0, big]]
        ids = []
        for i in range(4):
            a = f"{ids[-1]}.end" if ids else pts[0]
            b = f"{ids[0]}.start" if i == 3 else pts[i + 1]
            ids.append(cmd.line(points=[a, b], infer=False, connect=False)["created"]["curves"][0])
        cmd.finish()
        cutter = f"{name} keep face cutter"
        self.d.cmd.solid.extrude(sketch=sk, profiles=[{"point": [big / 2, 0]}],
                                 distance=f"{big:.9g} mm", direction="positive",
                                 operation="new_body", body_name=cutter, name=f"{name} (keep face)")
        self.d.cmd.solid.combine(target=tool, tools=[cutter], operation="cut",
                                 name=f"{name} (trim face)")

    def _edge_ends(self, picks):
        """The end points of the model edges at the picks."""
        out = []
        for b in self.bodies():
            for e in self.edges(b):
                if any(norm(sub(tuple(e["mid"]), tuple(q))) < 1e-3 for q in picks):
                    out.append((tuple(e["start"]), tuple(e["end"]), tuple(e["mid"])))
        return out

    def _fillet_arc_shape(self, p, r, ends=()):
        """Fusion's round of the circular edge at p where a plane meets a
        cylinder square to it: ("arc", axis point, axis, wall radius, the
        plane's outward normal, side of the wall the material is on, the
        edge's end points, which ends run on past (no picked edge goes on
        there), body). Fusion's torus confirms it."""
        hit = None
        for b in self.bodies():
            faces = {f["name"]: f for f in self.faces(b)}
            for e in self.edges(b):
                if norm(sub(tuple(e["mid"]), tuple(p))) > 1e-3:
                    continue
                names = [_strip_index(x) for x in _split_top(e["name"])]
                fs = [faces.get(n) for n in names]
                pl = [f for f in fs if f and f.get("plane_normal")]
                cy = [f for f in fs if f and f.get("cylinder")]
                if len(pl) == 1 and len(cy) == 1:
                    hit = (b, e, pl[0], cy[0])
        if hit is None:
            return None
        b, e, fp, fc = hit
        cyl = fc["cylinder"]
        ax = unit(tuple(cyl["axis"]))
        t = unit(tuple(fp["plane_normal"]))
        if abs(abs(dot(ax, t)) - 1) > 1e-6:
            return None
        R = cyl["radius"]
        c = tuple(cyl["origin"])
        m = tuple(e["mid"])
        er = unit(sub(sub(m, c), mul(ax, dot(sub(m, c), ax))))
        # material inside the wall (an outer wall) or outside it (a bore),
        # as the other face of the edge lies
        side = None
        for q, tax, major, minor in self.final_tori:
            if abs(minor - r) > 1e-4 or abs(abs(dot(unit(tax), ax)) - 1) > 1e-6:
                continue
            w = sub(q, c)
            if norm(sub(w, mul(ax, dot(w, ax)))) > 1e-3:
                continue
            if abs(major - (R - r)) < 1e-3:
                side = 1
            elif abs(major - (R + r)) < 1e-3:
                side = -1
        if side is None:
            return None
        A, B = tuple(e["start"]), tuple(e["end"])
        others = [x for x in ends if norm(sub(x[2], m)) > 1e-6]
        tang = [mul(_edge_tangent(A, B, m), -1), mul(_edge_tangent(B, A, m), -1)]
        pa = self._round_end(b, A, tang[0], others, (fp, fc))
        pb = self._round_end(b, B, tang[1], others, (fp, fc))
        return ("arc", c, ax, R, t, side, A, B, b, pa, pb)

    def _fillet_past_ends(self, name, picks, rad):
        """SolidCraft will not end a round on a face narrower than the ball.
        Where a picked chain ends on such a flat face with only air past it,
        the body is run on past that face for a while (the face extruded),
        the round is made there natively, and the run-on is cut off again:
        the round then ends on the face's plane, as Fusion's does. False,
        with nothing changed, where it does not apply or does not build."""
        r = _num(rad)
        es, body = self._chain_edges(picks)
        if not es:
            return False
        ends = [(tuple(e["start"]), tuple(e["end"]), tuple(e["mid"])) for e, _, _ in es]
        faces = {f["name"]: f for f in self.faces(body)}
        alle = self.edges(body)
        runs = []
        for (e, f1, f2), (a, b, m) in zip(es, ends):
            others = [x for x in ends if x[2] != m]
            for X, Y in ((a, b), (b, a)):
                if _joint_dir(X, others) is not None:
                    continue
                d = mul(_edge_tangent(X, Y, m), -1)
                # the flat face the edge ends on
                endf = None
                for e2 in alle:
                    if norm(sub(tuple(e2["start"]), X)) > 1e-4 and \
                            norm(sub(tuple(e2["end"]), X)) > 1e-4:
                        continue
                    for nm in (_strip_index(x) for x in _split_top(e2["name"])):
                        fc = faces.get(nm)
                        if not fc or nm in (f1["name"], f2["name"]) or not fc.get("plane_normal"):
                            continue
                        n = unit(tuple(fc["plane_normal"]))
                        if abs(dot(sub(tuple(fc["centroid"]), X), n)) < 1e-4 and dot(n, d) > 0.2:
                            endf = (fc, n)
                if endf is None:
                    continue
                fc, n = endf
                # a point on that face near X, and one just past it
                into = []
                for g in (f1, f2):
                    gn = g.get("plane_normal")
                    if gn:
                        w = mul(unit(tuple(gn)), -1)
                    else:
                        cy = g.get("cylinder") or {}
                        if not cy:
                            continue
                        cc = tuple(cy["origin"])
                        cax = unit(tuple(cy["axis"]))
                        w = unit(sub(sub(X, cc), mul(cax, dot(sub(X, cc), cax))))
                        # tried a little back along the edge, off the end face
                        Xb = sub(X, mul(d, 0.05))
                        w = mul(w, -1) if self._inside(body, add(Xb, mul(w, -0.02))) else w
                    w = sub(w, mul(n, dot(w, n)))
                    if norm(w) > 1e-9:
                        into.append(unit(w))
                if len(into) < 2:
                    continue
                on = add(X, mul(add(into[0], into[1]), 0.02))
                if self._inside(body, add(on, mul(n, 0.05))):
                    continue        # material past it: no room to run on
                pick = on
                try:
                    cl = self.d.cmd.inspect.classify_points(
                        body=body, points=[list(fc["centroid"])])["results"][0]
                    if cl["class"] == "on" and _strip_index(cl.get("face", "")) == fc["name"]:
                        pick = tuple(fc["centroid"])
                except Exception:  # noqa: BLE001
                    pass
                runs.append((pick, n))
        if not runs:
            return False
        L = 2 * r + 1
        cp = self.d.cmd.edit.checkpoint()["checkpoint"]
        rounds = list(getattr(self, "_rounds", []))
        try:
            cutters, joins = [], []
            for i, (on, n) in enumerate(runs):
                for role in ("run-on", "run-off"):
                    bn = f"{name} {role} {i + 1}"
                    self.d.cmd.solid.extrude(face=list(on), face_body=body,
                                             distance=f"{L:.9g} mm", direction="positive",
                                             operation="new_body", body_name=bn,
                                             name=f"{name} ({role} {i + 1})")
                    (joins if role == "run-on" else cutters).append(bn)
            self.d.cmd.solid.combine(target=body, tools=joins, operation="join",
                                     name=f"{name} (run on)")
            self.d.cmd.solid.fillet(edges=picks, radius=rad, tangent_chain=False, body=body,
                                    name=name)
            self.d.cmd.solid.combine(target=body, tools=cutters, operation="cut",
                                     name=f"{name} (run off)")
            self.rep["warnings"].append(
                f"{name}: SolidCraft will not end a round on a face narrower than its radius; "
                f"the body is run on past {len(runs)} such end face(s) for the round and "
                f"cut back after, so the round ends on the face as Fusion's does")
            return True
        except Exception as e:  # noqa: BLE001
            self.d.cmd.edit.restore_checkpoint(checkpoint=cp)
            self._rounds = rounds
            self.rep["warnings"].append(f"{name}: running the body on past its end faces "
                                        f"did not build ({str(e)[:160]})")
            return False

    def _inside(self, body, P):
        try:
            return self.d.cmd.inspect.classify_points(
                body=body, points=[list(P)])["results"][0]["class"] == "inside"
        except Exception:  # noqa: BLE001
            return True

    def _drop_new_bodies(self, name, before):
        """A Fusion fillet or chamfer makes no body. One that its emulation
        left (material cut off from the body by the round, which Fusion's
        ball takes; a piece of a trimmed tool, in air) is cut away whole by
        a box around it, aimed at it alone."""
        try:
            new = [b for b in self.d.measure()["bodies"] if b["name"] not in before]
        except Exception:  # noqa: BLE001
            return
        for i, b in enumerate(new):
            mn, mx = b["bbox"]["min"], b["bbox"]["max"]
            lo = [c - 0.5 for c in mn]
            try:
                self.d.cmd.solid.box(corner=lo, length=mx[0] - mn[0] + 1,
                                     width=mx[1] - mn[1] + 1, height=mx[2] - mn[2] + 1,
                                     operation="cut", targets=[b["name"]],
                                     name=f"{name} (leftover {i + 1})")
                self.rep["warnings"].append(
                    f"{name}: its emulation left a separate piece ({b.get('volume_mm3', 0):.3f} "
                    f"mm3) that Fusion's makes none of; cut away")
            except Exception as e:  # noqa: BLE001
                self.rep["warnings"].append(f"{name}: leftover piece {b['name']} not "
                                            f"removed ({str(e)[:120]})")

    def _end_tangent(self, mid, t):
        """The exact tangent of the model edge through mid at its start
        (t=0) or end (t=1), along the edge."""
        cp = self.d.cmd.edit.checkpoint()["checkpoint"]
        try:
            nm = "f3dconv tangent probe"
            self._free_name(nm)
            self.d.cmd.construct.plane.along_path(path={"edge": list(mid)}, t=t, name=nm)
            self.d.cmd.sketch.create(plane=nm, name=nm + " sketch")
            self.d.cmd.sketch.finish()
            sk = next(x for x in self.d.inspect_design(measure=False, sketches=True)
                      .get("sketches", []) if x.get("name") == nm + " sketch")
            pl = sk["plane"]
            return unit(cross(tuple(pl["x_dir"]), tuple(pl["y_dir"])))
        finally:
            self.d.cmd.edit.restore_checkpoint(checkpoint=cp)

    def _runout_plans(self, name, picks, r):
        """Fusion's ball runs on past a free end of the chain, along the
        straight tangent of its path there, while material is left in the
        corner (the next edge on the flat face goes on within 30 degrees,
        with no face across the way): the round's corner along that line,
        as _fillet_by_profile plans (point 11: the end)."""
        es, body = self._chain_edges(picks)
        if not es:
            return []
        ends = [(tuple(e["start"]), tuple(e["end"]), tuple(e["mid"])) for e, _, _ in es]
        alle = self.edges(body)
        out = []
        for (e, f1, f2), (a, b, m) in zip(es, ends):
            others = [x for x in ends if x[2] != m]
            for X, t in ((a, 0), (b, 1)):
                if _joint_dir(X, others) is not None:
                    continue
                flat = [g for g in (f1, f2) if g.get("plane_normal")]
                if len(flat) != 1:
                    continue
                fp = flat[0]
                side = f2 if fp is f1 else f1
                m1 = unit(tuple(fp["plane_normal"]))
                # the next edge on the flat face at X
                nxt = None
                for e2 in alle:
                    if e2["index"] == e["index"] or fp["name"] not in e2["name"]:
                        continue
                    for P, Q in ((tuple(e2["start"]), tuple(e2["mid"])),
                                 (tuple(e2["end"]), tuple(e2["mid"]))):
                        if norm(sub(P, X)) < 1e-4:
                            nxt = unit(sub(Q, P))
                if nxt is None:
                    continue
                tg = self._end_tangent(m, t)
                d = mul(tg, -1) if t == 0 else tg
                if dot(d, nxt) < math.cos(math.radians(30)):
                    continue
                if abs(dot(d, m1)) > 1e-6:
                    continue
                m2 = unit(cross(d, m1))
                # outward: away from the material beside the edge
                Pb = sub(sub(X, mul(d, 0.05)), mul(m1, 0.02))
                if self._inside(body, add(Pb, mul(m2, 0.02))):
                    m2 = mul(m2, -1)
                # the side face square to the flat one
                if not self._inside(body, sub(sub(sub(X, mul(d, 0.05)), mul(m1, 0.5 * r)),
                                              mul(m2, 0.002))) or \
                        self._inside(body, add(sub(sub(X, mul(d, 0.05)), mul(m1, 0.5 * r)),
                                               mul(m2, 0.002))):
                    continue
                C = sub(sub(X, mul(m1, r)), mul(m2, r))
                # how far material is left in the corner
                last = None
                s = 0.25
                samples = []
                for ph in (2, 6, 15, 45, 75, 84, 88):
                    c, sn = math.cos(math.radians(ph)), math.sin(math.radians(ph))
                    for k in (0.2, 0.6, 0.95):
                        samples.append(mul(add(mul(m1, c), mul(m2, sn)),
                                           r + k * (r / max(c, sn) - r)))
                while s <= 40 * r:
                    pts = [list(add(add(C, mul(d, s)), w)) for w in samples]
                    try:
                        res = self.d.cmd.inspect.classify_points(body=body, points=pts)["results"]
                    except Exception:  # noqa: BLE001
                        res = []
                    if any(x.get("class") == "inside" for x in res):
                        last = s
                    s += 0.25
                if last is None:
                    continue
                # on past the last material found: the corner empties where
                # the next edge crosses the line the cylinder touches the
                # flat face along, a little beyond the last sample
                L = last + r
                out.append((C, d, m1, m2, True, 0.0, L, body, (0.0, 0.0),
                            (C, mul(d, -1)), (add(C, mul(d, L)), d), X))
        return out

    def _chain_edges(self, picks):
        """The model edges at the picks with their two faces:
        [(edge, face, face)]."""
        out, body = [], None
        for b in self.bodies():
            faces = {f["name"]: f for f in self.faces(b)}
            for e in self.edges(b):
                if not any(norm(sub(tuple(e["mid"]), tuple(q))) < 1e-3 for q in picks):
                    continue
                fs = [faces.get(_strip_index(x)) for x in _split_top(e["name"])]
                if len(fs) != 2 or not all(fs) or body not in (None, b):
                    return None, None
                out.append((e, fs[0], fs[1]))
                body = b
        return (out, body) if len(out) == len(picks) else (None, None)

    def _round_chain(self, name, picks, ends, rad):
        """A chain of rounds along edges where one flat face (the top) meets
        walls square to it: the corner the ball takes away, swept along the
        chain (mitred where the edges meet at an angle, as Fusion's rounds
        meet), cut back to the faces a free end runs into, and cut from the
        body. False, with nothing changed, where it does not apply."""
        r = _num(rad)
        es, body = self._chain_edges(picks)
        if not es:
            return False
        # the face all of them share, flat
        common = None
        for cand in (es[0][1], es[0][2]):
            if cand.get("plane_normal") and all(cand["name"] in (f1["name"], f2["name"])
                                                for _, f1, f2 in es):
                common = cand
        if common is None:
            return False
        t = unit(tuple(common["plane_normal"]))
        top = dot(tuple(common["centroid"]), t)
        segs = []
        for e, f1, f2 in es:
            w = f2 if f1["name"] == common["name"] else f1
            a, b, m = tuple(e["start"]), tuple(e["end"]), tuple(e["mid"])
            if any(abs(dot(P, t) - top) > 1e-6 for P in (a, b, m)):
                return False
            if w.get("plane_normal"):
                nw = unit(tuple(w["plane_normal"]))
                if abs(dot(nw, t)) > 1e-6:
                    return False
                segs.append(("line", a, b, m, nw, None))
            elif w.get("cylinder"):
                cy = w["cylinder"]
                cax = unit(tuple(cy["axis"]))
                if abs(abs(dot(cax, t)) - 1) > 1e-6:
                    return False
                cc = tuple(cy["origin"])
                # the wall's outward side, from the material's side of the edge
                rad_m = unit(sub(sub(m, cc), mul(cax, dot(sub(m, cc), cax))))
                probe = sub(sub(m, mul(rad_m, 0.01)), mul(t, 0.01))
                try:
                    inside = self.d.cmd.inspect.classify_points(
                        body=body, points=[list(probe)])["results"][0]["class"] == "inside"
                except Exception:  # noqa: BLE001
                    return False
                segs.append(("arc", a, b, m, rad_m if inside else mul(rad_m, -1),
                             (cc, cy["radius"])))
            else:
                return False
        # order them into one chain
        chain = [segs.pop(0)]
        while segs:
            head, tail = chain[0][1], chain[-1][2]
            for i, sg in enumerate(segs):
                if norm(sub(sg[1], tail)) < 1e-4:
                    chain.append(segs.pop(i))
                    break
                if norm(sub(sg[2], tail)) < 1e-4:
                    chain.append(_flip_seg(segs.pop(i)))
                    break
                if norm(sub(sg[2], head)) < 1e-4:
                    chain.insert(0, segs.pop(i))
                    break
                if norm(sub(sg[1], head)) < 1e-4:
                    chain.insert(0, _flip_seg(segs.pop(i)))
                    break
            else:
                return False
        closed = norm(sub(chain[0][1], chain[-1][2])) < 1e-4
        cp = self.d.cmd.edit.checkpoint()["checkpoint"]
        try:
            self._sweep_round(name, chain, closed, t, r, rad, body, ends)
            self.rep["features"].append(name)
            return True
        except Exception as e:  # noqa: BLE001
            self.d.cmd.edit.restore_checkpoint(checkpoint=cp)
            self.rep["warnings"].append(f"{name}: its rounds swept as one failed "
                                        f"({str(e)[:160]})")
            return False

    def _sweep_round(self, name, chain, closed, t, r, rad, body, ends):
        o = chain[0][1]
        xd = unit(sub(chain[0][3], o)) if chain[0][0] == "line" else \
            unit(cross(t, (1, 0, 0) if abs(t[0]) < 0.9 else (0, 1, 0)))
        xd = unit(sub(xd, mul(t, dot(xd, t))))
        yd = cross(t, xd)

        def to2(P):
            q = sub(P, o)
            return [round(dot(q, xd), 9), round(dot(q, yd), 9)]
        L = 2 * r + 1
        # the path, run on past free ends
        pts = []
        segs = list(chain)
        if not closed:
            s0, s1 = segs[0], segs[-1]
            segs[0] = _extend_seg(s0, L, at_start=True)
            segs[-1] = _extend_seg(s1 if len(segs) > 1 else segs[0], L, at_start=False)
        psk = f"{name} path"
        self._free_name(psk)
        cmd = self.d.cmd.sketch
        cmd.create(plane={"origin": list(o), "x_dir": list(xd), "y_dir": list(yd)}, name=psk)
        ids = []
        for i, sg in enumerate(segs):
            st = f"{ids[-1]}.end" if ids else to2(sg[1])
            en = f"{ids[0]}.start" if closed and i == len(segs) - 1 else to2(sg[2])
            if sg[0] == "line":
                cid = cmd.line(points=[st, en], infer=False, connect=False)["created"]["curves"][0]
            else:
                cid = cmd.arc.three_point(start=st, through=to2(sg[3]), end=en,
                                          connect=False)["created"]["curves"][0]
            ids.append(cid)
        cmd.finish()
        # the corner at the path's start, square to it
        s0 = segs[0]
        P0 = s0[1]
        tan0 = _edge_tangent(s0[1], s0[2], s0[3])
        nw = _seg_normal(s0, P0)
        Q = sub(sub(P0, mul(nw, r)), mul(t, r))
        T1, T2 = sub(P0, mul(t, r)), sub(P0, mul(nw, r))
        ask = f"{name} profile"
        self._free_name(ask)
        pxd, pyd = nw, t
        if dot(cross(pxd, pyd), tan0) < 0:
            pxd = mul(nw, -1)

        def to2p(P):
            q = sub(P, P0)
            return [round(dot(q, pxd), 9), round(dot(q, pyd), 9)]
        cmd.create(plane={"origin": list(P0), "x_dir": list(pxd), "y_dir": list(pyd)}, name=ask)
        l1 = cmd.line(points=[to2p(T1), to2p(P0)], infer=False, connect=False)["created"]["curves"][0]
        l2 = cmd.line(points=[f"{l1}.end", to2p(T2)], infer=False, connect=False)["created"]["curves"][0]
        q2, a2, b2 = to2p(Q), to2p(T1), to2p(T2)
        cw = (a2[0] - q2[0]) * (b2[1] - q2[1]) - (a2[1] - q2[1]) * (b2[0] - q2[0])
        st, en = (f"{l1}.start", f"{l2}.end") if cw > 0 else (f"{l2}.end", f"{l1}.start")
        cmd.arc.center_point(center=q2, start=st, end=en, connect=False)
        cmd.finish()
        seed = add(Q, mul(unit(sub(P0, Q)), r + 0.5 * (norm(sub(P0, Q)) - r)))
        tool = f"{name} tool"
        self.d.cmd.solid.sweep(sketch=ask, profiles=[{"point": to2p(seed)}], path_sketch=psk,
                               path=ids, operation="new_body", body_name=tool, name=name)
        if not closed:
            for X, d, k in ((chain[0][1], mul(_edge_tangent(chain[0][1], chain[0][2],
                                                            chain[0][3]), -1), 1),
                            (chain[-1][2], mul(_edge_tangent(chain[-1][2], chain[-1][1],
                                                             chain[-1][3]), -1), 2)):
                mids = [sg[3] for sg in chain]
                others = [e for e in ends if all(norm(sub(e[2], m)) > 1e-3 for m in mids)]
                X2, n2 = self._round_end(body, X, d, others, self._faces_at(body, chain, k))
                self._trim_beyond(f"{name} (end {k})", tool, X2, n2, 4 * r + 2)
        keep = [kk for kk in getattr(self, "_rounds", []) if kk[5] and
                _near_round(kk, [sg[3] for sg in chain] + [chain[0][1], chain[-1][2]], r)]
        self._round_tool_keep(name, tool, keep, body, True)

    def _faces_at(self, body, chain, k):
        """The two faces of the chain's first (k=1) or last edge, as
        _round_end wants them (by name)."""
        sg = chain[0] if k == 1 else chain[-1]
        m = sg[3]
        faces = {f["name"]: f for f in self.faces(body)}
        for e in self.edges(body):
            if norm(sub(tuple(e["mid"]), m)) < 1e-3:
                fs = [faces.get(_strip_index(x)) for x in _split_top(e["name"])]
                if len(fs) == 2 and all(fs):
                    return tuple(fs)
        return ({"name": ""}, {"name": ""})

    def _round_all(self, name, plans, rad):
        """Every edge's round as a tool body, joined, then cut from (or added
        to) the body: False, with nothing changed, if any step fails."""
        cp = self.d.cmd.edit.checkpoint()["checkpoint"]
        rounds = list(getattr(self, "_rounds", []))
        try:
            tools = {True: [], False: []}
            body = None
            step = "start"
            for i, (p, pl) in enumerate(plans):
                nm = f"{name} (edge {i + 1})"
                step = f"edge {i + 1} {pl[0] if pl[0] == 'arc' else 'line'} at {[round(c, 2) for c in p]}"
                if pl[0] == "arc":
                    t, cv = self._fillet_by_revolve(nm, pl, rad, apply=False)
                    body = pl[8]
                else:
                    t, cv = self._fillet_by_profile(nm, pl, rad, apply=False)
                    body = pl[7]
                tools[cv].append(t)
            for cv, ts in tools.items():
                if not ts:
                    continue
                step = "join tools"
                if len(ts) > 1:
                    self.d.cmd.solid.combine(target=ts[0], tools=ts[1:], operation="join",
                                             name=f"{name} (tools{'' if cv else ', added'})")
                step = "cut"
                self.d.cmd.solid.combine(target=body, tools=[ts[0]],
                                         operation="cut" if cv else "join",
                                         name=name if cv or not tools[True] else f"{name} (added)")
            self.rep["features"].append(name)
            return True
        except Exception as e:  # noqa: BLE001
            self.d.cmd.edit.restore_checkpoint(checkpoint=cp)
            self._rounds = rounds
            self.rep["warnings"].append(f"{name}: its rounds as one tool failed at {step} "
                                        f"({str(e)[:160]})")
            return False

    def _round_tool_keep(self, name, tool, keep, body, convex):
        """Take from the tool body what lies inside the earlier rounds it
        runs into, then cut (or add) it."""
        for i, (ko, kax, kr, ks0, ks1, _) in enumerate(keep):
            kb = f"{name} keep{i + 1}"
            self.d.cmd.solid.cylinder(base=list(add(ko, mul(kax, ks0))), axis=list(kax),
                                      radius=f"{kr:.9g} mm", height=f"{ks1 - ks0:.9g} mm",
                                      operation="new_body", body_name=kb,
                                      name=f"{name} (keep {i + 1})")
            self.d.cmd.solid.combine(target=tool, tools=[kb], operation="cut",
                                     name=f"{name} (trim {i + 1})")
        if body is not None:
            self.d.cmd.solid.combine(target=body, tools=[tool],
                                     operation="cut" if convex else "join", name=f"{name} (cut)")

    def _fillet_by_revolve(self, name, pl, rad, apply=True):
        """Fusion's round of a circular edge: the corner profile turned
        about the wall's axis along the edge."""
        _, c, ax, R, t, side, A, B, body, pa, pb = pl
        r = _num(rad)

        def radial(X):
            w = sub(X, c)
            return unit(sub(w, mul(ax, dot(w, ax))))
        ea, eb = radial(A), radial(B)
        th = math.atan2(dot(cross(ea, eb), ax), dot(ea, eb))
        n = ax if th >= 0 else mul(ax, -1)
        th = abs(th)
        o = add(c, mul(ax, dot(sub(A, c), ax)))
        # turned on a little past both ends, then cut back to the planes it
        # ends on
        over = min(0.5, (2 * r + 1) / R)
        a0, a1 = -over, th + over
        # the profile in the plane through the axis at angle a0 from A
        ca, sa = math.cos(a0), math.sin(a0)
        e0 = add(mul(ea, ca), mul(cross(n, ea), sa))
        E = add(o, mul(e0, R))
        Q = sub(sub(E, mul(e0, side * r)), mul(t, r))
        T1, T2 = add(Q, mul(t, r)), add(Q, mul(e0, side * r))
        sk = f"{name} profile"
        self._free_name(sk)
        cmd = self.d.cmd.sketch
        # the sketch's normal is the way the revolve turns (A towards B)
        yv = mul(n, -1)
        cmd.create(plane={"origin": list(o), "x_dir": list(e0), "y_dir": list(yv)}, name=sk)

        def to2(w):
            q = sub(w, o)
            return [round(dot(q, e0), 9), round(dot(q, yv), 9)]
        l1 = cmd.line(points=[to2(T1), to2(E)], infer=False, connect=False)["created"]["curves"][0]
        l2 = cmd.line(points=[f"{l1}.end", to2(T2)], infer=False, connect=False)["created"]["curves"][0]
        # the arc between the two touch points, the short way
        cw = (to2(T1)[0] - to2(Q)[0]) * (to2(T2)[1] - to2(Q)[1]) - \
            (to2(T1)[1] - to2(Q)[1]) * (to2(T2)[0] - to2(Q)[0])
        st, en = (f"{l1}.start", f"{l2}.end") if cw > 0 else (f"{l2}.end", f"{l1}.start")
        cmd.arc.center_point(center=to2(Q), start=st, end=en, connect=False)
        cmd.finish()
        mid = unit(sub(E, Q))
        seed = add(Q, mul(mid, r + 0.5 * (norm(sub(E, Q)) - r)))
        args = dict(sketch=sk, profiles=[{"point": to2(seed)}],
                    axis={"origin": list(o), "dir": list(n)},
                    angle=f"{math.degrees(a1 - a0):.9g} deg")
        tool = f"{name} tool"
        self.d.cmd.solid.revolve(**args, operation="new_body", body_name=tool, name=name)
        for i, (X, nn) in enumerate((pa, pb)):
            self._trim_beyond(f"{name} (end {i + 1})", tool, X, nn, 4 * r + 2)
        if not apply:
            return tool, True
        self.d.cmd.solid.combine(target=body, tools=[tool], operation="cut",
                                 name=f"{name} (cut)")
        self.rep["features"].append(name)

    def _round_sliver(self, name, pl, X, d, nm, rad):
        """The sliver of a turned round between the cap SolidCraft ends it on
        (square to the edge at X, d pointing out of it) and Fusion's mitre
        (normal nm) beyond it: the round's tool kept between the two planes,
        cut from the body."""
        cp = self.d.cmd.edit.checkpoint()["checkpoint"]
        try:
            R = pl[3]
            big = 2 * R + 4 * _num(rad) + 4
            tool = self._fillet_by_revolve(name, pl, rad, apply=False)[0]
            self._trim_beyond(f"{name} (cap)", tool, X, mul(d, -1), big)
            self._trim_beyond(f"{name} (mitre)", tool, X, nm, big)
            self.d.cmd.solid.combine(target=pl[8], tools=[tool], operation="cut",
                                     name=f"{name} (cut)")
        except Exception as e:  # noqa: BLE001
            self.d.cmd.edit.restore_checkpoint(checkpoint=cp)
            self.rep["warnings"].append(f"{name}: the sliver between SolidCraft's round "
                                        f"and Fusion's mitre at {[round(c, 3) for c in X]} "
                                        f"not cut ({str(e)[:160]})")

    def _trim_beyond(self, name, tool, X, n, size):
        """Cut from the tool body what lies past the plane through X (n
        pointing out)."""
        xd = unit(cross(n, (1, 0, 0) if abs(n[0]) < 0.9 else (0, 1, 0)))
        yd = cross(n, xd)
        sk = f"{name} plane"
        self._free_name(sk)
        cmd = self.d.cmd.sketch
        cmd.create(plane={"origin": list(X), "x_dir": list(xd), "y_dir": list(yd)}, name=sk)
        h = size
        q = [[-h, -h], [h, -h], [h, h], [-h, h]]
        ids = []
        for i in range(4):
            a = f"{ids[-1]}.end" if ids else q[0]
            b = f"{ids[0]}.start" if i == 3 else q[i + 1]
            ids.append(cmd.line(points=[a, b], infer=False, connect=False)["created"]["curves"][0])
        cmd.finish()
        cutter = f"{name} cutter"
        self.d.cmd.solid.extrude(sketch=sk, profiles=[{"point": [0, 0]}],
                                 distance=f"{2 * size:.9g} mm", direction="positive",
                                 operation="new_body", body_name=cutter, name=name)
        self.d.cmd.solid.combine(target=tool, tools=[cutter], operation="cut",
                                 name=f"{name} (trim)")

    def _fillet_by_profile(self, name, pl, rad, apply=True, cut_only=False):
        """Fusion's round as a cut (convex) or join (concave) of the region
        between the cylinder and its tangent planes, along the edge."""
        o, ax, u1, u2, convex, s0, s1, body, span, pa, pb = pl[:11]
        r = _num(rad)
        org = add(o, mul(ax, 0.5 * (s0 + s1)))
        # from the plane it ends on at one end to the one at the other
        ext = {"from_": {"plane": {"origin": list(pa[0]), "normal": list(pa[1])}},
               "to": {"plane": {"origin": list(pb[0]), "normal": list(pb[1])}}}
        xd = u1
        yd = cross(ax, xd)

        def to2(w):
            q = sub(w, org)
            return [round(dot(q, xd), 9), round(dot(q, yd), 9)]
        T1, T2 = add(org, mul(u1, r)), add(org, mul(u2, r))
        mid = unit(add(u1, u2))
        sk = f"{name} profile"
        self._free_name(sk)
        cmd = self.d.cmd.sketch
        cmd.create(plane={"origin": list(org), "x_dir": list(xd), "y_dir": list(yd)}, name=sk)
        # the corner the round replaces: between the arc and the two
        # tangent planes, which meet at V (the edge)
        c = dot(u1, u2)
        V = add(org, mul(add(u1, u2), r / (1 + c)))
        pts = [T1, V, T2]
        seed = add(org, mul(mid, r + 0.5 * (norm(sub(V, org)) - r)))
        ids = []
        for i in range(len(pts) - 1):
            a = f"{ids[-1]}.end" if ids else to2(pts[i])
            ln = cmd.line(points=[a, to2(pts[i + 1])], infer=False, connect=False)
            ids.append(ln["created"]["curves"][0])
        # the arc T2 -> T1 about the axis (counter-clockwise from u2 to u1
        # in this frame is the short way only if u1 is ahead of u2)
        ang = math.atan2(dot(u2, yd), dot(u2, xd))
        ccw_from_t2 = ang < 0
        st, en = (f"{ids[-1]}.end", f"{ids[0]}.start") if ccw_from_t2 else \
            (f"{ids[0]}.start", f"{ids[-1]}.end")
        arc = cmd.arc.center_point(center=to2(org), start=st, end=en, connect=False)
        aid = arc["created"]["curves"][0]
        try:
            cmd.dimension(entities=[aid], type="radius", value=rad)
        except Exception:  # noqa: BLE001
            pass
        cmd.finish()
        # an earlier round this one runs into: Fusion's ball stops on its
        # surface, so what lies inside that round stays
        keep = [k for k in getattr(self, "_rounds", []) if convex and k[5] and
                _near_round(k, [add(org, mul(ax, (s1 - s0) * i / 40)) for i in range(41)], r)]
        ek = [x for x in (getattr(self, "_end_keeps", {}).get(_pkey(pa[0])),
                          getattr(self, "_end_keeps", {}).get(_pkey(pb[0]))) if x]
        if ek and convex:
            tool = f"{name} tool"
            self.d.cmd.solid.extrude(sketch=sk, profiles=[{"point": to2(seed)}], **ext,
                                     operation="new_body", body_name=tool, name=name)
            for i, (X, m, cyl) in enumerate(ek):
                self._plate_keep(f"{name} end{i + 1}", tool, X, m, cyl)
            self._round_tool_keep(name, tool, keep, body if apply else None, True)
            self._rounds = getattr(self, "_rounds", []) + [(o, ax, r, span[0], span[1], convex)]
            if not apply:
                return tool, convex
            self.rep["features"].append(name)
            return
        if not apply:
            tool = f"{name} tool"
            self.d.cmd.solid.extrude(sketch=sk, profiles=[{"point": to2(seed)}], **ext,
                                     operation="new_body", body_name=tool, name=name)
            if keep:
                self._round_tool_keep(name, tool, keep, None, True)
            self._rounds = getattr(self, "_rounds", []) + [(o, ax, r, span[0], span[1], convex)]
            return tool, convex
        if not keep:
            self.d.cmd.solid.extrude(sketch=sk, profiles=[{"point": to2(seed)}], **ext,
                                     operation="cut" if convex else "join", name=name)
            w = str(self.d.cmd.timeline.inspect(feature=name).get("warning") or "")
            if convex and "no material" in w:
                if cut_only:
                    raise RuntimeError("it removes no material")
                self.d.cmd.timeline.edit(feature=name, set={"operation": "join"})
                convex = False
        else:
            tool = f"{name} tool"
            self.d.cmd.solid.extrude(sketch=sk, profiles=[{"point": to2(seed)}], **ext,
                                     operation="new_body", body_name=tool, name=name)
            self._round_tool_keep(name, tool, keep, body, True)
        self.rep["features"].append(name)
        # what a later round keeps of this one: its own edge's run, not the
        # little the tool ran on past it
        self._rounds = getattr(self, "_rounds", []) + [(o, ax, r, span[0], span[1], convex)]

    def _dry(self, command, params):
        """Whether a command would succeed here (run and rolled back)."""
        if command in ("solid.fillet", "solid.chamfer") and "body" not in params:
            params = {**params, **self._scope(params.get("edges", []))}
        try:
            self.d.batch(commands=[{"command": command, "params": params}], dry_run=True)
            return True
        except Exception:  # noqa: BLE001
            return False

    def _round_edges(self, r):
        """Edges a fillet of radius r rounds, of any kind: a straight edge
        running along a final round (cylinder) of that radius, or a circular
        one about a final torus of it, a little way off the round's spine
        (r / sin(half the faces' angle))."""
        picks = []
        tol = max(0.03 * r, 1e-3)
        for b in self.bodies():
            faces = {x["name"]: x for x in self.faces(b)}
            for e in self.edges(b):
                a, c, m = tuple(e["start"]), tuple(e["end"]), tuple(e["mid"])
                names = [_strip_index(x) for x in _split_top(e["name"])]
                nrm = [faces.get(x, {}).get("plane_normal") for x in names]

                def want(rr):
                    """How far the edge lies from the spine of a round of
                    radius rr on it: rr / cos(half the normals' angle)."""
                    if len(nrm) == 2 and all(nrm):
                        cphi = max(-1.0, min(1.0, dot(unit(nrm[0]), unit(nrm[1]))))
                        if cphi > math.cos(math.radians(5)):
                            return None       # (nearly) tangent faces: no corner
                        h = math.cos(math.acos(cphi) / 2)
                        return rr / h if h > 1e-6 else None
                    return rr * math.sqrt(2)
                if norm(sub(a, c)) < 1e-9 and e.get("length", 0) < 1e-9:
                    continue
                chord = norm(sub(a, c))
                straight = norm(sub(mul(add(a, c), 0.5), m)) < 1e-6
                if straight:
                    u = unit(sub(c, a))
                    for p, ax, rr, t0, t1, r0, r1 in self.final_cyls:
                        if abs(r0 - r1) > TOL or abs(rr - r) > tol:
                            continue
                        if abs(abs(dot(ax, u)) - 1) > 1e-6:
                            continue
                        q = sub(m, p)
                        tq = dot(q, ax)
                        dist = norm(sub(q, mul(ax, tq)))
                        w = want(rr)
                        if w and abs(dist - w) < max(5e-3 * r, 1e-3) and t0 - TOL <= tq <= t1 + TOL:
                            picks.append(list(m))
                            break
                    continue
                circ = _circle3(a, m, c) if chord > 1e-9 else None
                if circ is None:
                    continue
                cc, nn, rho = circ
                for p, ax, R, rm in self.final_tori:
                    if abs(rm - r) > tol or abs(abs(dot(ax, nn)) - 1) > 1e-6:
                        continue
                    w = sub(cc, p)
                    if norm(sub(w, mul(ax, dot(w, ax)))) > TOL:
                        continue          # not on the torus's axis
                    q = sub(m, p)
                    z = dot(q, ax)
                    rad = norm(sub(q, mul(ax, z)))
                    dist = math.hypot(rad - R, z)
                    w = want(rm)
                    if w and abs(dist - w) < max(5e-3 * rm, 1e-3):
                        picks.append(list(m))
                        break
        return picks

    # -- planes / mirrors ------------------------------------------------------
    def work_plane(self, f):
        users = sorted((g for g in self.D.features if g.kind == "mirror" and not g.face_ref
                        and g.eid in self.mirror_plane), key=lambda g: g.state)
        if not users:
            if f.frame is None:
                self.rep["warnings"].append(f"{f.name}: no use found; skipped")
                return
            if self._plane_at_angle(f) or self._plane_tangent(f):
                return
            # where Fusion placed it (how it was defined is not decoded)
            o, x, y = f.frame
            self.d.cmd.construct.plane.offset(base={"x_dir": list(x), "y_dir": list(y)},
                                              through={"point": list(o)}, name=f.name)
            self.work_planes[f.eid] = f.name
            self.rep["features"].append(f.name)
            return
        n, dd = self.mirror_plane[users[0].eid]
        pt, body, idx = self.coplanar_face(n, dd, with_index=True)
        if pt is not None:
            self.d.cmd.construct.plane.offset(base={"face": list(pt), "body": body,
                                                    "index": idx},
                                              offset=0, name=f.name)
        else:
            base = "XY" if abs(abs(n[2]) - 1) < 1e-9 else ("XZ" if abs(abs(n[1]) - 1) < 1e-9 else "YZ")
            self.d.cmd.construct.plane.offset(base=base, offset=dd * sum(n), name=f.name)
        self.work_planes[f.eid] = f.name
        self.rep["features"].append(f.name)

    def _plane_at_angle(self, f):
        """Fusion's plane at an angle about a sketch line, driven by its own
        parameter. Fusion measures the angle from the line's sketch plane,
        SolidCraft from square to it: the plane's angle is Fusion's less 90°,
        written against a parameter holding Fusion's value and name."""
        if not f.angle_axis or not f.params.get("RotateAngle"):
            return False
        sid, cid = f.angle_axis
        em = getattr(self, "emitters", {}).get(sid)
        sk = self.sketch_name.get(sid)
        if em is None or sk is None or cid not in em.cv:
            return False
        pname = f.param_names.get("RotateAngle")
        expr = _signed(f.params["RotateAngle"])
        cp = self.d.cmd.edit.checkpoint()["checkpoint"]
        try:
            if pname:
                tmp = f"fusion_{pname}_{id(f) % 100000}"
                self.d.cmd.parameters.add(name=tmp, expression=expr)
                angle = f"{tmp} - 90 deg"
            else:
                angle = f"({expr}) - 90 deg"
            self.d.cmd.construct.plane.at_angle(axis={"sketch": sk, "curve": em.cv[cid]},
                                                angle=angle, name=f.name)
        except Exception as e:  # noqa: BLE001
            self.d.cmd.edit.restore_checkpoint(checkpoint=cp)
            self.rep["warnings"].append(f"{f.name}: plane at angle not built ({str(e)[:120]}); "
                                        "placed where Fusion has it")
            return False
        if pname:
            self.param_renames.append((tmp, pname))
        self.work_planes[f.eid] = f.name
        self.rep["features"].append(f.name)
        return True

    def _plane_tangent(self, f):
        """Fusion's Tangent Plane: a plane touching a curved model face where
        Fusion placed it (the frame's origin), turned by its own angle
        parameter."""
        if not getattr(f, "face_input", None) or f.frame is None:
            return False
        recs = []
        try:
            ix, fi = self._refs_index()
            recs = FREF.input_recipes(ix, f.face_input)
        except Exception:  # noqa: BLE001
            return False
        rc = next((r for r in recs if r.kind == "face" and r.groups), None)
        snap = fi.faces(rc.groups[0]) if rc else []
        if not snap or not all(fc.surface is not None and fc.surface.kind != "plane"
                               for fc in snap):
            return False
        o, x, y = f.frame
        pname = f.param_names.get("RotateAngle")
        expr = _signed(f.params.get("RotateAngle") or "0 deg")
        cp = self.d.cmd.edit.checkpoint()["checkpoint"]
        try:
            if pname:
                tmp = f"fusion_{pname}_{id(f) % 100000}"
                self.d.cmd.parameters.add(name=tmp, expression=expr)
                angle = tmp
            else:
                angle = expr
            # Fusion turns the plane from where it touches at the picked
            # point; SolidCraft from a reference it is parallel to at 0
            nf = cross(x, y)
            self.d.cmd.construct.plane.tangent(face={"face": list(o)}, at=list(o),
                                               reference={"plane": {"normal": list(nf)}},
                                               angle=angle, name=f.name)
            got = self._plane_frame(f.name)
            if got is None or abs(abs(dot(got[1], nf)) - 1) > 1e-6 or \
                    abs(dot(nf, sub(got[0], o))) > 1e-4:
                raise RuntimeError(f"it lies elsewhere than Fusion's ({got})")
        except Exception as e:  # noqa: BLE001
            self.d.cmd.edit.restore_checkpoint(checkpoint=cp)
            self.rep["warnings"].append(f"{f.name}: tangent plane not built ({str(e)[:140]}); "
                                        "placed where Fusion has it")
            return False
        if pname:
            self.param_renames.append((tmp, pname))
        self.work_planes[f.eid] = f.name
        self.rep["features"].append(f.name)
        return True

    def _plane_frame(self, name):
        """(origin, normal) of a construction plane as SolidCraft built it:
        read from a scratch sketch on it, then undone."""
        cp = None
        try:
            cp = self.d.cmd.edit.checkpoint()["checkpoint"]
            tmp = f"_frame_{name}"
            self.d.cmd.sketch.create(plane=name, name=tmp)
            wp = self.d.cmd.sketch.inspect(sketch=tmp)["world_plane"]
            return tuple(wp["origin"]), unit(cross(wp["x_dir"], wp["y_dir"]))
        except Exception:  # noqa: BLE001
            return None
        finally:
            if cp is not None:
                try:
                    try:
                        self.d.cmd.sketch.finish()
                    except Exception:  # noqa: BLE001
                        pass
                    self.d.cmd.edit.restore_checkpoint(checkpoint=cp)
                except Exception:  # noqa: BLE001
                    pass

    def offset_faces(self, f):
        """Fusion's Offset Faces: the faces its recipes name, moved along
        their normals by its distance."""
        dist = f.params.get("distance")
        if dist is None:
            self.rep["warnings"].append(f"{f.name}: no distance decoded; skipped")
            return
        pts = []
        for rc in self._recipes(f):
            if rc.kind != "face" or not rc.groups:
                continue
            got = self._ref_face(rc.groups[0])
            if got and all(norm(sub(got[0], q)) > 1e-6 for q in pts):
                pts.append(got[0])
        if not pts:
            self.rep["warnings"].append(f"{f.name}: its faces not found; skipped")
            return
        self.d.cmd.solid.offset_face(faces=[list(q) for q in pts], distance=_signed(dist),
                                     name=f.name, **self._scope(pts))
        self.rep["features"].append(f.name)

    def mirror(self, f):
        if f.eid not in self.mirror_plane:
            return
        n, dd = self.mirror_plane[f.eid]
        parts = [self.D.bodies[g] for g in f.guids if g in self.D.bodies
                 and self.D.bodies[g] != f.creates]
        plane = None
        if f.face_ref:
            pt, body, idx = self.coplanar_face(n, dd, bodies=parts or None, with_index=True)
            if pt is not None:
                plane = {"face": list(pt), "body": body, "index": idx}
        if plane is None and self.work_planes:
            plane = next(iter(self.work_planes.values()))
        if plane is None:
            plane = {"origin": list(mul(n, dd)), "normal": list(n)}
        kw = {"bodies": parts, "plane": plane, "name": f.name}
        if f.creates:
            kw["body_name"] = self._new_body_name(f.creates)
        else:
            kw["combine"] = True
        self.d.cmd.solid.mirror(**kw)
        self.rep["features"].append(f.name)

    # -- driver ------------------------------------------------------------------
    def run(self):
        self.bind_cache()
        self.bind_tags()
        self._hidden_parts = self._hidden_placements()
        if self.D.component and (self.D.others or self._hidden_parts):
            # Fusion's features act on their own component's bodies: not on
            # a copy lying on them, nor on the parts placed in or beside it
            self.only_component = self.D.component
        # what Fusion's timeline places in the root before this component
        # (put in at the start once the rest is built: a body lying where
        # the sketches are drawn would catch their points as they are drawn)
        first = min((f.tpos for f in self.D.features if f.tpos is not None), default=None)
        early = []
        for k, occ in list(self._hidden_parts):
            if occ.parent is None and first is not None and k < first:
                early.append(occ)
                self._hidden_parts.remove((k, occ))
        if self.D.component:
            # the timeline builds in a component of the root, as in Fusion
            try:
                self.d.cmd.component.create(name=self.D.component, activate=True, parent=0)
                self.rep["component"] = self.D.component
            except Exception as e:  # noqa: BLE001
                self.rep["warnings"].append(f"component {self.D.component}: {e}")
        marker = None
        here = self.D.component
        subs = {}
        self._plan_inserts()
        for rp, f in self._merged_order():
            if f.tpos is not None:
                # inserted designs, where Fusion's timeline places them
                self._insert_upto(f.tpos, here)
            while self._hidden_parts and f.tpos is not None and \
                    self._hidden_parts[0][0] < f.tpos and (rp is self or not f.rolled_back):
                _, occ = self._hidden_parts.pop(0)
                if occ.parent is None or self._comp_name(occ.parent) == self.D.component:
                    if here != self.D.component:
                        here = self._enter(self, subs)
                    self._place_tree(occ)
            if f.rolled_back and marker is None:
                marker = self._last_feature()
            if rp.D.component != here:
                here = self._enter(rp, subs)
            ids0 = self._feature_ids()
            if rp is self:
                self._do(f)
            else:
                self._do_other(rp, f)
            self._fold(f, ids0)
        if here != self.D.component and self.D.component:
            try:
                self.d.cmd.component.activate(component=self.D.component)
            except Exception:  # noqa: BLE001
                pass
        for rp in subs.values():
            self.param_renames += rp.param_renames
        self._insert_upto(None, self.D.component)
        if early and not os.environ.get("F3D_NOEARLY"):
            try:
                n0 = self._last_feature() or 0
                ids0 = self._feature_ids() or set()
                self.d.cmd.timeline.roll_to(position=0)
                for occ in early:
                    self._place_tree(occ)
                # suppressed: a hidden body lying over this component's own
                # (an earlier state of it) catches SolidCraft's face and edge
                # references when the timeline recomputes, and breaks them
                new = sorted((self._feature_ids() or set()) - ids0)
                if new:
                    self.d.cmd.timeline.suppress(features=new)
                    self.rep["warnings"].append(
                        f"{', '.join(o.name for o in early)}: placed at the start of the "
                        "timeline, suppressed (Fusion keeps it hidden; lying over this "
                        "component's body it would catch SolidCraft's face references on "
                        "recompute)")
                n1 = self._last_feature() or 0
                if marker is not None:
                    marker += n1 - n0
            except Exception as e:  # noqa: BLE001
                self.rep["warnings"].append(f"parts placed before the component: {str(e)[:160]}")
        self._materials([self] + list(subs.values()))
        self._recompute_check()
        if marker is not None:
            # Fusion's timeline marker: the features after it are in the
            # timeline but not computed
            try:
                self.d.cmd.timeline.roll_to(position=marker)
                self.rep["marker"] = marker
            except Exception as e:  # noqa: BLE001
                self.rep["warnings"].append(f"timeline marker: {e}")
        self.rename_params()

    def _materials(self, replays):
        """Each timeline's bodies get the physical material its body records
        name (Fusion's asset, matched to SolidCraft's by name)."""
        from . import container
        try:
            bulk = container.open_f3d(self.D.path).design.bulk
            names = F.material_names(self.D.path)
            known = [m["name"] for m in self.d.cmd.material.list().get("materials", [])]
        except Exception as e:  # noqa: BLE001
            self.rep["warnings"].append(f"materials not read ({str(e)[:120]})")
            return
        n = self._last_feature()
        try:
            self.d.cmd.timeline.roll_to(position=n)
        except Exception:  # noqa: BLE001
            pass
        for rp in replays:
            mid = F.design_material(bulk, rp.D.features)
            if not mid:
                continue
            mat = F.material_name(names.get(mid), known)
            if mat is None:
                self.rep["warnings"].append(
                    f"{rp.D.component or 'design'}: material {mid} "
                    f"({', '.join(names.get(mid) or [])}) has no match here; left as default")
                continue
            bodies = rp.bodies()
            if not bodies:
                continue
            try:
                self.d.cmd.material.assign(bodies=bodies, material=mat)
                self.rep.setdefault("materials", {})[rp.D.component or "design"] = mat
            except Exception as e:  # noqa: BLE001
                self.rep["warnings"].append(f"material {mat}: {str(e)[:120]}")

    def _recompute_check(self):
        """Recompute the whole timeline from its start, as reopening the
        document and rolling it forward does, and report every feature that
        fails then (the build itself can succeed where a recompute fails)."""
        try:
            n = len(self.d.inspect_design(measure=False, sketches=False)["timeline"])
            self.d.cmd.timeline.roll_to(position=0)
            self.d.cmd.timeline.roll_to(position=n)
            tl = self.d.inspect_design(measure=False, sketches=False)["timeline"]
        except Exception as e:  # noqa: BLE001
            self.rep["warnings"].append(f"recompute check not run ({str(e)[:120]})")
            return
        bad = [(t["name"], str(t["error"])[:160]) for t in tl if t.get("error")]
        self.rep["recompute_errors"] = len(bad)
        for nm, why in bad[:20]:
            self.rep["warnings"].append(f"{nm}: fails when the timeline recomputes ({why})")

    def _comp_name(self, comp):
        from .features import component_name
        return component_name(self._refs_index()[0], comp)

    def _hidden_placements(self):
        """[(timeline position, occurrence)]: the parts Fusion places in the
        root or in this component that it does not draw (hidden: it keeps
        no placed path for them, and leaves them out of an export), whose
        bodies only its blobs hold; each with what it holds. In timeline
        order."""
        from . import container, xref
        try:
            bulk = container.open_f3d(self.D.path).design.bulk
            self._occs = xref.tree(bulk)
            at = xref.created_at(bulk, self._occs)
        except Exception as e:  # noqa: BLE001
            self.rep["warnings"].append(f"placed parts: {str(e)[:160]}")
            self._occs = []
            return []
        others = {E.component for E in (self.D.others or [])}
        mine = {o.comp for o in self._occs if o.name == self.D.component}
        out = []
        for o in self._occs:
            if o.shown or o.occ not in at or o.name in others or o.name == self.D.component:
                continue
            if o.parent is None or o.parent in mine:
                out.append((at[o.occ], o))
        return sorted(out, key=lambda x: x[0])

    def _place_tree(self, top):
        """A part Fusion keeps as bodies (a base feature, or a design
        inserted and its link broken), and the parts placed under it, each
        a component with its bodies, where Fusion places it; hidden, as
        Fusion has it."""
        import tempfile
        from . import xref
        kids = {}
        for o in self._occs:
            kids.setdefault(o.parent, []).append(o)
        parent = self.D.component if top.parent is not None else None
        tmp = tempfile.mkdtemp(prefix=".f3dconv-part-", dir=getattr(self, "work_dir", None))
        self.tmp_dirs = getattr(self, "tmp_dirs", []) + [tmp]
        todo = [(top, parent, xref.IDENTITY)]
        hide, made = [], []
        while todo:
            o, par, pw = todo.pop(0)
            w = xref.mat_mul(pw, o.local) if o.local else pw
            try:
                self.d.cmd.component.activate(component=par if par else 0)
                before = set(self.bodies_all())
                steps = xref.write_steps(self.D.path, [xref.Placed(o.comp, o.name, [], w, o.guid)],
                                         tmp) if o.guid else {}
                if o.comp in steps:
                    path, wrote, skipped = steps[o.comp]
                    mat = [[w[4 * r], w[4 * r + 1], w[4 * r + 2], w[4 * r + 3] * 10]
                           for r in range(3)]
                    r = self.d.cmd.file.insert_step(path=path, name=o.name, matrix=mat,
                                                    tolerance=1e-6)
                    for sb in (r or {}).get("surface_bodies") or []:
                        self.rep["warnings"].append(
                            f"{o.name}: {sb.get('name')} came in as surfaces, not a solid "
                            f"({str(sb.get('reason'))[:120]})")
                    for nm, why in skipped:
                        self.rep["warnings"].append(f"{o.name}: {nm} not converted ({why})")
                else:
                    self.d.cmd.component.create(name=o.name, parent=par if par else 0,
                                                activate=False)
                hide += [b for b in self.bodies_all() if b not in before]
                made.append(o.name)
            except Exception as e:  # noqa: BLE001
                self.rep["warnings"].append(f"{o.name}: {str(e)[:160]}")
                continue
            for c in kids.get(o.comp, []):
                if not c.shown:
                    todo.append((c, o.name, w))
        # back in the component the timeline builds in
        try:
            self.d.cmd.component.activate(component=self.D.component if parent else 0)
        except Exception:  # noqa: BLE001
            pass
        if hide:
            try:
                self.d.cmd.browser.visibility(visible=False, items=hide)
            except Exception as e:  # noqa: BLE001
                self.rep["warnings"].append(f"{top.name}: not hidden ({str(e)[:120]})")
        self.rep.setdefault("hidden_parts", []).extend(made)
        self.rep["warnings"].append(
            f"{top.name}: placed hidden, with {len(made) - 1} part(s) under it: Fusion draws "
            "none of it (it keeps no placed path for them) and leaves it out of an export")

    def bodies_all(self):
        try:
            return [b["name"] for b in self.d.cmd.inspect.measure().get("bodies", [])]
        except Exception:  # noqa: BLE001
            return []

    def _do(self, f):
        """Build one timeline feature."""
        try:
            if f.kind == "sketch":
                self.sketch(f)
            elif f.kind == "extrude":
                self.extrude(f)
            elif f.kind in ("fillet", "chamfer"):
                before = set(self.bodies_all())
                try:
                    (self.fillet if f.kind == "fillet" else self.chamfer)(f)
                finally:
                    self._drop_new_bodies(f.name, before)
            elif f.kind == "work_plane":
                self.work_plane(f)
            elif f.kind == "mirror":
                self.mirror(f)
            elif f.kind == "offset_faces":
                self.offset_faces(f)
            else:
                self.rep["warnings"].append(f"{f.name}: unsupported feature type")
        except Exception as e:  # noqa: BLE001
            self.rep["warnings"].append(f"{f.name}: {e}")

    def _merged_order(self):
        """[(replay, feature)]: this design's timeline with the other
        components' (their own replays) in Fusion's timeline order."""
        mine, key = [], -1.0
        for f in self.order():
            # a feature Fusion's timeline does not list keeps its place
            key = float(f.tpos) if f.tpos is not None else key + 1e-3
            mine.append((key, 0, self, f))
        out = list(mine)
        self.others = getattr(self, "others", None) or []
        for k, E in enumerate(self.D.others or []):
            rp = Replay(E, self.d, self.rep)
            rp.work_dir = getattr(self, "work_dir", None)
            rp.tmp_dirs = []
            rp.only_component = E.component
            rp.body_alias = {}
            if rp.cache is not None and not rp.cache.finals and self.cache is not None \
                    and os.environ.get("F3D_COPYFIN", "1") == "1":
                # a pasted copy keeps no final bodies of its own; it lies where
                # the original does and shares its history up to the paste, so
                # the original's final rounds and faces stand in for its own
                rp.cache.finals = list(self.cache.finals)
                rp.finals_borrowed = True
                rp.final_tori = []
                rp.final_planes, rp.final_cyls = rp._final_geometry()
            self.exclude_components = tuple(getattr(self, "exclude_components", ())) + \
                (E.component,)
            self.others.append(rp)
            key = -1.0
            for f in rp.order():
                key = float(f.tpos) if f.tpos is not None else key + 1e-3
                out.append((key, k + 1, rp, f))
        out.sort(key=lambda x: (x[0], x[1]))
        return [(rp, f) for _, _, rp, f in out]

    def _enter(self, rp, subs):
        """Make the component rp builds in the active one (made, under the
        root, the first time: Fusion's Create Component)."""
        name = rp.D.component
        try:
            if rp is not self and name not in subs:
                self.d.cmd.component.create(name=name, parent=0, activate=True)
                subs[name] = rp
                rp.bind_cache()
                rp.bind_tags()
                self.rep.setdefault("components", []).append(name)
            else:
                self.d.cmd.component.activate(component=name)
        except Exception as e:  # noqa: BLE001
            self.rep["warnings"].append(f"component {name}: {str(e)[:160]}")
        return name

    def _do_other(self, rp, f):
        """A feature of another component: its parameters take Fusion's
        names here, as feature names repeat between components."""
        try:
            before = {p["name"] for p in self.d.cmd.parameters.list().get("parameters", [])}
        except Exception:  # noqa: BLE001
            before = None
        n0 = len(self.rep["warnings"])
        rp._do(f)
        for i in range(n0, len(self.rep["warnings"])):
            self.rep["warnings"][i] = f"{rp.D.component}: {self.rep['warnings'][i]}"
        if before is None:
            return
        roles = ROLES
        try:
            plist = self.d.cmd.parameters.list().get("parameters", [])
        except Exception:  # noqa: BLE001
            return
        claimed = getattr(self, "claimed_params", set())
        for p in plist:
            if p["name"] in before:
                continue
            claimed.add(p["name"])
            if p.get("source") != "feature":
                continue
            for tag in roles.get(p.get("input"), ()):
                if tag in f.param_names:
                    rp.param_renames.append((p["name"], f.param_names[tag]))
                    break
        self.claimed_params = claimed

    def _plan_inserts(self):
        """Inserted (XRef) designs: their components, their bodies imported
        from the blobs Fusion keeps (as STEP; SolidCraft does not read ASM),
        each at the timeline position of the item that places it, under
        the component (this timeline's, or a copy's) it sits in."""
        import tempfile
        from . import container, xref
        self._ins_pending = []
        self.rep.setdefault("inserted", [])
        try:
            bulk = container.open_f3d(self.D.path).design.bulk
            placed = xref.find(bulk)
            occs = xref.tree(bulk)
            at = xref.created_at(bulk, occs)
        except Exception as e:  # noqa: BLE001
            self.rep["warnings"].append(f"inserted designs: {e}")
            return
        tops = [self.D.component] + [E.component for E in (self.D.others or [])]
        tops = [t for t in tops if t]
        placed = [p for p in placed if p.ancestors and (not tops or p.ancestors[0] in tops)]
        if not placed:
            return
        tmp = tempfile.mkdtemp(prefix=".f3dconv-xref-", dir=getattr(self, "work_dir", None))
        self.tmp_dirs = getattr(self, "tmp_dirs", []) + [tmp]
        try:
            self._ins_steps = xref.write_steps(self.D.path, placed, tmp)
        except Exception as e:  # noqa: BLE001
            self.rep["warnings"].append(f"inserted designs: {e}")
            return
        pos_of = {}
        for o in occs:
            if o.shown and at.get(o.occ) is not None:
                pos_of.setdefault(o.comp, at[o.occ])
        k_of = {}
        out = []
        for p in placed:          # parents first
            k = pos_of.get(p.comp)
            if k is None:
                # placed with its parent (inside the inserted design)
                k = k_of.get(p.ancestors[-1], math.inf)
            k_of[p.name] = k
            out.append((k, len(p.ancestors), p))
        out.sort(key=lambda t: (t[0], t[1]))
        self._ins_pending = [(k, p) for k, _, p in out]
        self._ins_world = {t: xref.IDENTITY for t in tops} if tops else {}

    def _insert_upto(self, tpos, here):
        """Place the inserted designs Fusion's timeline places before tpos
        (None: all that are left), then go back to the component `here`."""
        from . import xref
        pend = getattr(self, "_ins_pending", None)
        if not pend:
            return
        world = self._ins_world
        moved = False
        while pend and (tpos is None or pend[0][0] < tpos):
            _, p = pend.pop(0)
            parent = p.ancestors[-1]
            if parent not in world:
                self.rep["warnings"].append(f"{p.name}: its parent {parent} was not made")
                continue
            m = xref.mat_mul(xref.mat_inv(world[parent]), p.matrix)
            mat = [[m[4 * r], m[4 * r + 1], m[4 * r + 2], m[4 * r + 3] * 10] for r in range(3)]
            moved = True
            try:
                if p.comp in self._ins_steps:
                    path, wrote, skipped = self._ins_steps[p.comp]
                    # a STEP file goes into the active component
                    self.d.cmd.component.activate(component=parent)
                    self.d.cmd.file.insert_step(path=path, name=p.name, matrix=mat,
                                                tolerance=1e-6)
                    world[p.name] = p.matrix
                    for nm, why in skipped:
                        self.rep["warnings"].append(f"{p.name}: {nm} not converted ({why})")
                else:
                    self.d.cmd.component.create(name=p.name, parent=parent, activate=False)
                    world[p.name] = world[parent]
                self.rep["inserted"].append(p.name)
            except Exception as e:  # noqa: BLE001
                self.rep["warnings"].append(f"{p.name}: {str(e)[:160]}")
        if moved and here:
            try:
                self.d.cmd.component.activate(component=here)
            except Exception:  # noqa: BLE001
                pass

    def _feature_ids(self):
        try:
            tl = self.d.inspect_design(measure=False, sketches=False).get("timeline") or []
            return {t["id"] for t in tl}
        except Exception:  # noqa: BLE001
            return None

    def _fold(self, f, ids0):
        """One Fusion feature is one item in its timeline: the steps SolidCraft
        takes to build it (tool bodies, trims, a face's sketch) go in a
        folder named after it."""
        if ids0 is None:
            return
        ids1 = self._feature_ids()
        if ids1 is None:
            return
        new = sorted(ids1 - ids0)
        if len(new) < 2:
            return
        try:
            self.d.cmd.timeline.group(name=f.name, features=new)
            self.rep.setdefault("folders", []).append(f.name)
        except Exception as e:  # noqa: BLE001
            self.rep["warnings"].append(f"{f.name}: its steps not put in a folder ({str(e)[:120]})")

    def _last_feature(self):
        """How many features SolidCraft's timeline holds now, or None."""
        try:
            return self.d.cmd.timeline.roll_to_end().get("features")
        except Exception:  # noqa: BLE001
            return None

    def rename_params(self):
        """Give SolidCraft's dimension parameters Fusion's names (d1, d2, ...),
        moving any SolidCraft parameter that already holds such a name aside."""
        # feature parameters: SolidCraft's (feature, input) -> Fusion's role tag
        roles = ROLES
        by_name = {f.name: f for f in self.D.features}
        try:
            plist = self.d.cmd.parameters.list().get("parameters", [])
        except Exception:  # noqa: BLE001
            plist = []
        claimed = getattr(self, "claimed_params", set())
        for p in plist:
            f = by_name.get(p.get("feature"))
            if f is None or p.get("source") != "feature" or p["name"] in claimed:
                continue
            for tag in roles.get(p.get("input"), ()):
                if tag in f.param_names:
                    self.param_renames.append((p["name"], f.param_names[tag]))
                    break
        want = dict(self.param_renames)
        try:
            plist = self.d.cmd.parameters.list().get("parameters", [])
        except Exception:  # noqa: BLE001
            plist = []
        have = [p["name"] for p in plist]
        targets = set(want.values())
        taken = set(have)
        # SolidCraft names a feature's parameters d1, d2, ... on its own: a
        # dN left on a step Fusion has no parameter for (a fillet's tool, a
        # trim) would read as Fusion's dN, which is something else
        auto = {p["name"] for p in plist if p.get("source") in ("feature", "sketch")
                and re.fullmatch(r"d\d+", p["name"]) and p["name"] not in want
                and p["name"] not in targets}
        for nm in have:
            if (nm in targets or nm in auto) and nm not in want:
                k = 1
                while f"sc_{nm}_{k}" in taken:
                    k += 1
                self.d.cmd.parameters.change(name=nm, new_name=f"sc_{nm}_{k}")
                taken.add(f"sc_{nm}_{k}")
        if auto:
            self.rep["parameters_set_aside"] = len(auto)
        tmp = {}
        for src, dst in want.items():
            t = f"tmp_{dst}"
            self.d.cmd.parameters.change(name=src, new_name=t)
            tmp[t] = dst
        for t, dst in tmp.items():
            self.d.cmd.parameters.change(name=t, new_name=dst)
        self.rep["renamed_parameters"] = len(tmp)


# SolidCraft's feature input -> the role tags Fusion gives that input's dN
ROLES = {"Distance": ("AlongDistance", "Distance", "Distance 1", "distance"),
         "Radius": ("Radius",), "Distance 2": ("Distance 2",),
         "Taper angle": ("TaperAngle",), "Start offset": ("ProfileOffset",),
         "To offset": ("Side1Offset",)}


def _split_top(name, sep="|"):
    """Split an edge name into its two face names at the top-level separator
    (face names can nest '|' inside brackets)."""
    out, depth, cur = [], 0, ""
    for ch in name:
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        if ch == sep and depth == 0:
            out.append(cur)
            cur = ""
        else:
            cur += ch
    out.append(cur)
    return out


def _strip_index(face_name):
    """Drop a trailing '~N' edge-instance suffix (not one inside brackets)."""
    depth = 0
    for i in range(len(face_name) - 1, -1, -1):
        ch = face_name[i]
        if ch in ")]":
            depth += 1
        elif ch in "([":
            depth -= 1
        elif ch == "~" and depth == 0:
            return face_name[:i]
    return face_name


def _key_points(body):
    """Vertices of a face set, plus arc centres; a full circle's seam point is
    arbitrary, so only its centre counts."""
    out = []
    for f in body.faces:
        for lp in f.loops:
            for e, _ in lp:
                circ = e.curve is not None and e.curve.kind == "circle"
                if circ:
                    out.append(e.curve.point)
                if not (circ and norm(sub(e.start, e.end)) < 1e-9):
                    out += [e.start, e.end]
    return out


def _reflect_bbox(bb, n, dd):
    pts = []
    for x in bb[0]:
        for y in bb[1]:
            for z in bb[2]:
                p = (x, y, z)
                k = 2 * (dot(n, p) - dd)
                pts.append(sub(p, mul(n, k)))
    return tuple((round(min(p[i] for p in pts), 6), round(max(p[i] for p in pts), 6))
                 for i in range(3))


def _union_bbox(a, b):
    return tuple((min(a[i][0], b[i][0]), max(a[i][1], b[i][1])) for i in range(3))


def _bbox_eq(a, b, tol=1e-3):
    return all(abs(a[i][j] - b[i][j]) < tol for i in range(3) for j in range(2))


def _mag(expr):
    e = expr.strip()
    return e[1:].strip() if e.startswith("-") else e


def _signed(expr):
    """An expression as Fusion holds it, sign included ("-0.1 mm")."""
    return expr.strip()


def _num(expr):
    import re
    m = re.match(r"\s*-?([\d.]+)\s*mm", expr or "")
    return float(m.group(1)) if m else 0.0


def build(path: str, out_path: str, session_factory=None) -> dict:
    import solidcraft as sc
    design = F.load(path)
    report = {"mode": "timeline", "parameters_added": 0, "sketches": [], "features": [],
              "warnings": []}
    if design.cache is None:
        raise ValueError("no BRep cache in this F3D")
    with (session_factory or sc.session)() as d:
        from .emit import _ordered_params

        class P:
            def __init__(self, n, e):
                self.name, self.expression = n, e
        for p in _ordered_params([P(n, e) for n, e in design.params]):
            d.cmd.parameters.add(name=p.name, expression=p.expression,
                                 comment="from F3D")
            report["parameters_added"] += 1
        import os
        import shutil
        rp = Replay(design, d, report)
        rp.work_dir = os.path.dirname(os.path.abspath(out_path))
        try:
            rp.run()
            d.cmd.file.save(path=out_path)
        finally:
            for t in getattr(rp, "tmp_dirs", []) + [t for o in getattr(rp, "others", [])
                                                    for t in getattr(o, "tmp_dirs", [])]:
                shutil.rmtree(t, ignore_errors=True)
    report["out_path"] = out_path
    return report
