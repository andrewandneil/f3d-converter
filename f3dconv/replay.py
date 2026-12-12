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


def _profile_poly(ids, curves, n=16, area=None):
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
        self.final_planes, self.final_cyls = self._final_geometry()
        self.param_renames = []     # (solidcraft param, Fusion name)
        self.fusion_sketches = set()  # sketch ids drawn from Fusion's entities
        self.emitters = {}            # sketch id -> SketchEmitter (id maps)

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
        return planes, cyls

    # -- model queries ---------------------------------------------------------
    def bodies(self):
        try:
            r = self.d.cmd.inspect.measure()
            return [b["name"] for b in r.get("bodies", [])]
        except Exception:  # noqa: BLE001
            return []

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
        feats = self.D.features
        stated = sorted((f for f in feats if f.state is not None), key=lambda f: f.state)
        out = list(stated)
        for f in sorted((f for f in feats if f.state is None), key=lambda f: f.eid or 0):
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

    def bind_cache(self):
        """Pair extrudes and mirrors (timeline order) with their cache entries."""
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

    def _profile_seeds(self, sketch, prof2):
        """Seeds for the SolidCraft profiles that together make Fusion's
        profile: every profile inside it, when their areas add up to it."""
        try:
            ins = self.d.cmd.sketch.inspect(sketch=sketch)
        except Exception:  # noqa: BLE001
            return None
        curves = {c["id"]: c for c in ins.get("curves", [])}
        want = _polys_area(prof2)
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
        for pr, polys in shapes:
            c = pr.get("centroid_sketch")
            if polys:
                ip = tuple(c) if c and _pip(c, polys) else _interior_point(polys)
            else:
                # its centroid, if no other (understood) profile holds it
                ip = tuple(c) if c else None
                if ip is not None and any(q and q is not polys and _pip(ip, q)
                                          for _, q in shapes):
                    return None
            if ip is None or not _pip(ip, prof2):
                continue
            picked.append(list(ip))
            total += pr.get("area_mm2", 0.0)
        if picked and abs(total - want) <= max(2e-3 * want, 1e-4):
            return picked
        return None

    # -- extrude ---------------------------------------------------------------
    def extrude(self, f):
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
        parts = [self.D.bodies[g] for g in f.guids if g in self.D.bodies
                 and self.D.bodies[g] != f.creates]
        if f.creates:
            kw["operation"] = "new"
            kw["body_name"] = f.creates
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
        self.d.cmd.solid.chamfer(**kw)
        self.rep["features"].append(f.name)
        self.rep.setdefault("edges", {})[f.name] = [[round(c, 4) for c in q] for q in picks]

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
        if not picks:
            self.rep["warnings"].append(f"{f.name}: no edges matched")
            return
        self.d.cmd.solid.fillet(edges=picks, radius=_mag(f.params["Radius"]), name=f.name)
        self.rep["features"].append(f.name)
        self.rep.setdefault("edges", {})[f.name] = [[round(c, 4) for c in q] for q in picks]

    # -- planes / mirrors ------------------------------------------------------
    def work_plane(self, f):
        users = sorted((g for g in self.D.features if g.kind == "mirror" and not g.face_ref
                        and g.eid in self.mirror_plane), key=lambda g: g.state)
        if not users:
            self.rep["warnings"].append(f"{f.name}: no use found; skipped")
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
            kw["body_name"] = f.creates
        else:
            kw["combine"] = True
        self.d.cmd.solid.mirror(**kw)
        self.rep["features"].append(f.name)

    # -- driver ------------------------------------------------------------------
    def run(self):
        self.bind_cache()
        for f in self.order():
            try:
                if f.kind == "sketch":
                    self.sketch(f)
                elif f.kind == "extrude":
                    self.extrude(f)
                elif f.kind == "fillet":
                    self.fillet(f)
                elif f.kind == "chamfer":
                    self.chamfer(f)
                elif f.kind == "work_plane":
                    self.work_plane(f)
                elif f.kind == "mirror":
                    self.mirror(f)
                else:
                    self.rep["warnings"].append(f"{f.name}: unsupported feature type")
            except Exception as e:  # noqa: BLE001
                self.rep["warnings"].append(f"{f.name}: {e}")
        self.rename_params()

    def rename_params(self):
        """Give SolidCraft's dimension parameters Fusion's names (d1, d2, ...),
        moving any SolidCraft parameter that already holds such a name aside."""
        # feature parameters: SolidCraft's (feature, input) -> Fusion's role tag
        roles = {"Distance": ("AlongDistance", "Distance", "Distance 1"),
                 "Radius": ("Radius",), "Distance 2": ("Distance 2",)}
        by_name = {f.name: f for f in self.D.features}
        try:
            plist = self.d.cmd.parameters.list().get("parameters", [])
        except Exception:  # noqa: BLE001
            plist = []
        for p in plist:
            f = by_name.get(p.get("feature"))
            if f is None or p.get("source") != "feature":
                continue
            for tag in roles.get(p.get("input"), ()):
                if tag in f.param_names:
                    self.param_renames.append((p["name"], f.param_names[tag]))
                    break
        want = dict(self.param_renames)
        if not want:
            return
        try:
            have = [p["name"] for p in self.d.cmd.parameters.list().get("parameters", [])]
        except Exception:  # noqa: BLE001
            have = []
        targets = set(want.values())
        taken = set(have)
        for nm in have:
            if nm in targets and nm not in want:
                k = 1
                while f"sc_{nm}_{k}" in taken:
                    k += 1
                self.d.cmd.parameters.change(name=nm, new_name=f"sc_{nm}_{k}")
                taken.add(f"sc_{nm}_{k}")
        tmp = {}
        for src, dst in want.items():
            t = f"tmp_{dst}"
            self.d.cmd.parameters.change(name=src, new_name=t)
            tmp[t] = dst
        for t, dst in tmp.items():
            self.d.cmd.parameters.change(name=t, new_name=dst)
        self.rep["renamed_parameters"] = len(tmp)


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
        Replay(design, d, report).run()
        d.cmd.file.save(path=out_path)
    report["out_path"] = out_path
    return report
