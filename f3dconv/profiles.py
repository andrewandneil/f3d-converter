"""Fusion extrude/revolve profile selections, as stored in the design.

A feature's profile input is a pick record (the sketch's id as text and a
GUID) followed by a record holding the picked regions:

    [00 00 01][u64 pick id][00 00]
    [u32 n] n x selected profile:
        loops                      its boundary
        [u32 m] m x loops          the elementary sketch regions it covers
    loops:  [u32 loops] loops x ([u32 curves] curves x entry, [u8 outer])
    entry:  [u32 3][u64 crv_primary_id][u64 split partner id]
            [u32 reversed][u32][u32][u64 0]                    (40 bytes)

Curves are named by their `crv_primary_id` attribute, not their entity id.
"""
from __future__ import annotations

import math
import struct
from dataclasses import dataclass, field


@dataclass
class LoopCurve:
    pid: int          # crv_primary_id of the sketch curve
    partner: int      # second id (a curve this piece is split by), 0 if none
    reversed: bool


@dataclass
class Loop:
    curves: list
    outer: bool


@dataclass
class Profile:
    loops: list = field(default_factory=list)
    regions: list = field(default_factory=list)   # elementary regions (Profiles)


def parse_profiles(r: bytes):
    """-> (pick id, [Profile], []) or None. Each selected profile is its
    boundary loops plus the elementary sketch regions it is made of
    (`Profile.regions`, themselves Profiles)."""
    if len(r) < 36 or r[19:22] != b"\x00\x00\x01":
        return None
    pick = struct.unpack_from("<Q", r, 22)[0]
    q = [32]

    def u32():
        v = struct.unpack_from("<I", r, q[0])[0]
        q[0] += 4
        return v

    def loops():
        pr = Profile()
        nl = u32()
        if nl > 1000:
            raise ValueError
        for _ in range(nl):
            nc = u32()
            if nc > 10000:
                raise ValueError
            cs = []
            for _ in range(nc):
                t, pid, sec, rev = struct.unpack_from("<IQQI", r, q[0])
                if t != 3:
                    raise ValueError
                cs.append(LoopCurve(pid, sec, rev == 1))
                q[0] += 40
            pr.loops.append(Loop(cs, r[q[0]] == 1))
            q[0] += 1
        return pr

    try:
        tops = []
        for _ in range(u32()):
            top = loops()
            top.regions = [loops() for _ in range(u32())]
            tops.append(top)
    except (struct.error, IndexError, ValueError):
        return None
    if q[0] != len(r):
        return None
    return pick, tops, []


# -- geometry -------------------------------------------------------------------

def _curve_pts(c, n=24):
    """Densely sampled points of a Fusion sketch curve in its own direction."""
    from .sketchdb import arc_point
    if c.kind == "line":
        return [c.p0, c.p1]
    if c.kind in ("arc", "circle"):
        sw = c.sweep if c.kind == "arc" else 2 * math.pi
        k = max(4, int(n * abs(sw) / (2 * math.pi)) + 1)
        return [arc_point(c, c.a0 + sw * i / k) for i in range(k + 1)]
    if c.kind == "ellipse":
        sw = c.sweep
        k = max(8, int(2 * n * abs(sw) / (2 * math.pi)) + 1)
        return [ellipse_point(c, c.a0 + sw * i / k) for i in range(k + 1)]
    if c.kind == "spline":
        from types import SimpleNamespace
        from .fusion import bspline_point
        c3 = SimpleNamespace(degree=c.degree, knots=c.knots, weights=c.weights,
                             poles=[(x, y, 0.0) for x, y in c.poles])
        u0, u1 = c.knots[c.degree], c.knots[len(c.poles)]
        k = max(16, n * 2)
        return [tuple(bspline_point(c3, u0 + (u1 - u0) * i / k)[:2]) for i in range(k + 1)]
    return None


def ellipse_point(c, t):
    ux, uy = c.xdir
    vx, vy = c.minor_dir
    return (c.c[0] + c.radius * math.cos(t) * ux + c.minor * math.sin(t) * vx,
            c.c[1] + c.radius * math.cos(t) * uy + c.minor * math.sin(t) * vy)


def _nearest_idx(pts, p):
    return min(range(len(pts)), key=lambda i: math.dist(pts[i], p))


def loop_polygon(loop: Loop, by_pid: dict, n=24):
    """The loop as a closed 2D polygon (sketch coords, mm), or None.
    Each curve is clipped between its junctions with its loop neighbours
    (a curve may be used only in part, between crossings)."""
    curves = [by_pid.get(lc.pid) for lc in loop.curves]
    if not curves or any(c is None for c in curves):
        return None
    m = len(curves)
    if m > 2 and not all(_meets(curves[i], curves[(i + 1) % m]) for i in range(m)):
        # not stored in chain order: chain them by where they meet
        order = _chain(curves)
        if order is not None:
            loop = Loop([loop.curves[i] for i in order], loop.outer)
            curves = [curves[i] for i in order]
    if m == 1:
        pts = _curve_pts(curves[0], n * 2)
        return pts[:-1] if pts else None
    samples = []
    for c, lc in zip(curves, loop.curves):
        pts = _curve_pts(c, n * 4)
        if pts is None:
            return None
        if c.kind == "circle":
            pts = pts[:-1]
        samples.append(pts)
    # junction between curve i and curve i+1: closest pair of sample points,
    # refined for lines/arcs by exact intersection where possible
    junction = []
    for i in range(m):
        a, b = samples[i], samples[(i + 1) % m]
        best = None
        for p in (a[0], a[-1]) if curves[i].kind != "circle" else a:
            for q in (b[0], b[-1]) if curves[(i + 1) % m].kind != "circle" else b:
                d = math.dist(p, q)
                if best is None or d < best[0]:
                    best = (d, p)
        if best[0] > 1e-3:
            x = _intersect(curves[i], curves[(i + 1) % m])
            if x:
                best = (0, min(x, key=lambda p: min(math.dist(p, s) for s in a)))
        junction.append(best[1])
    poly = []
    for i in range(m):
        c = curves[i]
        p0, p1 = junction[i - 1], junction[i]
        pts = samples[i]
        if c.kind == "line":
            poly.append(p0)
            continue
        i0, i1 = _nearest_idx(pts, p0), _nearest_idx(pts, p1)
        if c.kind == "circle":
            k = len(pts)
            fwd = [pts[(i0 + j) % k] for j in range((i1 - i0) % k + 1)]
            bwd = [pts[(i0 - j) % k] for j in range((i0 - i1) % k + 1)]
            seg = bwd if loop.curves[i].reversed else fwd
        else:
            seg = pts[i0:i1 + 1] if i0 <= i1 else pts[i1:i0 + 1][::-1]
        poly.append(p0)
        poly.extend(seg[1:-1])
    return poly


def _on_curve(c, p, tol=1e-3):
    if c.kind == "line":
        (x1, y1), (x2, y2) = c.p0, c.p1
        dx, dy = x2 - x1, y2 - y1
        L2 = dx * dx + dy * dy
        if L2 == 0:
            return False
        t = ((p[0] - x1) * dx + (p[1] - y1) * dy) / L2
        return -tol / math.sqrt(L2) <= t <= 1 + tol / math.sqrt(L2) and \
            abs((p[0] - x1) * dy - (p[1] - y1) * dx) / math.sqrt(L2) < tol
    if c.kind in ("arc", "circle"):
        if abs(math.dist(p, c.c) - c.radius) > tol:
            return False
        if c.kind == "circle":
            return True
        pts = _curve_pts(c, 96)
        return min(math.dist(p, q) for q in pts) < max(tol, c.radius * abs(c.sweep) / 96)
    pts = _curve_pts(c, 96)
    return bool(pts) and min(math.dist(p, q) for q in pts) < 0.05


def _meets(a, b, tol=1e-3):
    """Whether two loop curves touch: a shared end, or a crossing on both."""
    ea = _ends(a)
    eb = _ends(b)
    if any(math.dist(p, q) < tol for p in ea for q in eb):
        return True
    return any(_on_curve(a, x) and _on_curve(b, x) for x in _intersect(a, b))


def _ends(c):
    if c.kind == "circle":
        return []
    pts = _curve_pts(c, 8)
    return [pts[0], pts[-1]] if pts else []


def _chain(curves):
    """An order of the curves in which each meets the next (a closed cycle),
    or None."""
    m = len(curves)
    if m > 12:
        return None
    adj = [[j for j in range(m) if j != i and _meets(curves[i], curves[j])] for i in range(m)]

    def walk(path, seen):
        if len(path) == m:
            return path if path[0] in adj[path[-1]] else None
        for j in adj[path[-1]]:
            if j not in seen:
                r = walk(path + [j], seen | {j})
                if r:
                    return r
        return None
    return walk([0], {0})


def _intersect(a, b):
    """Intersections of two curves (line/arc/circle), as sketch points."""
    def circ(c):
        return c.kind in ("arc", "circle")
    if a.kind == "line" and b.kind == "line":
        (x1, y1), (x2, y2) = a.p0, a.p1
        (x3, y3), (x4, y4) = b.p0, b.p1
        d = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
        if abs(d) < 1e-12:
            return []
        t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / d
        return [(x1 + t * (x2 - x1), y1 + t * (y2 - y1))]
    if a.kind == "line" and circ(b) or b.kind == "line" and circ(a):
        ln, c = (a, b) if a.kind == "line" else (b, a)
        (x1, y1), (x2, y2) = ln.p0, ln.p1
        dx, dy = x2 - x1, y2 - y1
        fx, fy = x1 - c.c[0], y1 - c.c[1]
        A = dx * dx + dy * dy
        B = 2 * (fx * dx + fy * dy)
        Cc = fx * fx + fy * fy - c.radius ** 2
        disc = B * B - 4 * A * Cc
        if disc < -1e-9 or A == 0:
            return []
        s = math.sqrt(max(disc, 0))
        return [(x1 + t * dx, y1 + t * dy) for t in ((-B - s) / (2 * A), (-B + s) / (2 * A))]
    if circ(a) and circ(b):
        (x0, y0), r0 = a.c, a.radius
        (x1, y1), r1 = b.c, b.radius
        d = math.dist(a.c, b.c)
        if d < 1e-12 or d > r0 + r1 + 1e-9 or d < abs(r0 - r1) - 1e-9:
            return []
        aa = (r0 * r0 - r1 * r1 + d * d) / (2 * d)
        h = math.sqrt(max(r0 * r0 - aa * aa, 0))
        xm, ym = x0 + aa * (x1 - x0) / d, y0 + aa * (y1 - y0) / d
        return [(xm + h * (y1 - y0) / d, ym - h * (x1 - x0) / d),
                (xm - h * (y1 - y0) / d, ym + h * (x1 - x0) / d)]
    return []


def poly_area(poly):
    return 0.5 * sum(poly[i][0] * poly[(i + 1) % len(poly)][1]
                     - poly[(i + 1) % len(poly)][0] * poly[i][1] for i in range(len(poly)))


def profile_polys(pr: Profile, by_pid: dict):
    """[(polygon, outer)] for a profile, or None if any loop fails."""
    out = []
    for lp in pr.loops:
        p = loop_polygon(lp, by_pid)
        if p is None or len(p) < 3:
            return None
        out.append((p, lp.outer))
    return out
