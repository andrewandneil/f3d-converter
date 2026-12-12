"""
Sketch curve geometry decoder.

Curve geometry is serialised inside the SketchesRoot..BodiesRoot region of the
bulk stream. Each curve record is delimited by an "EntityGenesis" attribute and
carries a type code (the u32 just before its first double run) followed by the
curve's control geometry as (x, y, z) triples in centimetres, expressed in the
owning sketch's 2D frame (z == 0 on the sketch plane).

Type codes (low byte = primitive, high bits = flags):
    0x004  line, two explicit endpoints  P0, P1
    0x000  line, start point + (direction * length)
    0x200  flag bit: construction / reference geometry
    (other 0x000 records with 24-31 doubles are arcs / splines - not yet typed)

Sketch planes are stored as a frame: two orthonormal 3D unit vectors (the
sketch x-axis and y-axis) with an origin. We recover every frame, then assign
each curve to the frame nearest it in the stream, which groups curves by sketch
and lets us place each sketch on its true plane.
"""
from __future__ import annotations
import struct
import math
from dataclasses import dataclass, field

from .ir import CM_TO_MM


def _f64(d, i): return struct.unpack_from('<d', d, i)[0]
def _u32(d, i): return struct.unpack_from('<I', d, i)[0]
def _finite_coord(x): return math.isfinite(x) and abs(x) < 1e4


def _vec(d, i): return (_f64(d, i), _f64(d, i + 8), _f64(d, i + 16))
def _norm(v): return math.sqrt(sum(x * x for x in v))
def _dot(a, b): return sum(x * y for x, y in zip(a, b))
def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


@dataclass
class Segment:
    x0: float
    y0: float
    x1: float
    y1: float
    construction: bool = False

    def length(self) -> float:
        return math.hypot(self.x1 - self.x0, self.y1 - self.y0)


@dataclass
class SketchGroup:
    index: int
    x_dir: tuple[float, float, float]
    y_dir: tuple[float, float, float]
    origin_mm: tuple[float, float, float]
    segments: list[Segment] = field(default_factory=list)

    @property
    def normal(self):
        return _cross(self.x_dir, self.y_dir)

    def plane_name(self) -> str:
        """Classify the plane against the world origin planes, else 'custom'."""
        def close(a, b): return all(abs(x - y) < 1e-6 for x, y in zip(a, b))
        x, y = self.x_dir, self.y_dir
        if close(x, (1, 0, 0)) and close(y, (0, 1, 0)):
            return "XY"
        if close(x, (1, 0, 0)) and close(y, (0, 0, 1)):
            return "XZ"
        if close(x, (0, 1, 0)) and close(y, (0, 0, 1)):
            return "YZ"
        return "custom"


def _find_frames(d, lo, hi):
    """Recover sketch-plane frames: two consecutive orthonormal unit vectors."""
    frames = []
    i = lo
    while i < hi - 48:
        try:
            a = _vec(d, i)
            b = _vec(d, i + 24)
        except Exception:
            i += 8
            continue
        if all(math.isfinite(x) for x in a + b) \
                and abs(_norm(a) - 1) < 1e-7 and abs(_norm(b) - 1) < 1e-7 \
                and abs(_dot(a, b)) < 1e-7:
            origin = _vec(d, i - 24)   # the triple just before the x-axis
            frames.append((i, a, b, origin))
            i += 48
            continue
        i += 8
    return frames


def _curve_records(d, lo, hi):
    """Yield (offset, kind, (x0,y0), (x1,y1), construction) for planar lines."""
    occ = []
    s = lo
    while True:
        k = d.find(b"EntityGenesis", s)
        if k == -1 or k > hi:
            break
        occ.append(k)
        s = k + 1
    occ.append(hi)
    for a, b in zip(occ, occ[1:]):
        i = a
        while i < b - 8:
            if _finite_coord(_f64(d, i)):
                j = i
                c = 0
                while j < b - 8 and _finite_coord(_f64(d, j)):
                    c += 1
                    j += 8
                if c >= 6:
                    tc = _u32(d, i - 8)
                    if tc < 0x1000 and (tc & 0xFF) == 4:
                        # type 0x004: line as two explicit endpoints (unambiguous).
                        v = [_f64(d, i + 8 * k) for k in range(6)]
                        if abs(v[2]) < 1e-6 and abs(v[5]) < 1e-6:
                            yield a, (v[0], v[1]), (v[3], v[4]), bool(tc & 0x200)
                    elif tc == 0 and c >= 9:
                        # type 0x000 line: start + delta + unit-direction. We accept
                        # it only when the delta is parallel to the stored unit
                        # direction, which rejects arcs/splines sharing this code.
                        v = [_f64(d, i + 8 * k) for k in range(9)]
                        if abs(v[2]) < 1e-6 and abs(v[5]) < 1e-6 and abs(v[8]) < 1e-6:
                            dlen = math.hypot(v[3], v[4])
                            ulen = math.hypot(v[6], v[7])
                            if 1e-4 < dlen < 1e3 and abs(ulen - 1) < 1e-3:
                                cross = v[3] * v[7] - v[4] * v[6]
                                if abs(cross) < 1e-4 * dlen:   # delta ∥ unit dir => line
                                    yield a, (v[0], v[1]), (v[0] + v[3], v[1] + v[4]), False
                    break
                i = j
                continue
            i += 1


def extract_sketches(bulk: bytes, lo: int | None = None, hi: int | None = None):
    """Decode sketches grouped by plane. Returns list[SketchGroup] (mm)."""
    if lo is None:
        lo = bulk.find(b"SketchesRoot")
        lo = 0 if lo == -1 else lo
    if hi is None:
        hi = bulk.find(b"BodiesRoot")
        hi = len(bulk) if hi == -1 else hi
    frames = _find_frames(bulk, lo, hi)
    if not frames:
        # fall back: single XY sketch
        frames = [(lo, (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 0.0))]
    groups: dict[int, SketchGroup] = {}
    for off, p, q, constr in _curve_records(bulk, lo, hi):
        fi = min(range(len(frames)), key=lambda k: abs(frames[k][0] - off))
        if fi not in groups:
            foff, xa, ya, o = frames[fi]
            groups[fi] = SketchGroup(
                index=fi, x_dir=xa, y_dir=ya,
                origin_mm=(o[0] * CM_TO_MM, o[1] * CM_TO_MM, o[2] * CM_TO_MM))
        seg = Segment(round(p[0] * CM_TO_MM, 4), round(p[1] * CM_TO_MM, 4),
                      round(q[0] * CM_TO_MM, 4), round(q[1] * CM_TO_MM, 4), constr)
        if 1e-4 < seg.length() < 1e4:
            groups[fi].segments.append(seg)
    out = [g for g in groups.values() if g.segments]
    for n, g in enumerate(out):
        g.index = n
    return out


def extract_line_segments(bulk: bytes, lo=None, hi=None):
    """Flat list of all decoded line segments (compat / quick checks)."""
    segs = []
    for g in extract_sketches(bulk, lo, hi):
        segs.extend(g.segments)
    return segs
