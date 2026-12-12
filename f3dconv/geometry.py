"""
Sketch curve geometry decoder.

Curve geometry is serialised inside the SketchesRoot..BodiesRoot region of the
bulk stream. Each curve record is delimited by an "EntityGenesis" attribute and
carries a type code (the u32 just before its first double run) followed by the
curve's control geometry as (x, y, z) triples in centimetres, expressed in the
owning sketch's 2D frame (z == 0 on the sketch plane).

Type codes (low byte = primitive, high bits = flags):
    0x000  the real line definition: start point + (direction * length) vector
           + a redundant unit direction. This is what we decode.
    0x004  a curve's axis-aligned BOUNDING BOX (4 corner points), not the curve
           itself - ignored.
    0x200  flag bit: construction / reference geometry
    (0x000 records whose delta is not parallel to the stored unit direction are
     arcs / splines - skipped until typed)

Sketch plane: validated against a STEP export of the same model, every sketch
in this document lies on the world XY plane (the part is a 2D cross-section
extruded along Z). The decoded 2D coordinates overlay the STEP cross-section
almost exactly, so we place curves directly on XY.

(An earlier revision scanned for "frames" - pairs of consecutive orthonormal
unit vectors - and treated them as per-sketch planes. That was wrong: the unit
*direction* field stored inside each line record makes two perpendicular lines
look like an orthonormal XZ/YZ/rotated frame, so the scan invented planes that
do not exist and scattered the geometry across them. See docs/FORMAT.md.)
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


def _construction_flag(d, a, b):
    """Read a curve entity's construction flag from its EntityGenesis block.

    Each curve carries a fixed u32 slot that is 1 for construction / reference
    geometry and 0 for real geometry that bounds a solid. It sits in the signature
    ``0x1000000, <ref>, 0, 0, 0x100, FLAG, 0x1, 0x100``. (Verified against a STEP
    export: flag==0 edges reproduce the body outline; flag==1 are the mirror
    centre-lines, trimmed chords and other reference lines absent from the solid.)
    """
    try:
        u = [_u32(d, i) for i in range(a, b - 4, 4)]
    except Exception:
        return False
    for i in range(len(u) - 7):
        if (u[i] == 0x1000000 and u[i + 2] == 0 and u[i + 3] == 0
                and u[i + 4] == 0x100 and u[i + 6] == 0x1 and u[i + 7] == 0x100):
            return u[i + 5] != 0
    return False


def _curve_records(d, lo, hi):
    """Yield (offset, (x0,y0), (x1,y1), construction) for planar lines."""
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
                    # Only type 0x000 carries the real line geometry. (0x004 is the
                    # curve's bounding box; its first two points are a bbox edge, not
                    # the line, so we must not use it.)
                    if tc == 0 and c >= 9:
                        v = [_f64(d, i + 8 * k) for k in range(9)]
                        if abs(v[2]) < 1e-6 and abs(v[5]) < 1e-6 and abs(v[8]) < 1e-6:
                            dlen = math.hypot(v[3], v[4])     # |direction*length|
                            ulen = math.hypot(v[6], v[7])     # stored unit direction
                            if 1e-4 < dlen < 1e3 and abs(ulen - 1) < 1e-3:
                                cross = v[3] * v[7] - v[4] * v[6]
                                if abs(cross) < 1e-4 * dlen:  # delta ∥ unit dir => line
                                    constr = _construction_flag(d, a, b)
                                    yield a, (v[0], v[1]), (v[0] + v[3], v[1] + v[4]), constr
                    break
                i = j
                continue
            i += 1


def extract_sketches(bulk: bytes, lo: int | None = None, hi: int | None = None):
    """Decode the sketch line geometry onto the XY plane. Returns list[SketchGroup].

    All sketch geometry in this document lies on XY (verified against a STEP
    export), so we gather every decoded line into one XY sketch group, dropping
    exact duplicates. Splitting these lines back into the model's individual
    sketches needs the sketch entity graph, which is not yet walked.
    """
    if lo is None:
        lo = bulk.find(b"SketchesRoot")
        lo = 0 if lo == -1 else lo
    if hi is None:
        hi = bulk.find(b"BodiesRoot")
        hi = len(bulk) if hi == -1 else hi
    group = SketchGroup(index=0, x_dir=(1.0, 0.0, 0.0), y_dir=(0.0, 1.0, 0.0),
                        origin_mm=(0.0, 0.0, 0.0))
    seen = set()
    for off, p, q, constr in _curve_records(bulk, lo, hi):
        seg = Segment(round(p[0] * CM_TO_MM, 4), round(p[1] * CM_TO_MM, 4),
                      round(q[0] * CM_TO_MM, 4), round(q[1] * CM_TO_MM, 4), constr)
        key = tuple(sorted(((seg.x0, seg.y0), (seg.x1, seg.y1))))
        if 1e-4 < seg.length() < 1e4 and key not in seen:
            seen.add(key)
            group.segments.append(seg)
    return [group] if group.segments else []


def extract_line_segments(bulk: bytes, lo=None, hi=None):
    """Flat list of all decoded line segments (compat / quick checks)."""
    segs = []
    for g in extract_sketches(bulk, lo, hi):
        segs.extend(g.segments)
    return segs
