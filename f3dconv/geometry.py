"""
Sketch curve geometry decoder.

Curve geometry is serialised inside the SketchesRoot..BodiesRoot region of the
bulk stream. Each curve record is delimited by an "EntityGenesis" attribute and
carries a type code (the u32 just before its first double run) followed by the
curve's control geometry as (x, y, z) triples in centimetres.

Decoded type codes (low byte is the primitive, high bits are flags):
    0x004  line, given as two explicit endpoints  P0, P1
    0x000  line, given as start point + (direction * length) vector
    0x200  flag bit: construction / reference geometry
    (other 0x000 records with 24-31 doubles are arcs / splines - not yet typed)

Only planar (z == 0) line segments are returned today; arcs, circles and the
per-sketch plane assignment are future work (see docs/FORMAT.md).
"""
from __future__ import annotations
import struct
import math
from dataclasses import dataclass

from .ir import CM_TO_MM


def _f64(d, i): return struct.unpack_from('<d', d, i)[0]
def _u32(d, i): return struct.unpack_from('<I', d, i)[0]
def _finite_coord(x): return math.isfinite(x) and abs(x) < 1e4


@dataclass
class Segment:
    x0: float
    y0: float
    x1: float
    y1: float
    construction: bool = False

    def length(self) -> float:
        return math.hypot(self.x1 - self.x0, self.y1 - self.y0)


def _records(d, lo, hi):
    """Yield (record_offset, double_run_offset, ndoubles) per EntityGenesis record."""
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
                if c >= 3:
                    yield a, i, c
                    break
                i = j
                continue
            i += 1


def extract_line_segments(bulk: bytes, lo: int | None = None, hi: int | None = None):
    """Decode planar line segments (mm) from the sketch region."""
    if lo is None:
        lo = bulk.find(b"SketchesRoot")
        lo = 0 if lo == -1 else lo
    if hi is None:
        hi = bulk.find(b"BodiesRoot")
        hi = len(bulk) if hi == -1 else hi
    segs: list[Segment] = []
    for _rec, run, n in _records(bulk, lo, hi):
        tc = _u32(bulk, run - 8)
        if tc >= 0x1000:
            continue
        prim = tc & 0xFF
        construction = bool(tc & 0x200)
        if n < 6:
            continue
        p = [_f64(bulk, run + 8 * k) * CM_TO_MM for k in range(6)]
        if abs(p[2]) > 1e-6 or abs(p[5]) > 1e-6:
            continue  # non-planar; needs sketch-plane transform
        if prim == 4:                          # explicit endpoints
            x0, y0, x1, y1 = p[0], p[1], p[3], p[4]
        elif tc == 0:                          # start + direction*length
            x0, y0 = p[0], p[1]
            x1, y1 = p[0] + p[3], p[1] + p[4]
        else:
            continue
        seg = Segment(round(x0, 4), round(y0, 4), round(x1, 4), round(y1, 4), construction)
        if seg.length() > 1e-4 and seg.length() < 1e4:
            segs.append(seg)
    return segs
