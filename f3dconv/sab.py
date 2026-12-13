"""Reader for ASM (Autodesk ShapeManager) binary BRep files: ``.smb`` / ``.smbh``.

These are ACIS SAB streams with the ``ASM BinaryFile8`` signature, i.e. 8-byte
integers and entity references.  Each record is a sequence of tagged tokens
ending in a terminator; the record type is spelled by sub-identifier tokens
followed by an identifier (``plane`` + ``surface`` -> ``plane-surface``).

Fusion writes model units in centimetres; :func:`load` scales positions and
lengths to millimetres.
"""
from __future__ import annotations

import math
import struct
from dataclasses import dataclass, field

# token tags
T_CHAR, T_SHORT, T_LONG, T_FLOAT, T_DOUBLE = 0x02, 0x03, 0x04, 0x05, 0x06
T_STR8, T_STR16, T_STR32 = 0x07, 0x08, 0x09
T_TRUE, T_FALSE = 0x0A, 0x0B
T_REF = 0x0C
T_IDENT, T_SUBIDENT = 0x0D, 0x0E
T_SUB_OPEN, T_SUB_CLOSE = 0x0F, 0x10
T_TERM = 0x11
T_STR64 = 0x12
T_POS, T_VEC = 0x13, 0x14
T_ENUM = 0x15
T_VEC2 = 0x16


class Ref(int):
    """An entity reference (record index); -1 means none."""

    def __repr__(self):
        return f"${int(self)}"


class Pos(tuple):
    pass


class Vec(tuple):
    pass


class Enum(int):
    pass


@dataclass
class Record:
    index: int
    type: str
    tokens: list = field(default_factory=list)

    def refs(self):
        return [t for t in self.tokens if isinstance(t, Ref)]

    def of(self, kind):
        return [t for t in self.tokens if type(t) is kind]

    def __repr__(self):
        return f"<#{self.index} {self.type} {self.tokens[:12]}>"


class SabError(ValueError):
    pass


def _read(b: bytes):
    if not b.startswith(b"ASM BinaryFile8") and not b.startswith(b"ACIS BinaryFile"):
        raise SabError("not an ASM/ACIS binary file")
    sig = 15
    wide = b[14:15] == b"8"
    isz = 8 if wide else 4
    p = sig
    ifmt = "<q" if wide else "<i"
    header = struct.unpack_from("<4q" if wide else "<4i", b, p)
    p += 4 * isz
    recs: list[Record] = []
    toks: list = []
    names: list[str] = []
    n = len(b)
    while p < n:
        t = b[p]
        p += 1
        if t == T_TERM:
            recs.append(Record(len(recs), "-".join(names), toks))
            toks, names = [], []
        elif t == T_IDENT or t == T_SUBIDENT:
            ln = b[p]
            p += 1
            s = b[p:p + ln].decode("latin-1")
            p += ln
            if not toks:
                names.append(s)
            else:
                toks.append(("id" if t == T_IDENT else "sub", s))
        elif t == T_STR8:
            ln = b[p]
            p += 1
            toks.append(b[p:p + ln].decode("latin-1"))
            p += ln
        elif t == T_STR16:
            ln = struct.unpack_from("<H", b, p)[0]
            p += 2
            toks.append(b[p:p + ln].decode("latin-1"))
            p += ln
        elif t == T_STR32:
            ln = struct.unpack_from("<I", b, p)[0]
            p += 4
            toks.append(b[p:p + ln].decode("latin-1"))
            p += ln
        elif t == T_STR64:
            ln = struct.unpack_from("<Q", b, p)[0]
            p += 8
            toks.append(b[p:p + ln].decode("latin-1"))
            p += ln
        elif t == T_LONG:
            toks.append(struct.unpack_from(ifmt, b, p)[0])
            p += isz
        elif t == T_REF:
            toks.append(Ref(struct.unpack_from(ifmt, b, p)[0]))
            p += isz
        elif t == T_ENUM:
            toks.append(Enum(struct.unpack_from(ifmt, b, p)[0]))
            p += isz
        elif t == T_DOUBLE:
            toks.append(struct.unpack_from("<d", b, p)[0])
            p += 8
        elif t == T_FLOAT:
            toks.append(struct.unpack_from("<f", b, p)[0])
            p += 4
        elif t == T_CHAR:
            toks.append(b[p])
            p += 1
        elif t == T_SHORT:
            toks.append(struct.unpack_from("<h", b, p)[0])
            p += 2
        elif t == T_POS:
            toks.append(Pos(struct.unpack_from("<3d", b, p)))
            p += 24
        elif t == T_VEC:
            toks.append(Vec(struct.unpack_from("<3d", b, p)))
            p += 24
        elif t == T_VEC2:
            toks.append(Vec(struct.unpack_from("<2d", b, p)))
            p += 16
        elif t == T_TRUE:
            toks.append(True)
        elif t == T_FALSE:
            toks.append(False)
        elif t == T_SUB_OPEN:
            toks.append("{")
        elif t == T_SUB_CLOSE:
            toks.append("}")
        else:
            raise SabError(f"unknown tag 0x{t:02x} at {p - 1}")
        if names and names[-1] == "End-of-ASM-data":
            break
    return header, recs


# ----------------------------------------------------------------------------
# geometry/topology model


@dataclass
class Curve:
    kind: str                      # "line" | "circle" | "ellipse" | other
    point: tuple = None            # line root / ellipse centre (mm)
    dir: tuple = None              # line direction / ellipse normal
    major: tuple = None            # ellipse major axis vector (mm)
    ratio: float = 1.0

    @property
    def radius(self):
        return math.sqrt(sum(c * c for c in self.major)) if self.major else None


@dataclass
class Surface:
    kind: str                      # "plane" | "cone" | other
    point: tuple = None
    normal: tuple = None
    major: tuple = None
    ratio: float = 1.0
    sin_half: float = 0.0
    cos_half: float = 1.0

    @property
    def radius(self):
        return math.sqrt(sum(c * c for c in self.major)) if self.major else None

    @property
    def is_cylinder(self):
        return self.kind == "cone" and abs(self.sin_half) < 1e-12


@dataclass
class Edge:
    index: int
    start: tuple
    end: tuple
    curve: Curve | None
    params: tuple = (0.0, 0.0)
    sense_reversed: bool = False


@dataclass
class Face:
    index: int
    surface: Surface | None
    reversed: bool
    loops: list                    # list[list[(Edge, reversed_coedge)]]


@dataclass
class Body:
    index: int
    faces: list
    wire_edges: list
    attribs: dict
    transform: tuple | None = None

    @property
    def is_solid(self):
        return bool(self.faces)


class Model:
    """Positional decoding of ASM entities (fields after attrib, id, history)."""

    def __init__(self, data: bytes):
        self.header, self.records = _read(data)
        # Fusion's internal length unit is the centimetre (the header's first
        # double is a display scale, 10 in .smb and 50 in .smbh)
        self.scale = 10.0
        self._edges, self._curves, self._surfs = {}, {}, {}

    def rec(self, ref):
        ref = int(ref)
        if 0 <= ref < len(self.records):
            return self.records[ref]
        return None

    @staticmethod
    def f(r, i):
        """i-th type-specific field (after attrib, id, history)."""
        return r.tokens[3 + i]

    def _s(self, v):
        return tuple(c * self.scale for c in v)

    def curve(self, ref):
        r = self.rec(ref)
        if r is None:
            return None
        if r.index not in self._curves:
            if r.type == "straight-curve":
                c = Curve("line", self._s(self.f(r, 0)), tuple(self.f(r, 1)))
            elif r.type == "ellipse-curve":
                ratio = self.f(r, 3)
                c = Curve("circle" if abs(ratio - 1) < 1e-12 else "ellipse",
                          self._s(self.f(r, 0)), tuple(self.f(r, 1)),
                          self._s(self.f(r, 2)), ratio)
            elif r.type == "intcurve-curve":
                c = self._intcurve(r)
            else:
                c = Curve(r.type)
            self._curves[r.index] = c
        return self._curves[r.index]

    def _subtypes(self):
        """Every '{ ... }' sub-type block in file order: (tokens, start). A
        later '{ ref n }' stands for the n-th of them."""
        if not hasattr(self, "_subs"):
            self._subs = []
            for r in self.records:
                for i, x in enumerate(r.tokens):
                    if x == "{" and not (i + 1 < len(r.tokens)
                                         and isinstance(r.tokens[i + 1], tuple)
                                         and r.tokens[i + 1][1] == "ref"):
                        self._subs.append((r.tokens, i))
        return self._subs

    def _intcurve(self, r):
        """An exact B-spline (nubs / nurbs): degree, closure, distinct knots
        with multiplicities (an end knot's is the degree: the clamped vector
        repeats it once more), control points (x, y, z[, w], cm)."""
        t, i0 = r.tokens, r.tokens.index("{") if "{" in r.tokens else 0
        for _ in range(8):
            if (i0 + 2 < len(t) and isinstance(t[i0 + 1], tuple)
                    and t[i0 + 1][1] == "ref"):
                subs = self._subtypes()
                n = int(t[i0 + 2])
                if not 0 <= n < len(subs):
                    break
                t, i0 = subs[n]
            else:
                break
        k = next((i for i in range(i0, len(t)) if isinstance(t[i], tuple) and len(t[i]) == 2
                  and t[i][1] in ("nubs", "nurbs")), None)
        c = Curve(r.type)
        if k is None:
            return c
        try:
            rational = t[k][1] == "nurbs"
            deg, nk = int(t[k + 1]), int(t[k + 3])
            q = k + 4
            knots = []
            for j in range(nk):
                knots += [float(t[q])] * int(t[q + 1])
                q += 2
            knots = [knots[0]] + knots + [knots[-1]]
            npole = len(knots) - deg - 1
            w = 4 if rational else 3
            poles, weights = [], []
            for j in range(npole):
                v = [float(x) for x in t[q:q + w]]
                poles.append(self._s(v[:3]))
                if rational:
                    weights.append(v[3])
                q += w
        except (TypeError, ValueError, IndexError):
            return c
        c.kind = "spline"
        c.degree, c.knots, c.poles = deg, knots, poles
        c.weights = weights or None
        return c

    def surface(self, ref):
        r = self.rec(ref)
        if r is None:
            return None
        if r.index not in self._surfs:
            if r.type == "plane-surface":
                s = Surface("plane", self._s(self.f(r, 0)), tuple(self.f(r, 1)),
                            tuple(self.f(r, 2)))
            elif r.type == "cone-surface":
                dbl = [t for t in r.tokens[3:] if type(t) is float]
                s = Surface("cone", self._s(self.f(r, 0)), tuple(self.f(r, 1)),
                            self._s(self.f(r, 2)), dbl[0], dbl[1], dbl[2])
            elif r.type == "sphere-surface":
                s = Surface("sphere", self._s(self.f(r, 0)))
                s.r = float(self.f(r, 1)) * self.scale
                s.uvdir, s.pole = tuple(self.f(r, 2)), tuple(self.f(r, 3))
            elif r.type == "torus-surface":
                s = Surface("torus", self._s(self.f(r, 0)), tuple(self.f(r, 1)))
                s.major_r = float(self.f(r, 2)) * self.scale
                s.minor_r = float(self.f(r, 3)) * self.scale
            elif r.type == "spline-surface":
                s = self._splsurf(r)
            else:
                s = Surface(r.type)
            self._surfs[r.index] = s
        return self._surfs[r.index]

    def _block(self, t, i0):
        """The sub-type block opening at t[i0], following '{ ref n }'."""
        for _ in range(8):
            if (i0 + 2 < len(t) and isinstance(t[i0 + 1], tuple)
                    and t[i0 + 1][1] == "ref"):
                subs = self._subtypes()
                n = int(t[i0 + 2])
                if not 0 <= n < len(subs):
                    return None
                t, i0 = subs[n]
            else:
                return t, i0
        return None

    def _splsurf(self, r):
        """A spline surface: the B-spline (nubs / nurbs) ACIS keeps for it
        (exact for an exact one, its fit for a procedural one: the surface
        Fusion writes to STEP). Its own, not one of a surface it is made
        from: the last at the block's own depth."""
        t = r.tokens
        if "{" not in t:
            return Surface(r.type)
        blk = self._block(t, t.index("{"))
        if blk is None:
            return Surface(r.type)
        t, i0 = blk
        depth, best = 0, None
        for k in range(i0, len(t)):
            x = t[k]
            if x == "{":
                depth += 1
            elif x == "}":
                depth -= 1
                if depth == 0:
                    break
            elif depth == 1 and isinstance(x, tuple) and len(x) == 2 and \
                    x[1] in ("nubs", "nurbs"):
                got = self._bs3_surface(t, k)
                if got is not None:
                    best = got
        s = Surface("spline" if best else r.type)
        if best:
            s.du, s.dv, s.uknots, s.vknots, s.poles, s.weights = best
        return s

    def _bs3_surface(self, t, k):
        """nubs|nurbs du dv [rational directions, nurbs] u-closure
        v-closure u-singular v-singular (number of u knots) (number of v
        knots) (knot, multiplicity)... poles along u for each v (x, y,
        z[, w])."""
        try:
            rational = t[k][1] == "nurbs"
            q = k + 3
            # a rational one names its rational directions (u, v, both)
            if rational and isinstance(t[q], tuple):
                q += 1
            ints = list(t[k + 1:k + 3]) + list(t[q:q + 6])
            if not all(isinstance(x, int) and not isinstance(x, (bool, Ref)) for x in ints):
                return None
            du, dv, _, _, _, _, nku, nkv = ints
            if du < 1 or dv < 1 or nku < 2 or nkv < 2:
                return None
            q += 6
            kn = []
            for n in (nku, nkv):
                ks = []
                for _ in range(n):
                    if type(t[q]) is not float or not isinstance(t[q + 1], int):
                        return None
                    ks += [float(t[q])] * int(t[q + 1])
                    q += 2
                kn.append([ks[0]] + ks + [ks[-1]])
            npu, npv = len(kn[0]) - du - 1, len(kn[1]) - dv - 1
            if npu < 1 or npv < 1:
                return None
            w = 4 if rational else 3
            grid, wts = [], []
            for j in range(npv):
                row, wr = [], []
                for i in range(npu):
                    v = t[q:q + w]
                    if len(v) < w or not all(type(x) is float for x in v):
                        return None
                    row.append(self._s(v[:3]))
                    if rational:
                        wr.append(float(v[3]))
                    q += w
                grid.append(row)
                wts.append(wr)
            if q >= len(t) or type(t[q]) is not float:
                return None
            # poles[i][j]: i along u, j along v
            poles = [[grid[j][i] for j in range(npv)] for i in range(npu)]
            weights = [[wts[j][i] for j in range(npv)] for i in range(npu)] if rational else None
            return du, dv, kn[0], kn[1], poles, weights
        except (IndexError, TypeError, ValueError):
            return None

    def point(self, vref):
        v = self.rec(vref)
        p = self.rec(self.f(v, 2))
        return self._s(self.f(p, 0))

    def edge(self, ref):
        r = self.rec(ref)
        if r.index not in self._edges:
            e = Edge(r.index, self.point(self.f(r, 0)), self.point(self.f(r, 2)),
                     self.curve(self.f(r, 5)), (self.f(r, 1), self.f(r, 3)),
                     bool(self.f(r, 6)))
            self._edges[r.index] = e
        return self._edges[r.index]

    def attribs_of(self, ref):
        out = []
        a = self.rec(ref)
        seen = set()
        while a is not None and a.index not in seen and "attrib" in a.type:
            seen.add(a.index)
            out.append([t for t in a.tokens[3:] if not isinstance(t, Ref)])
            a = self.rec(self.f(a, 0))      # attrib: next, prev, owner
        return out

    def _chain(self, ref, slot=0):
        seen = set()
        r = self.rec(ref)
        while r is not None and r.index not in seen:
            seen.add(r.index)
            yield r
            r = self.rec(self.f(r, slot))

    def bodies(self):
        out = []
        for r in self.records:
            if r.type != "body":
                continue
            faces, wires = [], []
            for lump in self._chain(self.f(r, 0)):
                for shell in self._chain(self.f(lump, 1)):
                    for face in self._chain(self.f(shell, 2)):
                        faces.append(self._face(face))
                    for w in self._chain(self.f(shell, 3)):
                        wires.extend(self._wire_edges(w))
            for w in self._chain(self.f(r, 1)):
                wires.extend(self._wire_edges(w))
            out.append(Body(r.index, faces, wires, self.attribs_of(r.tokens[0]),
                            self._xform(self.f(r, 2))))
        return out

    def _xform(self, ref):
        r = self.rec(ref)
        if r is None:
            return None
        return r.tokens[2:7]

    def _face(self, fr):
        loops = [self._loop(lr) for lr in self._chain(self.f(fr, 1))]
        return Face(fr.index, self.surface(self.f(fr, 4)), bool(self.f(fr, 5)), loops)

    def _loop(self, lr):
        out = []
        for c in self._chain(self.f(lr, 1)):
            out.append((self.edge(self.f(c, 3)), bool(self.f(c, 4))))
        return out

    def _wire_edges(self, wr):
        # wire: next, coedge, owner...
        out, seen, stack = [], set(), [self.rec(self.f(wr, 1))]
        while stack:
            c = stack.pop()
            if c is None or c.index in seen or c.type != "coedge":
                continue
            seen.add(c.index)
            out.append(self.edge(self.f(c, 3)))
            stack.extend(self.rec(self.f(c, k)) for k in (0, 1, 2))
        return out


def load(data: bytes) -> Model:
    return Model(data)
