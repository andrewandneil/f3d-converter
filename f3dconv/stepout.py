"""Write decoded ASM (SAB) bodies as an AP214 STEP file of solid B-reps.

Fusion embeds the final bodies of an inserted (XRef) design as ASM blobs.
SolidCraft reads B-reps from STEP, so those bodies are written out as STEP:
the same faces, edges and vertices, on exact surfaces and curves.

Covered: planes, cylinders, cones, spheres, tori, spline surfaces (the
B-spline ACIS keeps for each: exact, or the fit of a procedural one, as
Fusion's own STEP export has it); lines, circles, ellipses and B-spline
curves. A body with any other surface (an elliptical cone) is left out and
named in `skipped`.

Orientation: STEP's elementary surfaces have fixed normals (away from the
axis or centre); ACIS marks an inward one with a negative cone cosine or a
negative radius. The face's sense is flipped to match.
"""
from __future__ import annotations

import math

from . import sab


class _W:
    def __init__(self):
        self.lines = []
        self.n = 0
        self.pts = {}

    def add(self, text):
        self.n += 1
        self.lines.append(f"#{self.n}={text};")
        return f"#{self.n}"

    @staticmethod
    def f(x):
        x = float(x)
        if x == 0:
            return "0."
        s = repr(x)
        if "e" in s or "E" in s:
            m, e = s.lower().split("e")
            if "." not in m:
                m += "."
            return f"{m}E{int(e)}"
        return s if "." in s else s + "."

    def point(self, p):
        return self.add("CARTESIAN_POINT('',(%s))" % ",".join(self.f(v) for v in p))

    def dir(self, v):
        n = math.sqrt(sum(c * c for c in v)) or 1.0
        return self.add("DIRECTION('',(%s))" % ",".join(self.f(c / n) for c in v))

    def axis2(self, o, z, x):
        x = _perp(x, z)
        return self.add(f"AXIS2_PLACEMENT_3D('',{self.point(o)},{self.dir(z)},{self.dir(x)})")


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _norm(a):
    return math.sqrt(_dot(a, a))


def _perp(x, z):
    """x made perpendicular to z (any perpendicular if x is parallel)."""
    zn = _norm(z) or 1.0
    z = tuple(c / zn for c in z)
    x = _sub(x, tuple(c * _dot(x, z) for c in z))
    if _norm(x) < 1e-12:
        x = _cross(z, (1.0, 0.0, 0.0) if abs(z[0]) < 0.9 else (0.0, 1.0, 0.0))
    return x


class Unsupported(ValueError):
    pass


class _Body:
    """One body's STEP entities."""

    def __init__(self, w: _W, model: sab.Model, xf):
        self.w, self.m, self.xf = w, model, xf
        self.verts, self.edges, self.curves, self.surfs = {}, {}, {}, {}

    # transform (the body's own ASM transform, usually identity)
    def P(self, p):
        return self.xf(p) if self.xf else p

    def V(self, v):
        if not self.xf:
            return v
        o = self.xf((0.0, 0.0, 0.0))
        return _sub(self.xf(v), o)

    def vertex(self, p):
        key = tuple(round(c, 9) for c in p)
        if key not in self.verts:
            self.verts[key] = self.w.add(f"VERTEX_POINT('',{self.w.point(self.P(p))})")
        return self.verts[key]

    def curve(self, c):
        w = self.w
        if c is None:
            raise Unsupported("edge without a curve")
        if id(c) in self.curves:
            return self.curves[id(c)]
        if c.kind == "line":
            vec = w.add(f"VECTOR('',{w.dir(self.V(c.dir))},1.)")
            r = w.add(f"LINE('',{w.point(self.P(c.point))},{vec})")
        elif c.kind in ("circle", "ellipse"):
            ax = w.axis2(self.P(c.point), self.V(c.dir), self.V(c.major))
            r1 = c.radius
            if c.kind == "circle":
                r = w.add(f"CIRCLE('',{ax},{w.f(r1)})")
            else:
                r = w.add(f"ELLIPSE('',{ax},{w.f(r1)},{w.f(r1 * c.ratio)})")
        elif c.kind == "spline":
            r = self._bspline(c)
        else:
            raise Unsupported(f"curve {c.kind}")
        self.curves[id(c)] = r
        return r

    def _bspline(self, c):
        w = self.w
        pts = ",".join(w.point(self.P(p)) for p in c.poles)
        ks, mult = [], []
        for k in c.knots:
            if ks and abs(k - ks[-1]) < 1e-12:
                mult[-1] += 1
            else:
                ks.append(k)
                mult.append(1)
        km = "(%s),(%s)" % (",".join(str(m) for m in mult), ",".join(w.f(k) for k in ks))
        if not c.weights:
            return w.add(f"B_SPLINE_CURVE_WITH_KNOTS('',{c.degree},({pts}),"
                         f".UNSPECIFIED.,.F.,.F.,{km},.UNSPECIFIED.)")
        wt = ",".join(w.f(x) for x in c.weights)
        return w.add(f"(BOUNDED_CURVE() B_SPLINE_CURVE({c.degree},({pts}),.UNSPECIFIED.,.F.,.F.) "
                     f"B_SPLINE_CURVE_WITH_KNOTS({km},.UNSPECIFIED.) CURVE() "
                     f"GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({wt})) "
                     f"REPRESENTATION_ITEM(''))")

    def surface(self, s):
        """(STEP surface, flip): flip when ACIS's normal is the opposite of
        STEP's for that surface."""
        w = self.w
        if s is None:
            raise Unsupported("face without a surface")
        if s.kind == "plane":
            x = s.major if s.major and _norm(s.major) > 1e-12 else _perp((1.0, 0.0, 0.0), s.normal)
            return w.add(f"PLANE('',{w.axis2(self.P(s.point), self.V(s.normal), self.V(x))})"), False
        if s.kind == "cone":
            if abs(s.ratio - 1) > 1e-9:
                raise Unsupported("elliptical cone")
            flip = s.cos_half < 0
            if abs(s.sin_half) < 1e-12:
                ax = w.axis2(self.P(s.point), self.V(s.normal), self.V(s.major))
                return w.add(f"CYLINDRICAL_SURFACE('',{ax},{w.f(s.radius)})"), flip
            ang = math.atan2(abs(s.sin_half), abs(s.cos_half))
            # STEP's cone widens along its axis: turn the axis round if
            # ACIS's narrows along it
            widens = (s.sin_half > 0) == (s.cos_half > 0)
            z = s.normal if widens else tuple(-c for c in s.normal)
            ax = w.axis2(self.P(s.point), self.V(z), self.V(s.major))
            return w.add(f"CONICAL_SURFACE('',{ax},{w.f(s.radius)},{w.f(ang)})"), flip
        if s.kind == "sphere":
            ax = w.axis2(self.P(s.point), self.V(s.pole), self.V(s.uvdir))
            return w.add(f"SPHERICAL_SURFACE('',{ax},{w.f(abs(s.r))})"), s.r < 0
        if s.kind == "torus":
            x = _perp((1.0, 0.0, 0.0), s.normal)
            ax = w.axis2(self.P(s.point), self.V(s.normal), self.V(x))
            return (w.add(f"TOROIDAL_SURFACE('',{ax},{w.f(abs(s.major_r))},"
                          f"{w.f(abs(s.minor_r))})"), s.minor_r < 0)
        if s.kind == "spline":
            return self._bsurface(s), False
        raise Unsupported(f"surface {s.kind}")

    def _bsurface(self, s):
        w = self.w

        def km(knots):
            ks, mult = [], []
            for k in knots:
                if ks and abs(k - ks[-1]) < 1e-12:
                    mult[-1] += 1
                else:
                    ks.append(k)
                    mult.append(1)
            return "(%s)" % ",".join(str(m) for m in mult), "(%s)" % ",".join(w.f(k) for k in ks)
        grid = "(%s)" % ",".join("(%s)" % ",".join(w.point(self.P(p)) for p in row)
                                 for row in s.poles)
        (mu, ku), (mv, kv) = km(s.uknots), km(s.vknots)
        if not s.weights:
            return w.add(f"B_SPLINE_SURFACE_WITH_KNOTS('',{s.du},{s.dv},{grid},.UNSPECIFIED.,"
                         f".F.,.F.,.F.,{mu},{mv},{ku},{kv},.UNSPECIFIED.)")
        wt = "(%s)" % ",".join("(%s)" % ",".join(w.f(x) for x in row) for row in s.weights)
        return w.add(f"(BOUNDED_SURFACE() B_SPLINE_SURFACE({s.du},{s.dv},{grid},.UNSPECIFIED.,"
                     f".F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS({mu},{mv},{ku},{kv},"
                     f".UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() "
                     f"RATIONAL_B_SPLINE_SURFACE({wt}) REPRESENTATION_ITEM('') SURFACE())")

    def edge(self, e):
        if e.index not in self.edges:
            v0, v1 = self.vertex(e.start), self.vertex(e.end)
            q = _edge_piece(e)
            if q is not e.curve:
                # (kept alive: curves are written once per object, by id)
                self.__dict__.setdefault("_pieces", []).append(q)
            c = self.curve(q)
            sense = ".F." if e.sense_reversed else ".T."
            self.edges[e.index] = self.w.add(f"EDGE_CURVE('',{v0},{v1},{c},{sense})")
        return self.edges[e.index]

    def face(self, f):
        w = self.w
        surf, flip = self.surface(f.surface)
        bounds = []
        for lp in f.loops:
            oes = ",".join(w.add(f"ORIENTED_EDGE('',*,*,{self.edge(e)},{'.F.' if rev else '.T.'})")
                           for e, rev in lp)
            loop = w.add(f"EDGE_LOOP('',({oes}))")
            bounds.append(w.add(f"FACE_BOUND('',{loop},.T.)"))
        same = (not f.reversed) != flip
        return w.add(f"ADVANCED_FACE('',({','.join(bounds)}),{surf},{'.T.' if same else '.F.'})")

    def solid(self, body, name):
        faces = [self.face(f) for f in body.faces]
        shell = self.w.add(f"CLOSED_SHELL('',({','.join(faces)}))")
        return self.w.add(f"MANIFOLD_SOLID_BREP('{_q(name)}',{shell})")


def _edge_piece(e):
    """The part of a spline an edge runs along, as a spline of its own: a
    reader trims a closed curve between the edge's vertices whichever way
    round it likes. ACIS keeps the edge's range on its curve, negated when
    the edge runs against it (on some curves, not on others), and on a
    closed curve as much as a period below its start; the range taken is
    the one whose ends are the edge's vertices."""
    c = e.curve
    if c is None or c.kind != "spline" or not getattr(c, "knots", None):
        return c
    k0, kn = c.knots[0], c.knots[-1]
    per = kn - k0
    eps = 1e-9 * max(1.0, abs(per))
    closed = _dist(c.poles[0], c.poles[-1]) < 1e-9
    a0, b0 = e.params
    if abs(b0 - a0) <= eps:
        return c
    tol = max(1e-6, 1e-7 * max(abs(x) for pt in c.poles for x in pt))
    cands = [(-b0, -a0), (a0, b0)] if e.sense_reversed else [(a0, b0), (-b0, -a0)]
    for a, b in cands:
        if a > b:
            a, b = b, a
        if closed:
            while a < k0 - eps:
                a, b = a + per, b + per
            while b > kn + eps:
                a, b = a - per, b - per
        if a < k0 - eps or b > kn + eps:
            continue
        a, b = max(a, k0), min(b, kn)
        if a <= k0 + eps and b >= kn - eps:
            if closed and _dist(e.start, e.end) < tol:
                return c
            continue
        try:
            q = _bspline_piece(c, a, b)
        except Exception:  # noqa: BLE001
            continue
        ends = (q.poles[0], q.poles[-1])
        if all(any(_dist(v, x) < tol for x in ends) for v in (e.start, e.end)) and \
                _dist(ends[0], ends[1]) > tol:
            return q
    return c


def _dist(p, q):
    return sum((x - y) ** 2 for x, y in zip(p, q)) ** 0.5


def _bspline_piece(c, a, b):
    """The spline c on [a, b]: a and b inserted to full multiplicity
    (Boehm), the poles between taken (weights in homogeneous form)."""
    import copy
    p = c.degree
    U = list(c.knots)
    w = list(c.weights) if c.weights else [1.0] * len(c.poles)
    P = [tuple(x * wi for x in pt) + (wi,) for pt, wi in zip(c.poles, w)]
    for t in (a, b):
        have = sum(1 for k in U if abs(k - t) < 1e-12)
        for _ in range(max(0, p - have)):
            k = max(i for i in range(len(U) - 1) if U[i] <= t + 1e-15) if t < U[-1] else \
                max(i for i in range(len(U) - 1) if U[i] < U[-1])
            Q = []
            for i in range(len(P) + 1):
                if i <= k - p:
                    Q.append(P[i])
                elif i > k:
                    Q.append(P[i - 1])
                else:
                    den = U[i + p] - U[i]
                    al = (t - U[i]) / den if den else 0.0
                    Q.append(tuple(al * x + (1 - al) * y for x, y in zip(P[i], P[i - 1])))
            U.insert(k + 1, t)
            P = Q
    # clamped on [a, b]; with a at multiplicity p the curve there is the
    # pole before a's first knot (the first pole when a is the start)
    knots = [a] * (p + 1) + [k for k in U if a + 1e-12 < k < b - 1e-12] + [b] * (p + 1)
    n = len(knots) - p - 1
    start = next(i for i in range(len(U)) if abs(U[i] - a) < 1e-12)
    Pi = P[start - 1:start - 1 + n] if start >= 1 else P[:n]
    out = copy.copy(c)
    out.knots = knots
    out.poles = [tuple(x / q[-1] for x in q[:-1]) for q in Pi]
    out.weights = [q[-1] for q in Pi] if c.weights else None
    return out


def _q(s):
    return str(s).replace("\\", "\\\\").replace("'", "''")


def _xform(model, body_index):
    """The body's ASM transform as a point map (mm), or None if identity."""
    r = model.records[body_index]
    t = model.rec(model.f(r, 2))
    if t is None or t.type != "transform":
        return None
    try:
        rows = [tuple(float(x) for x in t.tokens[k]) for k in (2, 3, 4)]
        tr = tuple(float(x) * model.scale for x in t.tokens[5])
        sc = float(t.tokens[6])
    except (TypeError, ValueError, IndexError):
        return None
    ident = all(abs(rows[i][j] - (i == j)) < 1e-12 for i in range(3) for j in range(3))
    if ident and all(abs(c) < 1e-12 for c in tr) and abs(sc - 1) < 1e-12:
        return None

    def xf(p):
        # ACIS: row vectors, p' = p * R * s + t
        return tuple(sc * sum(p[i] * rows[i][j] for i in range(3)) + tr[j] for j in range(3))
    return xf


def write(path, model: sab.Model, bodies, names, product="Part"):
    """Write the bodies (sab.Body, from `model`) to a STEP file at path,
    each a MANIFOLD_SOLID_BREP named from `names`. -> (written, skipped)
    lists of names."""
    w = _W()
    ctx = w.add("(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(("
                "#4)) GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3,#5)) REPRESENTATION_CONTEXT('',''))")
    # units: mm, radian, steradian; uncertainty
    w.lines.append("#2=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));")
    w.lines.append("#3=(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));")
    w.lines.append("#4=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#2,'distance_accuracy_value','');")
    w.lines.append("#5=(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT());")
    w.n = 5
    written, skipped, solids = [], [], []
    for b, name in zip(bodies, names):
        mark = (len(w.lines), w.n)
        try:
            solids.append(_Body(w, model, _xform(model, b.index)).solid(b, name))
            written.append(name)
        except (Unsupported, TypeError, ValueError, AttributeError) as e:
            del w.lines[mark[0]:]
            w.n = mark[1]
            skipped.append((name, str(e)))
    origin = w.axis2((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.0, 0.0, 0.0))
    rep = w.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('{_q(product)}',({','.join(solids + [origin])}),{ctx})")
    app = w.add("APPLICATION_CONTEXT('automotive design')")
    w.add(f"APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,{app})")
    pc = w.add(f"PRODUCT_CONTEXT('',{app},'mechanical')")
    prod = w.add(f"PRODUCT('{_q(product)}','{_q(product)}','',({pc}))")
    form = w.add(f"PRODUCT_DEFINITION_FORMATION('','',{prod})")
    pdc = w.add(f"PRODUCT_DEFINITION_CONTEXT('part definition',{app},'design')")
    pd = w.add(f"PRODUCT_DEFINITION('design','',{form},{pdc})")
    pds = w.add(f"PRODUCT_DEFINITION_SHAPE('','',{pd})")
    w.add(f"SHAPE_DEFINITION_REPRESENTATION({pds},{rep})")
    head = ("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('f3dconv inserted design'),'2;1');\n"
            f"FILE_NAME('{_q(product)}.step','',(''),(''),'f3dconv','f3dconv','');\n"
            "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n")
    with open(path, "w", encoding="ascii", errors="replace") as fh:
        fh.write(head + "\n".join(w.lines) + "\nENDSEC;\nEND-ISO-10303-21;\n")
    return written, skipped
