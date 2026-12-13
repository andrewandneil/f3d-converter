"""Rebuild a decoded Fusion sketch in SolidCraft: its points, lines, arcs and
circles (construction and projected kept), then its geometric constraints and
its dimensions, each dimension driven by Fusion's own expression and its
parameter renamed to Fusion's (d1, d2, ...)."""
from __future__ import annotations

import math
import re

from . import sketchdb as S


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


class SketchEmitter:
    def __init__(self, d, sk: S.Sketch, name: str, frame, param_names: dict, report: dict):
        """`frame` maps world (mm) -> SolidCraft sketch coords via .to2."""
        self.d = d
        self.sk = sk
        self.name = name
        self.fr = frame
        self.pnames = param_names
        self.rep = report
        self.pt = {}            # fusion point id -> SolidCraft point ref
        self.cv = {}            # fusion curve id -> SolidCraft curve id
        self.renames = []       # (solidcraft param, fusion name)
        # how Fusion's local axes land in SolidCraft's sketch
        ex, ey = S.axes(sk)
        o2 = self.fr.to2(S.to_world(sk, (0.0, 0.0)))
        x2 = self.fr.to2(S.to_world(sk, (1.0, 0.0)))
        y2 = self.fr.to2(S.to_world(sk, (0.0, 1.0)))
        self.ux = (x2[0] - o2[0], x2[1] - o2[1])
        self.uy = (y2[0] - o2[0], y2[1] - o2[1])
        self.mirrored = self.ux[0] * self.uy[1] - self.ux[1] * self.uy[0] < 0
        self.origin2 = o2
        self.warn = []
        self.fixed = set()      # SolidCraft ids that are fixed or linked projections
        self.linked = 0

    # -- coordinates -----------------------------------------------------------
    def xy(self, local):
        p = self.fr.to2(S.to_world(self.sk, local))
        return [round(p[0], 9), round(p[1], 9)]

    def ref(self, pid):
        """An existing SolidCraft point ref, or coordinates for a new point."""
        if pid in self.pt:
            return self.pt[pid]
        return self.xy(self.sk.points[pid].xy)

    def _created_point(self, pid, ref):
        if pid is not None and pid not in self.pt:
            self.pt[pid] = ref

    # -- geometry --------------------------------------------------------------
    def draw(self):
        sk = self.sk
        # the projected origin is SolidCraft's origin when the frames share it
        for p in sk.points.values():
            if p.origin and math.hypot(*self.xy(p.xy)) < 1e-7:
                self.pt[p.id] = "origin"
        cmd = self.d.cmd.sketch
        order = sorted(sk.curves.values(), key=lambda c: c.id)
        self._project_faces([c for c in order if c.projected])
        for c in order:
            if c.id in self.cv:
                continue
            if c.projected and self._project_curve(c):
                continue
            try:
                if c.kind == "line":
                    if c.start is None or c.end is None:
                        self.warn.append(f"line {c.id}: endpoints not resolved")
                        continue
                    r = cmd.line(points=[self.ref(c.start), self.ref(c.end)],
                                 construction=c.construction or None,
                                 infer=False, connect=False)
                    cid = r["created"]["curves"][0]
                    self._created_point(c.start, f"{cid}.start")
                    self._created_point(c.end, f"{cid}.end")
                elif c.kind == "spline":
                    cid = self._spline(c)
                elif c.kind == "ellipse":
                    cid = self._ellipse(c)
                elif c.kind == "circle":
                    r = cmd.circle.center(center=self.ref(c.center), radius=round(c.radius, 9),
                                          construction=c.construction or None, connect=False)
                    cid = r["created"]["curves"][0]
                    self._created_point(c.center, f"{cid}.center")
                else:
                    # Fusion arcs run counter-clockwise about +local z
                    ccw = (c.nz > 0) != self.mirrored
                    a, b = (c.start, c.end) if ccw else (c.end, c.start)
                    r = cmd.arc.center_point(center=self.ref(c.center), start=self.ref(a),
                                             end=self.ref(b),
                                             construction=c.construction or None,
                                             connect=False)
                    cid = r["created"]["curves"][0]
                    self._created_point(c.center, f"{cid}.center")
                    self._created_point(a, f"{cid}.start")
                    self._created_point(b, f"{cid}.end")
                self.cv[c.id] = cid
            except Exception as e:  # noqa: BLE001
                self.warn.append(f"{c.kind} {c.id}: {str(e)[:160]}")
        # points no curve uses (sketch points, the origin elsewhere)
        for p in sk.points.values():
            if p.id in self.pt:
                continue
            if p.projected and self._project_point(p):
                continue
            try:
                r = cmd.point(point=self.xy(p.xy), connect=False)
                self.pt[p.id] = r["created"]["points"][0]
                if p.origin:
                    cmd.constraint.fix(entity=self.pt[p.id], fixed=True)
            except Exception as e:  # noqa: BLE001
                self.warn.append(f"point {p.id}: {str(e)[:160]}")
        for t in self.sk.texts:
            self._text(t)
        # projected (reference) curves and points are fixed, as Fusion's are
        proj = [self.cv[c.id] for c in order if c.projected and c.id in self.cv
                and self.cv[c.id] not in self.fixed]
        used = {i for c in order if c.projected for i in (c.start, c.end, c.center)}
        proj += [self.pt[p.id] for p in sk.points.values()
                 if p.projected and p.id not in used and p.id in self.pt
                 and self.pt[p.id] not in self.fixed
                 and self.pt[p.id] != "origin" and "." not in self.pt[p.id]]
        self.fixed.update(proj)
        for c in order:
            if c.projected and c.id in self.cv:
                cid = self.cv[c.id]
                self.fixed.update(f"{cid}.{k}" for k in ("start", "end", "center"))
        if proj:
            try:
                cmd.constraint.fix(entities=proj, fixed=True)
            except Exception as e:  # noqa: BLE001
                self.warn.append(f"fix projected: {str(e)[:160]}")

    def check_drift(self, tol=1e-6, settle=True):
        """How far the solved sketch's points sit from Fusion's: the largest
        miss; each point off by more than tol is a warning. A point the
        constraints leave free (Fusion's sketch is not fully constrained
        there) can solve elsewhere than where Fusion left it: such points are
        dragged back to Fusion's place, within the constraints, first."""
        if settle:
            for _, pid, ref in self._drifted(tol)[:20]:
                self._settle(pid, ref, tol)
        return self._report_drift(tol)

    def _settle(self, pid, ref, tol):
        """Drag `ref` to Fusion's place. Where SolidCraft's solver holds it
        (a redundant pair, as a line through a point on a perpendicular line
        that is also kept perpendicular: Fusion accepts it, SolidCraft's
        solver settles on the zero-length answer), the redundant constraint on
        its curve goes (one whose removal leaves the degrees of freedom as
        they were), and the point is dragged again."""
        to = self.xy(self.sk.points[pid].xy)
        sk = self.d.cmd.sketch

        def here():
            try:
                info = sk.inspect(sketch=self.name)
            except Exception:  # noqa: BLE001
                return None, None
            for p in info.get("points", []):
                if p["id"] == ref:
                    return math.dist(p["at"], to), info
            return None, info

        def drag():
            try:
                sk.drag(entity=ref, to=to, sketch=self.name)
            except Exception:  # noqa: BLE001
                pass
            return here()

        d0, info = drag()
        if d0 is None or d0 <= tol or info is None:
            return
        cvs = [c["id"] for c in info.get("curves", [])]
        mine = {i for i, c in enumerate(info.get("curves", []))
                if ref.split(".")[0] == c["id"]}
        cands = [k for k in info.get("constraints", [])
                 if k.get("type") in ("perpendicular", "parallel")
                 and (k.get("a") in mine or k.get("b") in mine)]
        dof = info.get("dof")
        for k in cands:
            try:
                self.d.cmd.edit.checkpoint(name="settle")
                sk.delete(entities=[k["id"]], sketch=self.name)
            except Exception:  # noqa: BLE001
                continue
            d1, info1 = drag()
            if d1 is not None and d1 <= tol and info1 and info1.get("dof") == dof:
                self.warn.append(f"{k['name']} on {cvs[next(iter(mine))]} left out: redundant, "
                                 f"and SolidCraft's solver held point {pid} {d0:.3f} mm "
                                 "from Fusion's place with it")
                return
            try:
                self.d.cmd.edit.restore_checkpoint(name="settle")
            except Exception:  # noqa: BLE001
                return

    def _drifted(self, tol):
        try:
            info = self.d.cmd.sketch.inspect(sketch=self.name)
        except Exception:  # noqa: BLE001
            return []
        at = {p["id"]: p["at"] for p in info.get("points", [])}
        for c in info.get("curves", []):
            for k in ("start", "end", "center"):
                if c.get(k) and c.get(k + "_at"):
                    at.setdefault(c[k], c[k + "_at"])
        off = []
        for pid, ref in self.pt.items():
            if ref == "origin" or ref not in at or pid not in self.sk.points:
                continue
            d = math.dist(at[ref], self.xy(self.sk.points[pid].xy))
            if d > tol:
                off.append((d, pid, ref))
        return sorted(off, reverse=True)

    def _report_drift(self, tol):
        try:
            info = self.d.cmd.sketch.inspect(sketch=self.name)
        except Exception:  # noqa: BLE001
            return None
        at = {p["id"]: p["at"] for p in info.get("points", [])}
        for c in info.get("curves", []):
            for k in ("start", "end", "center"):
                if c.get(k) and c.get(k + "_at"):
                    at.setdefault(c[k], c[k + "_at"])
        worst, off = 0.0, []
        for pid, ref in self.pt.items():
            if ref == "origin" or ref not in at or pid not in self.sk.points:
                continue
            d = math.dist(at[ref], self.xy(self.sk.points[pid].xy))
            worst = max(worst, d)
            if d > tol:
                off.append((d, pid, ref))
        for d, pid, ref in sorted(off, reverse=True)[:5]:
            self.warn.append(f"point {pid} ({ref}) solved {d:.6f} mm from Fusion's")
        if len(off) > 5:
            self.warn.append(f"{len(off) - 5} more points off Fusion's")
        return worst

    def _point_ref(self, pid):
        """A SolidCraft point for Fusion point `pid`, made if needed."""
        if pid in self.pt:
            return self.pt[pid]
        r = self.d.cmd.sketch.point(point=self.xy(self.sk.points[pid].xy), connect=False)
        self.pt[pid] = r["created"]["points"][0]
        return self.pt[pid]

    def _spline(self, c):
        """Fusion's B-spline exactly: its degree, knots, control points (and
        weights); the ends are Fusion's end points."""
        pts = [self.xy(p) for p in c.poles]
        if c.start is not None:
            pts[0] = self._point_ref(c.start)
        if c.end is not None:
            pts[-1] = self._point_ref(c.end)
        kw = {"degree": c.degree, "knots": list(c.knots), "points": pts,
              "construction": c.construction or None}
        if c.weights:
            kw["weights"] = list(c.weights)
        r = self.d.cmd.sketch.spline.control_knots(**kw)
        return r["created"]["curves"][0]

    def _ellipse(self, c):
        """A full ellipse, or an elliptical arc as the exact rational
        quadratic B-spline through Fusion's end points."""
        cmd = self.d.cmd.sketch
        U, V = c.xdir, c.minor_dir
        a, b = c.radius, c.minor

        def E(t, k=1.0):
            return (c.c[0] + k * a * math.cos(t) * U[0] + k * b * math.sin(t) * V[0],
                    c.c[1] + k * a * math.cos(t) * U[1] + k * b * math.sin(t) * V[1])
        cp = self.sk.points.get(c.center)
        if cp is not None and c.center not in self.pt and cp.projected:
            self._project_point(cp)
        if c.start is None:
            r = cmd.ellipse(center=self.xy(c.c), major=self.xy(E(0.0)),
                            minor_radius=round(b, 9), axes=False,
                            construction=c.construction or None)
            cid = r["created"]["curves"][0]
            if c.center in self.pt:
                cmd.constraint.coincident(a=self.pt[c.center], b=f"{cid}.center")
            else:
                self._created_point(c.center, f"{cid}.center")
            return cid
        n = max(1, math.ceil(abs(c.sweep) / (math.pi / 2) - 1e-9))
        dt = c.sweep / n
        w = math.cos(dt / 2)
        pts, wts = [], []
        for k in range(n):
            t0, tm = c.a0 + k * dt, c.a0 + (k + 0.5) * dt
            pts += [self.xy(E(t0)), None]
            # the tangents' crossing: the mid point pushed out by 1/cos
            q = E(tm, 1.0)
            q = (c.c[0] + (q[0] - c.c[0]) / w, c.c[1] + (q[1] - c.c[1]) / w)
            pts[-1] = self.xy(q)
            wts += [1.0, w]
        pts.append(None)
        wts.append(1.0)
        pts[0] = self._point_ref(c.start)
        pts[-1] = self._point_ref(c.end)
        knots = [0.0] * 3 + [float(i) for i in range(1, n) for _ in (0, 1)] + [float(n)] * 3
        r = cmd.spline.control_knots(degree=2, knots=knots, points=pts, weights=wts,
                                     construction=c.construction or None)
        return r["created"]["curves"][0]

    # -- projected geometry ----------------------------------------------------
    def _project(self, ref):
        """sketch.project with a projection link; names the body when the
        pick lies on several (the first existing one is Fusion's source)."""
        cmd = self.d.cmd.sketch
        try:
            return cmd.project(refs=[ref], projection_link=True)
        except Exception as e:  # noqa: BLE001
            m = re.search(r"of \d+ bodies, (.+?): name", str(e))
            if not m:
                return None
            for body in re.split(r", | and ", m.group(1)):
                try:
                    return cmd.project(refs=[dict(ref, body=body.strip())],
                                       projection_link=True)
                except Exception:  # noqa: BLE001
                    continue
        return None

    def _undo_projection(self, r):
        made = (r.get("created") or {})
        ids = list(made.get("curves", [])) + list(made.get("points", []))
        if ids:
            try:
                self.d.cmd.sketch.delete(entities=ids)
            except Exception:  # noqa: BLE001
                pass

    def _project_curve(self, c):
        """A projected Fusion curve as a linked projection of the model edge
        under it; False (nothing left behind) if that edge is not Fusion's."""
        if c.kind == "line":
            if c.start is None or c.end is None:
                return False
            a, b = self.sk.points[c.start].xy, self.sk.points[c.end].xy
            mid = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
            want = {c.start: self.xy(a), c.end: self.xy(b)}
        else:
            if c.kind == "circle":
                t = c.a0 + math.pi / 3
            else:
                t = c.a0 + c.sweep / 2
            mid = S.arc_point(c, t)
            want = {}
            if c.start is not None:
                want[c.start] = self.xy(self.sk.points[c.start].xy)
            if c.end is not None and c.end != c.start:
                want[c.end] = self.xy(self.sk.points[c.end].xy)
        r = self._project({"edge": [round(v, 9) for v in S.to_world(self.sk, mid)]})
        if r is None:
            return False
        made = r.get("created") or {}
        curves = made.get("curves", [])
        if len(curves) != 1:
            self._undo_projection(r)
            return False
        cid = curves[0]
        info = next((x for x in self.d.cmd.sketch.inspect(sketch=self.name)["curves"]
                     if x["id"] == cid), None)
        ends = [] if info is None else [(info.get(k), info.get(k + "_at"))
                                        for k in ("start", "end") if info.get(k)]
        got = {}
        for fid, xy in want.items():
            hit = next((pid for pid, at in ends if at and math.dist(at, xy) < 1e-6), None)
            if hit is None:
                self._undo_projection(r)
                return False
            got[fid] = hit
        if c.kind != "line" and info is not None:
            if abs(info.get("radius", c.radius) - c.radius) > 1e-6:
                self._undo_projection(r)
                return False
        self.cv[c.id] = cid
        for fid, pid in got.items():
            if fid not in self.pt:
                self.pt[fid] = pid
        self.fixed.add(cid)
        self.fixed.update(got.values())
        self.fixed.update(f"{cid}.{k}" for k in ("start", "end", "center"))
        self.linked += 1
        return True

    # whole faces: one link per face loop survives upstream topology changes
    # better than one link per edge
    def _fusion_curve_2d(self, c):
        """(kind, data) of a Fusion curve in SolidCraft sketch coordinates."""
        if c.kind == "line":
            if c.start is None or c.end is None:
                return None
            return ("line", (self.xy(self.sk.points[c.start].xy),
                             self.xy(self.sk.points[c.end].xy)))
        ctr = self.xy(c.c)
        ends = [self.xy(self.sk.points[i].xy) for i in (c.start, c.end)
                if i is not None] if c.kind == "arc" else []
        return (c.kind, (ctr, c.radius, ends))

    @staticmethod
    def _same(info, want, tol=1e-6):
        kind, data = want
        t = info.get("type")
        if kind == "line":
            if t != "line":
                return False
            a, b = info["start_at"], info["end_at"]
            p, q = data
            return (math.dist(a, p) < tol and math.dist(b, q) < tol) or \
                (math.dist(a, q) < tol and math.dist(b, p) < tol)
        if t not in ("arc", "circle") or (t == "circle") != (kind == "circle"):
            return False
        ctr, r, ends = data
        if math.dist(info["center_at"], ctr) > tol or abs(info.get("radius", -1) - r) > tol:
            return False
        got = [info[k] for k in ("start_at", "end_at") if info.get(k)]
        return all(any(math.dist(g, e) < tol for g in got) for e in ends)

    def _project_faces(self, projected):
        if len(projected) < 2:
            return
        wants = {c.id: self._fusion_curve_2d(c) for c in projected}
        wants = {k: v for k, v in wants.items() if v is not None}
        tried = set()
        for c in projected:
            if c.id in self.cv or c.id not in wants:
                continue
            for pick in self._face_picks(c):
                key = tuple(round(v, 4) for v in pick)
                if key in tried:
                    continue
                tried.add(key)
                if self._try_face(pick, wants):
                    break

    def _face_picks(self, c):
        """Points just either side of a projected curve, on the sketch plane."""
        eps = 0.01
        if c.kind == "line":
            a, b = self.sk.points[c.start].xy, self.sk.points[c.end].xy
            m = ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2)
            L = math.dist(a, b) or 1.0
            nx, ny = -(b[1] - a[1]) / L, (b[0] - a[0]) / L
            pts = [(m[0] + eps * nx, m[1] + eps * ny), (m[0] - eps * nx, m[1] - eps * ny)]
        else:
            t = c.a0 + (c.sweep / 2 if c.kind == "arc" else math.pi / 3)
            p = S.arc_point(c, t)
            ux, uy = (p[0] - c.c[0]) / c.radius, (p[1] - c.c[1]) / c.radius
            pts = [(p[0] - eps * ux, p[1] - eps * uy), (p[0] + eps * ux, p[1] + eps * uy)]
        return [S.to_world(self.sk, q) for q in pts]

    def _try_face(self, pick, wants):
        r = self._project({"face": [round(v, 9) for v in pick]})
        if r is None:
            return False
        made = r.get("created") or {}
        cids = made.get("curves", [])
        infos = {x["id"]: x for x in self.d.cmd.sketch.inspect(sketch=self.name)["curves"]
                 if x["id"] in cids}
        match = {}
        for cid in cids:
            fid = next((f for f, w in wants.items() if f not in self.cv
                        and f not in match.values() and self._same(infos[cid], w)), None)
            if fid is None:
                self._undo_projection(r)
                return False
            match[cid] = fid
        if not match:
            self._undo_projection(r)
            return False
        for cid, fid in match.items():
            c = self.sk.curves[fid]
            info = infos[cid]
            self.cv[fid] = cid
            self.fixed.add(cid)
            ends = [(info.get(k), info.get(k + "_at")) for k in ("start", "end", "center")
                    if info.get(k)]
            for pid in (c.start, c.end, c.center):
                if pid is None or pid in self.pt:
                    continue
                xy = self.xy(self.sk.points[pid].xy) if pid in self.sk.points else None
                hit = next((e for e, at in ends if xy and at and math.dist(at, xy) < 1e-6), None)
                if hit:
                    self.pt[pid] = hit
                    self.fixed.add(hit)
            self.fixed.update(f"{cid}.{k}" for k in ("start", "end", "center"))
        self.linked += len(match)
        self.faces_linked = getattr(self, "faces_linked", 0) + 1
        return True

    def _project_point(self, p):
        r = self._project({"vertex": [round(v, 9) for v in S.to_world(self.sk, p.xy)]})
        if r is None:
            return False
        pts = (r.get("created") or {}).get("points", [])
        if len(pts) != 1 or (r.get("created") or {}).get("curves"):
            self._undo_projection(r)
            return False
        at = self._point_at(pts[0])
        if at is None or math.dist(at, self.xy(p.xy)) > 1e-6:
            # the nearest model vertex is not Fusion's point (a projected
            # circle or ellipse centre has none)
            self._undo_projection(r)
            return False
        self.pt[p.id] = pts[0]
        self.fixed.add(pts[0])
        self.linked += 1
        return True

    def _point_at(self, ref):
        try:
            info = self.d.cmd.sketch.inspect(sketch=self.name)
        except Exception:  # noqa: BLE001
            return None
        return next((q["at"] for q in info.get("points", []) if q["id"] == ref), None)

    # -- constraints -----------------------------------------------------------
    def _op(self, i):
        if i in self.cv:
            return self.cv[i]
        if i in self.pt:
            return self.pt[i]
        return None

    def _hv(self, kind):
        """Fusion's horizontal / vertical in SolidCraft's sketch axes."""
        u = self.ux if kind == "horizontal" else self.uy
        if abs(u[1]) < 1e-9:
            return "horizontal"
        if abs(u[0]) < 1e-9:
            return "vertical"
        return None

    def constraints(self):
        cmd = self.d.cmd.sketch.constraint
        made = 0
        for k in self.sk.constraints:
            ops = [self._op(i) for i in k.refs]
            if any(o is None for o in ops):
                self.warn.append(f"constraint {k.id} ({k.kind}): operand not drawn")
                continue
            kinds = ["P" if i in self.sk.points else self.sk.curves[i].kind[0].upper()
                     for i in k.refs]
            if all(o in self.fixed or o == "origin" for o in ops):
                continue                     # already held by the model / fixed
            try:
                if k.kind == "coincident":
                    if kinds.count("P") == 2 and ops[0] == ops[1]:
                        continue                     # already one point
                    if "P" in kinds:
                        pi = kinds.index("P")
                        cmd.coincident(a=ops[pi], b=ops[1 - pi])
                    else:
                        cmd.coincident(a=ops[0], b=ops[1])
                elif k.kind in ("horizontal", "vertical"):
                    hv = self._hv(k.kind)
                    if hv is None:
                        self.warn.append(f"constraint {k.id}: {k.kind} axis not aligned")
                        continue
                    if len(ops) == 1:
                        getattr(cmd, hv)(line=ops[0])
                    else:
                        getattr(cmd, hv)(points=ops)
                elif k.kind == "midpoint":
                    pi = kinds.index("P")
                    cmd.midpoint(point=ops[pi], line=ops[1 - pi])
                elif k.kind == "concentric" and "E" in kinds:
                    # SolidCraft's concentric takes circles and arcs: an
                    # ellipse shares its centre point instead
                    cs = [self.sk.curves[i].center for i in k.refs]
                    a, b = (self._op(c) for c in cs)
                    if a is None or b is None:
                        self.warn.append(f"constraint {k.id}: centre not drawn")
                        continue
                    if a != b:
                        cmd.coincident(a=a, b=b)
                elif k.kind == "concentric":
                    cmd.concentric(a=ops[0], b=ops[1])
                elif k.kind == "polygon":
                    if not self._polygon(k):
                        continue
                elif k.kind in ("parallel", "perpendicular", "collinear", "tangent"):
                    getattr(cmd, k.kind)(a=ops[0], b=ops[1])
                elif k.kind == "equal":
                    cmd.equal(a=ops[0], b=ops[1])
                elif k.kind == "symmetry":
                    cmd.symmetry(a=ops[0], b=ops[1], line=ops[2])
                else:
                    self.warn.append(f"constraint {k.id}: type {k.kind} not mapped")
                    continue
                made += 1
            except Exception as e:  # noqa: BLE001
                self.warn.append(f"constraint {k.id} ({k.kind} {kinds}): {str(e)[:140]}")
        return made

    # fonts with Arial's / Times' / Courier's metrics, for when the original
    # is not installed
    SUBSTITUTE = {"arial": "Liberation Sans", "helvetica": "Liberation Sans",
                  "times new roman": "Liberation Serif", "courier new": "Liberation Mono"}

    CAP_HEIGHT = 0.716   # Arial / Liberation Sans cap height per em

    def _text(self, t):
        """A sketch text where Fusion put it: centred in its box, along its
        baseline. Fusion's height is the font size; SolidCraft's is the
        capital height. A mirrored text (it reads right from the far side)
        is drawn, then mirrored about its up axis: SolidCraft keeps the
        mirrored copy as outlines, fixed in place, not as editable text."""
        cmd = self.d.cmd.sketch
        loc = (self.sk.points[t.centre].xy if t.centre in self.sk.points else
               (t.origin[0] + t.height / 2 * (t.xdir[0] + t.ydir[0]),
                t.origin[1] + t.height / 2 * (t.xdir[1] + t.ydir[1])))
        c = self.xy(loc)
        up = self.xy((loc[0] + t.ydir[0], loc[1] + t.ydir[1]))
        ux, uy = up[0] - c[0], up[1] - c[1]
        bx = self.xy((loc[0] + t.xdir[0], loc[1] + t.xdir[1]))
        mirrored = (bx[0] - c[0]) * uy - (bx[1] - c[1]) * ux < 0
        ang = math.degrees(math.atan2(-ux, uy))          # baseline = up turned -90°
        kw = {"text": t.text, "at": c, "height": round(t.height * self.CAP_HEIGHT, 9),
              "angle": round(ang, 9), "align": "center", "vertical_align": "middle"}
        made = None
        for font in (t.font, self.SUBSTITUTE.get(t.font.lower()), ""):
            if font is None:
                continue
            try:
                made = cmd.text(**dict(kw, font=font))
            except Exception as e:  # noqa: BLE001
                if "font" in str(e):
                    continue
                self.warn.append(f"text {t.id} '{t.text}': {str(e)[:140]}")
                return
            if font != t.font:
                self.warn.append(f"text {t.id} '{t.text}': font {t.font} not installed; "
                                 f"used {font or 'the built-in font'}")
            break
        if not made:
            return
        if not mirrored:
            return
        curves = made["created"]["curves"]
        ax = cmd.line(points=[c, [c[0] + ux, c[1] + uy]], construction=True,
                      infer=False, connect=False)["created"]["curves"][0]
        m = cmd.mirror(entities=curves, line=ax)
        cmd.delete(entities=[made["link"], ax])
        cmd.constraint.fix(entities=m["created"]["curves"], fixed=True)
        self.warn.append(f"text {t.id} '{t.text}': mirrored as in Fusion; kept as "
                         "outlines (SolidCraft cannot mirror live text)")

    def _polygon(self, k):
        """Fusion's polygon: corners (in order) then the centre. The sides
        are the lines joining consecutive corners; SolidCraft's polygon
        constraint makes them equal on one circle, and the centre is held as
        the midpoint of a construction diagonal (even sides)."""
        cmd = self.d.cmd.sketch
        corners, centre = k.refs[:-1], k.refs[-1]
        n = len(corners)
        sides = []
        for j in range(n):
            a, b = corners[j], corners[(j + 1) % n]
            c = next((c for c in self.sk.curves.values() if c.kind == "line"
                      and {c.start, c.end} == {a, b} and c.id in self.cv), None)
            if c is None:
                self.warn.append(f"constraint {k.id}: polygon side {j} not drawn")
                return False
            sides.append(self.cv[c.id])
        cmd.constraint.polygon(lines=sides)
        if n % 2 == 0 and centre in self.pt:
            r = cmd.line(points=[self.pt[corners[0]], self.pt[corners[n // 2]]],
                         construction=True, infer=False, connect=False)
            cmd.constraint.midpoint(point=self.pt[centre], line=r["created"]["curves"][0])
        elif centre in self.pt:
            self.warn.append(f"constraint {k.id}: odd polygon's centre left free")
        return True

    # -- dimensions ------------------------------------------------------------
    def dimensions(self):
        cmd = self.d.cmd.sketch
        made = 0
        for dm in self.sk.dimensions:
            ops = [self._op(i) for i in dm.refs]
            if not ops or any(o is None for o in ops):
                self.warn.append(f"dimension {dm.id}: operand not drawn")
                continue
            expr = dm.text or None
            kw = {"entities": ops, "value": expr}
            if dm.text_at is not None and all(math.isfinite(v) and abs(v) < 1e5
                                              for v in dm.text_at):
                kw["text_at"] = self.xy(dm.text_at)
            if dm.kind == "diameter":
                kw["type"] = "diameter"
            elif dm.kind == "radius":
                kw["type"] = "radius"
            elif dm.kind == "angular":
                kw["type"] = "angle"
            else:
                kw["type"] = self._linear_type(dm)
            if dm.driven:
                kw["driven"] = True      # a reference dimension, as in Fusion
                kw.pop("value", None)    # it measures; it sets nothing
            try:
                r = cmd.dimension(**kw)
            except Exception as e:  # noqa: BLE001
                try:
                    r = cmd.dimension(**kw, if_redundant="driven")
                    self.warn.append(f"dimension {dm.id}: driving in Fusion but already "
                                     "fixed by the other constraints (Fusion accepts a "
                                     "consistent redundant dimension, SolidCraft does not); "
                                     f"placed as driven ({str(e)[:60]})")
                except Exception as e2:  # noqa: BLE001
                    self.warn.append(f"dimension {dm.id} {kw}: {str(e2)[:160]}")
                    continue
            made += 1
            fname = self.pnames.get(getattr(dm, "param_rec", None)) or \
                self.pnames.get(dm.param) or self.pnames.get(dm.id + 1) or self.pnames.get(dm.id)
            if r.get("param") and fname:
                self.renames.append((r["param"], fname))
        return made

    def _linear_type(self, dm):
        """Aligned unless the value only matches the run along one axis."""
        pts = [self.sk.points[i].xy for i in dm.refs if i in self.sk.points]
        if len(pts) != 2:
            return "distance"
        dx = abs(pts[0][0] - pts[1][0])
        dy = abs(pts[0][1] - pts[1][1])
        dist = math.hypot(dx, dy)
        if dx > 1e-7 and dy > 1e-7:
            try:
                v = float(dm.text.split()[0])
            except (ValueError, IndexError):
                return "distance"
            axis = None
            if abs(v - dx) < 1e-6 and abs(v - dist) > 1e-6:
                axis = "horizontal"
            elif abs(v - dy) < 1e-6 and abs(v - dist) > 1e-6:
                axis = "vertical"
            if axis:
                return self._hv(axis) or "distance"
        return "distance"

    def run(self):
        self.draw()
        nc = self.constraints()
        nd = self.dimensions()
        try:
            s = self.d.cmd.sketch.solve()
        except Exception as e:  # noqa: BLE001
            s = {"status": f"error {e}"}
        self.drift = self.check_drift()
        return {"name": self.name, "curves": len(self.cv), "points": len(self.pt),
                "drift": self.drift,
                "projected_linked": self.linked,
                "faces_linked": getattr(self, "faces_linked", 0),
                "constraints": nc, "dimensions": nd, "dof": s.get("dof"),
                "status": s.get("status"), "warnings": self.warn}
