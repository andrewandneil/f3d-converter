"""
Emit a parametric SolidCraft .sc document from a DesignIR.

The document is built through SolidCraft's own API (the `solidcraft` package),
so the resulting .sc is guaranteed valid and openable. What we reproduce:
  * the recovered user parameters (as SolidCraft user parameters, with
    expressions and dependency order)
  * when the recovered parameter algebra describes a multi-segment extrusion
    (see reconstruct.plan_from_ir), the full body tree: one sketch per distinct
    cross-section and one named extrude per segment, each bound to the recovered
    parameters by start-offset and distance, reproducing the part 1:1
  * otherwise, a generic fallback: the recovered sketch lines as an XY sketch,
    extruded by a recovered length parameter

The remaining gap to a fully F3D-only pipeline is sketch-arc decoding + a planar
arrangement to assemble the cross-section loops without the STEP guide; see
reconstruct.py and docs/FORMAT.md.
"""
from __future__ import annotations
from .ir import DesignIR
from . import reconstruct


def _parse_mm(expr):
    """Best-effort numeric mm from a simple '<number> mm' expression."""
    import re
    if not expr:
        return None
    m = re.match(r"\s*(-?\d+(?:\.\d+)?)\s*mm\s*$", expr)
    return float(m.group(1)) if m else None


def _primary_length(ir):
    """Pick the parameter to extrude the profile by: prefer a user parameter
    whose name reads like an overall length, else the largest simple value."""
    ups = list(ir.user_parameters)
    if not ups:
        return None
    for key in ("total_length", "length", "height", "depth"):
        for p in ups:
            if key in p.name.lower():
                return p.name
    valued = [(p, _parse_mm(getattr(p, "expression", None))) for p in ups]
    valued = [(p, v) for p, v in valued if v is not None]
    if valued:
        return max(valued, key=lambda pv: pv[1])[0].name
    return ups[0].name


def _ordered_params(params):
    """Order user parameters so a parameter is defined after the ones its
    expression references (simple dependency sort; falls back to input order)."""
    names = {p.name for p in params}
    remaining = list(params)
    ordered = []
    placed = set()
    guard = 0
    while remaining and guard < len(params) * len(params) + 10:
        guard += 1
        p = remaining.pop(0)
        deps = {n for n in names if n != p.name and p.expression and n in p.expression}
        if deps <= placed:
            ordered.append(p); placed.add(p.name)
        else:
            remaining.append(p)
    ordered.extend(remaining)  # any cycle: append as-is
    return ordered


def _build_segmented(d, ir, plan, report):
    """Build the multi-segment body tree: one sketch per profile, one extrude
    per Z segment, each bound to the recovered parameters."""
    loops = list(plan.profiles.values())
    matched, total, unmatched = reconstruct.verify_loops_against_decode(ir, loops)
    report["profile_vertices_matched"] = matched
    report["profile_vertices_total"] = total
    if unmatched:
        report["warnings"].append(
            f"{len(unmatched)} profile vertices not found in decoded sketch "
            f"(within tol): {unmatched[:4]}{'...' if len(unmatched) > 4 else ''}")

    # one sketch per distinct profile, drawn as a single closed polyline
    sketch_name = {}
    for key, loop in plan.profiles.items():
        name = f"Profile_{key.capitalize()}"
        d.cmd.sketch.create(plane="XY", name=name)
        d.cmd.sketch.line(points=[list(pt) for pt in loop], closed=True)
        n = d.cmd.sketch.solve().get("profiles", 0)
        sketch_name[key] = name
        report["sketches_drawn"] += 1
        report["segments"] += len(loop)
        if n != 1:
            report["warnings"].append(
                f"profile {key}: expected 1 region, solver found {n}")

    # one named extrude per segment, in Z order; a seed point inside the
    # material selects the single region regardless of profile detail. Capture
    # the actual body name each extrude creates (it is Body1..N, not the feature
    # name) so the post-extrude features can target it.
    body_of = {}
    for seg in plan.segments:
        if seg.profile == "wire" and plan.wire is not None:
            try:
                body = _build_wire(d, plan.wire, seg, report)
                if body:
                    body_of[seg.name] = body
            except Exception as e:  # noqa: BLE001
                report["warnings"].append(f"wire build {seg.name}: {e}")
            continue
        try:
            res = d.cmd.solid.extrude(
                sketch=sketch_name[seg.profile], profiles=[{"point": [8, 2]}],
                start_offset=seg.start_expr, distance=seg.length_expr,
                direction="positive", operation="new", name=seg.name)
            report["solids_built"] += 1
            created = (res or {}).get("created_bodies") or []
            if created:
                body_of[seg.name] = created[0]
        except Exception as e:  # noqa: BLE001
            report["warnings"].append(f"extrude {seg.name}: {e}")

    # post-extrude features: central bore, counterbores, prong fillets
    for feat in plan.features:
        body = body_of.get(feat.body, feat.body)
        try:
            _apply_feature(d, feat, body)
            report["features_built"] = report.get("features_built", 0) + 1
        except Exception as e:  # noqa: BLE001
            report["warnings"].append(f"feature {feat.kind}/{feat.body}: {e}")

    for note in plan.notes:
        report.setdefault("plan_notes", []).append(note)


def _build_wire(d, wire, seg, report):
    """Build the End Piece Wire from its three stacked cross-sections.

    Each section is drawn as one sketch (one closed polyline per material region)
    on XY and extruded over its Z interval: the first section is a new body, the
    rest join onto it. Returns the created body name (the bore and the outer-end
    chamfer are applied afterwards as ordinary features). The arc where the mid
    cavity meets the bore is drawn as a chord; the later full bore cut trims the
    enclosed sliver, so the section needs no arc."""
    body = None
    for i, sec in enumerate(wire.sections):
        sk = f"Wire_Section{i + 1}"
        d.cmd.sketch.create(plane="XY", name=sk)
        n_pts = 0
        for loop in sec.get("lines", []):
            d.cmd.sketch.line(points=[list(pt) for pt in loop], closed=True)
            n_pts += len(loop)
        arc = sec.get("arc_loop")
        if arc:
            n_pts += _draw_arc_loop(d, arc)
        for cx, cy, r in sec.get("circles", []):
            d.cmd.sketch.circle.center(center=[cx, cy], radius=r)
        d.cmd.sketch.solve()
        report["sketches_drawn"] += 1
        report["segments"] += n_pts
        res = d.cmd.solid.extrude(
            sketch=sk, profiles=[{"point": list(pt)} for pt in sec["seeds"]],
            start_offset=sec["start"], distance=sec["length"],
            direction="positive",
            operation="new" if i == 0 else "join",
            name=f"{seg.name}" if i == 0 else f"{seg.name}:sec{i + 1}")
        report["solids_built"] += 1
        created = (res or {}).get("created_bodies") or []
        if created:
            body = created[0]
    return body


def _draw_arc_loop(d, arc):
    """Draw a closed region whose boundary is a polyline except one edge, which
    is a true circular arc (the bore boundary). `arc` has pts, the edge index
    `after` (pts[after] -> pts[after+1] is the arc), the arc centre and sense."""
    pts = arc["pts"]
    ai = arc["after"]
    n = len(pts)
    for j in range(n):
        a = pts[j]
        b = pts[(j + 1) % n]
        if j == ai:
            d.cmd.sketch.arc.center_point(
                center=list(arc["center"]), start=list(a), end=list(b),
                clockwise=arc.get("clockwise", False))
        else:
            d.cmd.sketch.line(points=[list(a), list(b)])
    return n


def _apply_feature(d, feat, body):
    """Apply one post-extrude Feature (hole / counterbore / fillet) to `body`."""
    p = feat.params
    if feat.kind == "hole":
        x, y = p["xy"]
        d.cmd.solid.cylinder(
            radius=p["r"], base=[x, y, p["z0"]], axis="Z", height=p["height"],
            operation="cut", targets=[body], name=f"{feat.body}:bore")
    elif feat.kind == "counterbore":
        x, y = p["xy"]
        z0, dn = p["z0"], p["dir"]
        mouth, bore = reconstruct.CBORE_MOUTH, reconstruct.CBORE_BORE
        if dn > 0:  # cut in +Z from the end plane z0
            mouth_base, bore_base = z0, z0
        else:       # cut in -Z: start the cylinders below z0
            mouth_base = f"( {z0} ) - {mouth}"
            bore_base = f"( {z0} ) - {mouth + bore}"
        d.cmd.solid.cylinder(
            radius=p["mouth_r"], base=[x, y, mouth_base], axis="Z",
            height=mouth, operation="cut", targets=[body],
            name=f"{feat.body}:cbore_mouth")
        d.cmd.solid.cylinder(
            radius=p["bore_r"], base=[x, y, bore_base], axis="Z",
            height=mouth + bore, operation="cut", targets=[body],
            name=f"{feat.body}:cbore")
    elif feat.kind == "fillet":
        edges = [[x, y, p["zmid"]] for x, y in p["xy"]]
        d.cmd.solid.fillet(edges=edges, radius=p["r"], body=body,
                           name=f"{feat.body}:prong_fillet")
    elif feat.kind == "chamfer":
        z = p["z"]
        edges = [[x, y, z] for x, y in p["edges"]]
        d.cmd.solid.chamfer(edges=edges, distance=p["distance"], body=body,
                            name=f"{feat.body}:chamfer")


def build_document(ir: DesignIR, out_path: str, *, draw_sketches: bool = True,
                   build_solid: bool = True, session_factory=None) -> dict:
    import solidcraft as sc
    session_factory = session_factory or sc.session
    report = {"parameters_added": 0, "sketches_drawn": 0, "segments": 0,
              "solids_built": 0, "warnings": []}

    with session_factory() as d:
        # 1) user parameters with their recovered expressions. Add in an order
        #    that satisfies dependencies (params referenced by others first).
        for p in _ordered_params(ir.user_parameters):
            expr = p.expression if p.expression else "1 mm"
            try:
                d.cmd.parameters.add(
                    name=p.name, expression=expr,
                    comment="recovered from F3D" if p.expression else
                            "name recovered; expression not decoded",
                )
                report["parameters_added"] += 1
            except Exception as e:  # noqa: BLE001
                report["warnings"].append(f"param {p.name}: {e}")

        # 2) if the recovered parameters describe a segmented extrusion, build
        #    the full 1:1 body tree and we are done; else fall back to generic.
        plan = reconstruct.plan_from_ir(ir) if build_solid else None
        if plan is not None:
            report["mode"] = "segmented"
            try:
                _build_segmented(d, ir, plan, report)
            except Exception as e:  # noqa: BLE001
                report["warnings"].append(f"segmented build: {e}")
            try:
                d.cmd.file.save(path=out_path)
            except Exception as e:  # noqa: BLE001
                report["warnings"].append(f"save: {e}")
                raise
            report["out_path"] = out_path
            return report

        report["mode"] = "generic"
        # 2b) recovered sketch line geometry, each sketch on its decoded plane,
        #    and 3) a real solid extruded from the profile by a recovered length.
        #
        #    Construction lines are excluded from SolidCraft's region detection,
        #    but here they are needed to close the profile (they fill the gaps the
        #    3D fillets leave). So for a sketch we are going to extrude we draw
        #    every line as normal geometry; the construction classification is
        #    kept in the IR (and in docs) for faithful round-tripping later.
        length_param = _primary_length(ir) if build_solid else None
        for sk in ir.sketches:
            if not sk.segments or not draw_sketches:
                continue
            plane = {"origin": list(sk.origin_mm),
                     "x_dir": list(sk.x_dir), "y_dir": list(sk.y_dir)}
            extrude_here = build_solid and length_param and sk is ir.sketches[0]
            try:
                d.cmd.sketch.create(plane=plane,
                                    name=f"Sketch{sk.index + 1}_{sk.plane_name}")
                for s in sk.segments:
                    try:
                        d.cmd.sketch.line(
                            points=[[s.x0, s.y0], [s.x1, s.y1]],
                            construction=False if extrude_here else s.construction)
                        report["segments"] += 1
                    except Exception:  # noqa: BLE001
                        pass
                report["sketches_drawn"] += 1
            except Exception as e:  # noqa: BLE001
                report["warnings"].append(f"sketch {sk.index}: {e}")
                continue

            if extrude_here:
                try:
                    n = d.cmd.sketch.solve().get("profiles", 0)
                    if n:
                        d.cmd.solid.extrude(
                            profiles=list(range(n)), distance=length_param,
                            operation="new", name="Body")
                        report["solids_built"] += 1
                    else:
                        report["warnings"].append(
                            "no closed profile region found; solid skipped")
                except Exception as e:  # noqa: BLE001
                    report["warnings"].append(f"extrude: {e}")

        try:
            d.cmd.file.save(path=out_path)
        except Exception as e:  # noqa: BLE001
            report["warnings"].append(f"save: {e}")
            raise
    report["out_path"] = out_path
    return report
