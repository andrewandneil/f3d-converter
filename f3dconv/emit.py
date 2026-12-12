"""
Emit a parametric SolidCraft .sc document from a DesignIR.

The document is built through SolidCraft's own API (the `solidcraft` package),
so the resulting .sc is guaranteed valid and openable. What we reproduce:
  * the recovered user parameters (as SolidCraft user parameters, with
    expressions and dependency order)
  * the recovered sketch profile geometry (as a parametric XY sketch)
  * a real solid: the sketch profile extruded along Z by a recovered length
    parameter, so changing the parameter re-lengths the body parametrically

Deeper feature replay (the per-body extrude extents, fillet/chamfer/mirror with
their topological references) is the documented next phase; see docs/FORMAT.md.
"""
from __future__ import annotations
from .ir import DesignIR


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

        # 2) recovered sketch line geometry, each sketch on its decoded plane,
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
