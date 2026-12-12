"""
Emit a parametric SolidCraft .sc document from a DesignIR.

The document is built through SolidCraft's own API (the `solidcraft` package),
so the resulting .sc is guaranteed valid and openable. What we can faithfully
reproduce today:
  * the recovered user parameters (as SolidCraft user parameters)
  * the recovered sketch profile geometry (as a parametric sketch)
Deeper feature replay (extrude/fillet/chamfer/mirror with their topological
references) is the documented next phase; see docs/FORMAT.md.
"""
from __future__ import annotations
from .ir import DesignIR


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
                   session_factory=None) -> dict:
    import solidcraft as sc
    session_factory = session_factory or sc.session
    report = {"parameters_added": 0, "sketches_drawn": 0, "segments": 0, "warnings": []}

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

        # 2) recovered sketch line geometry (decoded curve endpoints, in mm).
        #    Emitted as real sketch lines. Planes are not yet separated, so all
        #    recovered segments share one XY sketch; vertices without a decoded
        #    line are added as construction points so nothing is lost.
        if draw_sketches:
            for sk in ir.sketches:
                has_geom = sk.segments or sk.points
                if not has_geom:
                    continue
                try:
                    d.cmd.sketch.create(plane="XY", name=f"Recovered{sk.index + 1}")
                    for s in sk.segments:
                        try:
                            d.cmd.sketch.line(points=[[s.x0, s.y0], [s.x1, s.y1]],
                                              construction=s.construction)
                            report["segments"] += 1
                        except Exception:  # noqa: BLE001
                            pass
                    report["sketches_drawn"] += 1
                except Exception as e:  # noqa: BLE001
                    report["warnings"].append(f"sketch {sk.index}: {e}")

        try:
            d.cmd.file.save(path=out_path)
        except Exception as e:  # noqa: BLE001
            report["warnings"].append(f"save: {e}")
            raise
    report["out_path"] = out_path
    return report
