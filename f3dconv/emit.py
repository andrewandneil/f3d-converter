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


def build_document(ir: DesignIR, out_path: str, *, draw_sketches: bool = True,
                   session_factory=None) -> dict:
    import solidcraft as sc
    session_factory = session_factory or sc.session
    report = {"parameters_added": 0, "sketches_drawn": 0, "segments": 0, "warnings": []}

    with session_factory() as d:
        # 1) user parameters (values not yet decoded from the Neutron schema)
        for p in ir.user_parameters:
            try:
                d.cmd.parameters.add(
                    name=p.name,
                    expression=(f"{p.value_mm} mm" if p.value_mm is not None else "1 mm"),
                    comment=("recovered from F3D"
                             if p.value_mm is not None
                             else "name recovered from F3D; value pending schema decode"),
                )
                report["parameters_added"] += 1
            except Exception as e:  # noqa: BLE001
                report["warnings"].append(f"param {p.name}: {e}")

        # 2) recovered sketch vertices as individual construction points.
        #    We do NOT connect them: the recovered cloud merges all sketches and
        #    curve connectivity is not yet decoded, so any polyline would be
        #    fabricated. Placing true vertices lets the user trace/snap faithfully.
        if draw_sketches:
            for sk in ir.sketches:
                pts = [[p.x_mm, p.y_mm] for p in sk.points]
                if not pts:
                    continue
                try:
                    d.cmd.sketch.create(plane="XY", name=f"RecoveredVertices{sk.index + 1}")
                    placed = 0
                    for xy in pts:
                        try:
                            d.cmd.sketch.point(point=xy)
                            placed += 1
                        except Exception:  # noqa: BLE001
                            pass
                    report["sketches_drawn"] += 1
                    report["segments"] += placed
                except Exception as e:  # noqa: BLE001
                    report["warnings"].append(f"sketch {sk.index}: {e}")

        try:
            d.cmd.file.save(path=out_path)
        except Exception as e:  # noqa: BLE001
            report["warnings"].append(f"save: {e}")
            raise
    report["out_path"] = out_path
    return report
