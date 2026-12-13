"""Dump one decoded layer as JSON from the Python converter, in the same shape
as `f3dconv dump <layer>` from the Rust one, for parity checks:

    python tools/parity.py <layer> design.f3d > py.json
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from f3dconv import container, neutron, sab  # noqa: E402


def r6(x):
    return round(x * 1e6) / 1e6


def dump(layer, path):
    c = container.open_f3d(path)
    if layer == "container":
        return {"segments": [[n, len(s.meta) if s.meta else None, len(s.bulk) if s.bulk else None]
                             for n, s in c.segments.items()],
                "breps": [[k, len(v)] for k, v in sorted(c.breps.items())],
                "design_bulk": len(c.design.bulk)}
    if layer == "neutron":
        b = c.design.bulk
        t = neutron.find_parameter_table(b)[0] or []
        census = neutron.parse_feature_census(b)[0]
        return {"table": [[p.name, p.entity_id] for p in t],
                "user": [[k, v["expression"], v["unit"]] for k, v in neutron.extract_user_parameters(b).items()],
                "dims": [[k, v["expression"], v["unit"]] for k, v in sorted(neutron.extract_dimension_expressions(b).items())],
                "census": dict(sorted(census.items()))}
    if layer == "sab":
        out = {}
        for name, data in sorted(c.breps.items()):
            m = sab.Model(data)
            bodies = m.bodies()
            faces = []
            for bd in bodies:
                for f in bd.faces:
                    s = f.surface
                    pts, n = 0.0, 0
                    for lp in f.loops:
                        for e, r in lp:
                            pts += sum(e.start) + sum(e.end) + (1.0 if r else 0.0)
                            n += 1
                            if e.curve is not None:
                                pts += sum(sum(p) for p in (getattr(e.curve, "poles", None) or []))
                    sp = None
                    if s is not None:
                        sp = sum(sum(p) for row in (getattr(s, "poles", None) or []) for p in row) \
                            + getattr(s, "r", 0.0) + getattr(s, "major_r", 0.0) \
                            + getattr(s, "minor_r", 0.0) + s.sin_half
                    faces.append([f.index, s.kind if s else None, f.reversed, n, r6(pts),
                                  None if sp is None else r6(sp)])
            out[name] = {"records": len(m.records), "bodies": len(bodies), "faces": faces}
        return out
    raise SystemExit(f"unknown layer {layer}")


if __name__ == "__main__":
    print(json.dumps(dump(sys.argv[1], sys.argv[2])))
