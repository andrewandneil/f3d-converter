"""Dump one decoded layer as JSON from the Python converter, in the same shape
as `f3dconv dump <layer>` from the Rust one, for parity checks:

    python tools/parity.py <layer> design.f3d > py.json
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from f3dconv import container, facerefs, fusion, neutron, sab, xref  # noqa: E402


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
    if layer == "fusion":
        D = fusion.load(path)
        v = design_json(D, c.design.bulk)
        v["materials"] = fusion.material_names(path)
        return v
    if layer == "xref":
        import shutil
        import tempfile
        b = c.design.bulk
        placed = xref.find(b)
        occs = xref.tree(b)
        at = xref.created_at(b, occs)
        d = tempfile.mkdtemp()
        todo = [xref.Placed(o.comp, o.name, [], None, o.guid) for o in occs]
        w = xref.write_steps(path, todo, d)
        steps = {}
        for k in sorted(w):
            pth, wr, sk = w[k]
            text = open(pth, encoding="ascii").read()
            steps[str(k)] = [len(text), fnv(text), wr, [list(x) for x in sk]]
        shutil.rmtree(d)
        return {"placed": [[p.comp, p.name, p.ancestors, [r6(x) for x in p.matrix], p.guid] for p in placed],
                "tree": [[o.occ, o.comp, o.name, o.parent, [r6(x) for x in o.local] if o.local else None, o.shown,
                          o.guid, at.get(o.occ)] for o in occs],
                "steps": steps}
    if layer == "facerefs":
        import zipfile
        from f3dconv.features import Index
        D = fusion.load(path)
        b = c.design.bulk
        ix = Index(b)
        smb = [n.rsplit("/", 1)[-1] for n in zipfile.ZipFile(path).namelist() if n.endswith(".smb")]
        own = min(smb, key=lambda n: b.find(n.encode("utf-16le")) % (len(b) + 1), default=None)
        fi = facerefs.FaceIndex(path, own)

        def rj(rc):
            return [rc.kind, rc.rec, [[list(t) for t in g] for g in rc.groups],
                    [f.index for f in fi.faces(rc.groups[0])] if rc.groups else None]
        feats, known, order = [], {}, []
        for f in D.features:
            if not f.rec:
                continue
            tags = sorted(facerefs.feature_tags(ix, f.rec))
            if f.kind == "extrude":
                order.append(f.eid or 0)
                if len(tags) == 1:
                    known[f.eid or 0] = tags[0]
            fin = getattr(f, "face_input", None)
            feats.append([f.name, f.rec, tags, [rj(r) for r in facerefs.feature_recipes(ix, f.rec)],
                          [rj(r) for r in facerefs.input_recipes(ix, fin)] if fin is not None else None])
        assigned = sorted(facerefs.assign_tags(order, known, fi.tools).items())
        return {"own": own,
                "by_tags": [[sorted([list(t) for t in k]), [f.index for f in v]] for k, v in fi.by_tags.items()],
                "tools": [[k, [[bb.index, p.index if p is not None else None] for bb, p in v]] for k, v in fi.tools.items()],
                "features": feats, "assigned": [list(x) for x in assigned]}
    raise SystemExit(f"unknown layer {layer}")


def fnv(s):
    h = 0xcbf29ce484222325
    for ch in s.encode():
        h ^= ch
        h = (h * 0x100000001b3) & 0xFFFFFFFFFFFFFFFF
    return f"{h:016x}"


def p3(p):
    return [r6(x) for x in p]


def p2(p):
    return [r6(p[0]), r6(p[1])]


def design_json(D, bulk):
    feats = []
    for f in D.features:
        s = f.spec
        feats.append({
            "name": f.name, "kind": f.kind, "eid": f.eid, "state": f.state, "offset": f.offset, "end": f.end,
            "params": f.params, "guids": f.guids, "creates": f.creates, "sketch": f.sketch, "face_ref": f.face_ref,
            "param_names": f.param_names, "rec": f.rec, "suppressed": f.suppressed, "tpos": f.tpos,
            "rolled_back": f.rolled_back,
            "frame": [p3(x) for x in f.frame] if f.frame else None,
            "angle_axis": list(f.angle_axis) if f.angle_axis else None,
            "face_input": getattr(f, "face_input", None),
            "spec": None if s is None else [s.operation, s.symmetric, s.extent, s.start, p3(s.direction), s.from_ref,
                                            len(s.profiles), sum(len(p.regions) for p in s.profiles), s.sketch, s.targets],
        })
    sketches = []
    for sk in D.sketches.values():
        sketches.append({
            "id": sk.id,
            "xform": [[r6(x) for x in r] for r in sk.xform],
            "points": [[p.id, p2(p.xy), p.origin, p.projected] for p in sk.points.values()],
            "curves": [[c.id, c.kind, c.construction, c.projected, c.start, c.end, c.center, r6(c.radius), p2(c.c),
                        p2(c.xdir), r6(c.a0), r6(c.sweep), r6(c.nz), p2(c.p0), p2(c.p1), getattr(c, "pid", None),
                        getattr(c, "degree", 0), len(getattr(c, "knots", []) or []), len(getattr(c, "poles", []) or []),
                        r6(getattr(c, "minor", 0.0))] for c in sk.curves.values()],
            "constraints": [[c.id, c.kind, c.refs] for c in sk.constraints],
            "dimensions": [[m.id, m.kind, m.refs, m.text, m.param, m.orient, p2(m.text_at) if m.text_at else None,
                            m.driven, m.param_rec] for m in sk.dimensions],
            "texts": [[t.id, t.text, t.font, r6(t.height), p2(t.origin), p2(t.xdir), p2(t.ydir), t.frame, t.centre]
                      for t in sk.texts],
            "members": len(sk.members), "unknown": getattr(sk, "unknown", []),
        })
    c = D.cache
    cache = None if c is None else {
        "tools": [[t.tool.index, t.profile.index if t.profile else None, t.regions.index if t.regions else None]
                  for t in c.tools],
        "snapshots": [b.index for b in c.snapshots], "ref_faces": [b.index for b in c.ref_faces],
        "finals": [b.index for b in c.finals], "seq": [[k, b.index] for k, b in c.seq]}
    return {"features": feats, "sketch_ids": D.sketch_ids, "bodies": D.bodies, "params": [list(p) for p in D.params],
            "sketches": sketches, "param_names": [[k, v] for k, v in D.param_names.items()],
            "component": D.component, "marker": D.marker, "cache": cache,
            "material": fusion.design_material(bulk, D.features),
            "others": [design_json(o, bulk) for o in (D.others or [])]}


if __name__ == "__main__":
    print(json.dumps(dump(sys.argv[1], sys.argv[2])))
