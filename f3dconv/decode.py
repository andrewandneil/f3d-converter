"""Orchestrator: F3D container -> DesignIR, using the neutron structural decoder."""
from __future__ import annotations
import struct, math

from . import container as C
from . import neutron as N
from .ir import (DesignIR, UserParameter, Sketch, SketchPoint, FeatureExtent,
                 TimelineFeature, CM_TO_MM)


def _component_name(bulk: bytes) -> str:
    # The component part-number / name appears as utf16 near "Part Number".
    k = bulk.find("COB".encode("utf-16-le"))
    # generic: take the first reasonable utf16 identifier after 'arrangementsContainer'
    anchor = bulk.find("Part Number".encode("utf-16-le"))
    if anchor != -1:
        s, _ = N.read_lp_utf16(bulk, _back_to_len(bulk, anchor))
    name = ""
    # scan utf16 strings in first 3KB for a name-like token with letters+underscores
    i = 0
    while i < min(len(bulk), 4000):
        s, j = N.read_lp_utf16(bulk, i, maxlen=64)
        if s and 4 <= len(s) <= 48 and any(c.isalpha() for c in s) and "-" not in s \
                and " " not in s and s.lower() not in ("protein", "arrangementscontainer"):
            if "_" in s or (s[0].isupper() and s.isidentifier()):
                if not s.endswith(".protein") and "BREP" not in s:
                    name = s
                    break
        i += 1 if s is None else (j - i)
        if s is None:
            i += 1
    return name


def _back_to_len(bulk, str_pos):
    return str_pos - 4


def extract_sketch_points(bulk: bytes, lo: int, hi: int) -> list[SketchPoint]:
    """Best-effort: recover 2D sketch vertices (z~0 triples) in the region, in mm."""
    def f64(i): return struct.unpack_from('<d', bulk, i)[0]

    def coord(x): return math.isfinite(x) and abs(x) < 1e3
    ordered = []          # encounter order (reflects curve endpoint order)
    seen = set()
    i = lo
    while i < hi - 8:
        x = f64(i)
        if coord(x) and (x != 0.0 or (i + 16 < hi and (f64(i + 8) != 0 or f64(i + 16) != 0))):
            j = i; c = 0
            while j < hi - 8 and coord(f64(j)):
                c += 1; j += 8
            if c >= 3:
                vals = [f64(i + 8 * k) for k in range(c)]
                for t in range(0, c - 2, 3):
                    xx, yy, zz = vals[t], vals[t + 1], vals[t + 2]
                    if abs(zz) < 1e-6 and (abs(xx) + abs(yy)) > 0:
                        key = (round(xx * CM_TO_MM, 3), round(yy * CM_TO_MM, 3))
                        if key not in seen:
                            seen.add(key)
                            ordered.append(SketchPoint(*key))
                i = j
                continue
        i += 1
    return ordered


def decode_f3d(path: str) -> DesignIR:
    cont = C.open_f3d(path)
    ir = DesignIR(source=path)
    ir.brep_files = sorted(cont.breps.keys())

    if cont.doc_manifest:
        man = C.parse_manifest(cont.doc_manifest)
        ir.doc_type = man.get("doc_type", "")

    seg = cont.design
    if not seg or not seg.bulk or not seg.meta:
        ir.notes.append("no FusionDesignSegment streams found")
        return ir
    bulk, meta = seg.bulk, seg.meta

    # catalog from MetaStream
    secs = N.parse_meta_sections(meta)
    cat: dict[str, int] = {}
    for s in secs:
        cat[s.name] = cat.get(s.name, 0) + len(s.ids)
    ir.catalog = cat
    ir.body_count = cat.get("Body", 0)

    # parameters (names + ids), enriched with recovered expressions
    user_exprs = N.extract_user_parameters(bulk)
    dim_exprs = N.extract_dimension_expressions(bulk)
    params, _ = N.find_parameter_table(bulk)
    if params:
        for p in params:
            is_user = not (p.name[:1] == "d" and p.name[1:].isdigit())
            up = UserParameter(name=p.name, entity_id=p.entity_id, is_user=is_user)
            info = user_exprs.get(p.name) or dim_exprs.get(p.name)
            if info:
                up.expression = info["expression"]
            ir.parameters.append(up)

    # feature extents (extrude distances etc.) with their expressions
    for r in N.extract_feature_distances(bulk):
        ir.extents.append(FeatureExtent(tag=r["tag"], expression=r["expression"],
                                        offset=r["offset"]))

    # feature census / timeline types
    census, _raw = N.parse_feature_census(bulk)
    ir.feature_census = census

    # ordered feature timeline (types, numeric params, owning sketch refs)
    for i, f in enumerate(N.extract_feature_timeline(bulk)):
        ir.timeline.append(TimelineFeature(
            index=i, type=f["type"], params=f["params"],
            sketch_ref=f["sketch_ref"], offset=f["offset"]))

    # unit systems present
    for us in ("CmMKSUnitSystemName", "MmMKSUnitSystemName", "MMKSUnitSystemName",
               "InchImperialUnitSystemName", "ImperialUnitSystemName", "CustomUnitSystemName"):
        if bulk.find(us.encode()) != -1:
            ir.unit_systems.append(us.replace("UnitSystemName", ""))

    ir.component_name = _component_name(bulk)

    # sketch geometry between SketchesRoot and BodiesRoot, grouped by plane
    from .geometry import extract_sketches
    from .ir import LineSeg
    sk_root = bulk.find(b"SketchesRoot")
    bd_root = bulk.find(b"BodiesRoot")
    if sk_root != -1 and bd_root != -1 and bd_root > sk_root:
        for g in extract_sketches(bulk, sk_root, bd_root):
            xs = [c for s in g.segments for c in (s.x0, s.x1)]
            ys = [c for s in g.segments for c in (s.y0, s.y1)]
            ir.sketches.append(Sketch(
                index=g.index,
                segments=[LineSeg(s.x0, s.y0, s.x1, s.y1, s.construction) for s in g.segments],
                x_dir=g.x_dir, y_dir=g.y_dir, origin_mm=g.origin_mm,
                plane_name=g.plane_name(),
                x_range=(min(xs), max(xs)) if xs else None,
                y_range=(min(ys), max(ys)) if ys else None))
        ir.notes.append(
            "sketches grouped by decoded plane frame and placed on their real planes; "
            "arc/circle typing and closed-profile formation are future work")

    return ir
