"""
Reverse-engineered decoder for Autodesk Fusion "Neutron" document streams.

A Fusion design segment is stored as two parallel files:
  * MetaStream.dat - a catalog: for every entity *type* (identified by a pair of
    schema GUIDs and a human name such as "MSketch" or "Geometry") a sorted list
    of the entity IDs of that type.
  * BulkStream.dat - the payload: versioned, length-prefixed records holding the
    actual field data (doubles, strings, entity references), stored per type in
    the same sorted-ID order the MetaStream lists.

This module decodes the *structural* layer that is format-intrinsic (framing,
catalog, parameter table, feature census, unit systems, region map). The
per-feature positional field schemas live in Fusion's compiled code, so those
are decoded best-effort in neutron_features.py.

All parsing is read-only and defensive: malformed input yields partial results,
never crashes the converter.
"""
from __future__ import annotations
import struct
from dataclasses import dataclass, field
from typing import Optional


def u8(d, i): return d[i]
def u32(d, i): return struct.unpack_from('<I', d, i)[0]
def u64(d, i): return struct.unpack_from('<Q', d, i)[0]
def f64(d, i): return struct.unpack_from('<d', d, i)[0]


def read_lp_ascii(d, i, maxlen=4096):
    """[u32 len][len bytes ascii]. Returns (string, next_index) or (None, i)."""
    if i + 4 > len(d):
        return None, i
    L = u32(d, i)
    if not (0 <= L <= maxlen) or i + 4 + L > len(d):
        return None, i
    chunk = d[i + 4:i + 4 + L]
    try:
        s = chunk.decode('ascii')
    except UnicodeDecodeError:
        return None, i
    if any(b < 9 for b in chunk):
        return None, i
    return s, i + 4 + L


def read_lp_utf16(d, i, maxlen=4096):
    """[u32 char-count][count*2 bytes utf16-le]. Returns (string, next_index)."""
    if i + 4 > len(d):
        return None, i
    L = u32(d, i)
    if not (0 <= L <= maxlen) or i + 4 + 2 * L > len(d):
        return None, i
    chunk = d[i + 4:i + 4 + 2 * L]
    try:
        s = chunk.decode('utf-16-le')
    except UnicodeDecodeError:
        return None, i
    if any(ord(c) < 9 for c in s):
        return None, i
    return s, i + 4 + 2 * L


# ---------------------------------------------------------------------------
# MetaStream: the type catalog
# ---------------------------------------------------------------------------

@dataclass
class TypeSection:
    name: str
    ids: list[int]
    meta_offset: int


def _looks_like_id_table(d, i):
    """At i expect [u32 count][count * u64 increasing]. Return (ids, next) or None."""
    if i + 4 > len(d):
        return None
    count = u32(d, i)
    if not (1 <= count <= 2_000_000):
        return None
    end = i + 4 + count * 8
    if end > len(d):
        return None
    ids = []
    prev = -1
    p = i + 4
    for _ in range(count):
        v = u64(d, p)
        # ids are 32-bit in practice; high dword must be zero and strictly increasing
        if v >> 32 or v <= prev or v > 0xFFFF_FFFF:
            return None
        ids.append(v)
        prev = v
        p += 8
    return ids, end


def parse_meta_sections(meta: bytes) -> list[TypeSection]:
    """Walk the MetaStream collecting (type-name -> sorted id list) sections.

    The stream interleaves schema GUIDs, chained base-type references and the
    per-type id tables. Rather than model the full grammar we locate every
    length-prefixed ASCII *type name* that is immediately followed by a valid
    id table. This recovers the catalog robustly across schema versions.
    """
    sections: list[TypeSection] = []
    i = 0
    n = len(meta)
    while i < n - 8:
        s, j = read_lp_ascii(meta, i, maxlen=64)
        # type names are short identifiers, not GUIDs (36 chars with dashes)
        if s and 3 <= len(s) <= 40 and '-' not in s and s[0].isalpha() \
                and all(c.isalnum() or c == '_' for c in s):
            tbl = _looks_like_id_table(meta, j)
            if tbl:
                ids, end = tbl
                sections.append(TypeSection(name=s, ids=ids, meta_offset=i))
                i = end
                continue
        i += 1
    return sections


# ---------------------------------------------------------------------------
# BulkStream: parameter table
# ---------------------------------------------------------------------------

@dataclass
class Parameter:
    name: str
    entity_id: int


def find_parameter_table(bulk: bytes):
    """Locate and parse the model parameter table.

    Layout: [u32 count][ entries ] where each entry is
        [u32 namelen][utf16 name][0x01][u64 entity_id][u16 flags=0]
    The table is preceded by a run of 0x01+u64 id references; we detect the
    count by scanning for a plausible count directly followed by that entry
    shape.
    """
    n = len(bulk)
    i = 0
    while i < n - 16:
        count = u32(bulk, i)
        if 1 <= count <= 100000:
            params = _try_param_entries(bulk, i + 4, count)
            if params is not None:
                return params, i
        i += 1
    return None, -1


def _try_param_entries(d, i, count):
    out = []
    for _ in range(count):
        name, j = read_lp_utf16(d, i, maxlen=64)
        if name is None or j == i or len(name) == 0:
            return None
        if j >= len(d) or d[j] != 1:
            return None
        if j + 1 + 8 + 2 > len(d):
            return None
        eid = u64(d, j + 1)
        if eid >> 32:
            return None
        if u16le(d, j + 9) != 0:
            return None
        out.append(Parameter(name=name, entity_id=eid))
        i = j + 11
    # require at least a couple of auto 'd<N>' names to avoid false positives
    if sum(1 for p in out if p.name[:1] == 'd' and p.name[1:].isdigit()) < max(1, count // 4):
        return None
    return out


def u16le(d, i): return struct.unpack_from('<H', d, i)[0]


# ---------------------------------------------------------------------------
# BulkStream: feature-type census (doubles as the timeline type histogram)
# ---------------------------------------------------------------------------

FEATURE_METATYPES = {
    "DcSketchMetaType": "sketch",
    "DcExtrudeFeatureMetaType": "extrude",
    "DcFilletEdgeFeatureMetaType": "fillet",
    "DcChamferFeatureMetaType": "chamfer",
    "DcMirrorPatternMetaType": "mirror",
    "DcRectangularPatternMetaType": "rectangular_pattern",
    "DcCircularPatternMetaType": "circular_pattern",
    "DcWorkPlaneMetaType": "work_plane",
    "DcWorkAxisMetaType": "work_axis",
    "DcWorkPointMetaType": "work_point",
    "DcRevolveFeatureMetaType": "revolve",
    "DcHoleFeatureMetaType": "hole",
    "DcShellFeatureMetaType": "shell",
    "DcCombineFeatureMetaType": "combine",
    "DcThreadFeatureMetaType": "thread",
    "DcSweepFeatureMetaType": "sweep",
    "DcLoftFeatureMetaType": "loft",
}


def parse_feature_census(bulk: bytes):
    """Find the metatype registry: [u32 ntypes]{[u32 namelen][name][u64 count]}.

    Returns dict {friendly_type: count} and the raw (name,count) list.
    """
    anchor = bulk.find(b"DcSketchMetaType")
    if anchor == -1:
        # try any Dc*MetaType
        for mt in FEATURE_METATYPES:
            anchor = bulk.find(mt.encode())
            if anchor != -1:
                break
    if anchor == -1:
        return {}, []
    # the count u32 sits just before the first entry's [u32 namelen]. Scan back
    # for a small count that makes the entries parse cleanly.
    for start in range(anchor - 8, max(0, anchor - 400), -1):
        ntypes = u32(bulk, start)
        if 1 <= ntypes <= 64:
            entries = _try_census_entries(bulk, start + 4, ntypes)
            if entries is not None:
                friendly = {}
                for name, cnt in entries:
                    key = FEATURE_METATYPES.get(name, name)
                    friendly[key] = friendly.get(key, 0) + cnt
                return friendly, entries
    return {}, []


def _try_census_entries(d, i, ntypes):
    out = []
    for _ in range(ntypes):
        name, j = read_lp_ascii(d, i, maxlen=64)
        if name is None or not name.endswith("MetaType"):
            return None
        if j + 8 > len(d):
            return None
        cnt = u64(d, j)
        if cnt >> 32:
            return None
        out.append((name, cnt))
        i = j + 8
    return out


# ---------------------------------------------------------------------------
# Region map: named roots and markers in the bulk stream
# ---------------------------------------------------------------------------

REGION_MARKERS = [
    b"AssetSettings", b"ComponentsRoot", b"ComponentInstancesRoot",
    b"SketchesRoot", b"BodiesRoot", b"WorkingModelPlaceholderRoot",
    b"NamedTrackedEntitySet", b"body_recipe_data", b"rootInstance",
]


def find_regions(bulk: bytes):
    regions = []
    for m in REGION_MARKERS:
        start = 0
        while True:
            k = bulk.find(m, start)
            if k == -1:
                break
            regions.append((k, m.decode()))
            start = k + 1
    regions.sort()
    return regions
