"""Fusion face and edge references.

A feature input that picks model geometry (an extrude's start face or
to-object face, a face extrude's face, chamfer edges) is a class-268 record
holding a class-452 *recipe*. A face is named by the generic tags its ASM
face carries: (local name, tag of the feature that made it), more than one
pair when several features shaped it. A recipe is a list of such tag groups:

  bounded_face_recipe_data   the face, then the faces bounding it
  edge_recipe_data           the two faces meeting at the edge, then the
                             faces at its ends

The per-feature cache blob keeps a one-face body for each face a feature
references (a snapshot, tagged the same way), so a face recipe resolves to
real geometry: the snapshot whose tags equal its first group.
"""
from __future__ import annotations

import struct
import zipfile
from dataclasses import dataclass

from . import sab
from .features import Index


@dataclass
class Recipe:
    kind: str            # "face" | "edge"
    groups: list         # [[(name, tag), ...], ...]
    rec: int


def parse_recipe(ix: Index, eid: int) -> Recipe | None:
    c, v, e = ix.R.by_id[eid][0]
    r = ix.b[v:e]
    kind = "face" if b"face_recipe_data" in r else "edge" if b"edge_recipe_data" in r else None
    if kind is None:
        return None
    q = 21
    try:
        _, _, n = struct.unpack_from("<3I", r, q)
        q += 12
        groups = []
        for _ in range(n):
            k = struct.unpack_from("<I", r, q)[0]
            q += 4
            if k > 64:
                return None
            g = []
            for _ in range(k):
                ln = struct.unpack_from("<I", r, q)[0]
                name = r[q + 4:q + 4 + ln].decode("ascii")
                q += 4 + ln + 8          # name, u32 0, u32 1
                tag = struct.unpack_from("<Q", r, q)[0]
                q += 8
                g.append((name, tag))
            groups.append(g)
    except (struct.error, UnicodeDecodeError):
        return None
    return Recipe(kind, groups, eid)


def _cls(ix, i):
    rs = ix.R.by_id.get(i)
    return rs[0][0] if rs else None


def input_recipes(ix: Index, eid: int, depth=3) -> list:
    """Recipes under a feature input (a 307/268/393 chain), in stored order,
    duplicates dropped."""
    out, seen, keys = [], {eid}, set()

    def walk(i, d):
        for x in ix.refs(i):
            if x in seen or x not in ix.R.by_id:
                continue
            seen.add(x)
            c = _cls(ix, x)
            if c == "452":
                rc = parse_recipe(ix, x)
                if rc is not None:
                    key = (rc.kind, str(rc.groups))
                    if key not in keys:
                        keys.add(key)
                        out.append(rc)
            elif d > 0 and c in ("307", "268", "393", "366"):
                walk(x, d - 1)
    walk(eid, depth)
    return out


def feature_recipes(ix: Index, rec: int, skip=()) -> list:
    """Every recipe a feature's inputs hold, except under `skip` refs."""
    out, keys = [], set()
    for x in ix.refs(rec):
        if x in skip or _cls(ix, x) not in ("307", "393"):
            continue
        for rc in input_recipes(ix, x):
            key = (rc.kind, str(rc.groups))
            if key not in keys:
                keys.add(key)
                out.append(rc)
    return out


def face_tags(m: sab.Model, face) -> frozenset:
    """The (name, tag) pairs of a face's generic tag attribute."""
    out = set()
    for a in m.attribs_of(m.records[face.index].tokens[0]):
        if "generic_tag_attrib_def" not in a:
            continue
        for i, t in enumerate(a):
            if isinstance(t, str) and t and t.isdigit() and i + 3 < len(a) \
                    and a[i + 1] == 0 and a[i + 2] == 1 and isinstance(a[i + 3], int):
                out.add((t, a[i + 3]))
    return frozenset(out)


def _tag_279(ix: Index, eid: int):
    """The tag a feature gives its body's faces, from its class-279 body
    record: the u64 before the closing `00 01 00 00 00` (+ optional ref)."""
    c, v, e = ix.R.by_id[eid][0]
    r = ix.b[v:e]
    k = r.rfind(b"\x00\x01\x00\x00\x00")
    while k >= 8:
        t = struct.unpack_from("<Q", r, k - 8)[0]
        if 0 < t < 1 << 24:
            return t
        k = r.rfind(b"\x00\x01\x00\x00\x00", 0, k)
    return None


def feature_tags(ix: Index, rec: int) -> set:
    """Tags of the bodies a feature makes (new body / join features)."""
    out, seen, front = set(), {rec}, [rec]
    for _ in range(2):
        nxt = []
        for x in front:
            for y in ix.refs(x):
                if y in seen or y not in ix.R.by_id:
                    continue
                seen.add(y)
                nxt.append(y)
                if _cls(ix, y) == "279":
                    t = _tag_279(ix, y)
                    if t:
                        out.add(t)
        front = nxt
    return out


class FaceIndex:
    """Tagged faces of every BRep blob in the archive, by tag set; and the
    cached tool bodies whose every face one feature tagged, each with the
    flat profile body stored after it."""

    def __init__(self, path: str, own: str | None = None):
        self.by_tags: dict = {}
        self.tools: dict = {}     # tag -> [(tool body, profile body | None)]
        z = zipfile.ZipFile(path)
        seen = set()
        for n in z.namelist():
            if not n.endswith((".smb", ".smbh")):
                continue
            data = z.read(n)
            key = (len(data), data[:4096])
            if key in seen:
                continue
            seen.add(key)
            try:
                m = sab.load(data)
                bodies = m.bodies()
            except Exception:  # noqa: BLE001
                continue
            mine = own is not None and n.rsplit("/", 1)[-1] == own
            for k, b in enumerate(bodies):
                nums, untagged = set(), False
                for fc in b.faces:
                    t = face_tags(m, fc)
                    if t:
                        self.by_tags.setdefault(t, []).append(fc)
                    if len(t) != 1:
                        untagged = True
                    nums.update(x[1] for x in t)
                if mine and not untagged and len(nums) == 1 and len(b.faces) > 2:
                    prof = None
                    if k + 1 < len(bodies) and bodies[k + 1].faces and \
                            all(not face_tags(m, x) for x in bodies[k + 1].faces):
                        prof = bodies[k + 1]
                    self.tools.setdefault(nums.pop(), []).append((b, prof))

    def faces(self, group) -> list:
        """The faces a recipe's face group names. A face two features' faces
        merged into (coplanar, they became one) carries both tags; where no
        stored state holds it merged, a state that holds it with more merged
        in, or its pieces, each under its own tag, when they lie in one
        plane."""
        g = frozenset(group)
        hit = self.by_tags.get(g)
        if hit or len(g) < 2:
            return hit or []
        sup = [f for k, fs in self.by_tags.items() if g < k for f in fs]
        if sup:
            return sup
        parts = [self.by_tags.get(frozenset([t]), []) for t in g]
        if not all(parts):
            return []
        planes = set()
        for fs in parts:
            for fc in fs:
                s = fc.surface
                if s is None or s.kind != "plane":
                    return []
                n = s.normal
                ln = sum(c * c for c in n) ** 0.5
                n = tuple(c / ln for c in n)
                d = sum(a * b for a, b in zip(n, fc.loops[0][0][0].start)) if fc.loops else 0
                if n[0] < 0 or (n[0] == 0 and (n[1] < 0 or (n[1] == 0 and n[2] < 0))):
                    n, d = tuple(-c for c in n), -d
                planes.add((round(n[0], 6), round(n[1], 6), round(n[2], 6), round(d, 4)))
        return [fc for fs in parts for fc in fs] if len(planes) == 1 else []


def assign_tags(order: list, known: dict, tool_tags) -> dict:
    """Tags for the extrudes that name none (cuts make no body record).
    Fusion hands out tags in creation order, so between two extrudes of
    known tag lie the others, taking the cached tools' tags in between in
    order, when the counts agree. `order`: extrude ids in creation order;
    `known`: id -> tag."""
    out = dict(known)
    tags = sorted(set(tool_tags) - set(known.values()))
    gap, lo = [], 0
    for x in order + [None]:
        if x is not None and x not in known:
            gap.append(x)
            continue
        hi = known[x] if x is not None else float("inf")
        cand = [t for t in tags if lo < t < hi]
        if gap and len(cand) == len(gap):
            out.update(zip(gap, cand))
        gap = []
        if x is not None:
            lo = known[x]
    return out
