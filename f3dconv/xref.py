"""Inserted (XRef) designs: their components, placements and bodies.

A design inserted into a Fusion design keeps its own timeline in its own
file; this file holds only the result. What is stored here:

- each component (class 397, its name at payload offset 593);
- each occurrence (class 309) and the component it places;
- each placed occurrence path's world transform (class 403): the
  occurrences from the top down (in no set order) and a 4x4 row-major
  matrix in cm; only the active configuration's paths name a component;
- a component's final bodies: component -> class 405 -> class 345, which
  names an ASM blob (BREP.<guid>.smbh) by GUID (UTF-16). The bodies are in
  the component's own coordinates; the blob's final bodies are the ones
  before its first History record.
"""
from __future__ import annotations

import os
import re
import struct
import zipfile
from dataclasses import dataclass, field

from . import features as FX
from . import sab, stepout

GUID16 = re.compile(rb"((?:[0-9a-fA-F]\x00){8}-\x00(?:(?:[0-9a-fA-F]\x00){4}-\x00){3}"
                    rb"(?:[0-9a-fA-F]\x00){12})")


@dataclass
class Placed:
    comp: int
    name: str
    ancestors: list                  # component names, top down
    matrix: tuple                    # 4x4 row-major, world, cm
    guid: str | None = None
    bodies: list = field(default_factory=list)


def _classes(ix):
    return {i: {r[0] for r in rs} for i, rs in ix.R.by_id.items()}


def _allrefs(ix, i):
    out = []
    for k in range(len(ix.R.by_id.get(i) or [])):
        out += [x for x in ix.refs(i, k) if x not in out]
    return out


def _matrix(ix, i):
    for _, v, e in ix.R.by_id[i]:
        for q in range(v + 19, e - 127):
            m = struct.unpack_from("<16d", ix.b, q)
            if abs(m[15] - 1) < 1e-12 and m[12] == m[13] == m[14] == 0 and \
                    all(abs(x) < 1e5 for x in m) and \
                    all(abs(sum(m[4 * r + c] ** 2 for c in range(3)) - 1) < 1e-6 for r in range(3)):
                return m
    return None


def _guid(ix, cls, comp):
    for x in _allrefs(ix, comp):
        if "405" not in cls.get(x, ()):
            continue
        for y in _allrefs(ix, x):
            if "345" in cls.get(y, ()):
                blob = b"".join(ix.b[v:e] for _, v, e in ix.R.by_id[y])
                m = GUID16.search(blob)
                if m:
                    return m.group(1).decode("utf-16le").lower()
    return None


def find(bulk, root_comp=None):
    """The placed components of inserted designs, parents first."""
    ix = FX.Index(bulk)
    cls = _classes(ix)
    comps = {i for i, c in cls.items() if "397" in c}
    occ_comp = {}
    for i, c in cls.items():
        if "309" in c:
            cc = [x for x in _allrefs(ix, i) if x in comps]
            if len(cc) == 1:
                occ_comp[i] = cc[0]
    paths = {}                       # component -> (occurrence path set, matrix, ref order)
    for i, c in cls.items():
        if "403" not in c:
            continue
        rr = _allrefs(ix, i)
        targets = [x for x in rr if x in comps]
        occs = [x for x in rr if x in occ_comp]
        if len(targets) != 2 and len(targets) != 1:
            continue
        own = [t for t in targets if any(occ_comp[o] == t for o in occs)]
        if len(own) != 1:
            continue
        m = _matrix(ix, i)
        if m is not None:
            paths[own[0]] = (occs, m)
    # the root component owns the timeline; it is not a placed part
    roots = {o for _, o, _ in FX.timeline_lists(ix)}
    root = {i for i in comps if any(h in roots for h in _allrefs(ix, i))}
    out = []
    for comp, (occs, m) in paths.items():
        if comp in root:
            continue
        own = next(o for o in occs if occ_comp[o] == comp)
        anc = [o for o in occs if o != own]
        # top down: an occurrence higher up has the shorter path of its own
        # (those placed by no path of their own come first, in stored order)
        anc.sort(key=lambda o: (len(paths[occ_comp[o]][0]) if occ_comp[o] in paths else 0,
                                occs.index(o)))
        out.append(Placed(comp, FX.component_name(ix, comp) or f"Component{comp}",
                          [FX.component_name(ix, occ_comp[o]) or "?" for o in anc], m,
                          _guid(ix, cls, comp)))
    out.sort(key=lambda p: len(p.ancestors))
    return out


def write_steps(f3d_path, placed, out_dir):
    """Each placed component's final bodies as <out_dir>/<name>.step.
    -> {component: (path, [written body names], [skipped (name, why)])}"""
    z = zipfile.ZipFile(f3d_path)
    names = z.namelist()
    os.makedirs(out_dir, exist_ok=True)
    res = {}
    for p in placed:
        if not p.guid:
            continue
        n = next((x for x in names if p.guid in x.lower() and x.endswith(".smbh")), None)
        if n is None:
            continue
        m = sab.load(z.read(n))
        hist = next((r.index for r in m.records if "History" in r.type), len(m.records))
        bodies = [b for b in m.bodies() if b.index < hist and b.faces]
        if not bodies:
            continue
        safe = re.sub(r"[^A-Za-z0-9._ ()-]+", "_", p.name)
        path = os.path.join(out_dir, f"{safe}.step")
        body_names = [f"Body{i + 1}" for i in range(len(bodies))]
        w, s = stepout.write(path, m, bodies, body_names, p.name)
        res[p.comp] = (path, w, s)
    return res


def mat_mul(a, b):
    """4x4 row-major product."""
    return tuple(sum(a[4 * r + k] * b[4 * k + c] for k in range(4)) for r in range(4) for c in range(4))


def mat_inv(m):
    """Inverse of a rigid 4x4 row-major transform."""
    R = [[m[4 * r + c] for c in range(3)] for r in range(3)]
    t = [m[3], m[7], m[11]]
    Rt = [[R[c][r] for c in range(3)] for r in range(3)]
    ti = [-sum(Rt[r][k] * t[k] for k in range(3)) for r in range(3)]
    return (Rt[0][0], Rt[0][1], Rt[0][2], ti[0], Rt[1][0], Rt[1][1], Rt[1][2], ti[1],
            Rt[2][0], Rt[2][1], Rt[2][2], ti[2], 0.0, 0.0, 0.0, 1.0)


IDENTITY = (1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0)
