"""
F3D container (ZIP) parser.

An .f3d is a ZIP holding one or more "assets". The active design asset holds
"segments"; the FusionDesignSegment carries the parametric document as a
Meta/Bulk stream pair, and Breps.BlobParts holds the evaluated ASM geometry.

Note: asset folder names contain brackets (e.g. "FusionAssetName[Active]"), so
callers must use zipfile, not shell globbing, to extract.
"""
from __future__ import annotations
import zipfile
import struct
from dataclasses import dataclass, field


@dataclass
class Segment:
    name: str                      # e.g. FusionDesignSegmentType1
    meta: bytes | None = None
    bulk: bytes | None = None


@dataclass
class F3DContainer:
    asset_dir: str
    segments: dict[str, Segment] = field(default_factory=dict)
    breps: dict[str, bytes] = field(default_factory=dict)      # filename -> bytes
    proteins: dict[str, bytes] = field(default_factory=dict)
    preview_png: bytes | None = None
    doc_manifest: bytes | None = None
    asset_manifest: bytes | None = None

    @property
    def design(self) -> Segment | None:
        for n, s in self.segments.items():
            if n.startswith("FusionDesignSegment"):
                return s
        # newer files name the design segment's folder after the design
        # ("Design1"); its type is only in the asset manifest. It is the one
        # segment that is neither the ACT nor the Browser segment.
        rest = [s for n, s in self.segments.items()
                if s.bulk and not n.startswith(("FusionACTSegment", "FusionBrowserSegment"))]
        return max(rest, key=lambda s: len(s.bulk)) if rest else None


def open_f3d(path: str) -> F3DContainer:
    z = zipfile.ZipFile(path)
    names = z.namelist()
    asset_dir = None
    for n in names:
        if "[Active]" in n:
            asset_dir = n.split("[Active]")[0] + "[Active]"
            break
    if asset_dir is None:
        # fall back: first top-level directory
        for n in names:
            if "/" in n:
                asset_dir = n.split("/")[0]
                break
    c = F3DContainer(asset_dir=asset_dir or "")
    for n in names:
        if n.endswith("/"):
            continue
        data = z.read(n)
        base = n[len(asset_dir) + 1:] if asset_dir and n.startswith(asset_dir) else n
        if n == "Manifest.dat":
            c.doc_manifest = data
        elif base == "Manifest.dat":
            c.asset_manifest = data
        elif "/BulkStream.dat" in base or base.endswith("BulkStream.dat"):
            seg = base.split("/")[0]
            c.segments.setdefault(seg, Segment(seg)).bulk = data
        elif base.endswith("MetaStream.dat"):
            seg = base.split("/")[0]
            c.segments.setdefault(seg, Segment(seg)).meta = data
        elif base.endswith(".smb") or base.endswith(".smbh"):
            c.breps[base.split("/")[-1]] = data
        elif base.endswith(".protein"):
            c.proteins[base.split("/")[-1]] = data
        elif base.endswith("small.png"):
            c.preview_png = data
    return c


def parse_manifest(data: bytes) -> dict:
    """Best-effort decode of a Fusion Manifest.dat key/value header.

    Format mixes [u32 len][ascii] and [u32 len][utf16] fields; we extract the
    readable strings in order, which is enough for document type / GUIDs.
    """
    out = {"strings": []}
    i = 0
    n = len(data)
    while i < n - 4:
        L = struct.unpack_from('<I', data, i)[0]
        if 1 <= L <= 256 and i + 4 + L <= n:
            chunk = data[i + 4:i + 4 + L]
            if all(32 <= b < 127 for b in chunk):
                out["strings"].append(chunk.decode())
                i += 4 + L
                continue
            if L <= 128 and i + 4 + 2 * L <= n:
                w = data[i + 4:i + 4 + 2 * L]
                if all(w[j + 1] == 0 and 32 <= w[j] < 127 for j in range(0, len(w), 2)):
                    out["strings"].append(w[::2].decode())
                    i += 4 + 2 * L
                    continue
        i += 1
    for j, s in enumerate(out["strings"]):
        if s == "FusionDocType" and j + 1 < len(out["strings"]):
            out["doc_type"] = out["strings"][j + 1]
    return out
