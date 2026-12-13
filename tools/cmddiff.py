"""Compare two SolidCraft command logs (Python's and Rust's $F3DCONV_CMDLOG):
the first differing call, with context. Floats compare to a relative 1e-12, object keys in any order;
the output path and temporary directory names are normalised.
python -I tools/cmddiff.py a.jsonl b.jsonl [max_diffs]"""
import json
import math
import re
import sys

TMP = re.compile(r"\.f3dconv-(part|xref)-[^/]+")


def load(p):
    out = []
    for line in open(p, encoding="utf-8"):
        j = json.loads(line)
        out.append(j)
    return out


def norm(v):
    if isinstance(v, str):
        v = TMP.sub(r".f3dconv-\1-TMP", v)
        # the output document: its name only (one run is given it relative)
        return re.sub(r"^(.*/)?([^/]*)\.(py|rs)\.sc$", r"\2.X.sc", v)
    if isinstance(v, list):
        return [norm(x) for x in v]
    if isinstance(v, dict):
        return {k: norm(x) for k, x in v.items()}
    return v


def same(a, b, path=""):
    if isinstance(a, bool) or isinstance(b, bool):
        return None if a == b else path
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if a == b or (math.isfinite(a) and math.isfinite(b) and
                      abs(a - b) <= 1e-12 * max(abs(a), abs(b), 1e-300)):
            return None
        return path
    if type(a) is not type(b):
        return path
    if isinstance(a, list):
        if len(a) != len(b):
            return path + "[len]"
        for i, (x, y) in enumerate(zip(a, b)):
            r = same(x, y, f"{path}[{i}]")
            if r:
                return r
        return None
    if isinstance(a, dict):
        if set(a) != set(b):
            return path + "{keys}"
        for k in a:
            r = same(a[k], b[k], f"{path}.{k}")
            if r:
                return r
        return None
    return None if a == b else path


def main():
    a, b = load(sys.argv[1]), load(sys.argv[2])
    mx = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    n = 0
    for i in range(max(len(a), len(b))):
        x = norm(a[i]) if i < len(a) else None
        y = norm(b[i]) if i < len(b) else None
        r = same(x, y) if x is not None and y is not None else "<missing>"
        if r is None:
            continue
        print(f"call {i + 1} differs at {r or '(top)'}")
        for j in range(max(0, i - 2), i):
            print(f"   ctx {j + 1}: {json.dumps(norm(a[j]))[:300]}")
        print(f"   py: {json.dumps(x)[:1500]}")
        print(f"   rs: {json.dumps(y)[:1500]}")
        n += 1
        if n >= mx:
            break
    if n == 0:
        print(f"same ({len(a)} calls)")
    return 1 if n else 0


sys.exit(main())
