#!/bin/sh
# Compare one decoded layer between the Python and Rust converters on the
# given designs: tools/parity.sh <layer> a.f3d [b.f3d ...]
layer=$1; shift
cd "$(dirname "$0")/.." || exit 1
bin=target/release/f3dconv
status=0
for f in "$@"; do
  tmp=$(mktemp -d)
  .venv/bin/python -I tools/parity.py "$layer" "$f" > "$tmp/py.json"
  $bin dump "$layer" "$f" > "$tmp/rs.json"
  if .venv/bin/python -I - "$tmp/py.json" "$tmp/rs.json" <<'PY'
import json, sys
a, b = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
def walk(x, y, path=""):
    if type(x) != type(y) and not (isinstance(x, (int, float)) and isinstance(y, (int, float))):
        print("  ", path, "py:", str(x)[:160], "rs:", str(y)[:160]); return 1
    if isinstance(x, dict):
        n = 0
        for k in sorted(set(x) | set(y)):
            if k not in x or k not in y:
                print("  ", path + "/" + str(k), "only in", "rs" if k not in x else "py"); n += 1
            else:
                n += walk(x[k], y[k], path + "/" + str(k))
            if n > 12: return n
        return n
    if isinstance(x, list):
        n = 0
        if len(x) != len(y):
            print("  ", path, "len py", len(x), "rs", len(y)); n = 1
        for i, (p, q) in enumerate(zip(x, y)):
            n += walk(p, q, f"{path}[{i}]")
            if n > 12: return n
        return n
    if x != y:
        print("  ", path, "py:", str(x)[:160], "rs:", str(y)[:160]); return 1
    return 0
sys.exit(1 if walk(a, b) else 0)
PY
  then echo "same   $layer $(basename "$f")"
  else echo "DIFFER $layer $(basename "$f")"; status=1
  fi
  rm -rf "$tmp"
done
exit $status
