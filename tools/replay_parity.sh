#!/bin/sh
# Run the Rust converter on each design with $F3DCONV_CMDLOG and compare its
# SolidCraft command stream and report against the Python reference's
# (build/cmdlog/<name>.py.jsonl and .py.report.json, from tools/cmdlog.py).
# tools/replay_parity.sh samples/a.f3d [samples/b.f3d ...]
set -u
here=$(cd "$(dirname "$0")/.." && pwd)
out="$here/build/cmdlog"
mkdir -p "$out"
rc=0
for f in "$@"; do
    s=$(basename "$f" .f3d)
    rm -f "$out/$s.rs.jsonl"
    start=$(date +%s)
    F3DCONV_CMDLOG="$out/$s.rs.jsonl" "$here/target/release/f3dconv" convert "$f" -o "$out/$s.rs.sc" \
        > "$out/$s.rs.out" 2> "$out/$s.rs.err" || { echo "$s: convert failed"; tail -3 "$out/$s.rs.err"; rc=1; continue; }
    echo "$s: $(( $(date +%s) - start )) s"
    python3 -I "$here/tools/cmddiff.py" "$out/$s.py.jsonl" "$out/$s.rs.jsonl" 3 || rc=1
    python3 -I "$here/tools/repdiff.py" "$out/$s.py.report.json" "$out/$s.rs.out" || rc=1
done
exit $rc
