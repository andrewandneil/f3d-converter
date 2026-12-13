"""Run the Python converter on one design, logging every SolidCraft tool call
(one JSON line each, as the Rust converter's $F3DCONV_CMDLOG does):
python -I tools/cmdlog.py design.f3d out.sc log.jsonl"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from solidcraft import _mcp  # noqa: E402

from f3dconv import replay  # noqa: E402

path, out, log = sys.argv[1:4]
fh = open(log, "a", encoding="utf-8")
orig = _mcp.Client.call_tool


def call_tool(self, name, arguments):
    err = True
    try:
        r = orig(self, name, arguments)
        err = False
        return r
    except _mcp.SolidCraftError:
        raise
    finally:
        fh.write(json.dumps({"tool": name, "args": arguments, "err": err}) + "\n")
        fh.flush()


_mcp.Client.call_tool = call_tool
rep = replay.build(path, out, session_factory=lambda: __import__("solidcraft").headless())
print(json.dumps(rep, indent=1, default=str))
