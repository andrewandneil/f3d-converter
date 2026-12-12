# f3dconv — Autodesk Fusion `.f3d` → SolidCraft `.sc` converter

Reverse-engineers the Autodesk Fusion "Neutron" document stored inside an
`.f3d` file and converts the recovered design into a **parametric SolidCraft
`.sc` document** that opens directly in SolidCraft.

This is a clean-room reverse-engineering effort — see
[`docs/FORMAT.md`](docs/FORMAT.md) for the decoded format specification.

## Status

| layer | state |
|---|---|
| `.f3d` ZIP container + manifests + thumbnail | ✅ complete |
| Neutron Meta/Bulk framing + type catalog + entity index | ✅ complete |
| parameter table (auto `d1..dN` + named user parameters) | ✅ names complete |
| feature census / timeline (sketch, extrude, fillet, chamfer, mirror, …) | ✅ complete |
| unit systems, component name | ✅ complete |
| sketch geometry (vertex cloud, mm) | 🟡 partial |
| parameter values/expressions, faithful feature replay | 🔜 frontier (needs Fusion schema) |
| ASM B-rep solids (`.smb`) | ⛔ out of scope (proprietary kernel) |

The emitter builds the `.sc` through SolidCraft's own API, so output is always
a valid, openable document. Today it carries the recovered **user parameters**
and the recovered **sketch vertices**; deeper feature fidelity is the next phase.

## Install

```bash
python -m venv .venv && . .venv/bin/activate
pip install -e .           # pulls in `solidcraft` for the emitter
```

## Use

```bash
# Inspect what we can recover from an .f3d:
python -m f3dconv.cli inspect path/to/model.f3d
python -m f3dconv.cli inspect path/to/model.f3d --json > design_ir.json

# Convert to a parametric SolidCraft document:
python -m f3dconv.cli convert path/to/model.f3d -o out.sc
```

```python
from f3dconv.decode import decode_f3d
from f3dconv.emit import build_document

ir = decode_f3d("model.f3d")
print(ir.coverage())
build_document(ir, "out.sc")
```

## Layout

```
f3dconv/
  container.py   .f3d ZIP + manifest parsing
  neutron.py     Neutron Meta/Bulk structural decoder (catalog, params, census)
  decode.py      orchestrator: .f3d -> DesignIR
  ir.py          kernel-neutral intermediate representation
  emit.py        DesignIR -> parametric .sc via the SolidCraft API
  cli.py         command line
docs/FORMAT.md   reverse-engineered .f3d / Neutron specification
tests/
```
