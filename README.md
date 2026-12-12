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
| parameter table (auto `d1..dN` + named user parameters) | ✅ complete |
| **parameter values + expressions (all 76, incl. dependent exprs)** | ✅ complete |
| **feature extents / extrude distances (expressions)** | ✅ complete |
| feature census / timeline (sketch, extrude, fillet, chamfer, mirror, …) | ✅ complete |
| unit systems, component name | ✅ complete |
| **sketch line geometry (type codes decoded, real coords)** | ✅ lines complete |
| **per-sketch plane frames + grouping (XZ/YZ/rotated)** | ✅ orientation complete |
| exact plane origins, arc/circle typing, closed profiles | 🟡 partial |
| feature replay (bind extrudes to profiles, topology naming) | 🔜 frontier |
| ASM B-rep solids (`.smb`) | ⛔ out of scope (proprietary kernel) |

The emitter builds the `.sc` through SolidCraft's own API, so output is always a
valid, openable document. It carries the recovered **user parameters with their
real expressions** — verified evaluating correctly in SolidCraft, e.g.
`led_spacer_length = led_total_length - (clip_width*2 + led_end_caps_length*2) = 100 mm`
with the full dependency graph — plus the **decoded sketch line geometry**
(92 segments in the sample, lengths matching the dimensions). Per-sketch plane
separation and arc typing to form closed profiles are the next phase.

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
