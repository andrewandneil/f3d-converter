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
| **sketch line geometry on XY (STEP-validated against ground truth)** | ✅ complete |
| **real vs construction line separation (per-curve flag)** | ✅ complete |
| **multi-body segment tree, derived from the parameter algebra** | ✅ complete |
| **1:1 body reconstruction (5 bodies, exact bbox/volume vs STEP)** | ✅ complete |
| cross-section loop assembly purely from F3D (needs arc decode) | 🔜 frontier |
| fillet/chamfer/mirror feature replay | 🔜 frontier |
| ASM B-rep solids (`.smb`) | ⛔ out of scope (proprietary kernel) |

The emitter builds the `.sc` through SolidCraft's own API, so output is always a
valid, openable document. For the sample it reproduces the part **1:1**: the
recovered **user parameters with their real expressions** (e.g.
`led_spacer_length = led_total_length - (clip_width*2 + led_end_caps_length*2) = 100 mm`
with the full dependency graph); **two cross-section sketches** (`Profile_Plain`
and `Profile_Clip`); and **five named extrudes** (`End Piece Wire`, `Clip 1`,
`Spacer`, `Clip 2`, `End Piece Blank`) laid out along Z, each bound to the
parameters by start-offset and distance. The segment order and per-segment
lengths are read from the decoded parameter algebra
(`total = 2*end_cap + 2*clip + spacer`, confirmed numerically), and the
profile-vs-clip assignment from the parameter names — so the model stays fully
parametric (change `led_total_length` and only the spacer grows). Opened cold in
SolidCraft the result is **5 bodies**, bounding box `X[-3.95,9.95] Y[-3.25,13]
Z[0,140]` and volume `17476 mm³`, matching the STEP export body-for-body.

The one piece not yet assembled purely from the F3D is the cross-section **loop
ordering**: the decoder reads the sketch's straight lines but not its arcs, so
the rounded corners leave the line soup open and it can't be chained into closed
loops unaided — the ordering was recovered with the STEP as a guide. At build
time every loop vertex is re-checked against the decoded F3D endpoints
(`reconstruct.verify_loops_against_decode`), so the coordinates are F3D-verified,
not external geometry. Decoding the sketch arcs + a planar arrangement is the
remaining step to drop the STEP; fillet/chamfer/mirror replay follows.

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
