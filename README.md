# f3d-converter: Autodesk Fusion `.f3d` → SolidCraft `.sc`

`f3dconv` reads an Autodesk Fusion `.f3d` file and rebuilds the design as a
**parametric SolidCraft `.sc` document**. The goal is that opening the `.sc`
feels like opening the F3D in Fusion. It does not convert a dead mesh or a
STEP. It replays Fusion's timeline from the F3D alone, with the same:

- **feature order and names** (`Sketch1`, `Extrude3`, `Chamfer2`, `Plane1`, …)
- **body names**
- **sketches**:
  - every point, line, arc and circle, construction and projected geometry
    included;
  - Fusion's **geometric constraints**;
  - **dimensions driven by Fusion's own expressions**, under Fusion's parameter
    names (`d1`, `d2`, …);
- **user parameters** with their expressions and dependencies
- **feature inputs**, also named as in Fusion (extrude distances, fillet radii,
  one- and two-distance chamfers, mirrors, work planes)
- **geometry**, checked against Fusion's own STEP exports

This is a clean-room reverse-engineering project. No Autodesk code, SDK, API
or documentation was used: the format was worked out only by pulling `.f3d`
files apart and comparing what they hold against STEP exports of the same
designs.

- [`docs/F3D_STRUCTURE.md`](docs/F3D_STRUCTURE.md) gives a top-down map of
  the file's structure, from the ZIP down to single records.
- [`docs/FORMAT.md`](docs/FORMAT.md) is the research log of how each part was
  decoded and verified.

## Status

Verified on two private sample designs (not distributed with this repo):

- **`cob_led_assembly.f3d`** (23 timeline items, 5 bodies):
  - Every body matches the STEP in name, volume and face count.
  - The boolean difference is empty.
  - 4 of 5 sketches are fully constrained. The fifth has one free
    construction-line end, which is also free in the F3D.
- **`panasonic-ju-455-lever.f3d`** (5 timeline items, including a two-distance
  chamfer):
  - The volume matches the STEP.
  - The sketch is fully constrained.

Changing a parameter (user parameters, sketch dimensions, feature distances)
rebuilds the model.

| layer | state |
|---|---|
| `.f3d` container, Neutron Meta/Bulk streams, entity index | complete |
| parameters: names, values, expressions | complete |
| timeline: feature kinds, names, order, inputs, body names | complete |
| ASM SAB B-rep reader (`.smb` feature cache, `.smbh` final bodies) | complete for planes, cylinders, cones, lines, arcs |
| sketch entities, plane, construction and projected flags | complete |
| sketch constraints | coincident, concentric, parallel, perpendicular, horizontal, vertical, equal and midpoint all verified; collinear, tangent and symmetry mapped but not seen in the samples |
| sketch dimensions (linear, diameter, angular) with label positions | complete |
| extrude, fillet, chamfer, mirror, work-plane replay | complete for the samples |
| revolve, sweep, loft, shell, patterns, splines | not yet seen in the samples |

Known differences that come from SolidCraft, not from the converter:

- SolidCraft keeps two coincident fillet faces that Fusion merges into one, so
  the lever has 12 faces against Fusion's 11. The shape and volume are the
  same.
- SolidCraft's topological naming can lose an edge pick after a big upstream
  edit. For example, editing the cob's `d1` breaks `Chamfer3`.

## Install

```bash
python -m venv .venv && . .venv/bin/activate
pip install -e .           # pulls in the `solidcraft` package
```

## Use

```bash
# Show the decoded timeline and parameters
python -m f3dconv.cli inspect path/to/model.f3d

# Convert to a parametric SolidCraft document
python -m f3dconv.cli convert path/to/model.f3d -o out.sc
```

```python
from f3dconv import replay
report = replay.build("model.f3d", "/abs/path/out.sc")
print(report["features"], report["sketches"], report["warnings"])
```

SolidCraft only writes inside the folders it allows, such as its recovery
folder and the current project, so give an absolute output path inside one of
them.

## Layout

```
f3dconv/
  container.py    .f3d ZIP and manifest parsing
  neutron.py      Neutron Meta/Bulk decoder (catalog, parameters, census)
  fusion.py       timeline features, bodies, parameters, B-rep cache
  sab.py          ASM SAB binary B-rep reader
  sketchdb.py     Fusion sketch entities, constraints, dimensions
  sketch_emit.py  rebuilds a decoded sketch in SolidCraft
  replay.py       replays the timeline into a SolidCraft document
  cli.py          command line
  emit.py, decode.py, reconstruct.py, ir.py, geometry.py
                  the earlier STEP-guided emitter (`convert --legacy`)
docs/F3D_STRUCTURE.md  map of the .f3d structure
docs/FORMAT.md    the reverse-engineering log / detailed specification
tests/            pytest suite (needs SolidCraft and the private
                  sample .f3d files in samples/, which are not included)
```

## Disclaimer

Not affiliated with or endorsed by Autodesk. "Autodesk" and "Fusion" are
trademarks of Autodesk, Inc. This project reads files for interoperability
only.

## License

MIT. See [LICENSE](LICENSE).
