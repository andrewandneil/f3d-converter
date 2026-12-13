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
- **components**: the timeline's own component, components pasted as copies
  (each replayed from its own history), inserted designs placed at the
  timeline position that inserts them, and parts Fusion keeps hidden, placed
  hidden
- **physical materials** (matched to SolidCraft's by name: steel stays
  steel, so mass matches)
- **user parameters** with their expressions and dependencies
- **feature inputs**, also named as in Fusion (extrude distances, fillet radii,
  one- and two-distance chamfers, mirrors, work planes, offset faces)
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

Verified on three private sample designs (not distributed with this repo):

- **`cob_led_assembly.f3d`** (23 timeline items, 5 bodies):
  - Every body matches the STEP in name, volume and face count.
  - The boolean difference is empty.
  - 4 of 5 sketches are fully constrained. The fifth has one free
    construction-line end, which is also free in the F3D.
- **`panasonic-ju-455-lever.f3d`** (5 timeline items, including a two-distance
  chamfer):
  - The volume matches the STEP.
  - The sketch is fully constrained.

- **A larger multi-component design** (271 timeline items, a timeline marker,
  two pasted copies of the main component, inserted and hidden parts):
  - The main body at the marker is within 0.01 mm³ of Fusion's final body
    (28609.91 mm³); it has one face more (a sliver and a face split
    differently).
  - A hidden root part imports as a closed solid that matches Fusion's. It
    sits first in the timeline, as in Fusion, but suppressed rather than
    hidden: it is an earlier state of the main body lying over it, and
    SolidCraft's face references caught on it when the timeline recomputed.
  - The whole timeline, rolled forward past the marker (the copies and
    the uncomputed features included), recomputes with no failing feature.
    The converter checks this on every build (`recompute_errors` in the
    report).
  - Parameters: 251 of Fusion's 280 dimension and feature parameters (the
    copies' included) are in the document under Fusion's own `dN` name, on
    the same sketch or feature, with the same value; no SolidCraft parameter
    holds a `dN` name Fusion uses for something else. A plane at an angle
    is driven by a parameter with Fusion's name and value (SolidCraft
    measures the angle from square to the sketch, so the plane's own input
    is `dN - 90 deg`). Not carried over, as SolidCraft has nowhere to put
    them: fillet tangency weights, offsets on through-all extents, reference
    (driven) sketch dimensions, and the radius of the fillets built as
    profile cuts.
  - Every sketch point solves to Fusion's position (within 1e-6 mm), the
    copies' sketches included. Each timeline's bodies carry Fusion's
    physical material (steel here), so mass matches.
  - Feature names, sketches and work planes follow Fusion's timeline order.
    The steps SolidCraft needs for one Fusion fillet or chamfer sit in a
    timeline folder named after it.
  - The pasted copies replay from their own history. They keep no final
    bodies, so their fillets are emulated from the original's final rounds,
    which lie in the same place.
  - Still open: Fusion's `Position` (captured position) and `CutPaste`
    timeline items are not reproduced as items (their effect, the parts'
    placements and the copies, is).
  - Work planes are built the way Fusion defines them: at an angle about a
    sketch line, or tangent to a curved face, each driven by Fusion's
    angle parameter; the converter checks each lies where Fusion has it.

Changing a parameter (user parameters, sketch dimensions, feature distances)
rebuilds the model.

| layer | state |
|---|---|
| `.f3d` container, Neutron Meta/Bulk streams, entity index | complete |
| parameters: names, values, expressions | complete |
| timeline: feature kinds, names, order, inputs, body names | complete |
| ASM SAB B-rep reader (`.smb` feature cache, `.smbh` final bodies) | planes, cylinders, cones, tori, lines, arcs, B-splines (rational too) |
| B-rep → STEP writer (for parts imported as bodies) | complete; edges on part of a spline are trimmed to their range |
| components: occurrence tree, transforms, drawn vs hidden, pasted copies | decoded and replayed |
| inserted designs (XRefs) | placed from their final bodies, at their timeline position |
| sketch entities, plane, construction and projected flags | complete |
| sketch constraints | coincident, concentric, parallel, perpendicular, horizontal, vertical, equal and midpoint all verified; collinear, tangent and symmetry mapped but not seen in the samples |
| sketch dimensions (linear, diameter, angular) with label positions | complete |
| extrude, fillet, chamfer, mirror, work-plane replay | complete for the samples; fillets SolidCraft refuses are emulated from Fusion's final round |
| offset faces | decoded and replayed |
| CutPaste, Position timeline items | effect reproduced, not as items |
| revolve, sweep, loft, shell, patterns, splines | not yet seen in the samples |

Known differences that come from SolidCraft, not from the converter:

- SolidCraft keeps two coincident fillet faces that Fusion merges into one, so
  the lever has 12 faces against Fusion's 11. The shape and volume are the
  same.
- Body names must be unique across a SolidCraft design, so a pasted copy's
  `Body1` becomes `Body1 (2)`.
- Where a sketch holds a redundant pair Fusion accepts (a line through a
  point on a perpendicular line, kept perpendicular as well), SolidCraft's
  solver settles on a zero-length line. The converter leaves the redundant
  constraint out (one whose removal leaves the degrees of freedom as they
  were), drags the point back to Fusion's place and reports it.
- SolidCraft's topological naming can lose an edge pick after a big upstream
  edit. For example, editing the cob's `d1` breaks `Chamfer3`.

## Install

The converter is written in Rust. It needs SolidCraft's `solidcraft-cli`,
found through `$SOLIDCRAFT_CLI`, then `PATH`, then the installed app.

```bash
cargo build --release      # target/release/f3dconv
```

## Use

```bash
# Show the decoded timeline and parameters
f3dconv inspect path/to/model.f3d

# Convert to a parametric SolidCraft document (a headless SolidCraft session)
f3dconv convert path/to/model.f3d -o out.sc

# ... or build it in a running SolidCraft, to watch it appear
f3dconv convert path/to/model.f3d -o out.sc --connect 127.0.0.1:7878
```

`convert` prints a JSON report: the sketches and features built, the
parameters added and renamed, and a warning for everything that is not 1:1.
SolidCraft writes the document, and reads the temporary STEP files of placed
parts, in the output's folder.

### The Python reference

The converter was first written in Python (`f3dconv/`). That version stays in
the repository as the reference until the Rust port has been shown equal to
it on every sample, then it goes. The parity tools:

- `tools/parity.sh <layer> files...`: each decoded layer (container, neutron,
  sab, fusion, xref, facerefs) dumped by both and compared.
- `tools/cmdlog.py`: the Python converter, logging every SolidCraft call.
  The Rust converter logs the same calls when `$F3DCONV_CMDLOG` names a file.
- `tools/replay_parity.sh files...`: the Rust conversion of each design, its
  command stream compared call by call with the Python log
  (`tools/cmddiff.py`), and its report compared too (`tools/repdiff.py`).

## Layout

```
src/              the Rust converter (one module per Python one below;
                  replay/ splits replay.py, sc.rs is the SolidCraft client,
                  pyfmt.rs keeps Python's float arithmetic and formatting)
f3dconv/          the Python reference:
  container.py    .f3d ZIP and manifest parsing
  neutron.py      Neutron Meta/Bulk decoder (catalog, parameters, census)
  fusion.py       timeline features, bodies, parameters, B-rep cache
  sab.py          ASM SAB binary B-rep reader
  sketchdb.py     Fusion sketch entities, constraints, dimensions
  sketch_emit.py  rebuilds a decoded sketch in SolidCraft
  facerefs.py     Fusion's face/edge references, by B-rep tag
  xref.py         occurrences, inserted designs, hidden parts
  stepout.py      writes SAB bodies as STEP (for import into SolidCraft)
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
