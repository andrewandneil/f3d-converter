# The Autodesk Fusion `.f3d` format (reverse-engineered)

This document records what this project has reverse-engineered about how Fusion
stores a parametric design in a `.f3d` file. It is clean-room work, derived
purely from inspecting sample files and comparing them with STEP exports of the
same designs. No Autodesk code, SDK, API or documentation was used. A top-down
summary is in [`F3D_STRUCTURE.md`](F3D_STRUCTURE.md).

## 1. Container

`.f3d` is a **ZIP** archive (stored, uncompressed). Caveat: asset folder names
contain literal brackets, e.g. `FusionAssetName[Active]/`, which shell `unzip`
treats as a glob — extract with a real ZIP library.

```
Manifest.dat                         document header: "FusionDocType", ".f3d", doc GUIDs
Properties.dat                       (near-empty)
FusionAssetName[Active]/
    Manifest.dat                     asset header: lists the segments
    FusionDesignSegmentType1/
        MetaStream.dat               the type catalog / entity index  (see §3)
        BulkStream.dat               the serialized parametric document (see §4)
    FusionACTSegmentType1/           appearance/material/transform table
        MetaStream.dat, BulkStream.dat
    Breps.BlobParts/
        BREP.<guid>.smb  / .smbh     evaluated geometry: Autodesk ShapeManager (ASM) binary
    ProteinAssets.BlobParts/*.protein   materials (themselves nested ZIPs)
    Previews/small.png               256x256 thumbnail
    DesignConfigurationTable.BlobParts/  configurations
```

A design is stored **twice**: the editable *feature recipe* (Neutron streams)
and the evaluated *B-rep solids* (ASM `.smb`). The `.smb` files begin
`ASM BinaryFile ... Autodesk Neutron  ASM 231.5.1.65535` — the same kernel
Inventor uses. ASM is proprietary and is **not** decoded by this project.

## 2. The "Neutron" document model

The parametric document is an object graph of **entities**, each with a 32-bit
entity id. Entities have a *type* (named like `MSketch`, `Geometry`,
`CommonData`, `Component`, `Body`, `Fusion`). The graph is split across two
files: a **MetaStream** catalog and a **BulkStream** payload.

Primitive encodings used throughout:

| encoding | layout |
|---|---|
| length-prefixed ASCII | `u32 len` + `len` bytes |
| length-prefixed UTF-16 | `u32 char_count` + `2*count` bytes LE |
| class code | 3-digit ASCII string (`"321"`, `"430"`) stamped per record (see §3a) |
| double | raw little-endian IEEE-754 |
| entity reference | `0x01` tag + `u64` id |

**Internal length unit is centimetre.** Multiply by 10 for millimetres.

## 3. MetaStream — the type catalog

A sequence of type sections. For each entity *type* it stores the human type
name followed by a sorted table of the entity ids of that type:

```
[u32 namelen][type name ascii]
[u32 count][count * u64 entity_id]        # strictly increasing
```

(Chained schema GUID pairs and base-type references surround these; the
converter locates the `name -> id-table` pairs robustly rather than modelling
the full grammar.) Recovered catalog for the sample file:

```
Geometry 595   MSketch 112   CommonData 204   Component 7   Body 13   ...
```

The BulkStream stores each type's records in this same sorted-id order, so the
MetaStream is the index that lets a reader locate any entity.

Also present: an `EntityTracking` section = `u32 count` + `count * u64 ids`.

## 3a. Class codes

Every BulkStream record begins `03 00 00 00` + three ASCII digits + `u32`
entity id. The digits are a **class code**, and the code is not fixed: the
same class has different codes in different files. An entity has one record
per level of its class hierarchy that stores data, each with that level's
code.

The MetaStream numbers them. Its class definitions read

```
[u32 36][class GUID][u32 len][parent class GUID][u32 flags][u32 len][module name] ...
```

Walking the definitions in order, each GUID not seen before, the class's
and then its parent's, takes the next code from 256. This reproduces every
record's code in all four sample files.

The GUIDs are stable across Fusion releases; the codes shift as classes are
added. Two examples from the samples:

| class | GUID | codes seen |
|---|---|---|
| component | `42054630-20A0-40E1-B969-CFE9E742F5C9` | 391, 397, 398, 405 |
| occurrence | `CE2913AA-CFE0-4F04-9102-24424ED3BCFA` | 309, 362, 370, 406 |

The converter names classes by the codes of the file it was first written
against and translates each file's codes through the GUIDs on opening it
(`neutron::class_guids`, `sketchdb::register_classes`). Codes of classes it
does not name are set apart (`~` + code), so that no other class can pass
for one of them.

## 4. BulkStream — the payload

A flat stream of versioned, length-prefixed records. Notable regions (in order):

| marker | contents |
|---|---|
| `AssetSettings`, `ProteinAssetManager` | document settings, material manager |
| `ComponentsRoot` | component tree root |
| **parameter table** | see §5 |
| metatype registry | feature-type histogram, see §6 |
| `...UnitSystemName` blocks | CmMKS / MmMKS / MMKS / InchImperial / Imperial / Custom |
| `ComponentInstancesRoot`, `rootInstance` | assembly instances |
| `NamedTrackedEntitySet` | named tracked entities |
| `SketchesRoot` | sketch geometry (curves as point triples, z≈0) |
| `BodiesRoot`, `body_recipe_data` | body recipes referencing the ASM blobs |

### 5. Parameter table

```
[u32 count]
repeat count:
    [u32 namelen][utf16 name]      # "d1".."d76" auto-dims + named user params
    0x01 [u64 entity_id]
    [u16 0]                        # flags
```

The parameter table above only holds `name -> entity_id`. The **expressions**
are stored in two places and are now fully recovered:

* **Named user parameters** serialise (in the BodiesRoot region) as the ordered
  UTF-16 run `[expression]["User Parameter"][unit][name]`, e.g.
  `["140 mm"]["User Parameter"]["mm"]["led_total_length"]`. Dependent
  expressions are kept verbatim:
  `led_spacer_length = led_total_length - ( clip_width * 2 + led_end_caps_length * 2 )`.
* **Auto dimension parameters** `d1..dN` are sketch/feature dimensions,
  serialised as `[expression][display name][...][unit][param dN]`, e.g.
  `["13 mm"]["Linear Dimension-2"] ... ["mm"]["d1"]`.

Sample file: **76/76 parameters recovered with expressions**; 4 named user
parameters. Decoded by `neutron.extract_user_parameters` and
`neutron.extract_dimension_expressions`.

### 5b. Feature extents (extrude distances etc.)

A feature's extent serialises as `[value-expression][extent-tag]`, e.g.
`["led_spacer_length / 2"]["AlongDistance"]`. `neutron.extract_feature_distances`
recovers these; sample file yields 7 extrude distances including parametric
ones (`led_spacer_length / 2`, `led_end_caps_length`) and literals
(`-1.5 mm`, `-7.00 mm`, …).

### 6. Feature census (timeline type histogram)

```
[u32 ntypes]
repeat ntypes:
    [u32 namelen][metatype name ascii]   # e.g. "DcExtrudeFeatureMetaType"
    [u64 count]
```

Sample: sketch×5, extrude×9, chamfer×4, mirror×3, fillet×1, work_plane×1.
Known metatypes are mapped to friendly names in `neutron.FEATURE_METATYPES`.

### 7. Sketch geometry

Each curve record is delimited by an `EntityGenesis` attribute and carries a
**type code** (the u32 immediately before its first run of doubles) followed by
control geometry as (x, y, z) triples in **centimetres**.

Decoded type codes (low byte = primitive, high bits = flags):

| code | meaning |
|---|---|
| `0x000` | **the real line geometry**: `start(3) + delta(3) + unit-direction(3)` + extent/bbox tail, where `end = start + delta` and `unit = delta / \|delta\|` |
| `0x004` | the curve's axis-aligned **bounding box** (4 corner points) — *not* the curve; must be ignored |
| bit `0x200` | construction / reference geometry |

`0x000` is polymorphic. A record whose `delta` is parallel to its stored unit
direction is a **line** (recovered). Records whose second/third triples are not a
small delta + matching unit vector (e.g. `n=19` point/projection records) are
arcs/other and are skipped until typed.

> **Important:** an earlier revision of this decoder mistook the `0x004`
> bounding-box records for lines and emitted their *top edge* as the segment.
> That produced plausible-looking but wrong geometry. The real line definition
> is always the `0x000` record.

`geometry.extract_sketches` decodes the line segments; their lengths match the
recovered dimensions (0.4, 0.6, 0.95, 1.575, 2.625, 4.2, 7.25 mm …), confirming
the decode.

### 7b. Sketch plane (validated against STEP)

A STEP export of the same part (`AUTOMOTIVE_DESIGN`, 5 `MANIFOLD_SOLID_BREP`
bodies) was used as ground truth. It shows the part is a 2D cross-section in the
**XY** plane extruded along **Z** (bbox `Z[-10, 130]` = the 140 mm length).
Overlaying the decoded 2D line coordinates on the STEP cross-section, they match
almost exactly — the outer boundary, the `(3.95,13)->(9.95,7)` 8.485 mm chamfer,
the right edge, the slot walls — so **every sketch lies on XY** and we place the
geometry there directly.

> **Important — a trap that cost a rewrite.** An earlier revision scanned the
> stream for a "frame": two consecutive orthonormal 3D unit vectors, taken as a
> sketch x-axis / y-axis. This *invented* planes. Each line record stores a unit
> **direction** vector, so a line along `(1,0,0)` followed by one along `(0,0,1)`
> reads as an orthonormal "XZ frame", and a pair of angled lines as a "rotated
> plane". The scan turned these coincidences into XZ/YZ/≈73° planes that do not
> exist and scattered one XY cross-section across all of them. The STEP overlay
> disproved them: there are no XZ/YZ/rotated sketches here.

All decoded line geometry belongs to a single sketch on XY (see §7c), with real
and construction lines separated by the per-curve flag (§7c/§7d). Emitted as one
XY sketch, construction lines flagged as such.

### 7c. Entity graph (membership) - partially mapped

Entities are serialised between `SketchesRoot` and `BodiesRoot` as `EntityGenesis`
blocks carrying length-prefixed attribute fields. The connectivity vocabulary is
small: `pt_tag` (58 sketch points), `crv_primary_id` / `crv_secondary_id` (75
curves, each naming its two endpoint point-tags; tags run 103..235 in one
continuous sequence).

**Membership lists** are runs of entity references, each reference `0x01` + `u64`
id + `0x0000`, stride 11 bytes. `@60490` is the five **sketch** ids
(`199, 1216, 1664, 2025, 5373`). Smaller lists are scattered through the curve
region (`@72879, @77593, @82647, @116473, @145430`, 5-7 refs each).

**Owning sketch.** Each curve's `EntityGenesis` block carries a back-reference to
its owning sketch's id (one of the five from `@60490`). In the sample **all 65
decoded line curves reference sketch `199`** - the model draws one sketch of
line work; the other four sketches hold no straight geometry. So there is nothing
to "split": the apparent clutter is all in one sketch.

**Construction flag (§7d).** Within that sketch each curve has a construction
flag: a `u32` in the fixed signature
`0x01000000, <ref>, 0, 0, 0x00000100, FLAG, 0x00000001, 0x00000100`. `FLAG == 1`
marks construction / reference geometry (mirror centre-lines, trimmed chords,
layout lines); `FLAG == 0` marks real geometry that bounds the solid. Validated
against the STEP: the 31 `FLAG == 0` curves reproduce the body outline (outer
boundary, chamfer, slot walls); the 34 `FLAG == 1` curves are exactly the lines
absent from the solid - including a `y = 4` line that overshoots the part to
`x = 11.05` (past the `9.95` bound). `geometry._construction_flag` reads it and
`Segment.construction` carries it, so the emitter draws construction lines as
construction geometry.

**Sketch arcs:** none in this model. Every curve record in sketch 199 is a line,
a point, or a bounding box - there are no centre/radius arc records. The 26
circles in the STEP come from 3D fillet / chamfer *features* (12 cylindrical
surfaces) applied after extrusion, not from sketch geometry. The real-line
profile is 34 vertices with 6 open ends, and those ends fall exactly where the
3D rounds sit. So the **sketch line layer is complete** for this part.

**Still open:** replaying the 3D feature tree - binding the recovered extrude
distances to the non-construction profile, then the fillet / chamfer / mirror
features - to rebuild the five solids.

### 7e. Body segmentation from the parameter algebra

The five solids are **segments stacked along Z**, and the recovered parameters
spell out the layout without touching the geometry. The dependent expression

```
led_spacer_length = led_total_length - ( clip_width*2 + led_end_caps_length*2 )
```

rearranges to `total = end_cap + clip + spacer + clip + end_cap`: five segments
in order, two end caps, two clips, one spacer. Confirmed against the STEP bodies:

| segment | parameter | length | Z range |
|---|---|---|---|
| End Piece Wire | `led_end_caps_length` | 10 | 0–10 |
| Clip 1 | `clip_width` | 10 | 10–20 |
| Spacer | `led_spacer_length` | 100 | 20–120 |
| Clip 2 | `clip_width` | 10 | 120–130 |
| End Piece Blank | `led_end_caps_length` | 10 | 130–140 |

The clip segments carry the clip cross-section (pronged tab + central slots), the
others the plain cross-section; the assignment is read from the parameter *names*
driving each segment. `reconstruct.plan_from_ir` builds this plan (order, per-
segment length and start-offset expressions) and the emitter lays the five
extrudes out along Z, each bound to the parameters. Verified in SolidCraft: 5
bodies, bbox `X[-3.95,9.95] Y[-3.25,13] Z[0,140]`, volume `17476 mm³`, matching
the STEP body-for-body, and still parametric (changing `led_total_length` grows
only the spacer).

The cross-section **loop ordering** is the one input not yet assembled purely
from the F3D: the straight-line decode (§7) leaves the profile open at the arc
corners, so the loops were ordered with the STEP as a guide, then re-verified
vertex-by-vertex against the decoded endpoints at build time. Decoding the sketch
**arcs** + a planar arrangement would close the loops from the F3D alone.

### 7f. Feature timeline (recipe region)

The ordered feature tree lives in the **body-recipe region** (after `BodiesRoot`,
marked by repeated `body_recipe_data`). Each feature record is anchored by a
UTF-16 **type marker** — `Extrude`, `Chamfer`, `Mirror`, `WorkPlane` — and
carries:

* **numeric parameters** as `[value][tag]` UTF-16 pairs: `AlongDistance`,
  `Side1Offset`/`Side2Offset`, `ProfileOffset`, `TaperAngle`, chamfer `Distance`.
  Values are either a recovered parameter expression (`led_spacer_length / 2`,
  `led_end_caps_length`) or a literal (`-7.00 mm`).
* **entity references** inline as `[0x01][u64 id][0x0000]`: an extrude names its
  **owning sketch** (one of the five sketch ids 199/1216/1664/2025/5373) and its
  **profile-curve ids**; a chamfer names its **edge ids**.

`neutron.extract_feature_timeline` walks this region and returns the features in
order. For the sample it recovers all sixteen, matching the census
(9 extrude / 4 chamfer / 3 mirror / 1 work-plane):

```
 1. extrude    AlongDistance = led_spacer_length / 2     (main body)
 2. work_plane
 3. mirror
 4. extrude    sketch 2025  AlongDistance = led_end_caps_length
 5. extrude    sketch 2025  AlongDistance = -1.5 mm      (cut)
 6. extrude    AlongDistance = -7.00 mm                  (cut: wire cavity)
 7. chamfer    Distance = 1 mm       8. chamfer Distance = 2 mm
 9. chamfer    Distance = 0.4 mm
10. extrude    two-sided (Side1Offset)
11. mirror     12. mirror
13. extrude    AlongDistance = -4 mm                     (cut)
14. extrude    sketch 5373  AlongDistance = -6.00 mm     (cut)
15. extrude    two-sided
16. chamfer    Distance = 1.2 mm
```

This corrected an earlier wrong assumption: the clip prong rounds are **chamfers**
(1 mm, 2 mm), not fillets, and the End-Piece-Wire cavity is carved by the
negative-distance **cut extrudes** (−1.5, −7, −4, −6 mm) of sketch profiles, then
chamfered — not a single pocket.

**End Piece Wire now rebuilt 1:1.** The wire cavity is the one non-prismatic
body. It is reconstructed as **three stacked cross-sections** along the end-cap
length (solid pentagon at the outer end; a two-region cavity section; a notched
top section), each carrying the central bore, then the 0.4 mm outer-end
perimeter chamfer. The two inner Z breakpoints are the decoded −1.5 mm and −7 mm
cut depths. The section loops were lifted from the STEP wire body with
SolidCraft's own sectioning kernel (`sketch.fit_curves_to_section`); the rebuilt
body matches the STEP wire to **5×10⁻⁷ mm³** and reproduces its **31-face
topology exactly**, and the converter emits it parametrically (see
`reconstruct.WireBuild` / `emit._build_wire`). The bore is drawn straight into
each section — a real circle where it is a clean hole, a true arc of the r=1.6
cylinder where the mid cavity opens into it — so every bore edge lies on the
cylinder by construction and the exported STEP re-imports with **zero geometry
warnings** (an earlier chord-and-trim shortcut left one edge ~3×10⁻⁵ mm off the
cylinder).

The STEP-guided assembly above is superseded by the timeline replay (section 8);
it was dropped when the converter moved to Rust (it is in the git history).

## 8. Timeline replay from the F3D alone (`src/fusion.rs`, `src/replay/`)

### 8a. Feature records
Each feature is marked `[u32 len][UTF-16 kind]` (Extrude, Fillet, Chamfer, Mirror,
WorkPlane, Sketch). With `s` = end of the kind string:

| offset | meaning |
|---|---|
| `s` u32 | ordinal: the N in Fusion's default name (Extrude**3**) |
| `s+19` = 0x01, `s+20` u64 | entity id |
| `s+31` i32 | ASM history state; −1 for sketches and work planes |

**Timeline order = ascending state**, not stream order. Each sketch sits just
before its first consumer, and a work plane after the last feature whose entity
id is lower than its own. Parameters in a span are `[value][tag]` string pairs:
AlongDistance, Distance, Distance 1/2 (two-distance chamfer), Radius,
Side1Offset, ProfileOffset. A body record is `guid, "D_N", …, "PrismMaterial-…",
<body name>`; its owner is the feature whose span holds it. The SketchesRoot
list is `[u32 n][n × (0x01, u64 id, 0x0000)]`.

### 8b. B-rep files are ASM SAB (`src/sab.rs`)
`BREP.*.smb` and `.smbh` begin "ASM BinaryFile8". Tags: 0x04 long, 0x06 double,
0x07 str8, 0x0C ref, 0x0D/0x0E ident, 0x11 end, 0x13 position, 0x14 vector,
0x15 enum. Ref index = record index, and units are cm (scale ×10; the header
double is **not** the unit). Entity fields follow the 3 common ones (attrib, id,
history) in standard ACIS order.

* `.smbh`: the final bodies, then the ASM history stream.
* `.smb`: a per-feature cache in **reverse state order**. Each extrude has its
  tool solid, then its profile face (world coordinates), then optionally the
  sketch's full region set in sketch-local coordinates. Each mirror has an
  input snapshot (Timestamp attrib). Referenced faces come last.

### 8c. Binding references to geometry
* **Sketch:** the region set gives every curve (lines, arcs, circles). Its frame
  is found by matching vertex and arc-centre key points against the world
  profile.
* **Extrude:**
  * The tool solid's extent along the normal gives the direction, the
    start-from face and the distance.
  * The profile picks the regions.
  * The participant GUIDs name the target bodies.
  * The operation is new body when the feature creates one, otherwise the
    decoded one (a point-in-body probe where none is decoded).
  * An extrude of a sketch's text records no profile. Its cached tools are
    one body per letter, and the regions of the sketch inside their start
    faces are its profile.
  * An extrude that starts from a model face can run back towards its
    sketch: its tool then ends on the sketch side of the start face.
  * A "through all" cut's cached tool shows where Fusion stopped: in one
    sample three such cuts stop 2.54 mm in, through a wall, though the body
    goes on behind it (why is not decoded; the converter cuts to that
    depth).
* **Occurrences:** an occurrence record (309) names the component it places
  and the one it sits in (that component's id + 1, a class-435 record). Its
  own transform can be the identity while the placed-path record (403) that
  names both the occurrence and its component holds the transform Fusion
  draws it at (seen for a component with a timeline of its own, moved 3 mm).
  Whether an occurrence is shown (its light bulb) is not in the occurrence
  record, its companion records (class 280, 272), the 403 paths, the
  appearance table (ACT segment) or the browser segment: hidden and shown
  occurrences store the same bytes there, apart from ids and an index that
  is unique per occurrence. The display scene
  (`OGS.BlobFolder/OGS/DefaultScene/world`, UTF-16 class names) holds
  `OverrideVisibilityAttribute` records, each after a
  `PersistentPassiveNodePath` whose node ids are big-endian u16s in
  zero-padded slots (root, occurrence, component, nested occurrence...);
  their value does not match what Fusion's own STEP export leaves out, so
  this is not decoded yet.
* **Profiles split by a stray curve:** a region Fusion stored as one loop can
  be split in the sketch by a curve inside it (a second, all but equal
  circle 0.0001 mm from the first, or lines across a circle). The profile
  is then picked by Fusion's cached profile face, and a hair-thin ring
  between two concentric circles inside it is picked by a point on its
  middle radius.
* **Chamfer and fillet:** a candidate edge is kept when its bevel plane (or
  cone, for circular edges) or fillet cylinder is a face of the **final** body
  and the probe points fall inside that face's outline. Two fillets of one
  radius leave the same trace; where the feature's edge references resolve
  to edges that are all among the candidates, only those are its edges.
* **Mirror:** the plane whose reflection of the snapshot bbox equals a final
  body bbox.

Results:

* `cob_led_assembly`: 23 timeline items. All 5 bodies match the STEP export in
  name, face count and volume, and the boolean difference is empty.
* `panasonic-ju-455-lever`: 5 items, including a two-distance chamfer. The
  volume matches and the boolean difference is empty.

## 9. Sketch entities, constraints and dimensions (`src/sketchdb.rs`)

Fusion's own sketch, not the region set: every point, line, arc and circle,
the construction and projected flags, every geometric constraint and every
dimension with its expression and parameter. Class codes change between files
and Fusion versions (cob/lever: constraint 265/281, point 350/314, line 278/267,
arc/circle 359/368), so records are recognised by structure. References are
`01 + u64 id`; operand lists are `[u32 n] n * (01 u64, u16, u32 slot)` (stride
15; the u32 is a sequence number, not a role).

* **Sketch** (id from SketchesRoot). Record 0: the constraint id list, then
  the dimension id list. Record 1: refs `[plane entity, ...]`, then the member
  entity list.
* **Sketch plane**: the first ref of record 1 is an entity whose record holds
  16 doubles at offset 22: a row-major 4x4, translation in the last column, cm.
  A short record is the identity (XY). The lever sketch is on XZ (columns x = X,
  y = -Z, n = Y); the cob face sketches are `diag(-1, 1, -1)` at z = 0, -10 and
  -1.5.
* **Point**: after the `pt_tag` attribute's u64 (`j`): `[j+14]` origin, `[j+16]`
  fixed (the projected sketch origin has `01 01 01` at j+14..16), `[j+17]`
  projected from the model; x and y doubles (cm) at `j+19`, `j+27`.
* **Curve**: after `crv_secondary_id`'s u64 (`T`), 12 doubles. Line: start(3),
  delta(3), dir(3). Arc/circle: centre(3), normal(3), x-dir(3), radius, start
  angle, sweep (2 pi = circle). At `T+96` the point refs: a line has end, start;
  an arc has centre, end, start. After the refs, one byte later, the
  **projected** flag; the u32 just before `01 00 00 00 00 01` is the
  **construction** flag.
* **Constraint**: `r[19] == 01`, operand list at 20. The type is a bit mask,
  the u32 at `t+19` after the EntityGenesis string. Each was verified against the
  decoded geometry:

  | mask | constraint | operands |
  |---|---|---|
  | 0x1 | coincident | point-point, point-curve |
  | 0x4 | concentric | 2 arcs/circles |
  | 0x10 / 0x20 | parallel / perpendicular | 2 lines |
  | 0x40 / 0x80 | horizontal / vertical | 1 line |
  | 0x800 | equal | 2 curves |
  | 0x1000 | midpoint | line + point |

  Not seen in the samples, so these meanings are guesses: 0x2 collinear,
  0x100 tangent, 0x200 symmetry.
* **Dimension**: an operand list, often led by a null ref. Linear: 2 points,
  aligned distance. Diameter: 1 circle. Angular: 2 lines. The value text is a
  UTF-16 string holding Fusion's expression (`( 15 / 2 ) * 1 mm`), then the
  label position: 2 doubles, sketch-local cm. Its parameter is the entity `id + 1` in the parameter table
  (`d1`, `d2`, ...).
* **Text** (a member whose records hold `textex_tag`): after `txt_tag_base`,
  `[u32 n][UTF-16 font] 00 [f64 height, cm] 01 [u64 height parameter]`, then
  `[u32 n][UTF-16 text]` (line breaks are `\n`), the weight `[u32 400]`, 5
  bytes, and a 4x4 placement (row-major, cm). Its x and y columns are the
  text's baseline and up directions; its translation is a corner of the
  text's box.
  * Older files link the box to the text with a constraint (the text, 4
    construction lines, a centre point), and the text is centred in it.
  * Later files leave the box as 4 construction lines that are not linked to
    the text, starting at the placement corner along the two directions.
    The text starts at the box's edge, with no side bearing before its first
    letter. The first line's capitals reach the box's top, and the height is
    the capital height. Lines are Arial's ascent plus descent apart
    (1.117 em), and words wrap at the box's width; a word wider than the box
    keeps a line of its own. All of this was checked against the per-letter
    tool bodies Fusion caches, to within 0.02 mm.
* **Feature parameters** (`d32 = AlongDistance` of Extrude1, `d15/d16` =
  Distance 1/2 of the lever chamfer): the last reference to the parameter id
  lies inside its feature's record span. The role tag is the string before the
  `dN` name.

**Rebuild** (`src/sketch_emit.rs`):

* Each sketch is made on its real face, or else on Fusion's plane.
* Points are shared between curves exactly as in Fusion, and the Fusion
  origin point is SolidCraft's `origin`.
* Projected curves and points become **linked projections**. Whole faces are
  projected first: the pick is just inside each projected curve, and a face is
  accepted only if every curve it yields is one of Fusion's projected curves.
  A face link survives upstream topology changes that break single-edge links.
  Any curves left over are projected one edge at a time, then vertices. Where
  the edge under a projection is not Fusion's, they are fixed geometry
  instead.
* Constraints are applied as decoded. Horizontal and vertical are mapped
  through the frame.
* Dimensions are driven by Fusion's expression text. Parameters are renamed to
  Fusion's names, and so are the extrude, fillet and chamfer inputs.
* Extrude profiles are the SolidCraft profiles that lie inside Fusion's cached
  profile and together have its area.

Results:

* Every sketch in both samples rebuilds with Fusion's exact coordinates.
* All are dof 0 except cob Sketch1, which has dof 1: a construction line end
  with only horizontal, 7 mm and 45 deg on it. Fusion has nothing more on that
  point either: the class-395 records are point-to-curve adjacency lists, and
  point 659's list holds only its own line.
* The geometry still matches the STEP.

## What is fully vs partially recovered

| layer | status |
|---|---|
| container, manifests, thumbnail, brep blob list | **complete** |
| Neutron framing + type catalog + entity index | **complete** |
| parameter names, values, expressions | **complete** |
| feature records: kind, default name, state order, params | **complete** |
| body names and creating feature | **complete** |
| SAB B-rep reader (finals + per-feature cache) | **complete** for planes, cylinders, cones, lines, arcs |
| sketches with arcs and circles, on their real faces | **complete** |
| extrude / fillet / chamfer / mirror / work plane replay from F3D refs | **complete** for both samples |
| sketch entities, constraints, dimensions, dN names, projections | **complete** for both samples (mask 0x2/0x100/0x200 meanings unverified) |
| splines, revolve, sweep, loft, shell, patterns | not yet seen in samples |
