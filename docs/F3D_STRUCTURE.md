# Structure of an Autodesk Fusion `.f3d` file

A top-down map of what is inside an `.f3d`, from the ZIP down to single
records. [`FORMAT.md`](FORMAT.md) is the research log behind it: how each
piece was found and checked against STEP exports. This file only describes
the layout.

## Clean-room

This is a clean-room reverse-engineering effort. No Autodesk code, SDK,
API, documentation or tooling was used: nothing was disassembled, decompiled
or linked against. Everything here came from:

1. opening sample `.f3d` files and reading the bytes;
2. exporting the same designs from Fusion as STEP;
3. comparing the two until each decoded field reproduced the STEP geometry
   (volumes, face counts, coordinates) or the values shown in Fusion's UI.

Where something is unverified or only partly understood, it is marked so.

Conventions used below:

- All integers are little-endian.
- `u32`/`u64` are unsigned, `i32` is signed and `f64` is an IEEE double.
- `ref` means a reference to another entity: one byte `01`, then a `u64` entity id.
- Lengths are in **centimetres** unless stated otherwise; multiply by 10 for mm.

---

## 1. The big picture

A design is stored twice:

1. **The recipe.** This is the editable document: components, sketches,
   features in timeline order, parameters and names. It lives in the
   *Neutron* Meta/Bulk stream pair (sections 3–6).
2. **The result.** These are the evaluated solids, as Autodesk ShapeManager
   (ASM) SAB B-rep blobs. Fusion also keeps per-feature caches of
   intermediate geometry (section 7).

To get a parametric copy, read the recipe. The B-reps show what the recipe
should evaluate to, and they help with the few references that are hard to
resolve symbolically.

```
.f3d  (ZIP)
├── Manifest.dat, Properties.dat, ComponentReferenceData.json
└── FusionAssetName[Active]/
    ├── Manifest.dat                         lists the asset's segments
    ├── <design segment>/                    THE RECIPE
    │     MetaStream.dat                     type catalog / entity index
    │     BulkStream.dat                     the entity records
    ├── FusionACTSegmentType1/               appearance/attribute table
    ├── FusionBrowserSegmentType1/           browser-tree state
    ├── Breps.BlobParts/BREP.<guid>.smb      per-feature geometry caches
    ├── Breps.BlobParts/BREP.<guid>.smbh     final bodies + ASM history
    ├── ProteinAssets.BlobParts/*.protein    materials (nested ZIPs)
    ├── DesignConfigurationTable.BlobParts/  configurations
    ├── OGS.BlobFolder/                      display scene data
    └── Previews/small.png                   thumbnail
```

---

## 2. The ZIP container

- **Compression.** Entries are stored without compression.
- **Folder names contain brackets** (`FusionAssetName[Active]`). Shell
  `unzip` patterns treat these as globs, so use a real ZIP library.
- **The design segment's folder name varies.**
  - Older files call it `FusionDesignSegmentType1/`.
  - Newer files name it after the design, e.g. `Design1/`. In that case
    the segment type appears only in the asset `Manifest.dat`.
  - Either way, it is the stream pair that belongs to neither the ACT nor
    the Browser segment, and it is by far the largest.
- **`Breps.BlobParts` holds many blobs.**
  - Each component that owns geometry has its own `.smb`/`.smbh` pair.
  - An assembly with inserted or derived parts carries a pair for each of
    them too.
  - Identical blobs are common: one part inserted twice gives two
    same-sized files.

---

## 3. Neutron streams: the entity graph

The recipe is an object graph of **entities**. Each entity has a numeric id
(the ids follow creation order) and a type. The graph is split into two
files:

| file | role |
|---|---|
| `MetaStream.dat` | catalog: for each type name, the sorted list of entity ids of that type |
| `BulkStream.dat` | the entity records themselves |

### MetaStream

```
repeat:
    [u32 n][n bytes ASCII type name]        e.g. "MSketch", "Body", "Component"
    [u32 count][count × u64 entity id]      strictly increasing
```

Schema GUIDs and base-type links sit between these sections. An
`EntityTracking` section is `[u32 n][n × u64]`.

### BulkStream records

The BulkStream is a flat run of records. Every record starts with the same
header:

```
offset  size  field
0       4     u32 = 3                      record tag
4       3     ASCII digits, e.g. "294"     class code
7       8     u64 entity id
15      4     u32                          (flags; usually 0)
19      …     payload                      up to the next record tag
```

- **One entity can own several consecutive records** with the same id and
  different class codes. A curve can be a header record plus a data record,
  and a feature has a main record plus a short trailer. The first record is
  the entity's primary record.
- **Class codes are not stable.** They are assigned per file (or per Fusion
  version), so the same kind of entity gets a different code in different
  files. A reader has to recognise records by **structure**: attribute
  names, field patterns and what they reference. The codes cannot be
  hard-coded.

### Common payload encodings

| encoding | layout |
|---|---|
| reference | `01` + `u64` id; a null reference is `01` + 0 or a bare `00` |
| reference list | `[u32 n]` then `n` references, each padded to a fixed stride (11 bytes in membership lists, 15 in operand lists) |
| UTF-16 string | `[u32 char count][2 × count bytes]` |
| attribute | `[u32 n][name]` `[u32 23]"IntrinsicMetaTypeuint64"` `[u64 value]`; names seen: `pt_tag`, `crv_primary_id`, `crv_secondary_id`, `EntityGenesis` |
| double | raw `f64`; lengths in cm, angles in radians |

### Named roots

Some ASCII markers in the BulkStream mark where major collections begin:

- `AssetSettings`, `ProteinAssetManager`
- `ComponentsRoot`
- `ComponentInstancesRoot` / `rootInstance`
- `NamedTrackedEntitySet`
- `SketchesRoot`
- `BodiesRoot` and `body_recipe_data`

`SketchesRoot` is followed by the design's sketch list:
`[u32 n][n × (01, u64 sketch id, 00 00)]`.

---

## 4. Designs, components and the timeline

### One BulkStream can hold several designs

A file whose design uses inserted, derived or pasted-in designs stores each
of those designs **inside the same BulkStream**. Each embedded design has:

- its own name string;
- its own feature ordinals (an embedded Extrude1 can follow the root's
  Extrude31);
- its own census (below);
- its own B-rep blobs.

The root design's features are not always contiguous. The root timeline can
resume after an embedded copy.

### Census: name counters per feature type

```
[u32 ntypes]
repeat: [u32 n][ASCII metatype name][u64 value]
```

The metatype names are `DcExtrudeFeatureMetaType`, `DcSketchMetaType`,
`DcFilletEdgeFeatureMetaType` and so on, one census per design. The value
is the **highest default-name number** handed out so far, not the number of
features still present. Deleted features leave gaps (a timeline can run
Extrude13 → Extrude16).

### Feature records

Each timeline feature has a primary record whose payload contains its type
marker: a UTF-16 string such as `Extrude`, `Sketch`, `Fillet`, `Chamfer`,
`WorkPlane`, `Mirror`, `CreateComponent`, `OffsetFaces`, `Position` (a
snapshot), `RemoveInstance` or `CutPaste`. Let `s` be the offset just past
the marker string:

| offset | field |
|---|---|
| `s` | `u32` ordinal: the N in the default name (Extrude**N**) |
| `s+19` = `01`, `s+20` | `u64` reference to the feature's result entity |
| `s+31` | `i32` ASM history state, or −1; but if byte `s+30` is `01`, an extra `u64` reference sits at `s+31` and the state is at `s+41` |

- **Timeline order.** The root component's class-450 record owns a
  class-410 record that lists the timeline items in order:
  `00 00 01 [u64 owner] 00 00 [u32 n]`, then n × `01 [u64 item] 00 00`.
  The items are the features' primary records. (Each component's own
  list, class 456, holds the same items in creation order.) The computed
  features' ASM states rise along the timeline list, which confirms it.
- **The timeline marker.** No marker index was found. It sits after the
  last computed item: the uncomputed features after it are past the
  marker. Fusion inserts new features at the marker, so features made
  later can sit before older, uncomputed ones.
- **Suppressed features.** An uncomputed feature (other than a sketch or
  plane) *before* the marker is suppressed.
- **Sketch ids.** The sketch a sketch feature owns is among the feature
  record's references. The sketch id an extrude's pick names can be wrong
  in edited designs; the plane of the cached profile face settles it.
- **Feature inputs.** Before the marker, the primary record lists the
  feature's inputs as a reference list. These are wrapper records pointing
  at:
  - parameters (section 6);
  - the profile pick (section 5);
  - target bodies (records carrying body GUIDs);
  - extent definitions.

### Extrude feature header

The extrude's primary record (an extrude, for example) starts its payload
with a fixed header:

```
19   00 01 00 00 00 00
     [optional: 01 + u64 "from" entity]   present when start = 2
     00 … 01
     u32 operation   1 join · 2 cut · 3 intersect (assumed) · 4 new body
     u32 sides       1 one side · 3 symmetric
     u32 extent      2 distance · 1 up to an entity / through all
     u8  all         with extent 1: 1 = through all, 0 = to object
     01
     u8  start       0 profile plane · 1 offset (ProfileOffset) · 2 from entity
     3 bytes
     f64 × 3         the profile sketch's normal, unit vector, world space
```

The vector is the sketch normal, not the side the extrude runs to: every
cached cut runs against it, and new-body/join features go either way with
no difference in the header. The side comes from the cached tool body.

The operation codes are Fusion's API `FeatureOperations` enum plus one.
Join, cut and new body are confirmed by geometry; intersect is inferred.

### Component ownership

- A component's record has a long reference list that includes **every
  profile pick of every extrude in that component**.
- Each pick in turn references its feature's primary record.
- This is the reliable way to find which features belong to which
  component, and to find a pick when the feature's own input list does not
  show it directly.

### Components and occurrences

| class | holds |
|---|---|
| 397 | a component; its name at payload offset 593 (`[u32 n][UTF-16]`) |
| 450 | a component's history; refers to its feature list (class 456) |
| 309 | an occurrence: refers to the component it places |
| 403 | an occurrence path's **world** placement: the path's occurrences (in no set order) and a 4×4 row-major matrix, cm |
| 405 → 345 | a component's final bodies: 345 names the `BREP.<GUID>.smbh` blob (UTF-16 GUID) |

- **Which component a timeline builds in.** It is the component whose
  class-450 record refers to the feature list that holds the timeline's
  features.
- **Hierarchy.** An occurrence path lists its ancestors unordered. A
  shorter path of its own puts an ancestor higher up.
- **Configurations.** A design with configurations holds every variant's
  components ("Name (variant)"). Only the active one's occurrences have
  placements that name a component.
- **Inserted designs.** These are linked designs. Their timeline is not
  in this file, only their components, placements and final bodies.
- **The occurrence tree.** Each class-309 occurrence refers to the
  component it places and to the class-435 record of the component it sits
  in (that component's id + 1; the root's for a top-level occurrence). Some
  carry their own 4×4 (row-major, cm, in the parent); these can be stale
  against the 403 world placement, which wins where there is one.
- **Hidden occurrences.** Fusion writes a class-403 placement only for
  occurrences it draws. One with none is hidden: it is missing from Fusion's
  own STEP export and from the preview, and is placed hidden here. No
  visibility flag was found in the bulk stream.
- **When an occurrence is placed.** The first timeline item whose
  references reach the occurrence (or its id + 1).
- **Pasted copies.** A component pasted as a copy (`CutPaste` in the
  timeline) has its own feature list and its own history blob
  (`<component name>…smb`), named after the component, and no final-body
  blob. Its features keep the original's names and parameters but get new
  tags, and carry no ASM states, so their cache entries bind by timeline
  position instead.

### Face and edge references (recipes)

An input that picks model geometry (a start face, a to-object face, the
face of a face extrude, chamfer edges) is a class-268 record, reached from
the feature through class 307 (or 393 → 307 for chamfer edge sets). It
holds a class-452 **recipe**:

```
21   u32 1 · u32 3 · u32 n groups
     n × { u32 k, k × { [u32 len][ascii name] · u32 0 · u32 1 · u64 tag } }
     [u32 len] "bounded_face_recipe_data" | "edge_recipe_data"
```

- **Tags.** Fusion gives every feature a tag from one counter, in creation
  order. Each ASM face it makes carries a `generic_tag_attrib_def`
  attribute: `(local name, tag)` pairs, more than one when several features
  shaped the face. A recipe group is exactly such a set.
- **Face recipe.** The face, then the faces bounding it.
- **Edge recipe.** The two faces meeting at the edge, then the faces at its
  ends.
- **Snapshots.** For each face a feature references, the design's
  per-feature cache blob keeps a one-face body tagged the same way. So a
  face recipe resolves to geometry: the snapshot whose tags equal its first
  group.
- **Which feature owns a tag.** A new-body or join feature names its tag in
  its class-279 body record (the u64 before the closing
  `00 01 00 00 00`). Cuts make no body record. Their tags lie between their
  neighbours' in creation order: the component's own feature list (class
  456).
- **Tool bodies.** The cache's tool bodies are tagged too. That finds the
  tool of a feature past the marker, which the state order cannot.

### Work planes

A `WorkPlane` record refers to a class-306 record that holds the plane's
placed frame: a 4×4 row-major matrix of doubles at payload offset 66, in
cm. Its first two columns are the plane's x and y directions, the third
its normal, the fourth its origin.

A **plane at an angle** about a sketch line refers to a class-425 record,
which refers to a class-314 record holding the sketch's id and the line's
primary id (u64 each). Its angle is the parameter of role `RotateAngle`
(class 274 → 308). Fusion measures it from the line's sketch plane: 90°
stands square to the sketch.

A **tangent plane** (on a cylinder or cone) has no class-425 record: its
class-306 record refers to a class-268 input whose recipe names the curved
face. The frame's origin is the point where it touches. Its angle is again
the `RotateAngle` parameter, turned from that point about the face's axis.

### Parameter records of sketch dimensions

A sketch dimension's record refers to a CommonData record (the ref after
the `00 40 00 00 00 00 00 00 01` marker near its end). The class-308
parameter record the parameter table names `dN` sits right beside it (one
entity id either side) and refers back to it. Where the CommonData ref is
missing, the 308 record is among the next three entity ids after the
dimension's own.

### Offset faces

An `OffsetFaces` record (class 468) has the usual feature header. Its span
holds the distance (`-0.1 mm`, role tag `distance`, parameter `dN`) and
one face recipe (class 268) per face it moves.

### Body records

A body appears in the feature span as a run of UTF-16 strings: GUID,
`"D_N"`, …, `"PrismMaterial-…"`, then the body's name. The feature whose
span holds the record is the one that creates the body.

---

## 5. Sketches

### The sketch entity

**Record 0** holds two reference lists (stride 11):

1. the sketch's constraint ids;
2. its dimension ids.

**Record 1** holds:

1. a reference to the **plane** entity;
2. the **member list**: every point and curve in the sketch.

**The plane entity** stores 16 doubles at payload offset 22. They form a
row-major 4×4 transform, with the translation in the last column, in cm.
Its columns are:

- the sketch x axis;
- the y axis;
- the normal;
- the origin.

A short plane record means the identity transform (XY).

### Points

The point's data follows its `pt_tag` attribute. Let `j` be the offset just
past the attribute's `u64`:

| offset | field |
|---|---|
| `j+14..16` | `01 01 01` on the projected sketch origin |
| `j+16` | fixed |
| `j+17` | projected from the model |
| `j+19`, `j+27` | x, y (`f64`, cm, sketch space) |

### Curves

**Where the data lives.** A curve has `crv_primary_id` and
`crv_secondary_id` attributes. Its geometry comes in one of two forms:

- **Older files:** it follows the `crv_secondary_id` value in the same
  record.
- **Newer files:** that record can be a bare header. The geometry is then
  in the entity's next record, which has no attributes, and its payload
  starts at byte 19.

**Layout.** Let `T` be the start of the data. It begins with 12 doubles:

| kind | doubles |
|---|---|
| line | start(3), delta(3), unit direction(3), … |
| arc / circle | centre(3), normal (0,0,±1), x-dir(3), radius, start angle, sweep (sweep = 2π for a circle) |
| ellipse | centre(3), major dir(3), minor dir(3), major radius, minor radius, 0; then start and end angle at `T+88` (from the major axis; equal mod 2π for a full ellipse) |

**Telling the kinds apart.** The shape of the vectors decides it:

- A **line**'s delta is parallel to its unit direction.
- A **circle** has a unit normal along ±z.
- An **ellipse** has two orthogonal unit vectors in the plane.

**Point references** start at `T+96`, or after the angles for an ellipse:

- a line has end, start;
- an arc, and an elliptical arc, has centre, end, start;
- a full ellipse has only its centre.

**Flags:**

- The **projected** flag is one byte after the point references.
- The **construction** flag is the `u32` just before the byte pattern
  `01 00 00 00 00 01`.

**Text.** A sketch text entity carries `textex_tag` and `txt_tag_base`
attributes. Its fields are:

- `[u32 n][UTF-16 font]`, then `00` and the height as an f64 in cm. This
  is the font size, not the cap height;
- `[u32 n][UTF-16 text]`;
- a `u32 400` (the weight) and 5 bytes;
- a 4×4 placement, row-major, cm. Its x and y columns are the text's
  baseline and up directions; a negative determinant means mirrored. Its
  translation is the frame's corner.

A constraint-like record ties the text to its frame: the text, its 4
construction lines and the frame's centre point.

**Splines.** A third curve class (its header has a NaN secondary value)
is a B-spline. Its data record holds:

```
[u32 degree] [f64 1e-9]
3 arrays, each [u32 n][u32 n][u32 8] then n entries:
    knots            n doubles (the full clamped vector)
    weights          n doubles (n = 0: not rational)
    control points   n × (x, y, z) doubles, sketch-local cm
```

The point references (start, end) lead the payload. The spline's end
points are ordinary sketch points that other curves share.

### Curve identity

A curve's `crv_primary_id` is a **small number that is unique only within
its sketch**. It is not the curve's entity id. Profiles (section 5) name
curves by this value.

### Constraints

- **Operands.** The payload has `01` at byte 19, then the operand list at
  byte 20: `[u32 n] n × (01, u64 id, u16, u32 seq)`, stride 15.
- **Type mask, older layout:** an `EntityGenesis` attribute follows. The
  mask is the `u32` 19 bytes past that attribute's value.
- **Type mask, newer layout:** there is no `EntityGenesis`. The list is
  followed by `00`, a reference to the owning sketch, two bytes, then the
  mask (operand-list end + 12).

| mask | constraint | operands |
|---|---|---|
| 0x1 | coincident | point–point, point–curve |
| 0x4 | concentric | 2 arcs/circles |
| 0x10 | parallel | 2 lines |
| 0x20 | perpendicular | 2 lines |
| 0x40 | horizontal | 1 line, or 2 points |
| 0x80 | vertical | 1 line, or 2 points |
| 0x100 | tangent | line–arc, arc–arc |
| 0x800 | equal | 2 lines or 2 arcs |
| 0x1000 | midpoint | point + line |
| 0x2 / 0x200 | collinear / symmetry (unverified) | |
| 0x2000 | regular polygon | its corners in order, then its centre |

Each mapping except the unverified ones was checked against the decoded
geometry.

### Dimensions

- **Operands:**
  - linear: 2 points;
  - diameter or radius: 1 arc or circle;
  - angular: 2 lines.
- **Value.** The value text is a UTF-16 string holding Fusion's own
  expression, e.g. `( 15 / 2 ) * 1 mm`. The text position follows it as 2
  doubles, in sketch-local cm.
- **Parameter.** The driving parameter is entity `id + 1`. Its name is
  `dN` in the parameter table.
- **Driven (reference) dimensions.** They have a parameter too. In its
  class-308 record (expression, display name, `dN`), the u32 six bytes after
  the expression string is 1 for a driven dimension and 0 for a driving
  one. Their value text is the measured value (`13.1552174865 mm`).
- **Redundant driving dimensions.** Fusion keeps a driving dimension that
  the other constraints already fix, as long as it agrees with them. Nothing
  in the record marks it.

### Profile picks (extrude/revolve inputs)

A feature's profile input is a **pick record** that holds:

- the sketch id as UTF-16 text;
- a GUID.

A separate **profile record** refers back to the pick and lists the picked
regions as a tree:

```
19  00 00 01 [u64 pick id] 00 00
    [u32 n]  n × profile:
        loops
        [u32 nsub]  nsub × (loops)        the elementary regions inside it
loops = [u32 nloops]  nloops × loop
loop  = [u32 nc]  nc × entry,  u8 outer (1 = outer loop, 0 = hole)
entry = u32 3, u64 crv_primary_id, u64 split partner id,
        u32 reversed, u32, u32, u64 0                     (40 bytes)
```

- The **top level** lists the selected profiles. The cache holds one tool
  body per entry (section 7).
- Each profile's **sub-profiles** are the sketch's elementary regions
  that make it up.
- **Loop order.** A loop's curves are not always stored in chain order.
  Chain them by where they meet.
- **Sub-profiles.** These do not always add up to their profile, so check
  them before using them.
- **Stale regions.** The tree is stored when the feature is made. If the
  sketch is edited later, a loop can name curves that no longer exist, or
  a new curve can cut a stored region. Fusion then re-identifies the
  profile from the current geometry. A reader must do the same: the
  cached profile face (section 7) is what Fusion actually extruded.

---

## 6. Parameters

### Parameter table

```
[u32 count]
repeat: [u32 n][UTF-16 name] 01 [u64 entity id] [u16 flags]
```

The table maps each name to its parameter entity. Names are either `d1…dN`
(dimensions and feature inputs) or the user's own names.

### Expressions

Expressions are UTF-16 runs in the records:

- **User parameters:**
  `[expression]["User Parameter"][unit][name]`.
- **Feature inputs:** `[expression][role tag]`. The role tags are:
  - `AlongDistance`, `Side1Offset`, `Side2Offset`, `ProfileOffset` and
    `TaperAngle`;
  - `Distance`, `Distance 1` and `Distance 2` (chamfers);
  - `Radius` and `TangencyWeight` (fillets).

  A feature's parameter `dN` is the last reference to that parameter entity
  that falls inside the feature's record span.

---

## 7. B-rep blobs (ASM SAB)

`.smb` and `.smbh` files begin with `ASM BinaryFile8`. After the header,
each entity is a tagged field list:

| tag | type |
|---|---|
| 0x04 | long |
| 0x06 | double |
| 0x07 | string |
| 0x0C | reference (record index) |
| 0x0D / 0x0E | identifier |
| 0x11 | end of entity |
| 0x13 | position |
| 0x14 | vector |
| 0x15 | enum |

- **Fields.** Entities follow ACIS field order after the three common
  fields (attribute, id, history).
- **Units.** Lengths are in cm. The header's unit double is not the
  model's scale.

| file | contents |
|---|---|
| `.smbh` | the component's final bodies, then the ASM history stream |
| `.smb` | a per-feature cache in **reverse timeline order**: for each extrude, its tool solid(s), its profile face (world coords) and optionally the sketch's region set; mirror input snapshots; referenced faces last |

- **Tools per profile.** Older files hold one tool solid per extrude. Newer
  ones hold one per selected profile (top level of the profile tree). A
  face extrude (no sketch profile) has one tool and no profile face.
- **Which side.** The extrude header's direction vector does not say
  which way an extrude went (two extrudes with the same vector and
  positive distances can go opposite ways). The tool solid does: it lies
  on one side of the start plane.
- **Splines** are `intcurve-curve` entities with an `exact_int_cur`
  sub-type: `nubs` or `nurbs`, the degree, a closure enum, the number of
  distinct knots, then (knot, multiplicity) pairs. An end knot's
  multiplicity is the degree, so the clamped vector repeats it once more.
  Control points (x, y, z, and a weight for `nurbs`) follow.
- **Shared sub-types.** A sub-type block can be `{ ref n }`: it stands for
  the n-th earlier `{ … }` block in the file that is not itself a ref.
- **Tori** (`torus-surface`): centre, axis, major radius, minor radius.
- **Face tags.** Final faces carry a `generic_tag_attrib_def` whose numbers
  group the faces each feature made (all rounds of one fillet share one).
- **Edge ranges.** An edge keeps its parameter range on its curve. Where
  the edge runs against the curve the range is sometimes negated and
  sometimes not, and on a closed curve it can sit up to one period below
  the curve's start. The range whose ends land on the edge's vertices is
  the right one. A STEP reader trims a closed curve between the vertices
  whichever way round it likes, so the writer cuts such an edge's piece of
  the spline out (knot insertion) instead of handing over the whole curve.

Body records in the recipe carry no geometry. A STEP export names bodies
after their component.

**Default body names.** A body the user never renamed has no name string
anywhere in the file. Fusion calls it `Body<N>`, counting the bodies made
so far in its component. The string that follows the material in a body
record is then an appearance id, not a name.

---

## 8. Other segments

- **`FusionACTSegmentType1`:**
  - appearance and attribute assignments, keyed by strings like
    `0_<entity id>`;
  - no timeline information.
- **`FusionBrowserSegmentType1`:**
  - browser-tree UI state;
  - no readable names.
- **`Previews/small.png`:** the thumbnail.
- **`ProteinAssets`:** materials and appearances, each a nested ZIP. Its
  `AssetData/DefinitionIteratorProperties.bin` is a run of length-prefixed
  (u32) ASCII strings; each asset appears as its id twice
  (`PrismMaterial-018`, `Prism-256`), its category (`Metal`,
  `Metal/Steel`), a description or `Default`, then its name (`Steel, mill
  finish`, `Steel - satin`). A body record names its physical material by
  that id (`PrismMaterial-018`), and the material's appearance as
  `<material>_physmat_aspects:<appearance>`. Per-face and per-body
  appearance overrides are keyed `0_<entity id>` in the ACT segment; their
  values are not decoded yet.

---

## 9. Status at a glance

| area | state |
|---|---|
| container, streams, record framing | understood |
| parameters and expressions | understood |
| sketch points, lines, arcs, circles, ellipses; constraints; dimensions | understood |
| splines, elliptical arcs | understood |
| feature markers, ordinals, ASM states | understood |
| extrude header (operation, extent, direction, start) | understood |
| profile picks and the region tree | understood (stored regions can be stale) |
| face and edge references (recipes), face tags | understood |
| offset faces (distance, faces), work-plane frames, planes at an angle about a sketch line | understood |
| planes about a body edge, `Position`, `CutPaste` | located, not decoded |
| sweep | located, not decoded |
| ASM SAB | planes, cylinders, cones, spheres, tori, lines, arcs, ellipses, exact B-splines |
| timeline order and marker | understood (class-410 list) |
| components, occurrences, placements, inserted designs, hidden occurrences, pasted copies | understood |
| sketch text | understood |
