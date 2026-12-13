//! Fusion sketch entities, constraints and dimensions from the BulkStream.
//!
//! Every Neutron object is serialised as one or more records
//! `[u32 3]["NNN" ascii class code][u32 entity id][body ...]`. The class
//! code is a per-file serialisation number, so records are recognised here
//! by their structure:
//!
//! * a **sketch** is a record whose id is listed in SketchesRoot. Its first
//!   record holds the constraint and dimension lists, the next one lists
//!   every member entity.
//! * a **point** carries a `pt_tag` attribute, x, y, z (sketch cm) 19 bytes
//!   after the tag value.
//! * a **curve** carries `crv_primary_id` / `crv_secondary_id`; its geometry
//!   follows the secondary id: a line is start(3) delta(3) dir(3), an arc or
//!   circle centre(3) normal(3) x-dir(3) radius start sweep. Point refs
//!   follow; a line's construction flag sits in the u32 before
//!   `01 00 00 00 00 01`.
//! * a **constraint** is `01 [u32 n] n x (01 u64 id, u16, u32 slot)`, then an
//!   EntityGenesis attribute, `u64, 01 u64 sketch, u16 0`, and a u32 type mask.
//! * a **dimension** lists its operands the same way (the first is often
//!   null), then layout doubles, the value text, and a ref to its parameter.

use std::collections::HashSet;
use std::f64::consts::PI;

use indexmap::IndexMap;
use once_cell::sync::Lazy;
use serde::Serialize;

pub const GEN: &[u8] = b"IntrinsicMetaTypeuint64";
const ANCHOR: &[u8] = b"\x01\x00\x00\x00\x00\x01";

pub fn constraint_kind(mask: u32) -> String {
    match mask {
        0x1 => "coincident",
        0x2 => "collinear",
        0x4 => "concentric",
        0x8 => "0x8",
        0x800 => "equal",
        0x10 => "parallel",
        0x20 => "perpendicular",
        0x40 => "horizontal",
        0x80 => "vertical",
        0x100 => "tangent",
        0x200 => "symmetry",
        0x1000 => "midpoint",
        // a regular polygon: its corners, then its centre
        0x2000 => "polygon",
        m => return format!("0x{m:x}"),
    }
    .to_string()
}

pub type P2 = (f64, f64);

#[derive(Debug, Clone, Serialize)]
pub struct Point {
    pub id: u64,
    /// sketch-local, mm
    pub xy: P2,
    /// the sketch's projected origin
    pub origin: bool,
    /// projected from the model (fixed in Fusion)
    pub projected: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct Curve {
    pub id: u64,
    /// line | circle | arc | ellipse | spline
    pub kind: String,
    pub construction: bool,
    /// reference geometry projected from the model
    pub projected: bool,
    pub start: Option<u64>,
    pub end: Option<u64>,
    pub center: Option<u64>,
    /// mm
    pub radius: f64,
    /// arcs: centre, unit x-dir, sweep start/extent (rad), normal z sign
    pub c: P2,
    pub xdir: P2,
    pub a0: f64,
    pub sweep: f64,
    pub nz: f64,
    /// line endpoints, mm (as stored); a spline's first and last poles
    pub p0: P2,
    pub p1: P2,
    /// ellipse
    pub minor: f64,
    pub minor_dir: P2,
    /// spline
    pub degree: usize,
    pub knots: Vec<f64>,
    pub poles: Vec<P2>,
    pub weights: Option<Vec<f64>>,
    /// the point refs stored with the curve
    pub refs: Vec<u64>,
    /// the curve's primary id (projections and planes refer to it)
    pub pid: Option<u64>,
}

impl Curve {
    fn new(id: u64, kind: &str, construction: bool, projected: bool) -> Curve {
        Curve {
            id,
            kind: kind.into(),
            construction,
            projected,
            start: None,
            end: None,
            center: None,
            radius: 0.0,
            c: (0.0, 0.0),
            xdir: (1.0, 0.0),
            a0: 0.0,
            sweep: 0.0,
            nz: 1.0,
            p0: (0.0, 0.0),
            p1: (0.0, 0.0),
            minor: 0.0,
            minor_dir: (0.0, 0.0),
            degree: 0,
            knots: vec![],
            poles: vec![],
            weights: None,
            refs: vec![],
            pid: None,
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct Constraint {
    pub id: u64,
    pub kind: String,
    pub mask: u32,
    pub refs: Vec<u64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Dimension {
    pub id: u64,
    /// linear | diameter | radius | angular
    pub kind: String,
    pub refs: Vec<u64>,
    pub text: String,
    pub param: Option<u64>,
    pub orient: u32,
    /// label position, sketch-local mm
    pub text_at: Option<P2>,
    /// a reference dimension (measures, drives nothing)
    pub driven: bool,
    /// its parameter's class-308 record (the dN's entity id)
    pub param_rec: Option<u64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct Text {
    pub id: u64,
    pub text: String,
    pub font: String,
    /// mm
    pub height: f64,
    /// sketch-local mm: the text frame's corner
    pub origin: P2,
    /// the baseline direction
    pub xdir: P2,
    /// its up direction (x cross y < 0: mirrored)
    pub ydir: P2,
    /// its box: 4 construction lines
    pub frame: Vec<u64>,
    /// the box's centre point
    pub centre: Option<u64>,
    /// files from later Fusion releases: the box (width along the
    /// baseline, height up), from construction lines that are not linked
    /// to the text; the text starts at its left edge, the first line's
    /// capitals reaching its top
    pub box_wh: Option<(f64, f64)>,
}

pub type Xform = [[f64; 4]; 3];
pub const IDENTITY: Xform = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]];

#[derive(Debug, Clone, Serialize)]
pub struct Sketch {
    pub id: u64,
    /// sketch-local (mm) -> world (mm): rows of a 3x4 [R | t]
    pub xform: Xform,
    pub points: IndexMap<u64, Point>,
    pub curves: IndexMap<u64, Curve>,
    pub constraints: Vec<Constraint>,
    pub dimensions: Vec<Dimension>,
    pub members: Vec<u64>,
    pub texts: Vec<Text>,
    pub unknown: Vec<u64>,
}

impl Sketch {
    fn new(id: u64) -> Sketch {
        Sketch {
            id,
            xform: IDENTITY,
            points: IndexMap::new(),
            curves: IndexMap::new(),
            constraints: vec![],
            dimensions: vec![],
            members: vec![],
            texts: vec![],
            unknown: vec![],
        }
    }
    /// Sketch-local point (mm) to world (mm).
    pub fn to_world(&self, xy: P2) -> [f64; 3] {
        let r = &self.xform;
        [0, 1, 2].map(|i| r[i][0] * xy.0 + r[i][1] * xy.1 + r[i][3])
    }
    pub fn normal(&self) -> [f64; 3] {
        [0, 1, 2].map(|i| self.xform[i][2])
    }
    pub fn axes(&self) -> ([f64; 3], [f64; 3]) {
        ([0, 1, 2].map(|i| self.xform[i][0]), [0, 1, 2].map(|i| self.xform[i][1]))
    }
}

/// Point on an arc/circle at parameter t (rad from its x-dir).
pub fn arc_point(c: &Curve, t: f64) -> P2 {
    let (ux, uy) = c.xdir;
    let (vx, vy) = (-uy * c.nz, ux * c.nz);
    (
        c.c.0 + c.radius * (t.cos() * ux + t.sin() * vx),
        c.c.1 + c.radius * (t.cos() * uy + t.sin() * vy),
    )
}

// --- byte helpers (None past the end, as Python's struct would raise) ---------

pub fn u32at(b: &[u8], i: usize) -> Option<u32> {
    Some(u32::from_le_bytes(b.get(i..i + 4)?.try_into().ok()?))
}
pub fn u64at(b: &[u8], i: usize) -> Option<u64> {
    Some(u64::from_le_bytes(b.get(i..i + 8)?.try_into().ok()?))
}
pub fn dat(b: &[u8], i: usize) -> Option<f64> {
    Some(f64::from_le_bytes(b.get(i..i + 8)?.try_into().ok()?))
}
/// `bytes.find(needle, start)`
pub fn bfind(b: &[u8], needle: &[u8], start: usize) -> Option<usize> {
    crate::neutron::find(b, needle, start)
}
/// `bytes.find(needle, start, end)`: the needle wholly inside [start, end)
pub fn bfind_in(b: &[u8], needle: &[u8], start: usize, end: usize) -> Option<usize> {
    let end = end.min(b.len());
    if start >= end {
        return None;
    }
    crate::neutron::find(&b[..end], needle, start)
}
pub fn contains(b: &[u8], needle: &[u8]) -> bool {
    bfind(b, needle, 0).is_some()
}

// --- the record index ------------------------------------------------------------

/// The class codes this converter names, by class GUID, as files saved by
/// the Fusion version it was first written against number them. Each file's
/// own codes are read as these (see `neutron::class_guids`).
const CANONICAL_CLASSES: [(&str, &str); 17] = [
    ("42054630-20A0-40E1-B969-CFE9E742F5C9", "397"), // component
    ("CE2913AA-CFE0-4F04-9102-24424ED3BCFA", "309"), // occurrence
    ("3B6814F4-D87B-46BD-AD9D-0BE07880F7BB", "403"), // placed occurrence path
    ("CD57BC48-50EC-47DC-975A-FB6DEA72F4DA", "405"),
    ("74CA4562-59F8-4C97-8AD1-F8297C21F9AA", "345"),
    ("904F885E-D859-4755-A7EF-6EBED8732FAD", "435"),
    ("C3423E04-7E85-4B44-8E31-A5FA9C100052", "450"),
    ("7ACC2A03-0261-4879-A14A-A93D661A5BDC", "452"),
    ("2CA5A1CD-C99B-4C9B-91AF-57989148E841", "307"),
    ("5662F619-2281-4AD9-93DC-1FCFDA1062E7", "268"),
    ("0D383DB2-A6E5-48C7-82D5-ED3DD0C275C5", "393"),
    ("9716F783-676D-42E0-93F9-EBF273E7C035", "366"),
    ("ABA79BE7-D8D2-4C17-B59B-C2035E111F77", "279"),
    ("7B6C3C2D-4096-4E6D-B225-699E8C2D9355", "306"),
    ("E2CEFD18-D755-4E09-8E7F-953A2F6D43F8", "314"),
    ("5A1BF548-241F-46FD-9FB5-E4B05126EB9D", "425"),
    ("7A6A3D31-BE74-4E19-9115-20642944C2E4", "308"),
];

type CodeMap = std::collections::HashMap<String, String>;

static CLASS_MAPS: Lazy<std::sync::Mutex<std::collections::HashMap<(usize, u64), std::sync::Arc<CodeMap>>>> =
    Lazy::new(Default::default);

/// A stream's key in the registry, whichever copy of it is read: its length
/// and a hash of its first and last 64 KiB.
fn stream_key(bulk: &[u8]) -> (usize, u64) {
    let n = bulk.len();
    let k = n.min(1 << 16);
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in bulk[..k].iter().chain(bulk[n - k..].iter()) {
        h = (h ^ b as u64).wrapping_mul(0x100000001b3);
    }
    (n, h)
}

/// Read a segment's record class codes as the canonical ones: a known class
/// takes its canonical code, any other code is set apart (`~` + code) so it
/// cannot pass for one.
pub fn register_classes(bulk: &[u8], meta: &[u8]) {
    let canon: std::collections::HashMap<&str, &str> = CANONICAL_CLASSES.iter().copied().collect();
    let map: CodeMap = crate::neutron::class_guids(meta)
        .into_iter()
        .map(|(code, g)| {
            let c = canon.get(g.to_ascii_uppercase().as_str()).map(|c| c.to_string()).unwrap_or_else(|| format!("~{code}"));
            (code, c)
        })
        .collect();
    if map.is_empty() {
        return;
    }
    CLASS_MAPS.lock().unwrap().insert(stream_key(bulk), std::sync::Arc::new(map));
}

fn class_map(bulk: &[u8]) -> Option<std::sync::Arc<CodeMap>> {
    CLASS_MAPS.lock().unwrap().get(&stream_key(bulk)).cloned()
}

/// Every record of the stream by entity id: (class code, start, end).
pub struct Records<'a> {
    pub b: &'a [u8],
    pub by_id: IndexMap<u64, Vec<(String, usize, usize)>>,
}

impl<'a> Records<'a> {
    pub fn new(bulk: &'a [u8]) -> Records<'a> {
        // \x03\x00\x00\x00 then three ASCII digits, non-overlapping
        let mut offs = Vec::new();
        let mut i = 0;
        let n = bulk.len();
        while i + 7 <= n {
            match crate::neutron::find(bulk, b"\x03\x00\x00\x00", i) {
                None => break,
                Some(k) => {
                    if k + 7 <= n && bulk[k + 4..k + 7].iter().all(|c| c.is_ascii_digit()) {
                        offs.push(k);
                        i = k + 7;
                    } else {
                        i = k + 1;
                    }
                }
            }
        }
        let mut by_id: IndexMap<u64, Vec<(String, usize, usize)>> = IndexMap::new();
        let map = class_map(bulk);
        for (k, &v) in offs.iter().enumerate() {
            let e = offs.get(k + 1).copied().unwrap_or(n);
            let Some(eid) = u32at(bulk, v + 7) else { continue };
            let mut cls = String::from_utf8_lossy(&bulk[v + 4..v + 7]).into_owned();
            if let Some(c) = map.as_ref().and_then(|m| m.get(&cls)) {
                cls = c.clone();
            }
            by_id.entry(eid as u64).or_default().push((cls, v, e));
        }
        Records { b: bulk, by_id }
    }

    pub fn first(&self, eid: u64) -> Option<&(String, usize, usize)> {
        self.by_id.get(&eid).and_then(|r| r.first())
    }

    pub fn class(&self, eid: u64) -> Option<&str> {
        self.first(eid).map(|r| r.0.as_str())
    }

    pub fn body(&self, eid: u64, k: usize) -> Option<&'a [u8]> {
        let (_, v, e) = self.by_id.get(&eid)?.get(k)?;
        Some(&self.b[*v..*e])
    }

    pub fn all(&self, eid: u64) -> &[(String, usize, usize)] {
        self.by_id.get(&eid).map(|v| v.as_slice()).unwrap_or(&[])
    }

    /// The ids a record refers to: every `01 u64` that names a record.
    pub fn refs(&self, eid: u64) -> Vec<u64> {
        let body = self.body(eid, 0).unwrap_or(&[]);
        let mut out = Vec::new();
        if body.len() < 10 {
            return out;
        }
        for q in 11..body.len() - 9 {
            if body[q] == 1 {
                let r = u64at(body, q + 1).unwrap();
                if self.first(r).is_some() {
                    out.push(r);
                }
            }
        }
        out
    }
}

/// `[u32 n] n x (01 u64 ...stride)` -> (ids, slots, end).
pub fn reflist(b: &[u8], p: usize, stride: usize) -> Option<(Vec<u64>, Vec<Option<u32>>, usize)> {
    let n = u32at(b, p)? as usize;
    if !(1..5000).contains(&n) {
        return None;
    }
    let mut q = p + 4;
    let mut ids = Vec::new();
    let mut extra = Vec::new();
    for _ in 0..n {
        if q + stride > b.len() || b[q] != 1 {
            return None;
        }
        ids.push(u64at(b, q + 1)?);
        extra.push(if stride >= 15 { u32at(b, q + 11) } else { None });
        q += stride;
    }
    Some((ids, extra, q))
}

/// The u64 value of an attribute and the offset after it. A
/// missing genesis tag reads at offset 22.
pub fn attr_u64(r: &[u8], name: &[u8]) -> (Option<u64>, i64) {
    let Some(i) = bfind(r, name, 0) else { return (None, -1) };
    let j = bfind(r, GEN, i).map(|g| g as i64).unwrap_or(-1) + GEN.len() as i64;
    (u64at(r, j as usize), j + 8)
}

/// (record, payload offset) of an entity's geometry: usually the record
/// carrying the attribute tag; in newer files that record can be a bare
/// header, and the payload is the entity's next record, which has no
/// attributes and starts its payload at byte 19.
pub fn data_record<'a>(rs: &Records<'a>, eid: u64, tag: &[u8], need: usize) -> Option<(&'a [u8], usize)> {
    for (_, v, e) in rs.all(eid) {
        let r = &rs.b[*v..*e];
        if contains(r, tag) {
            let (_, off) = attr_u64(r, tag);
            if off > 0 && r.len() >= off as usize + need {
                return Some((r, off as usize));
            }
        } else if !contains(r, GEN) && r.len() >= 19 + need {
            return Some((r, 19));
        }
    }
    None
}

pub fn parse_point(eid: u64, r: &[u8], j: Option<usize>) -> Option<Point> {
    let j = match j {
        Some(j) => j,
        None => {
            let (v, j) = attr_u64(r, b"pt_tag");
            v?;
            j as usize
        }
    };
    let x = dat(r, j + 19)? * 10.0;
    let y = dat(r, j + 27)? * 10.0;
    // flags: [j+14] origin, [j+16] fixed, [j+17] projected reference
    Some(Point {
        id: eid,
        xy: (x, y),
        origin: r.get(j + 14..j + 17)? == b"\x01\x01\x01",
        projected: *r.get(j + 17)? == 1,
    })
}

/// line | circle | ellipse | None from the payload's leading doubles.
pub fn curve_kind(r: &[u8], t: usize) -> Option<&'static str> {
    if r.len() < t + 96 {
        return None;
    }
    let ds: Vec<f64> = (0..12).map(|k| dat(r, t + 8 * k).unwrap()).collect();
    if !ds[..11].iter().all(|v| v.is_finite()) {
        return None;
    }
    let (a, b) = (&ds[3..6], &ds[6..9]);
    let na = crate::pyfmt::hypot(a);
    let nb = crate::pyfmt::hypot(b);
    let ab = crate::pyfmt::sum([a[0] * b[0], a[1] * b[1], a[2] * b[2]]);
    if (nb - 1.0).abs() < 1e-9 && na > 1e-12 && (ab.abs() - na).abs() < 1e-9 * na.max(1.0) {
        return Some("line");
    }
    if (na - 1.0).abs() < 1e-9 && (a[2].abs() - 1.0).abs() < 1e-9 && (nb - 1.0).abs() < 1e-9 && ds[9] > 0.0 {
        return Some("circle");
    }
    if (na - 1.0).abs() < 1e-9
        && (nb - 1.0).abs() < 1e-9
        && a[2].abs() < 1e-9
        && b[2].abs() < 1e-9
        && ab.abs() < 1e-9
        && ds[9] > 0.0
        && ds[10] > 0.0
    {
        return Some("ellipse");
    }
    None
}

pub fn parse_curve(eid: u64, r: &[u8], kind: &str, t: usize) -> Option<Curve> {
    let ds: Vec<f64> = (0..12).map(|k| dat(r, t + 8 * k)).collect::<Option<_>>()?;
    if kind == "ellipse" {
        return ellipse(eid, r, t, &ds);
    }
    let mut refs = Vec::new();
    let mut q = t + 96;
    while q + 9 < r.len() && refs.len() < 3 {
        if r[q] == 1 {
            refs.push(u64at(r, q + 1)?);
            q += 9;
        } else {
            q += 1;
            if q > t + 140 {
                break;
            }
        }
    }
    // flags after the point refs: [+25] 01, [+26] projected, then the u32
    // construction flag just before the anchor 01 00 00 00 00 01
    let mut f = t + 96 + if kind == "line" { 11 } else { 22 };
    while f < r.len() && r[f] != 1 {
        f += 1;
    }
    f += 9;
    while f < r.len() && r[f] == 0 {
        f += 1;
    }
    let projected = f + 1 < r.len() && r[f + 1] == 1;
    if kind == "line" {
        let k = bfind_in(r, ANCHOR, f + 1, f + 20);
        let flag = match k {
            Some(k) if k > 0 => u32at(r, k - 4)?,
            _ => 0,
        };
        let (sx, sy, dx, dy) = (ds[0], ds[1], ds[3], ds[4]);
        let mut c = Curve::new(eid, "line", flag == 1, projected);
        c.p0 = (sx * 10.0, sy * 10.0);
        c.p1 = ((sx + dx) * 10.0, (sy + dy) * 10.0);
        c.refs = refs;
        return Some(c);
    }
    let sw = ds[11];
    let full = (sw - 2.0 * PI).abs() < 1e-9;
    let mut c = Curve::new(eid, if full { "circle" } else { "arc" }, false, projected);
    c.center = refs.first().copied();
    c.radius = ds[9] * 10.0;
    c.c = (ds[0] * 10.0, ds[1] * 10.0);
    c.xdir = (ds[6], ds[7]);
    c.a0 = ds[10];
    c.sweep = sw;
    c.nz = ds[5];
    if !full && refs.len() >= 3 {
        c.start = Some(refs[2]);
        c.end = Some(refs[1]);
    }
    c.refs = refs;
    Some(c)
}

/// centre(3), major dir(3), minor dir(3), major r, minor r, start, end (cm,
/// rad from the major axis); then refs centre, end, start like an arc (only
/// a centre on a full ellipse).
fn ellipse(eid: u64, r: &[u8], t: usize, ds: &[f64]) -> Option<Curve> {
    let st = dat(r, t + 88)?;
    let en = dat(r, t + 96)?;
    let mut refs = Vec::new();
    let mut q = t + 104;
    while q + 9 < r.len() && refs.len() < 3 {
        if r[q] == 1 {
            refs.push(u64at(r, q + 1)?);
            q += 9;
        } else {
            q += 1;
            if q > t + 140 {
                break;
            }
        }
    }
    let sw = en - st;
    let full = (sw - 2.0 * PI).abs() < 1e-9 || sw.abs() < 1e-12;
    let flag = match bfind(r, ANCHOR, q) {
        Some(k) if k > 0 => u32at(r, k - 4)?,
        _ => 0,
    };
    let mut c = Curve::new(eid, "ellipse", flag == 1, false);
    c.center = refs.first().copied();
    c.radius = ds[9] * 10.0;
    c.c = (ds[0] * 10.0, ds[1] * 10.0);
    c.xdir = (ds[3], ds[4]);
    c.a0 = st;
    c.sweep = if full { 2.0 * PI } else { sw };
    c.nz = 1.0;
    c.minor = ds[10] * 10.0;
    c.minor_dir = (ds[6], ds[7]);
    if !full && refs.len() >= 3 {
        c.start = Some(refs[2]);
        c.end = Some(refs[1]);
    }
    c.refs = refs;
    Some(c)
}

fn printable(s: &str) -> bool {
    s.chars().all(|c| !c.is_control() && (c == ' ' || !c.is_whitespace()) && (c as u32) < 0x3000)
}

/// A sketch text: ... `[u32 n][UTF-16 font] 00 [f64 height cm] 01 [u64]` ...
/// `[u32 n][UTF-16 text]` ... `[u32 400 weight]` 5 bytes, then a 4x4
/// placement (row-major, cm) whose x and y columns are the text's axes and
/// whose translation is the frame corner.
pub fn parse_text(eid: u64, r: &[u8]) -> Option<Text> {
    let k = bfind(r, b"\x90\x01\x00\x00", 0)?;
    let m: Vec<f64> = (0..16).map(|j| dat(r, k + 9 + 8 * j)).collect::<Option<_>>()?;
    if (m[15] - 1.0).abs() > 1e-9 {
        return None;
    }
    let mut font: Option<String> = None;
    let mut height = 0.0;
    let mut text: Option<String> = None;
    let mut q = bfind(r, b"txt_tag_base", 0)?;
    while q < k {
        let n = u32at(r, q)? as usize;
        if n > 0 && n < 64 && q + 4 + 2 * n <= k {
            let units: Vec<u16> = r[q + 4..q + 4 + 2 * n].chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).collect();
            if let Ok(st) = String::from_utf16(&units) {
                // a text may break lines; a font name does not
                let ok = if font.is_none() { printable(&st) } else { printable(&st.replace(['\n', '\r'], " ")) };
                if !st.is_empty() && ok {
                    if font.is_none() {
                        font = Some(st);
                        height = dat(r, q + 4 + 2 * n + 1)? * 10.0;
                        q += 4 + 2 * n + 9;
                        continue;
                    }
                    text = Some(st);
                    break;
                }
            }
        }
        q += 1;
    }
    let font = font.filter(|f| !f.is_empty())?;
    let text = text?;
    Some(Text {
        id: eid,
        text,
        font,
        height,
        origin: (m[3] * 10.0, m[7] * 10.0),
        xdir: (m[0], m[4]),
        ydir: (m[1], m[5]),
        frame: vec![],
        centre: None,
        box_wh: None,
    })
}

/// A text's box drawn as construction lines and not linked to it: the
/// lines from its origin along its baseline and up directions, closed by two
/// more. (width, height)
fn text_box(t: &Text, curves: &IndexMap<u64, Curve>) -> Option<(f64, f64)> {
    let lines: Vec<&Curve> = curves.values().filter(|c| c.kind == "line" && c.construction).collect();
    let along = |d: P2| -> Option<f64> {
        lines.iter().find_map(|c| {
            for (a, b) in [(c.p0, c.p1), (c.p1, c.p0)] {
                if dist(a, t.origin) < 1e-4 {
                    let v = (b.0 - a.0, b.1 - a.1);
                    let l = (v.0 * v.0 + v.1 * v.1).sqrt();
                    if l > 1e-6 && ((v.0 * d.0 + v.1 * d.1) / l - 1.0).abs() < 1e-6 {
                        return Some(l);
                    }
                }
            }
            None
        })
    };
    let (w, h) = (along(t.xdir)?, along(t.ydir)?);
    // the far corner closes it
    let far = (t.origin.0 + w * t.xdir.0 + h * t.ydir.0, t.origin.1 + w * t.xdir.1 + h * t.ydir.1);
    let ends_at_far = lines.iter().filter(|c| dist(c.p0, far) < 1e-4 || dist(c.p1, far) < 1e-4).count();
    (ends_at_far == 2).then_some((w, h))
}

/// 1e-9, after the degree
const SPLINE_TOL: [u8; 8] = [0x95, 0xd6, 0x26, 0xe8, 0x0b, 0x2e, 0x11, 0x3e];

/// A B-spline data record: `[u32 degree][f64 1e-9]`, then three arrays, each
/// `[u32 n][u32 n][u32 8]` + data: knots, weights (n = 0 when not
/// rational), control points (x, y, z, cm). The point refs (start, end) lead
/// the payload.
pub fn parse_spline(eid: u64, r: &[u8]) -> Option<Curve> {
    let i = bfind(r, &SPLINE_TOL, 0)?;
    if i < 4 {
        return None;
    }
    let deg = u32at(r, i - 4)? as usize;
    let mut q = i + 8;
    let mut arr = |width: usize| -> Option<Vec<Vec<f64>>> {
        let n = u32at(r, q)? as usize;
        let n2 = u32at(r, q + 4)? as usize;
        u32at(r, q + 8)?;
        if n != n2 || n > 10000 {
            return None;
        }
        q += 12;
        let mut out = Vec::new();
        for k in 0..n {
            out.push((0..width).map(|w| dat(r, q + 8 * width * k + 8 * w)).collect::<Option<Vec<f64>>>()?);
        }
        q += 8 * width * n;
        Some(out)
    };
    let knots: Vec<f64> = arr(1)?.into_iter().map(|k| k[0]).collect();
    let weights: Vec<f64> = arr(1)?.into_iter().map(|w| w[0]).collect();
    let poles = arr(3)?;
    if !(1..=9).contains(&deg) || poles.len() + deg + 1 != knots.len() || poles.len() < 2 {
        return None;
    }
    let weights = if weights.is_empty() || weights.len() != poles.len() || weights.iter().all(|w| (w - 1.0).abs() < 1e-12) {
        None
    } else {
        Some(weights)
    };
    let pts: Vec<P2> = poles.iter().map(|p| (p[0] * 10.0, p[1] * 10.0)).collect();
    let flag = match bfind(r, ANCHOR, q) {
        Some(k) if k > 0 => u32at(r, k - 4)?,
        _ => 0,
    };
    let mut refs = Vec::new();
    let mut p = 19;
    while p < 80 && refs.len() < 4 {
        if *r.get(p)? == 1 && *r.get(p + 9)? == 0 {
            refs.push(u64at(r, p + 1)?);
            p += 9;
        } else {
            p += 1;
        }
    }
    let mut c = Curve::new(eid, "spline", flag == 1, false);
    c.degree = deg;
    c.knots = knots;
    c.p0 = pts[0];
    c.p1 = *pts.last().unwrap();
    c.poles = pts;
    c.weights = weights;
    c.refs = refs;
    Some(c)
}

pub fn parse_constraint(eid: u64, r: &[u8]) -> Option<Constraint> {
    if r.len() < 25 || r[19] != 1 {
        return None;
    }
    let (ids, _, q) = reflist(r, 20, 15)?;
    let mask = match bfind(r, GEN, q) {
        Some(g) => {
            let t = g + GEN.len();
            if *r.get(t + 8)? != 1 {
                return None;
            }
            u32at(r, t + 19)?
        }
        None => {
            // newer files leave out the EntityGenesis attribute: the list is
            // followed by 00, the owning sketch ref, two bytes, then the mask
            if q + 16 > r.len() || r[q + 1] != 1 {
                return None;
            }
            u32at(r, q + 12)?
        }
    };
    Some(Constraint { id: eid, kind: constraint_kind(mask), mask, refs: ids })
}

static DIM_TEXT: Lazy<regex::bytes::Regex> =
    Lazy::new(|| regex::bytes::Regex::new(r"(?-u)[\x01-\x40]\x00\x00\x00(?:[\x20-\x7e]\x00){1,64}").unwrap());

pub fn parse_dimension(eid: u64, r: &[u8], kind: &str) -> Option<Dimension> {
    if !(r.len() > 25 && r[19] == 1) {
        return None;
    }
    let (ids, slots, q) = reflist(r, 20, 15)?;
    // the value text: the first length-prefixed UTF-16 string after the
    // operands that holds a digit
    let mut text = None;
    let mut text_at = None;
    let tail = &r[q..];
    for m in DIM_TEXT.find_iter(tail) {
        let n = u32at(r, q + m.start())? as usize;
        let lo = q + m.start() + 4;
        let s = &r[lo..(lo + 2 * n).min(r.len())];
        if s.len() % 2 != 0 {
            continue;
        }
        let units: Vec<u16> = s.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).collect();
        let Ok(t) = String::from_utf16(&units) else { continue };
        if t.chars().any(|c| c.is_numeric()) {
            let e = lo + 2 * n;
            if e + 16 <= r.len() {
                text_at = Some((dat(r, e)? * 10.0, dat(r, e + 8)? * 10.0));
            }
            text = Some(t);
            break;
        }
    }
    // its parameter: the CommonData ref right after the 0x40 marker near the end
    let param = match crate::neutron::rfind(r, b"\x00\x40\x00\x00\x00\x00\x00\x00\x01") {
        Some(k) if k > 0 => u64at(r, k + 9),
        _ => None,
    };
    let orient = if !slots.is_empty() && !ids.is_empty() && ids[0] == 0 { slots[0].unwrap_or(0) } else { 0 };
    Some(Dimension {
        id: eid,
        kind: kind.into(),
        refs: ids.into_iter().filter(|&i| i != 0).collect(),
        text: text.unwrap_or_default(),
        param,
        orient,
        text_at,
        driven: false,
        param_rec: None,
    })
}

fn key(param: u64) -> Vec<u8> {
    let mut k = vec![1u8];
    k.extend(param.to_le_bytes());
    k
}

/// The class-308 record of a dimension's parameter (the entity the parameter
/// table names dN): the one beside the dimension's CommonData reference that
/// refers to it; else the first 308 record just after the dimension's own.
pub fn param_record(rs: &Records, param: Option<u64>, eid: u64) -> Option<u64> {
    if let Some(p) = param.filter(|&p| p != 0) {
        let k = key(p);
        for x in [p as i64 + 1, p as i64 - 1, p as i64 + 2, p as i64 - 2] {
            if x < 0 {
                continue;
            }
            let x = x as u64;
            if rs.class(x) == Some("308") {
                if let Some(r) = rs.body(x, 0) {
                    if contains(r, &k) {
                        return Some(x);
                    }
                }
            }
        }
    }
    (eid + 1..eid + 4).find(|&x| rs.class(x) == Some("308"))
}

/// A dimension parameter's class-308 record (its name, expression and
/// 'dN'): the u32 six bytes after the expression string is 1 for a driven
/// (reference) dimension.
pub fn param_driven(rs: &Records, param: Option<u64>) -> bool {
    let Some(p) = param.filter(|&p| p != 0) else { return false };
    let k = key(p);
    for x in [p as i64 - 1, p as i64 + 1, p as i64 - 2, p as i64 + 2] {
        if x < 0 {
            continue;
        }
        let x = x as u64;
        if rs.class(x) != Some("308") {
            continue;
        }
        let Some(r) = rs.body(x, 0) else { continue };
        let Some(at) = bfind(r, &k, 0) else { continue };
        let mut q = at + 9 + 2;
        let Some(n) = u32at(r, q) else { return false };
        q += 4 + 2 * n as usize + 6;
        return q + 4 <= r.len() && u32at(r, q) == Some(1);
    }
    false
}

pub fn load_sketches(bulk: &[u8], sketch_ids: &[u64]) -> IndexMap<u64, Sketch> {
    let rs = Records::new(bulk);
    load_sketches_with(&rs, sketch_ids)
}

pub fn load_sketches_with(rs: &Records, sketch_ids: &[u64]) -> IndexMap<u64, Sketch> {
    let mut out = IndexMap::new();
    for &sid in sketch_ids {
        if rs.all(sid).len() < 2 {
            continue;
        }
        let mut sk = Sketch::new(sid);
        let b0 = rs.body(sid, 0).unwrap();
        let mut lists: Vec<Vec<u64>> = Vec::new();
        let mut p = 20;
        while p + 4 < b0.len() && lists.len() < 2 {
            match reflist(b0, p, 11) {
                Some((ids, _, e)) if !ids.is_empty() && ids.iter().all(|&i| rs.first(i).is_some()) => {
                    lists.push(ids);
                    p = e;
                }
                _ => p += 1,
            }
        }
        let cons_ids = lists.first().cloned().unwrap_or_default();
        let dim_ids = lists.get(1).cloned().unwrap_or_default();
        let b1 = rs.body(sid, 1).unwrap();
        let mut members: Vec<u64> = Vec::new();
        let mut p = 20;
        while p + 4 < b1.len() {
            match reflist(b1, p, 11) {
                Some((ids, _, e)) if ids.len() > members.len() && ids.iter().all(|&i| rs.first(i).is_some()) => {
                    members = ids;
                    p = e;
                }
                _ => p += 1,
            }
        }
        sk.members = members.clone();
        // the sketch plane: the first ref of the member record, a 4x4 (cm)
        let tid = (11..60).find_map(|q| {
            if b1.get(q) == Some(&1) {
                let v = u64at(b1, q + 1)?;
                rs.first(v).map(|_| v)
            } else {
                None
            }
        });
        if let Some(tb) = tid.and_then(|t| rs.body(t, 0)) {
            if tb.len() >= 22 + 128 {
                let m: Vec<f64> = (0..16).map(|k| dat(tb, 22 + 8 * k).unwrap()).collect();
                if (m[15] - 1.0).abs() < 1e-9 && m[12] == 0.0 && m[13] == 0.0 && m[14] == 0.0 {
                    sk.xform = [0, 1, 2].map(|i| [m[4 * i], m[4 * i + 1], m[4 * i + 2], m[4 * i + 3] * 10.0]);
                }
            }
        }
        // each member's data record and kind, by structure
        for &i in &members {
            let whole: Vec<u8> = rs.all(i).iter().flat_map(|(_, v, e)| rs.b[*v..*e].iter().copied()).collect();
            if contains(&whole, b"pt_tag") {
                if let Some((r, j)) = data_record(rs, i, b"pt_tag", 35) {
                    if let Some(pt) = parse_point(i, r, Some(j)) {
                        sk.points.insert(i, pt);
                    }
                }
                continue;
            }
            if contains(&whole, b"textex_tag") {
                if let Some(tx) = parse_text(i, &whole) {
                    sk.texts.push(tx);
                }
                continue;
            }
            if !contains(&whole, b"crv_secondary_id") {
                continue;
            }
            let pid = attr_u64(&whole, b"crv_primary_id").0;
            match data_record(rs, i, b"crv_secondary_id", 96) {
                None => {
                    let sp = rs.all(i).iter().skip(1).find_map(|(_, v, e)| parse_spline(i, &rs.b[*v..*e]));
                    match sp {
                        Some(mut sp) => {
                            sp.pid = pid;
                            sk.curves.insert(i, sp);
                        }
                        None => sk.unknown.push(i),
                    }
                }
                Some((r, t)) => match curve_kind(r, t) {
                    None => match parse_spline(i, r) {
                        Some(mut sp) => {
                            sp.pid = pid;
                            sk.curves.insert(i, sp);
                        }
                        None => sk.unknown.push(i),
                    },
                    Some(k) => {
                        if let Some(mut cv) = parse_curve(i, r, k, t) {
                            cv.pid = pid;
                            sk.curves.insert(i, cv);
                        }
                    }
                },
            }
        }
        // resolve line and spline endpoints by position
        let points = sk.points.clone();
        for cv in sk.curves.values_mut() {
            if cv.kind != "spline" && cv.kind != "line" {
                continue;
            }
            let refs: Vec<u64> = cv.refs.iter().copied().filter(|x| points.contains_key(x)).collect();
            for x in refs {
                let q = points[&x].xy;
                if dist(q, cv.p0) < 1e-6 && cv.start.is_none() {
                    cv.start = Some(x);
                } else if dist(q, cv.p1) < 1e-6 && cv.end.is_none() {
                    cv.end = Some(x);
                }
            }
        }
        let texts: HashSet<u64> = sk.texts.iter().map(|t| t.id).collect();
        for &i in &cons_ids {
            let Some(c) = rs.body(i, 0).and_then(|r| parse_constraint(i, r)) else { continue };
            if c.refs.iter().any(|r| texts.contains(r)) {
                // a text's link to its box: [text, 4 frame lines, centre]
                let frame: Vec<u64> = c.refs.iter().copied().filter(|x| sk.curves.contains_key(x)).collect();
                let centre = c.refs.iter().copied().find(|x| sk.points.contains_key(x));
                let t = sk.texts.iter_mut().find(|t| c.refs.contains(&t.id)).unwrap();
                t.frame = frame;
                t.centre = centre;
            } else {
                sk.constraints.push(c);
            }
        }
        for t in sk.texts.iter_mut().filter(|t| t.frame.is_empty() && t.centre.is_none()) {
            t.box_wh = text_box(t, &sk.curves);
        }
        for &i in &dim_ids {
            let Some(r) = rs.body(i, 0) else { continue };
            let ops: Vec<u64> = reflist(r, 20, 15).map(|x| x.0).unwrap_or_default().into_iter().filter(|&x| x != 0).collect();
            let curves: Vec<&Curve> = ops.iter().filter_map(|x| sk.curves.get(x)).collect();
            let kind = if ops.len() == 1 && !curves.is_empty() && curves[0].kind != "line" {
                "diameter"
            } else if ops.len() == 2 && ops.iter().all(|x| sk.curves.get(x).map(|c| c.kind == "line").unwrap_or(false)) {
                "angular"
            } else {
                "linear"
            };
            if let Some(mut d) = parse_dimension(i, r, kind) {
                d.driven = param_driven(rs, d.param);
                d.param_rec = param_record(rs, d.param, i);
                sk.dimensions.push(d);
            }
        }
        out.insert(sid, sk);
    }
    out
}

/// `math.dist`
pub fn dist(a: P2, b: P2) -> f64 {
    crate::pyfmt::dist(&[a.0, a.1], &[b.0, b.1])
}
