//! Feature inputs decoded from the feature's own records (no B-rep cache).
//!
//! Every timeline feature has a primary record holding its type marker;
//! before the marker it lists its inputs. An extrude's payload starts with a
//! fixed header (operation, sides, extent, start, direction), and its inputs
//! reach the profile pick, the target bodies and the parameters.

use std::cell::OnceCell;
use std::collections::{HashMap, HashSet};

use indexmap::IndexMap;

use crate::profiles::{parse_profiles, Profile};
use crate::sketchdb::{u32at, u64at, Records};

#[derive(Debug, Clone)]
pub struct ExtrudeSpec {
    /// join | cut | intersect | new
    pub operation: String,
    pub symmetric: bool,
    /// distance | through_all | to_object
    pub extent: String,
    /// profile | offset | entity
    pub start: String,
    /// world unit vector
    pub direction: [f64; 3],
    pub from_ref: Option<u64>,
    pub profiles: Vec<Profile>,
    /// sketch id from the pick
    pub sketch: Option<u64>,
    /// body entity ids (to-object)
    pub targets: Vec<u64>,
}

/// Record lookups shared by the decoders.
pub struct Index<'a> {
    pub b: &'a [u8],
    pub r: Records<'a>,
    starts: Vec<(usize, usize, u64)>,
    profiles: OnceCell<IndexMap<u64, (u64, Vec<Profile>)>>,
    classes: OnceCell<IndexMap<u64, HashSet<String>>>,
}

impl<'a> Index<'a> {
    pub fn new(bulk: &'a [u8]) -> Index<'a> {
        let r = Records::new(bulk);
        let mut starts: Vec<(usize, usize, u64)> =
            r.by_id.iter().filter_map(|(eid, rs)| rs.first().map(|(_, v, e)| (*v, *e, *eid))).collect();
        starts.sort();
        Index { b: bulk, r, starts, profiles: OnceCell::new(), classes: OnceCell::new() }
    }

    /// Entity id of the primary record containing byte offset `off`.
    pub fn record_at(&self, off: usize) -> Option<u64> {
        let k = self.starts.partition_point(|s| s.0 <= off);
        if k == 0 {
            return None;
        }
        let (v, e, eid) = self.starts[k - 1];
        (v <= off && off < e).then_some(eid)
    }

    /// The ids record `rec` of `eid` refers to (each once, in order).
    pub fn refs(&self, eid: u64, rec: usize) -> Vec<u64> {
        let Some(r) = self.r.body(eid, rec) else { return vec![] };
        let mut out = Vec::new();
        if r.len() < 10 {
            return out;
        }
        for i in 19..r.len() - 9 {
            if r[i] == 1 {
                let x = u64at(r, i + 1).unwrap();
                if x != eid && self.r.by_id.contains_key(&x) && !out.contains(&x) {
                    out.push(x);
                }
            }
        }
        out
    }

    /// pick id -> parsed profile record (first one).
    pub fn profiles(&self) -> &IndexMap<u64, (u64, Vec<Profile>)> {
        self.profiles.get_or_init(|| {
            let mut out = IndexMap::new();
            for rs in self.r.by_id.values() {
                let (_, v, e) = rs[0];
                if e - v < 40 || &self.b[v + 19..v + 22] != b"\x00\x00\x01" {
                    continue;
                }
                if let Some(pp) = parse_profiles(&self.b[v..e]) {
                    out.entry(pp.0).or_insert(pp);
                }
            }
            out
        })
    }

    /// The printable UTF-16 runs of an entity's first record.
    pub fn strings(&self, eid: u64) -> Vec<String> {
        let r = self.r.body(eid, 0).unwrap_or(&[]);
        let mut out = Vec::new();
        let mut i = 0;
        while i + 1 < r.len() {
            if (0x20..0x7f).contains(&r[i]) && r[i + 1] == 0 {
                let mut j = i;
                let mut s = String::new();
                while j + 1 < r.len() && (0x20..0x7f).contains(&r[j]) && r[j + 1] == 0 {
                    s.push(r[j] as char);
                    j += 2;
                }
                out.push(s);
                i = j;
            } else {
                i += 1;
            }
        }
        out
    }

    /// The class codes of each entity's records.
    pub fn classes(&self) -> &IndexMap<u64, HashSet<String>> {
        self.classes.get_or_init(|| {
            self.r
                .by_id
                .iter()
                .filter(|(_, rs)| !rs.is_empty())
                .map(|(i, rs)| (*i, rs.iter().map(|r| r.0.clone()).collect()))
                .collect()
        })
    }
}

/// (ordinal, result ref, extra refs, state or None) after a type marker.
pub fn feature_header(b: &[u8], p: usize) -> (u32, Option<u64>, Vec<u64>, Option<i32>) {
    let ordinal = u32at(b, p).unwrap_or(0);
    let r = if b.get(p + 19) == Some(&1) { u64at(b, p + 20) } else { None };
    let mut extra = Vec::new();
    let mut st_at = p + 31;
    if b.get(p + 30) == Some(&1) {
        if let Some(x) = u64at(b, p + 31) {
            extra.push(x);
        }
        st_at = p + 41;
    }
    let st = b.get(st_at..st_at + 4).map(|s| i32::from_le_bytes(s.try_into().unwrap())).unwrap_or(-1);
    (ordinal, r, extra, (st >= 0).then_some(st))
}

pub struct ExtrudeHeader {
    pub op: u32,
    pub sides: u32,
    pub extent: u32,
    pub all: u8,
    pub start: u8,
    pub from_ref: Option<u64>,
    pub v: [f64; 3],
}

pub fn extrude_header(r: &[u8]) -> Option<ExtrudeHeader> {
    let mut q = 19;
    if r.get(q..q + 6)? != b"\x00\x01\x00\x00\x00\x00" {
        return None;
    }
    q += 6;
    let mut from_ref = None;
    if *r.get(q)? == 1 {
        from_ref = u64at(r, q + 1);
        q += 9;
    }
    while q < r.len() && r[q] == 0 {
        q += 1;
    }
    if q + 40 >= r.len() || r[q] != 1 {
        return None;
    }
    q += 1;
    let op = u32at(r, q)?;
    let sides = u32at(r, q + 4)?;
    let extent = u32at(r, q + 8)?;
    q += 12;
    let all = r[q];
    q += 1;
    if r[q] != 1 {
        return None;
    }
    q += 1;
    let start = r[q];
    q += 4;
    let d = |k: usize| crate::sketchdb::dat(r, q + 8 * k);
    Some(ExtrudeHeader { op, sides, extent, all, start, from_ref, v: [d(0)?, d(1)?, d(2)?] })
}

pub fn decode_extrude(ix: &Index, rec: u64) -> Option<ExtrudeSpec> {
    let h = extrude_header(ix.r.body(rec, 0)?)?;
    let extent = if h.extent == 2 {
        "distance"
    } else if h.all != 0 {
        "through_all"
    } else {
        "to_object"
    };
    let mut spec = ExtrudeSpec {
        operation: match h.op {
            1 => "join",
            2 => "cut",
            3 => "intersect",
            4 => "new",
            _ => "join",
        }
        .into(),
        symmetric: h.sides == 3,
        extent: extent.into(),
        start: match h.start {
            1 => "offset",
            2 => "entity",
            _ => "profile",
        }
        .into(),
        direction: h.v,
        from_ref: h.from_ref,
        profiles: vec![],
        sketch: None,
        targets: vec![],
    };
    let inputs = ix.refs(rec, 0);
    let profiles = ix.profiles();
    let mut pick = inputs.iter().copied().find(|x| profiles.contains_key(x));
    if pick.is_none() {
        // the pick names its feature; find it that way
        pick = profiles.keys().copied().find(|&p| ix.refs(p, 0).contains(&rec));
    }
    if let Some(p) = pick {
        spec.profiles = profiles[&p].1.clone();
        let nums: Vec<String> = ix.strings(p).into_iter().filter(|s| !s.is_empty() && s.chars().all(|c| c.is_ascii_digit())).collect();
        spec.sketch = nums.last().and_then(|s| s.parse().ok());
    }
    // to-object: an input wrapper whose target record names a body entity
    if extent == "to_object" {
        for w in &inputs {
            for t in ix.refs(*w, 0) {
                if t == rec {
                    continue;
                }
                let strs = ix.strings(t);
                let named = strs.iter().any(|s| s.ends_with('$') && s.len() == 37);
                let digits = strs.iter().any(|s| !s.is_empty() && s.chars().all(|c| c.is_ascii_digit()));
                if named && !profiles.contains_key(&t) && !digits {
                    for x in ix.refs(t, 0) {
                        if x != rec && is_body(ix, x) {
                            spec.targets.push(x);
                        }
                    }
                }
            }
            if !spec.targets.is_empty() {
                break;
            }
        }
    }
    Some(spec)
}

/// A body entity: one GUID string and a back reference to its feature.
fn is_body(ix: &Index, eid: u64) -> bool {
    let s = ix.strings(eid);
    s.len() == 1 && s[0].len() == 36 && s[0].contains('-')
}

/// Reference lists (stride 11, at payload start) of the records that list a
/// design's whole timeline: [(record id, [entity ids])].
pub fn component_lists(ix: &Index) -> Vec<(u64, Vec<u64>)> {
    let mut out = Vec::new();
    for (eid, rs) in &ix.r.by_id {
        for (_, v, e) in rs {
            let (v, e) = (*v, *e);
            if e - v < 19 + 4 + 11 * 8 {
                continue;
            }
            let n = u32at(ix.b, v + 19).unwrap() as usize;
            if !(8..=(e - v) / 11).contains(&n) || ix.b[v + 23] != 1 {
                continue;
            }
            if (0..n).all(|i| ix.b.get(v + 23 + 11 * i) == Some(&1)) {
                let ids = (0..n).map(|i| u64at(ix.b, v + 24 + 11 * i).unwrap_or(0)).collect();
                out.push((*eid, ids));
            }
        }
    }
    out
}

/// The timeline: a record whose payload is `00 00 01 [u64 owner] 00 00 [u32
/// n]` then n x `(01 [u64 item] 00 00)`, the items in timeline order.
/// [(record id, owner, [item ids])].
pub fn timeline_lists(ix: &Index) -> Vec<(u64, u64, Vec<u64>)> {
    let mut out = Vec::new();
    for (eid, rs) in &ix.r.by_id {
        for (_, v, e) in rs {
            let (v, e) = (*v, *e);
            let p = v + 20;
            if e < p + 15 + 11 * 4 || &ix.b[p..p + 2] != b"\x00\x01" || &ix.b[p + 10..p + 12] != b"\x00\x00" {
                continue;
            }
            let n = u32at(ix.b, p + 12).unwrap() as usize;
            let q = p + 16;
            if !(4..=(e - q) / 11).contains(&n) || q + 11 * n > e {
                continue;
            }
            if (0..n).all(|i| ix.b[q + 11 * i] == 1 && &ix.b[q + 11 * i + 9..q + 11 * i + 11] == b"\x00\x00") {
                let owner = u64at(ix.b, p + 2).unwrap();
                out.push((*eid, owner, (0..n).map(|i| u64at(ix.b, q + 1 + 11 * i).unwrap()).collect()));
            }
        }
    }
    out
}

/// A component record's (class 397) name: `[u32 n][UTF-16 name]` at payload
/// offset 593.
pub fn component_name(ix: &Index, comp: u64) -> Option<String> {
    for (c, v, e) in ix.r.all(comp) {
        let (v, e) = (*v, *e);
        if c != "397" || e - v < 620 {
            continue;
        }
        let n = u32at(ix.b, v + 612)? as usize;
        if n > 0 && n < 256 && v + 616 + 2 * n <= e {
            let units: Vec<u16> = ix.b[v + 616..v + 616 + 2 * n].chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])).collect();
            return String::from_utf16(&units).ok();
        }
    }
    None
}

/// The component (class 397 record) whose feature list is `list_rec`:
/// component -> its class-450 record -> the list. (component, is_root); the
/// root's 450 record also owns the timeline.
pub fn owning_component(ix: &Index, list_rec: u64) -> (Option<u64>, bool) {
    let cls = ix.classes();
    let holders: Vec<u64> = cls.iter().filter(|(i, c)| c.contains("450") && ix.refs(**i, 0).contains(&list_rec)).map(|(i, _)| *i).collect();
    for h in holders {
        for (i, c) in cls {
            if c.contains("397") && (0..ix.r.all(*i).len()).any(|k| ix.refs(*i, k).contains(&h)) {
                let roots: HashSet<u64> = timeline_lists(ix).into_iter().map(|t| t.1).collect();
                return (Some(*i), roots.contains(&h));
            }
        }
    }
    (None, false)
}

/// Component lists by owner, for the callers that look several up.
pub fn lists_by_id(ix: &Index) -> HashMap<u64, Vec<u64>> {
    component_lists(ix).into_iter().collect()
}
