//! Fusion face and edge references.
//!
//! A feature input that picks model geometry (an extrude's start face or
//! to-object face, a face extrude's face, chamfer edges) is a class-268 record
//! holding a class-452 *recipe*. A face is named by the generic tags its ASM
//! face carries: (local name, tag of the feature that made it), more than one
//! pair when several features shaped it. A recipe is a list of such tag groups:
//!
//! - `bounded_face_recipe_data`: the face, then the faces bounding it
//! - `edge_recipe_data`: the two faces meeting at the edge, then the faces at
//!   its ends
//!
//! The per-feature cache blob keeps a one-face body for each face a feature
//! references (a snapshot, tagged the same way), so a face recipe resolves to
//! real geometry: the snapshot whose tags equal its first group.

use std::collections::HashSet;
use std::rc::Rc;

use indexmap::IndexMap;

use crate::container::Container;
use crate::features::Index;
use crate::pyfmt;
use crate::sab::{self, Body, Face, Tok};
use crate::sketchdb::{bfind, u32at, u64at};

/// (local name, tag): Python ints, so an unsigned recipe tag and a negative
/// face tag are distinct values
pub type Tag = (String, i128);
/// A tag group as a set: sorted, no repeats.
pub type TagSet = Vec<Tag>;

#[derive(Debug, Clone, PartialEq)]
pub struct Recipe {
    /// "face" | "edge"
    pub kind: String,
    pub groups: Vec<Vec<Tag>>,
    pub rec: u64,
}

pub fn parse_recipe(ix: &Index, eid: u64) -> Option<Recipe> {
    parse_recipe_body(ix.r.body(eid, 0)?, eid)
}

/// A class-452 record's body as a face or edge recipe.
pub fn parse_recipe_body(r: &[u8], eid: u64) -> Option<Recipe> {
    let kind = if bfind(r, b"face_recipe_data", 0).is_some() {
        "face"
    } else if bfind(r, b"edge_recipe_data", 0).is_some() {
        "edge"
    } else {
        return None;
    };
    let mut q = 21;
    let n = u32at(r, q + 8)?;
    q += 12;
    let mut groups = Vec::new();
    for _ in 0..n {
        let k = u32at(r, q)?;
        q += 4;
        if k > 64 {
            return None;
        }
        let mut g = Vec::new();
        for _ in 0..k {
            let ln = u32at(r, q)? as usize;
            let raw = r.get(q + 4..q + 4 + ln)?;
            if !raw.is_ascii() {
                return None;
            }
            let name = String::from_utf8(raw.to_vec()).ok()?;
            // name, u32 0, u32 1
            q += 4 + ln + 8;
            let tag = u64at(r, q)?;
            q += 8;
            g.push((name, tag as i128));
        }
        groups.push(g);
    }
    Some(Recipe { kind: kind.into(), groups, rec: eid })
}

fn key(rc: &Recipe) -> (String, Vec<Vec<Tag>>) {
    (rc.kind.clone(), rc.groups.clone())
}

/// Recipes under a feature input (a 307/268/393 chain), in stored order,
/// duplicates dropped.
pub fn input_recipes(ix: &Index, eid: u64, depth: u32) -> Vec<Recipe> {
    let mut out = Vec::new();
    let mut seen: HashSet<u64> = HashSet::from([eid]);
    let mut keys = HashSet::new();
    fn walk(ix: &Index, i: u64, d: u32, seen: &mut HashSet<u64>, keys: &mut HashSet<(String, Vec<Vec<Tag>>)>, out: &mut Vec<Recipe>) {
        for x in ix.refs(i, 0) {
            if seen.contains(&x) || !ix.r.by_id.contains_key(&x) {
                continue;
            }
            seen.insert(x);
            let c = ix.r.class(x);
            if c == Some("452") {
                if let Some(rc) = parse_recipe(ix, x) {
                    if keys.insert(key(&rc)) {
                        out.push(rc);
                    }
                }
            } else if d > 0 && matches!(c, Some("307" | "268" | "393" | "366")) {
                walk(ix, x, d - 1, seen, keys, out);
            }
        }
    }
    walk(ix, eid, depth, &mut seen, &mut keys, &mut out);
    out
}

/// Every recipe a feature's inputs hold, except under `skip` refs.
pub fn feature_recipes(ix: &Index, rec: u64, skip: &[u64]) -> Vec<Recipe> {
    let mut out = Vec::new();
    let mut keys = HashSet::new();
    for x in ix.refs(rec, 0) {
        if skip.contains(&x) || !matches!(ix.r.class(x), Some("307" | "393")) {
            continue;
        }
        for rc in input_recipes(ix, x, 3) {
            if keys.insert(key(&rc)) {
                out.push(rc);
            }
        }
    }
    out
}

/// `x == v` for a Python number token (an int, enum, bool or float).
fn num_eq(t: &Tok, v: i64) -> bool {
    match t {
        Tok::Int(x) | Tok::Enum(x) | Tok::Ref(x) => *x == v,
        Tok::Bool(b) => *b as i64 == v,
        Tok::F(f) => *f == v as f64,
        _ => false,
    }
}

/// The (name, tag) pairs of a face's generic tag attribute, as a set.
pub fn face_tags(m: &sab::Model, face: &Face) -> TagSet {
    let mut out: Vec<Tag> = Vec::new();
    let first = m.records[face.index].tokens.first();
    for a in m.attribs_of(first) {
        if !a.iter().any(|t| matches!(t, Tok::Str(s) if s == "generic_tag_attrib_def")) {
            continue;
        }
        for (i, t) in a.iter().enumerate() {
            let Tok::Str(s) = t else { continue };
            if s.is_empty() || !s.chars().all(|c| c.is_ascii_digit()) || i + 3 >= a.len() {
                continue;
            }
            if num_eq(&a[i + 1], 0) && num_eq(&a[i + 2], 1) && a[i + 3].is_intlike() {
                if let Some(v) = a[i + 3].as_int() {
                    out.push((s.clone(), v as i128));
                }
            }
        }
    }
    out.sort();
    out.dedup();
    out
}

/// The tag a feature gives its body's faces, from its class-279 body
/// record: the u64 before the closing `00 01 00 00 00` (+ optional ref).
fn tag_279(ix: &Index, eid: u64) -> Option<i128> {
    let r = ix.r.body(eid, 0)?;
    const PAT: &[u8] = b"\x00\x01\x00\x00\x00";
    let mut k = crate::neutron::rfind(r, PAT);
    while let Some(kk) = k {
        if kk < 8 {
            break;
        }
        let t = u64at(r, kk - 8)?;
        if t > 0 && t < 1 << 24 {
            return Some(t as i128);
        }
        k = crate::neutron::rfind(&r[..kk], PAT);
    }
    None
}

/// Tags of the bodies a feature makes (new body / join features).
pub fn feature_tags(ix: &Index, rec: u64) -> HashSet<i128> {
    let mut out = HashSet::new();
    let mut seen: HashSet<u64> = HashSet::from([rec]);
    let mut front = vec![rec];
    for _ in 0..2 {
        let mut nxt = Vec::new();
        for x in &front {
            for y in ix.refs(*x, 0) {
                if seen.contains(&y) || !ix.r.by_id.contains_key(&y) {
                    continue;
                }
                seen.insert(y);
                nxt.push(y);
                if ix.r.class(y) == Some("279") {
                    if let Some(t) = tag_279(ix, y) {
                        out.insert(t);
                    }
                }
            }
        }
        front = nxt;
    }
    out
}

/// Tagged faces of every BRep blob in the archive, by tag set; and the
/// cached tool bodies whose every face one feature tagged, each with the
/// flat profile body stored after it.
pub struct FaceIndex {
    pub by_tags: IndexMap<TagSet, Vec<Rc<Face>>>,
    /// tag -> [(tool body, profile body)]
    pub tools: IndexMap<i128, Vec<(Rc<Body>, Option<Rc<Body>>)>>,
}

impl FaceIndex {
    pub fn new(c: &Container, own: Option<&str>) -> FaceIndex {
        let mut fi = FaceIndex { by_tags: IndexMap::new(), tools: IndexMap::new() };
        let mut seen: HashSet<(usize, Vec<u8>)> = HashSet::new();
        for n in &c.names {
            if !(n.ends_with(".smb") || n.ends_with(".smbh")) {
                continue;
            }
            let base = n.rsplit('/').next().unwrap();
            let Some(data) = c.breps.get(base) else { continue };
            let k = (data.len(), data[..data.len().min(4096)].to_vec());
            if !seen.insert(k) {
                continue;
            }
            let Ok(m) = sab::load(data) else { continue };
            let bodies: Vec<Rc<Body>> = m.bodies().into_iter().map(Rc::new).collect();
            let mine = own == Some(base);
            for (k, b) in bodies.iter().enumerate() {
                let mut nums: HashSet<i128> = HashSet::new();
                let mut untagged = false;
                for fc in &b.faces {
                    let t = face_tags(&m, fc);
                    if t.len() != 1 {
                        untagged = true;
                    }
                    nums.extend(t.iter().map(|x| x.1));
                    if !t.is_empty() {
                        fi.by_tags.entry(t).or_default().push(fc.clone());
                    }
                }
                if mine && !untagged && nums.len() == 1 && b.faces.len() > 2 {
                    let mut prof = None;
                    if let Some(nb) = bodies.get(k + 1) {
                        if !nb.faces.is_empty() && nb.faces.iter().all(|x| face_tags(&m, x).is_empty()) {
                            prof = Some(nb.clone());
                        }
                    }
                    fi.tools.entry(*nums.iter().next().unwrap()).or_default().push((b.clone(), prof));
                }
            }
        }
        fi
    }

    /// The faces a recipe's face group names. A face two features' faces
    /// merged into (coplanar, they became one) carries both tags; where no
    /// stored state holds it merged, a state that holds it with more merged
    /// in, or its pieces, each under its own tag, when they lie in one plane.
    pub fn faces(&self, group: &[Tag]) -> Vec<Rc<Face>> {
        let mut g: TagSet = group.to_vec();
        g.sort();
        g.dedup();
        let hit = self.by_tags.get(&g).cloned().unwrap_or_default();
        if !hit.is_empty() || g.len() < 2 {
            return hit;
        }
        let sup: Vec<Rc<Face>> = self
            .by_tags
            .iter()
            .filter(|(k, _)| k.len() > g.len() && g.iter().all(|t| k.contains(t)))
            .flat_map(|(_, fs)| fs.iter().cloned())
            .collect();
        if !sup.is_empty() {
            return sup;
        }
        let parts: Vec<Vec<Rc<Face>>> = g.iter().map(|t| self.by_tags.get(&vec![t.clone()]).cloned().unwrap_or_default()).collect();
        if parts.iter().any(|p| p.is_empty()) {
            return vec![];
        }
        let mut planes: HashSet<[u64; 4]> = HashSet::new();
        for fs in &parts {
            for fc in fs {
                let Some(s) = fc.surface.as_ref().filter(|s| s.kind == "plane") else { return vec![] };
                let Some(n) = s.normal else { return vec![] };
                let ln = pyfmt::sum(n.iter().map(|c| c * c)).powf(0.5);
                let mut n = n.map(|c| c / ln);
                let mut d = match fc.loops.first().and_then(|l| l.first()) {
                    Some((e, _)) => pyfmt::sum((0..3).map(|i| n[i] * e.start[i])),
                    None => 0.0,
                };
                if n[0] < 0.0 || (n[0] == 0.0 && (n[1] < 0.0 || (n[1] == 0.0 && n[2] < 0.0))) {
                    n = n.map(|c| -c);
                    d = -d;
                }
                // -0.0 and 0.0 are one key, as in a Python set
                let r = |x: f64, k: i32| (pyfmt::round(x, k) + 0.0).to_bits();
                planes.insert([r(n[0], 6), r(n[1], 6), r(n[2], 6), r(d, 4)]);
            }
        }
        if planes.len() == 1 {
            parts.into_iter().flatten().collect()
        } else {
            vec![]
        }
    }
}

/// Tags for the extrudes that name none (cuts make no body record).
/// Fusion hands out tags in creation order, so between two extrudes of
/// known tag lie the others, taking the cached tools' tags in between in
/// order, when the counts agree. `order`: extrude ids in creation order;
/// `known`: id -> tag.
pub fn assign_tags(order: &[u64], known: &IndexMap<u64, i128>, tool_tags: impl IntoIterator<Item = i128>) -> IndexMap<u64, i128> {
    let mut out = known.clone();
    let used: HashSet<i128> = known.values().copied().collect();
    let mut tags: Vec<i128> = tool_tags.into_iter().filter(|t| !used.contains(t)).collect::<HashSet<_>>().into_iter().collect();
    tags.sort();
    let mut gap: Vec<u64> = Vec::new();
    let mut lo: i128 = 0;
    let mut it: Vec<Option<u64>> = order.iter().map(|x| Some(*x)).collect();
    it.push(None);
    for x in it {
        if let Some(x) = x {
            if !known.contains_key(&x) {
                gap.push(x);
                continue;
            }
        }
        let hi = x.map(|x| known[&x]);
        let cand: Vec<i128> = tags.iter().copied().filter(|t| lo < *t && hi.map(|h| *t < h).unwrap_or(true)).collect();
        if !gap.is_empty() && cand.len() == gap.len() {
            for (g, c) in gap.iter().zip(cand) {
                out.insert(*g, c);
            }
        }
        gap.clear();
        if let Some(x) = x {
            lo = known[&x];
        }
    }
    out
}
