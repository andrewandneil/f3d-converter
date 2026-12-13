//! Inserted (XRef) designs and the occurrence tree: components, placements
//! and bodies.
//!
//! - each component (class 397, its name at payload offset 593);
//! - each occurrence (class 309) and the component it places;
//! - each placed occurrence path's world transform (class 403): the
//!   occurrences from the top down (in no set order) and a 4x4 row-major
//!   matrix in cm; only the active configuration's paths name a component;
//! - a component's final bodies: component -> class 405 -> class 345, which
//!   names an ASM blob (BREP.<guid>.smbh) by GUID (UTF-16). The bodies are in
//!   the component's own coordinates; the blob's final bodies are the ones
//!   before its first History record.

use std::collections::{HashMap, HashSet};

use once_cell::sync::Lazy;
use regex::bytes::Regex;

use crate::container::Container;
use crate::features::{self as fx, Index};
use crate::sab;
use crate::sketchdb::dat;
use crate::stepout;

pub type Mat = [f64; 16];
pub const IDENTITY: Mat = [1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0];

static GUID16: Lazy<Regex> = Lazy::new(|| {
    Regex::new(r"(?-u)((?:[0-9a-fA-F]\x00){8}-\x00(?:(?:[0-9a-fA-F]\x00){4}-\x00){3}(?:[0-9a-fA-F]\x00){12})").unwrap()
});

#[derive(Debug, Clone)]
pub struct Placed {
    pub comp: u64,
    pub name: String,
    /// component names, top down
    pub ancestors: Vec<String>,
    /// 4x4 row-major, world, cm
    pub matrix: Mat,
    pub guid: Option<String>,
}

#[derive(Debug, Clone)]
pub struct Occ {
    pub occ: u64,
    pub comp: u64,
    pub name: String,
    /// the parent component (None: the root's)
    pub parent: Option<u64>,
    /// 4x4 row-major in the parent, cm (None: identity)
    pub local: Option<Mat>,
    /// Fusion keeps a placed path (drawn) for it
    pub shown: bool,
    /// its final bodies' blob
    pub guid: Option<String>,
}

fn allrefs(ix: &Index, i: u64) -> Vec<u64> {
    let mut out: Vec<u64> = Vec::new();
    for k in 0..ix.r.all(i).len() {
        for x in ix.refs(i, k) {
            if !out.contains(&x) {
                out.push(x);
            }
        }
    }
    out
}

fn matrix(ix: &Index, i: u64) -> Option<Mat> {
    for (_, v, e) in ix.r.all(i) {
        let (v, e) = (*v, *e);
        if e < 128 {
            continue;
        }
        for q in v + 19..e.saturating_sub(127) {
            let mut m = [0.0; 16];
            let mut ok = true;
            for k in 0..16 {
                match dat(ix.b, q + 8 * k) {
                    Some(x) => m[k] = x,
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            if (m[15] - 1.0).abs() < 1e-12
                && m[12] == 0.0
                && m[13] == 0.0
                && m[14] == 0.0
                && m.iter().all(|x| x.abs() < 1e5)
                && (0..3).all(|r| (crate::pyfmt::sum((0..3).map(|c| m[4 * r + c] * m[4 * r + c])) - 1.0).abs() < 1e-6)
            {
                return Some(m);
            }
        }
    }
    None
}

fn has(ix: &Index, i: u64, cls: &str) -> bool {
    ix.classes().get(&i).map(|c| c.contains(cls)).unwrap_or(false)
}

fn guid(ix: &Index, comp: u64) -> Option<String> {
    for x in allrefs(ix, comp) {
        if !has(ix, x, "405") {
            continue;
        }
        for y in allrefs(ix, x) {
            if has(ix, y, "345") {
                let blob: Vec<u8> = ix.r.all(y).iter().flat_map(|(_, v, e)| ix.b[*v..*e].iter().copied()).collect();
                if let Some(m) = GUID16.captures(&blob) {
                    let b = m.get(1).unwrap().as_bytes();
                    let s: String = b.chunks_exact(2).map(|c| c[0] as char).collect();
                    return Some(s.to_lowercase());
                }
            }
        }
    }
    None
}

fn root_components(ix: &Index, comps: &HashSet<u64>) -> HashSet<u64> {
    let roots: HashSet<u64> = fx::timeline_lists(ix).into_iter().map(|t| t.1).collect();
    comps.iter().copied().filter(|&i| allrefs(ix, i).iter().any(|h| roots.contains(h))).collect()
}

/// The placed components of inserted designs, parents first.
pub fn find(ix: &Index) -> Vec<Placed> {
    let cls = ix.classes();
    let comps: HashSet<u64> = cls.iter().filter(|(_, c)| c.contains("397")).map(|(i, _)| *i).collect();
    let root = root_components(ix, &comps);
    let mut occ_comp: HashMap<u64, u64> = HashMap::new();
    for (i, c) in cls {
        if c.contains("309") {
            let mut cc: Vec<u64> = allrefs(ix, *i).into_iter().filter(|x| comps.contains(x)).collect();
            if cc.len() > 1 && nested(ix, *i, &comps, &root) {
                // some occurrences inside another also name the root component
                cc.retain(|x| !root.contains(x));
            }
            if cc.len() == 1 {
                occ_comp.insert(*i, cc[0]);
            }
        }
    }
    // component -> (occurrence path, matrix), in record order
    let mut paths: indexmap::IndexMap<u64, (Vec<u64>, Mat)> = indexmap::IndexMap::new();
    for (i, c) in cls {
        if !c.contains("403") {
            continue;
        }
        let rr = allrefs(ix, *i);
        let targets: Vec<u64> = rr.iter().copied().filter(|x| comps.contains(x)).collect();
        let occs: Vec<u64> = rr.iter().copied().filter(|x| occ_comp.contains_key(x)).collect();
        if targets.len() != 2 && targets.len() != 1 {
            continue;
        }
        let own: Vec<u64> = targets.iter().copied().filter(|t| occs.iter().any(|o| occ_comp[o] == *t)).collect();
        if own.len() != 1 {
            continue;
        }
        if let Some(m) = matrix(ix, *i) {
            paths.insert(own[0], (occs, m));
        }
    }
    // the root component owns the timeline; it is not a placed part
    let mut out = Vec::new();
    for (comp, (occs, m)) in &paths {
        if root.contains(comp) {
            continue;
        }
        let own = *occs.iter().find(|o| occ_comp[o] == *comp).unwrap();
        let mut anc: Vec<u64> = occs.iter().copied().filter(|o| *o != own).collect();
        // top down: an occurrence higher up has the shorter path of its own
        // (those placed by no path of their own come first, in stored order)
        anc.sort_by_key(|o| (paths.get(&occ_comp[o]).map(|p| p.0.len()).unwrap_or(0), occs.iter().position(|x| x == o).unwrap()));
        out.push(Placed {
            comp: *comp,
            name: fx::component_name(ix, *comp).unwrap_or_else(|| format!("Component{comp}")),
            ancestors: anc.iter().map(|o| fx::component_name(ix, occ_comp[o]).unwrap_or_else(|| "?".into())).collect(),
            matrix: *m,
            guid: guid(ix, *comp),
        });
    }
    out.sort_by_key(|p| p.ancestors.len());
    out
}

/// Every occurrence's (component name, transform in the component it sits
/// in, None for identity), in record order: where the components that keep
/// a timeline of their own are placed (`tree` leaves those out).
pub fn timeline_placements(ix: &Index) -> Vec<(String, Option<Mat>)> {
    let cls = ix.classes();
    let comps: HashSet<u64> = cls.iter().filter(|(_, c)| c.contains("397")).map(|(i, _)| *i).collect();
    let mut ids: Vec<u64> = cls.iter().filter(|(_, c)| c.contains("309")).map(|(i, _)| *i).collect();
    ids.sort();
    let mut pids: Vec<u64> = cls.iter().filter(|(_, c)| c.contains("403")).map(|(i, _)| *i).collect();
    pids.sort();
    let paths: Vec<(u64, Vec<u64>)> = pids.into_iter().map(|p| (p, allrefs(ix, p))).collect();
    let mut out = Vec::new();
    for i in ids {
        let rr = ix.refs(i, 0);
        let par: Vec<u64> = rr.iter().copied().filter(|x| *x >= 1 && has(ix, *x, "435") && comps.contains(&(x - 1))).map(|x| x - 1).collect();
        // the component placed: the one it names besides the one it sits in
        let cc: Vec<u64> = rr.iter().copied().filter(|x| comps.contains(x) && !par.contains(x)).collect();
        if cc.len() != 1 || par.len() != 1 {
            continue;
        }
        let Some(name) = fx::component_name(ix, cc[0]) else { continue };
        // where Fusion draws it: the placed path (class 403) naming the
        // occurrence and its component carries the transform that counts
        let path = paths.iter().find(|(_, rr)| rr.contains(&i) && rr.contains(&cc[0])).and_then(|(p, _)| matrix(ix, *p));
        out.push((name, path.or_else(|| matrix(ix, i))));
    }
    out
}

/// Every occurrence (class 309): the component it places, the component it
/// sits in (its reference to that component's class-435 record, the
/// component's id + 1), its own transform there, and whether a placed path
/// (class 403) names it: Fusion keeps those for what it draws, and leaves out
/// of an export what it does not (hidden).
/// An occurrence that sits in a component other than the root.
fn nested(ix: &Index, occ: u64, comps: &HashSet<u64>, root: &HashSet<u64>) -> bool {
    let par: Vec<u64> = ix.refs(occ, 0).into_iter().filter(|x| *x >= 1 && has(ix, *x, "435") && comps.contains(&(x - 1))).map(|x| x - 1).collect();
    par.len() == 1 && !root.contains(&par[0])
}

pub fn tree(ix: &Index) -> Vec<Occ> {
    let cls = ix.classes();
    let comps: HashSet<u64> = cls.iter().filter(|(_, c)| c.contains("397")).map(|(i, _)| *i).collect();
    let root = root_components(ix, &comps);
    let mut drawn = HashSet::new();
    for (i, c) in cls {
        if c.contains("403") {
            drawn.extend(allrefs(ix, *i).into_iter().filter(|x| has(ix, *x, "309")));
        }
    }
    let mut ids: Vec<u64> = cls.keys().copied().collect();
    ids.sort();
    let mut out = Vec::new();
    for i in ids {
        if !has(ix, i, "309") {
            continue;
        }
        let rr = ix.refs(i, 0);
        let mut cc: Vec<u64> = rr.iter().copied().filter(|x| comps.contains(x)).collect();
        if cc.len() > 1 && nested(ix, i, &comps, &root) {
            // some occurrences inside another also name the root component:
            // the one placed is the other
            cc.retain(|x| !root.contains(x));
        }
        let par: Vec<u64> = rr.iter().copied().filter(|x| *x >= 1 && has(ix, *x, "435") && comps.contains(&(x - 1))).map(|x| x - 1).collect();
        if cc.len() != 1 || root.contains(&cc[0]) || par.len() != 1 {
            continue;
        }
        out.push(Occ {
            occ: i,
            comp: cc[0],
            name: fx::component_name(ix, cc[0]).unwrap_or_else(|| format!("Component{}", cc[0])),
            parent: if root.contains(&par[0]) { None } else { Some(par[0]) },
            local: matrix(ix, i),
            shown: drawn.contains(&i),
            guid: guid(ix, cc[0]),
        });
    }
    out
}

/// {occurrence: the timeline position of the item that places it}.
pub fn created_at(ix: &Index, occs: &[Occ]) -> HashMap<u64, usize> {
    let Some(tl) = fx::timeline_lists(ix).into_iter().next() else { return HashMap::new() };
    let refs: Vec<HashSet<u64>> = tl.2.iter().map(|i| allrefs(ix, *i).into_iter().collect()).collect();
    let mut out = HashMap::new();
    for o in occs {
        if let Some(k) = refs.iter().position(|r| r.contains(&o.occ) || r.contains(&(o.occ + 1))) {
            out.insert(o.occ, k);
        }
    }
    out
}

/// The final bodies (before the first History record) of a blob.
pub fn final_bodies(m: &sab::Model) -> Vec<sab::Body> {
    let hist = m.records.iter().find(|r| r.kind.contains("History")).map(|r| r.index).unwrap_or(m.records.len());
    m.bodies().into_iter().filter(|b| b.index < hist && !b.faces.is_empty()).collect()
}

pub struct Written {
    pub path: String,
    pub written: Vec<String>,
    pub skipped: Vec<(String, String)>,
}

/// Each placed component's final bodies as `<out_dir>/<name>.step`.
pub fn write_steps(c: &Container, placed: &[(u64, String, Option<String>)], out_dir: &str) -> HashMap<u64, Written> {
    let _ = std::fs::create_dir_all(out_dir);
    let mut res = HashMap::new();
    static SAFE: Lazy<regex::Regex> = Lazy::new(|| regex::Regex::new(r"[^A-Za-z0-9._ ()-]+").unwrap());
    for (comp, name, guid) in placed {
        let Some(guid) = guid else { continue };
        let Some(n) = c.names.iter().find(|x| x.to_lowercase().contains(guid.as_str()) && x.ends_with(".smbh")) else { continue };
        let last = n.rsplit('/').next().unwrap();
        let Some(data) = c.breps.get(last) else { continue };
        let Ok(m) = sab::Model::new(data) else { continue };
        let bodies = final_bodies(&m);
        if bodies.is_empty() {
            continue;
        }
        let safe = SAFE.replace_all(name, "_");
        let path = format!("{}/{}.step", out_dir.trim_end_matches('/'), safe);
        // named after the part, as Fusion's export names them
        let mut names = vec![name.clone()];
        names.extend((1..bodies.len()).map(|i| format!("{} ({})", name, i + 1)));
        let refs: Vec<&sab::Body> = bodies.iter().collect();
        if let Ok((w, s)) = stepout::write(&path, &m, &refs, &names, name) {
            res.insert(*comp, Written { path, written: w, skipped: s });
        }
    }
    res
}

/// 4x4 row-major product.
pub fn mat_mul(a: &Mat, b: &Mat) -> Mat {
    let mut out = [0.0; 16];
    for r in 0..4 {
        for c in 0..4 {
            out[4 * r + c] = crate::pyfmt::sum((0..4).map(|k| a[4 * r + k] * b[4 * k + c]));
        }
    }
    out
}

/// Inverse of a rigid 4x4 row-major transform.
pub fn mat_inv(m: &Mat) -> Mat {
    let rt = |r: usize, c: usize| m[4 * c + r];
    let t = [m[3], m[7], m[11]];
    let ti: Vec<f64> = (0..3).map(|r| -crate::pyfmt::sum((0..3).map(|k| rt(r, k) * t[k]))).collect();
    [rt(0, 0), rt(0, 1), rt(0, 2), ti[0], rt(1, 0), rt(1, 1), rt(1, 2), ti[1], rt(2, 0), rt(2, 1), rt(2, 2), ti[2], 0.0, 0.0, 0.0, 1.0]
}
