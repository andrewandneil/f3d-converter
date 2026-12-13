//! The structural layer of Fusion's "Neutron" document streams: framing,
//! length-prefixed strings, the parameter table, user parameters, dimension
//! tags, the type catalog and the feature census. Read-only and defensive:
//! malformed input gives partial results, never a crash.

use std::collections::BTreeMap;

use memchr::memmem;
use once_cell::sync::Lazy;
use regex::Regex;

pub fn u32le(d: &[u8], i: usize) -> u32 {
    u32::from_le_bytes(d[i..i + 4].try_into().unwrap())
}
pub fn u16le(d: &[u8], i: usize) -> u16 {
    u16::from_le_bytes(d[i..i + 2].try_into().unwrap())
}
pub fn u64le(d: &[u8], i: usize) -> u64 {
    u64::from_le_bytes(d[i..i + 8].try_into().unwrap())
}
pub fn i32le(d: &[u8], i: usize) -> i32 {
    i32::from_le_bytes(d[i..i + 4].try_into().unwrap())
}
pub fn f64le(d: &[u8], i: usize) -> f64 {
    f64::from_le_bytes(d[i..i + 8].try_into().unwrap())
}

/// First index of `needle` in `hay` at or after `from`.
pub fn find(hay: &[u8], needle: &[u8], from: usize) -> Option<usize> {
    if from > hay.len() {
        return None;
    }
    memmem::find(&hay[from..], needle).map(|k| k + from)
}

/// Last index of `needle` in `hay`.
pub fn rfind(hay: &[u8], needle: &[u8]) -> Option<usize> {
    memmem::rfind(hay, needle)
}

pub fn utf16(s: &str) -> Vec<u8> {
    s.encode_utf16().flat_map(|u| u.to_le_bytes()).collect()
}

/// `[u32 len][len bytes ascii]` -> (string, next index).
pub fn read_lp_ascii(d: &[u8], i: usize, maxlen: usize) -> Option<(String, usize)> {
    if i + 4 > d.len() {
        return None;
    }
    let l = u32le(d, i) as usize;
    if l > maxlen || i + 4 + l > d.len() {
        return None;
    }
    let chunk = &d[i + 4..i + 4 + l];
    if chunk.iter().any(|&b| b >= 128 || b < 9) {
        return None;
    }
    Some((String::from_utf8(chunk.to_vec()).ok()?, i + 4 + l))
}

/// `[u32 char count][count*2 bytes utf16-le]` -> (string, next index).
pub fn read_lp_utf16(d: &[u8], i: usize, maxlen: usize) -> Option<(String, usize)> {
    if i + 4 > d.len() {
        return None;
    }
    let l = u32le(d, i) as usize;
    if l > maxlen || i + 4 + 2 * l > d.len() {
        return None;
    }
    let units: Vec<u16> = d[i + 4..i + 4 + 2 * l]
        .chunks_exact(2)
        .map(|c| u16::from_le_bytes([c[0], c[1]]))
        .collect();
    let s = String::from_utf16(&units).ok()?;
    if s.chars().any(|c| (c as u32) < 9) {
        return None;
    }
    Some((s, i + 4 + 2 * l))
}

/// Every length-prefixed UTF-16 string in `[lo, hi)`: (offset, string).
pub fn utf16_strings(d: &[u8], lo: usize, hi: usize, maxlen: usize) -> Vec<(usize, String)> {
    let hi = hi.min(d.len());
    let mut out = Vec::new();
    let mut i = lo;
    while i + 4 < hi {
        match read_lp_utf16(d, i, maxlen) {
            Some((s, j)) if j > i && !s.is_empty() => {
                out.push((i, s));
                i = j;
            }
            _ => i += 1,
        }
    }
    out
}

// --- MetaStream: the type catalog -------------------------------------------

#[derive(Debug, Clone, serde::Serialize)]
pub struct TypeSection {
    pub name: String,
    pub ids: Vec<u64>,
    pub meta_offset: usize,
}

fn id_table(d: &[u8], i: usize) -> Option<(Vec<u64>, usize)> {
    if i + 4 > d.len() {
        return None;
    }
    let count = u32le(d, i) as usize;
    if !(1..=2_000_000).contains(&count) {
        return None;
    }
    let end = i + 4 + count * 8;
    if end > d.len() {
        return None;
    }
    let mut ids = Vec::with_capacity(count);
    let mut prev: i64 = -1;
    for k in 0..count {
        let v = u64le(d, i + 4 + 8 * k);
        if v >> 32 != 0 || (v as i64) <= prev {
            return None;
        }
        ids.push(v);
        prev = v as i64;
    }
    Some((ids, end))
}

/// (type name -> sorted id list) sections: every short identifier
/// immediately followed by a valid id table.
pub fn parse_meta_sections(meta: &[u8]) -> Vec<TypeSection> {
    let mut out = Vec::new();
    let mut i = 0;
    while i + 8 < meta.len() {
        if let Some((s, j)) = read_lp_ascii(meta, i, 64) {
            let ok = (3..=40).contains(&s.len())
                && !s.contains('-')
                && s.chars().next().map(|c| c.is_ascii_alphabetic()).unwrap_or(false)
                && s.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
            if ok {
                if let Some((ids, end)) = id_table(meta, j) {
                    out.push(TypeSection { name: s, ids, meta_offset: i });
                    i = end;
                    continue;
                }
            }
        }
        i += 1;
    }
    out
}

/// Each record class's code in this file -> its class GUID. A record's
/// three-digit class code is not fixed: the MetaStream lists its class
/// definitions (`[u32 36][class GUID][u32 len][parent GUID][u32 flags]
/// [u32 len][module]...`), and walking them in order, each GUID not yet seen,
/// the class's and then its parent's, takes the next code from 256. So the
/// same class has different codes in files saved by other Fusion versions.
pub fn class_guids(meta: &[u8]) -> Vec<(String, String)> {
    static DEF: Lazy<regex::bytes::Regex> =
        Lazy::new(|| regex::bytes::Regex::new(r"(?-u)\x24\x00\x00\x00([0-9A-Fa-f-]{36})([\x24-\x26])\x00\x00\x00").unwrap());
    let mut seen: std::collections::HashSet<String> = std::collections::HashSet::new();
    let mut out = Vec::new();
    for m in DEF.captures_iter(meta) {
        let l2 = m[2][0] as usize;
        let end = m.get(0).unwrap().end();
        let j = end + l2;
        if j + 8 > meta.len() || u32le(meta, j + 4) > 40 {
            continue;
        }
        let g = String::from_utf8_lossy(&m[1]).into_owned();
        let parent = String::from_utf8_lossy(&meta[end..j]).into_owned();
        for x in [g, parent] {
            if seen.insert(x.clone()) {
                out.push(((256 + out.len()).to_string(), x));
            }
        }
    }
    out
}

// --- BulkStream: the parameter table ------------------------------------------

#[derive(Debug, Clone, serde::Serialize)]
pub struct Parameter {
    pub name: String,
    pub entity_id: u64,
}

static DIM_NAME: Lazy<Regex> = Lazy::new(|| Regex::new(r"^d\d+$").unwrap());

pub fn is_dim_name(s: &str) -> bool {
    DIM_NAME.is_match(s)
}

/// `[u32 count]` then entries `[u32 namelen][utf16 name][0x01][u64 id][u16 0]`.
pub fn find_parameter_table(bulk: &[u8]) -> Option<(Vec<Parameter>, usize)> {
    let mut i = 0;
    while i + 16 < bulk.len() {
        let count = u32le(bulk, i) as usize;
        if (1..=100_000).contains(&count) {
            if let Some(p) = param_entries(bulk, i + 4, count) {
                return Some((p, i));
            }
        }
        i += 1;
    }
    None
}

fn param_entries(d: &[u8], mut i: usize, count: usize) -> Option<Vec<Parameter>> {
    let mut out = Vec::new();
    for _ in 0..count {
        let (name, j) = read_lp_utf16(d, i, 64)?;
        if j == i || name.is_empty() || j >= d.len() || d[j] != 1 || j + 11 > d.len() {
            return None;
        }
        let eid = u64le(d, j + 1);
        if eid >> 32 != 0 || u16le(d, j + 9) != 0 {
            return None;
        }
        out.push(Parameter { name, entity_id: eid });
        i = j + 11;
    }
    let auto = out
        .iter()
        .filter(|p| p.name.starts_with('d') && p.name.len() > 1 && p.name[1..].chars().all(|c| c.is_ascii_digit()))
        .count();
    if auto < (count / 4).max(1) {
        return None;
    }
    Some(out)
}

#[derive(Debug, Clone, serde::Serialize)]
pub struct Expr {
    pub expression: String,
    pub unit: String,
}

/// Named user parameters: each serialises as the UTF-16 run
/// `[expression]["User Parameter"][unit][name]`. Name -> expression, in
/// stream order.
pub fn extract_user_parameters(bulk: &[u8]) -> Vec<(String, Expr)> {
    let comment = "User Parameter";
    let anchor = utf16(comment);
    let mut out: Vec<(String, Expr)> = Vec::new();
    let mut s = 0;
    while let Some(j) = find(bulk, &anchor, s) {
        s = j + 1;
        let win = utf16_strings(bulk, j.saturating_sub(300), j + 200, 256);
        let mut ci = win
            .iter()
            .position(|(o, v)| *o + 4 == j || (v == comment && (*o as i64 - j as i64).abs() <= 4));
        if ci.is_none() {
            ci = win.iter().position(|(_, v)| v == comment);
        }
        let Some(ci) = ci else { continue };
        if ci == 0 || ci + 2 >= win.len() {
            continue;
        }
        let expr = win[ci - 1].1.clone();
        let unit = win[ci + 1].1.clone();
        let name = win[ci + 2].1.clone();
        let ok = !name.is_empty()
            && name.chars().all(|c| c.is_alphanumeric() || c == '_')
            && !name.chars().next().unwrap().is_ascii_digit();
        if ok {
            let e = Expr { expression: expr, unit };
            if let Some(slot) = out.iter_mut().find(|(n, _)| *n == name) {
                slot.1 = e;
            } else {
                out.push((name, e));
            }
        }
    }
    out
}

/// Auto dimension parameters (d1..dN): each dN name paired with the nearest
/// preceding string that is not boilerplate (for a feature parameter: its
/// role tag, AlongDistance, Radius, ...).
pub fn extract_dimension_expressions(bulk: &[u8]) -> BTreeMap<String, Expr> {
    let strs = utf16_strings(bulk, 0, bulk.len(), 96);
    let units = ["mm", "deg", "rad", "cm", "in"];
    let mut out = BTreeMap::new();
    for (idx, (_, s)) in strs.iter().enumerate() {
        if !is_dim_name(s) {
            continue;
        }
        let mut unit = "mm".to_string();
        let lo = idx.saturating_sub(6);
        for k in (lo..idx).rev() {
            let cand = &strs[k].1;
            let skip = units.contains(&cand.as_str())
                || cand.starts_with("Linear")
                || cand.starts_with("Angular")
                || cand.starts_with("Diameter")
                || cand.starts_with("Radial")
                || is_dim_name(cand);
            if skip {
                if units.contains(&cand.as_str()) {
                    unit = cand.clone();
                }
                continue;
            }
            out.insert(s.clone(), Expr { expression: cand.clone(), unit: unit.clone() });
            break;
        }
    }
    out
}

// --- the feature census -------------------------------------------------------

pub const FEATURE_METATYPES: &[(&str, &str)] = &[
    ("DcSketchMetaType", "sketch"),
    ("DcExtrudeFeatureMetaType", "extrude"),
    ("DcFilletEdgeFeatureMetaType", "fillet"),
    ("DcChamferFeatureMetaType", "chamfer"),
    ("DcMirrorPatternMetaType", "mirror"),
    ("DcRectangularPatternMetaType", "rectangular_pattern"),
    ("DcCircularPatternMetaType", "circular_pattern"),
    ("DcWorkPlaneMetaType", "work_plane"),
    ("DcWorkAxisMetaType", "work_axis"),
    ("DcWorkPointMetaType", "work_point"),
    ("DcRevolveFeatureMetaType", "revolve"),
    ("DcHoleFeatureMetaType", "hole"),
    ("DcShellFeatureMetaType", "shell"),
    ("DcCombineFeatureMetaType", "combine"),
    ("DcThreadFeatureMetaType", "thread"),
    ("DcSweepFeatureMetaType", "sweep"),
    ("DcLoftFeatureMetaType", "loft"),
];

/// The metatype registry `[u32 n]{[u32 len][name][u64 count]}`: friendly
/// type -> count.
pub fn parse_feature_census(bulk: &[u8]) -> BTreeMap<String, u64> {
    let mut anchor = find(bulk, b"DcSketchMetaType", 0);
    if anchor.is_none() {
        anchor = FEATURE_METATYPES.iter().find_map(|(m, _)| find(bulk, m.as_bytes(), 0));
    }
    let Some(anchor) = anchor else { return BTreeMap::new() };
    let lo = anchor.saturating_sub(400);
    let mut start = anchor.saturating_sub(8);
    while start > lo {
        let n = u32le(bulk, start) as usize;
        if (1..=64).contains(&n) {
            if let Some(entries) = census_entries(bulk, start + 4, n) {
                let mut out = BTreeMap::new();
                for (name, cnt) in entries {
                    let key = FEATURE_METATYPES
                        .iter()
                        .find(|(m, _)| *m == name)
                        .map(|(_, k)| k.to_string())
                        .unwrap_or(name);
                    *out.entry(key).or_insert(0) += cnt;
                }
                return out;
            }
        }
        start -= 1;
    }
    BTreeMap::new()
}

fn census_entries(d: &[u8], mut i: usize, n: usize) -> Option<Vec<(String, u64)>> {
    let mut out = Vec::new();
    for _ in 0..n {
        let (name, j) = read_lp_ascii(d, i, 64)?;
        if !name.ends_with("MetaType") || j + 8 > d.len() {
            return None;
        }
        let cnt = u64le(d, j);
        if cnt >> 32 != 0 {
            return None;
        }
        out.push((name, cnt));
        i = j + 8;
    }
    Some(out)
}
