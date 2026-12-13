//! Reader for ASM (Autodesk ShapeManager) binary B-rep files, `.smb` and
//! `.smbh`: ACIS SAB streams with the `ASM BinaryFile8` signature (8-byte
//! integers and references). A record is a run of tagged tokens ending in a
//! terminator; its type is spelled by the leading identifier tokens
//! (`plane` + `surface` -> `plane-surface`). Fusion's model unit is the
//! centimetre: positions and lengths are scaled to millimetres here.

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use anyhow::{bail, Result};

const T_CHAR: u8 = 0x02;
const T_SHORT: u8 = 0x03;
const T_LONG: u8 = 0x04;
const T_FLOAT: u8 = 0x05;
const T_DOUBLE: u8 = 0x06;
const T_STR8: u8 = 0x07;
const T_STR16: u8 = 0x08;
const T_STR32: u8 = 0x09;
const T_TRUE: u8 = 0x0A;
const T_FALSE: u8 = 0x0B;
const T_REF: u8 = 0x0C;
const T_IDENT: u8 = 0x0D;
const T_SUBIDENT: u8 = 0x0E;
const T_SUB_OPEN: u8 = 0x0F;
const T_SUB_CLOSE: u8 = 0x10;
const T_TERM: u8 = 0x11;
const T_STR64: u8 = 0x12;
const T_POS: u8 = 0x13;
const T_VEC: u8 = 0x14;
const T_ENUM: u8 = 0x15;
const T_VEC2: u8 = 0x16;

pub type P3 = [f64; 3];

#[derive(Debug, Clone, PartialEq)]
pub enum Tok {
    /// a char, short or long integer
    Int(i64),
    /// an entity reference (record index); -1 is none
    Ref(i64),
    Enum(i64),
    F(f64),
    Str(String),
    Pos(P3),
    Vec3(P3),
    Vec2([f64; 2]),
    Bool(bool),
    Open,
    Close,
    /// an identifier inside a record (`("id", s)`)
    Id(String),
    /// a sub-identifier inside a record (`("sub", s)`)
    Sub(String),
}

impl Tok {
    /// `int(x)` as Python would take it.
    pub fn as_int(&self) -> Option<i64> {
        match self {
            Tok::Int(v) | Tok::Ref(v) | Tok::Enum(v) => Some(*v),
            Tok::Bool(b) => Some(*b as i64),
            Tok::F(f) if f.is_finite() => Some(f.trunc() as i64),
            _ => None,
        }
    }
    /// `float(x)` as Python would take it.
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            Tok::F(f) => Some(*f),
            Tok::Int(v) | Tok::Ref(v) | Tok::Enum(v) => Some(*v as f64),
            Tok::Bool(b) => Some(*b as i64 as f64),
            Tok::Str(s) => s.trim().parse().ok(),
            _ => None,
        }
    }
    /// A plain integer token (`isinstance(x, int)` minus bools and refs).
    pub fn is_plain_int(&self) -> bool {
        matches!(self, Tok::Int(_) | Tok::Enum(_))
    }
    /// `isinstance(x, int)`: bools and refs count too.
    pub fn is_intlike(&self) -> bool {
        matches!(self, Tok::Int(_) | Tok::Enum(_) | Tok::Ref(_) | Tok::Bool(_))
    }
    pub fn is_float(&self) -> bool {
        matches!(self, Tok::F(_))
    }
    pub fn truthy(&self) -> bool {
        match self {
            Tok::Bool(b) => *b,
            Tok::Int(v) | Tok::Ref(v) | Tok::Enum(v) => *v != 0,
            Tok::F(f) => *f != 0.0,
            Tok::Str(s) => !s.is_empty(),
            _ => true,
        }
    }
    /// The word of an identifier token.
    pub fn word(&self) -> Option<&str> {
        match self {
            Tok::Id(s) | Tok::Sub(s) => Some(s),
            _ => None,
        }
    }
    pub fn p3(&self) -> Option<P3> {
        match self {
            Tok::Pos(p) | Tok::Vec3(p) => Some(*p),
            _ => None,
        }
    }
    pub fn as_ref(&self) -> Option<i64> {
        match self {
            Tok::Ref(r) => Some(*r),
            _ => None,
        }
    }
}

#[derive(Debug, Clone)]
pub struct Record {
    pub index: usize,
    pub kind: String,
    pub tokens: Vec<Tok>,
}

impl Record {
    pub fn refs(&self) -> Vec<i64> {
        self.tokens.iter().filter_map(|t| t.as_ref()).collect()
    }
    /// The i-th type-specific field (after attrib, id, history).
    pub fn f(&self, i: usize) -> Option<&Tok> {
        self.tokens.get(3 + i)
    }
}

fn rd<const N: usize>(b: &[u8], p: usize) -> Result<[u8; N]> {
    match b.get(p..p + N) {
        Some(s) => Ok(s.try_into().unwrap()),
        None => bail!("truncated SAB at {p}"),
    }
}

fn latin1(b: &[u8]) -> String {
    b.iter().map(|&c| c as char).collect()
}

pub fn read(b: &[u8]) -> Result<(Vec<i64>, Vec<Record>)> {
    if !b.starts_with(b"ASM BinaryFile8") && !b.starts_with(b"ACIS BinaryFile") {
        bail!("not an ASM/ACIS binary file");
    }
    let wide = b.get(14) == Some(&b'8');
    let isz = if wide { 8 } else { 4 };
    let mut p = 15;
    let int = |p: usize| -> Result<i64> {
        Ok(if wide { i64::from_le_bytes(rd::<8>(b, p)?) } else { i32::from_le_bytes(rd::<4>(b, p)?) as i64 })
    };
    let mut header = Vec::new();
    for _ in 0..4 {
        header.push(int(p)?);
        p += isz;
    }
    let mut recs: Vec<Record> = Vec::new();
    let mut toks: Vec<Tok> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    let n = b.len();
    let f64at = |p: usize| -> Result<f64> { Ok(f64::from_le_bytes(rd::<8>(b, p)?)) };
    while p < n {
        let t = b[p];
        p += 1;
        match t {
            T_TERM => {
                recs.push(Record { index: recs.len(), kind: names.join("-"), tokens: std::mem::take(&mut toks) });
                names.clear();
            }
            T_IDENT | T_SUBIDENT => {
                let ln = *b.get(p).ok_or_else(|| anyhow::anyhow!("truncated"))? as usize;
                p += 1;
                let s = latin1(b.get(p..p + ln).unwrap_or(&[]));
                p += ln;
                if toks.is_empty() {
                    names.push(s);
                } else if t == T_IDENT {
                    toks.push(Tok::Id(s));
                } else {
                    toks.push(Tok::Sub(s));
                }
            }
            T_STR8 | T_STR16 | T_STR32 | T_STR64 => {
                let (ln, w) = match t {
                    T_STR8 => (*b.get(p).unwrap_or(&0) as usize, 1),
                    T_STR16 => (u16::from_le_bytes(rd::<2>(b, p)?) as usize, 2),
                    T_STR32 => (u32::from_le_bytes(rd::<4>(b, p)?) as usize, 4),
                    _ => (u64::from_le_bytes(rd::<8>(b, p)?) as usize, 8),
                };
                p += w;
                toks.push(Tok::Str(latin1(b.get(p..p + ln).unwrap_or(&[]))));
                p += ln;
            }
            T_LONG => {
                toks.push(Tok::Int(int(p)?));
                p += isz;
            }
            T_REF => {
                toks.push(Tok::Ref(int(p)?));
                p += isz;
            }
            T_ENUM => {
                toks.push(Tok::Enum(int(p)?));
                p += isz;
            }
            T_DOUBLE => {
                toks.push(Tok::F(f64at(p)?));
                p += 8;
            }
            T_FLOAT => {
                toks.push(Tok::F(f32::from_le_bytes(rd::<4>(b, p)?) as f64));
                p += 4;
            }
            T_CHAR => {
                toks.push(Tok::Int(*b.get(p).unwrap_or(&0) as i64));
                p += 1;
            }
            T_SHORT => {
                toks.push(Tok::Int(i16::from_le_bytes(rd::<2>(b, p)?) as i64));
                p += 2;
            }
            T_POS | T_VEC => {
                let v = [f64at(p)?, f64at(p + 8)?, f64at(p + 16)?];
                toks.push(if t == T_POS { Tok::Pos(v) } else { Tok::Vec3(v) });
                p += 24;
            }
            T_VEC2 => {
                toks.push(Tok::Vec2([f64at(p)?, f64at(p + 8)?]));
                p += 16;
            }
            T_TRUE => toks.push(Tok::Bool(true)),
            T_FALSE => toks.push(Tok::Bool(false)),
            T_SUB_OPEN => toks.push(Tok::Open),
            T_SUB_CLOSE => toks.push(Tok::Close),
            _ => bail!("unknown tag 0x{t:02x} at {}", p - 1),
        }
        if names.last().map(|s| s == "End-of-ASM-data").unwrap_or(false) {
            break;
        }
    }
    Ok((header, recs))
}

// --- geometry and topology ------------------------------------------------------

#[derive(Debug, Clone, Default)]
pub struct Curve {
    /// "line" | "circle" | "ellipse" | "spline" | the record type
    pub kind: String,
    pub point: Option<P3>,
    pub dir: Option<P3>,
    pub major: Option<P3>,
    pub ratio: f64,
    pub degree: usize,
    pub knots: Vec<f64>,
    pub poles: Vec<P3>,
    pub weights: Option<Vec<f64>>,
}

impl Curve {
    fn new(kind: &str) -> Self {
        Curve { kind: kind.into(), ratio: 1.0, ..Default::default() }
    }
    pub fn radius(&self) -> Option<f64> {
        self.major.map(|m| crate::pyfmt::sum([m[0] * m[0], m[1] * m[1], m[2] * m[2]]).sqrt())
    }
}

#[derive(Debug, Clone, Default)]
pub struct Surface {
    /// "plane" | "cone" | "sphere" | "torus" | "spline" | the record type
    pub kind: String,
    pub point: Option<P3>,
    pub normal: Option<P3>,
    pub major: Option<P3>,
    pub ratio: f64,
    pub sin_half: f64,
    pub cos_half: f64,
    /// sphere
    pub r: f64,
    pub uvdir: Option<P3>,
    pub pole: Option<P3>,
    /// torus
    pub major_r: f64,
    pub minor_r: f64,
    /// spline: degrees, clamped knot vectors, poles[i][j] (i along u)
    pub du: usize,
    pub dv: usize,
    pub uknots: Vec<f64>,
    pub vknots: Vec<f64>,
    pub poles: Vec<Vec<P3>>,
    pub weights: Option<Vec<Vec<f64>>>,
}

impl Surface {
    fn new(kind: &str) -> Self {
        Surface { kind: kind.into(), ratio: 1.0, cos_half: 1.0, ..Default::default() }
    }
    pub fn radius(&self) -> Option<f64> {
        self.major.map(|m| crate::pyfmt::sum([m[0] * m[0], m[1] * m[1], m[2] * m[2]]).sqrt())
    }
    pub fn is_cylinder(&self) -> bool {
        self.kind == "cone" && self.sin_half.abs() < 1e-12
    }
}

#[derive(Debug, Clone)]
pub struct Edge {
    pub index: usize,
    pub start: P3,
    pub end: P3,
    pub curve: Option<Rc<Curve>>,
    pub params: (f64, f64),
    pub sense_reversed: bool,
}

#[derive(Debug, Clone)]
pub struct Face {
    pub index: usize,
    pub surface: Option<Rc<Surface>>,
    pub reversed: bool,
    /// loops of (edge, coedge reversed)
    pub loops: Vec<Vec<(Rc<Edge>, bool)>>,
}

#[derive(Debug, Clone)]
pub struct Body {
    pub index: usize,
    pub faces: Vec<Rc<Face>>,
    pub wire_edges: Vec<Rc<Edge>>,
    /// each attribute record's non-reference tokens, down the chain
    pub attribs: Vec<Vec<Tok>>,
    pub transform: Option<Vec<Tok>>,
}

impl Body {
    pub fn is_solid(&self) -> bool {
        !self.faces.is_empty()
    }
}

pub struct Model {
    pub header: Vec<i64>,
    pub records: Vec<Record>,
    pub scale: f64,
    edges: RefCell<HashMap<usize, Rc<Edge>>>,
    curves: RefCell<HashMap<usize, Rc<Curve>>>,
    surfs: RefCell<HashMap<usize, Rc<Surface>>>,
    subs: RefCell<Option<Vec<(usize, usize)>>>,
}

fn sc(v: P3, s: f64) -> P3 {
    [v[0] * s, v[1] * s, v[2] * s]
}

impl Model {
    pub fn new(data: &[u8]) -> Result<Model> {
        let (header, records) = read(data)?;
        Ok(Model::from_records(header, records))
    }

    pub fn from_records(header: Vec<i64>, records: Vec<Record>) -> Model {
        Model {
            header,
            records,
            // Fusion's internal length unit is the centimetre (the header's
            // first double is a display scale)
            scale: 10.0,
            edges: Default::default(),
            curves: Default::default(),
            surfs: Default::default(),
            subs: Default::default(),
        }
    }

    pub fn rec(&self, r: i64) -> Option<&Record> {
        if r >= 0 {
            self.records.get(r as usize)
        } else {
            None
        }
    }

    fn rec_tok(&self, t: Option<&Tok>) -> Option<&Record> {
        t.and_then(|t| t.as_int()).and_then(|r| self.rec(r))
    }

    fn s(&self, v: P3) -> P3 {
        sc(v, self.scale)
    }

    fn fp3(r: &Record, i: usize) -> P3 {
        r.f(i).and_then(|t| t.p3()).unwrap_or([0.0; 3])
    }

    fn ff(r: &Record, i: usize) -> f64 {
        r.f(i).and_then(|t| t.as_f64()).unwrap_or(0.0)
    }

    pub fn curve(&self, r: i64) -> Option<Rc<Curve>> {
        let rec = self.rec(r)?;
        if let Some(c) = self.curves.borrow().get(&rec.index) {
            return Some(c.clone());
        }
        let c = match rec.kind.as_str() {
            "straight-curve" => {
                let mut c = Curve::new("line");
                c.point = Some(self.s(Self::fp3(rec, 0)));
                c.dir = Some(Self::fp3(rec, 1));
                c
            }
            "ellipse-curve" => {
                let ratio = Self::ff(rec, 3);
                let mut c = Curve::new(if (ratio - 1.0).abs() < 1e-12 { "circle" } else { "ellipse" });
                c.point = Some(self.s(Self::fp3(rec, 0)));
                c.dir = Some(Self::fp3(rec, 1));
                c.major = Some(self.s(Self::fp3(rec, 2)));
                c.ratio = ratio;
                c
            }
            "intcurve-curve" => self.intcurve(rec),
            k => Curve::new(k),
        };
        let c = Rc::new(c);
        self.curves.borrow_mut().insert(rec.index, c.clone());
        Some(c)
    }

    /// Every `{ ... }` sub-type block in file order (record, token index); a
    /// later `{ ref n }` stands for the n-th of them.
    fn subtypes(&self) -> Vec<(usize, usize)> {
        if let Some(s) = self.subs.borrow().as_ref() {
            return s.clone();
        }
        let mut out = Vec::new();
        for r in &self.records {
            for (i, x) in r.tokens.iter().enumerate() {
                if *x == Tok::Open && r.tokens.get(i + 1).and_then(|t| t.word()) != Some("ref") {
                    out.push((r.index, i));
                }
            }
        }
        *self.subs.borrow_mut() = Some(out.clone());
        out
    }

    /// The sub-type block opening at `t[i0]`, following `{ ref n }`.
    fn block<'a>(&'a self, mut t: &'a [Tok], mut i0: usize) -> Option<(&'a [Tok], usize)> {
        for _ in 0..8 {
            if t.get(i0 + 1).and_then(|x| x.word()) == Some("ref") && i0 + 2 < t.len() {
                let subs = self.subtypes();
                let n = t[i0 + 2].as_int()?;
                if n < 0 || n as usize >= subs.len() {
                    return None;
                }
                let (ri, ti) = subs[n as usize];
                t = &self.records[ri].tokens;
                i0 = ti;
            } else {
                return Some((t, i0));
            }
        }
        None
    }

    /// An exact B-spline curve (nubs / nurbs): degree, closure, distinct
    /// knots with multiplicities (an end knot's is the degree: the clamped
    /// vector repeats it once more), control points (x, y, z[, w], cm).
    fn intcurve(&self, r: &Record) -> Curve {
        let mut c = Curve::new(&r.kind);
        let open = r.tokens.iter().position(|t| *t == Tok::Open).unwrap_or(0);
        let (t, i0) = match self.block_lenient(&r.tokens, open) {
            Some(x) => x,
            None => return c,
        };
        let Some(k) = (i0..t.len()).find(|&i| matches!(t[i].word(), Some("nubs") | Some("nurbs"))) else {
            return c;
        };
        let parse = || -> Option<(usize, Vec<f64>, Vec<P3>, Vec<f64>)> {
            let rational = t[k].word() == Some("nurbs");
            let deg = t.get(k + 1)?.as_int()? as usize;
            let nk = t.get(k + 3)?.as_int()?;
            let mut q = k + 4;
            let mut knots = Vec::new();
            for _ in 0..nk.max(0) {
                let v = t.get(q)?.as_f64()?;
                let m = t.get(q + 1)?.as_int()?;
                for _ in 0..m.max(0) {
                    knots.push(v);
                }
                q += 2;
            }
            if knots.is_empty() {
                return None;
            }
            let (a, b) = (knots[0], *knots.last().unwrap());
            knots.insert(0, a);
            knots.push(b);
            let npole = knots.len().checked_sub(deg + 1)?;
            let w = if rational { 4 } else { 3 };
            let mut poles = Vec::new();
            let mut weights = Vec::new();
            for _ in 0..npole {
                let v: Option<Vec<f64>> = (0..w).map(|j| t.get(q + j).and_then(|x| x.as_f64())).collect();
                let v = v?;
                poles.push(self.s([v[0], v[1], v[2]]));
                if rational {
                    weights.push(v[3]);
                }
                q += w;
            }
            Some((deg, knots, poles, weights))
        };
        if let Some((deg, knots, poles, weights)) = parse() {
            c.kind = "spline".into();
            c.degree = deg;
            c.knots = knots;
            c.poles = poles;
            c.weights = if weights.is_empty() { None } else { Some(weights) };
        }
        c
    }

    /// As `block`, but a bad `{ ref n }` leaves the block where it is (the
    /// curve reader's behaviour).
    fn block_lenient<'a>(&'a self, t: &'a [Tok], i0: usize) -> Option<(&'a [Tok], usize)> {
        let (mut t, mut i0) = (t, i0);
        for _ in 0..8 {
            if i0 + 2 < t.len() && t[i0 + 1].word() == Some("ref") {
                let subs = self.subtypes();
                let Some(n) = t[i0 + 2].as_int() else { break };
                if n < 0 || n as usize >= subs.len() {
                    break;
                }
                let (ri, ti) = subs[n as usize];
                t = &self.records[ri].tokens;
                i0 = ti;
            } else {
                break;
            }
        }
        Some((t, i0))
    }

    pub fn surface(&self, r: i64) -> Option<Rc<Surface>> {
        let rec = self.rec(r)?;
        if let Some(s) = self.surfs.borrow().get(&rec.index) {
            return Some(s.clone());
        }
        let s = match rec.kind.as_str() {
            "plane-surface" => {
                let mut s = Surface::new("plane");
                s.point = Some(self.s(Self::fp3(rec, 0)));
                s.normal = Some(Self::fp3(rec, 1));
                s.major = Some(Self::fp3(rec, 2));
                s
            }
            "cone-surface" => {
                let dbl: Vec<f64> = rec.tokens[3..]
                    .iter()
                    .filter_map(|t| if let Tok::F(f) = t { Some(*f) } else { None })
                    .collect();
                let mut s = Surface::new("cone");
                s.point = Some(self.s(Self::fp3(rec, 0)));
                s.normal = Some(Self::fp3(rec, 1));
                s.major = Some(self.s(Self::fp3(rec, 2)));
                s.ratio = dbl.first().copied().unwrap_or(1.0);
                s.sin_half = dbl.get(1).copied().unwrap_or(0.0);
                s.cos_half = dbl.get(2).copied().unwrap_or(1.0);
                s
            }
            "sphere-surface" => {
                let mut s = Surface::new("sphere");
                s.point = Some(self.s(Self::fp3(rec, 0)));
                s.r = Self::ff(rec, 1) * self.scale;
                s.uvdir = Some(Self::fp3(rec, 2));
                s.pole = Some(Self::fp3(rec, 3));
                s
            }
            "torus-surface" => {
                let mut s = Surface::new("torus");
                s.point = Some(self.s(Self::fp3(rec, 0)));
                s.normal = Some(Self::fp3(rec, 1));
                s.major_r = Self::ff(rec, 2) * self.scale;
                s.minor_r = Self::ff(rec, 3) * self.scale;
                s
            }
            "spline-surface" => self.splsurf(rec),
            k => Surface::new(k),
        };
        let s = Rc::new(s);
        self.surfs.borrow_mut().insert(rec.index, s.clone());
        Some(s)
    }

    /// A spline surface: the B-spline ACIS keeps for it (exact, or its fit
    /// for a procedural one: the surface Fusion writes to STEP). Its own,
    /// not one of a surface it is made from: the last at the block's depth.
    fn splsurf(&self, r: &Record) -> Surface {
        let t = &r.tokens;
        let Some(open) = t.iter().position(|x| *x == Tok::Open) else { return Surface::new(&r.kind) };
        let Some((t, i0)) = self.block(t, open) else { return Surface::new(&r.kind) };
        let mut depth = 0i32;
        let mut best = None;
        for k in i0..t.len() {
            match &t[k] {
                Tok::Open => depth += 1,
                Tok::Close => {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
                x if depth == 1 && matches!(x.word(), Some("nubs") | Some("nurbs")) => {
                    if let Some(got) = self.bs3_surface(t, k) {
                        best = Some(got);
                    }
                }
                _ => {}
            }
        }
        match best {
            Some((du, dv, uk, vk, poles, weights)) => {
                let mut s = Surface::new("spline");
                s.du = du;
                s.dv = dv;
                s.uknots = uk;
                s.vknots = vk;
                s.poles = poles;
                s.weights = weights;
                s
            }
            None => Surface::new(&r.kind),
        }
    }

    /// `nubs|nurbs du dv [rational directions] u-closure v-closure
    /// u-singular v-singular nku nkv (knot, multiplicity)... poles along u
    /// for each v (x, y, z[, w])`, then the fit tolerance.
    #[allow(clippy::type_complexity)]
    pub fn bs3_surface(
        &self,
        t: &[Tok],
        k: usize,
    ) -> Option<(usize, usize, Vec<f64>, Vec<f64>, Vec<Vec<P3>>, Option<Vec<Vec<f64>>>)> {
        let rational = t.get(k)?.word() == Some("nurbs");
        let mut q = k + 3;
        if rational && t.get(q).map(|x| x.word().is_some() || matches!(x, Tok::Pos(_) | Tok::Vec3(_) | Tok::Vec2(_))).unwrap_or(false) {
            q += 1;
        }
        let mut ints = Vec::new();
        for x in t.get(k + 1..k + 3)?.iter().chain(t.get(q..q + 6)?.iter()) {
            if !x.is_plain_int() {
                return None;
            }
            ints.push(x.as_int()?);
        }
        let (du, dv, nku, nkv) = (ints[0], ints[1], ints[6], ints[7]);
        if du < 1 || dv < 1 || nku < 2 || nkv < 2 {
            return None;
        }
        q += 6;
        let mut kn: Vec<Vec<f64>> = Vec::new();
        for n in [nku, nkv] {
            let mut ks = Vec::new();
            for _ in 0..n {
                let a = t.get(q)?;
                let m = t.get(q + 1)?;
                if !a.is_float() || !m.is_intlike() {
                    return None;
                }
                for _ in 0..m.as_int()?.max(0) {
                    ks.push(a.as_f64()?);
                }
                q += 2;
            }
            if ks.is_empty() {
                return None;
            }
            let mut full = vec![ks[0]];
            full.extend(&ks);
            full.push(*ks.last().unwrap());
            kn.push(full);
        }
        let (du, dv) = (du as usize, dv as usize);
        let npu = kn[0].len() as i64 - du as i64 - 1;
        let npv = kn[1].len() as i64 - dv as i64 - 1;
        if npu < 1 || npv < 1 {
            return None;
        }
        let (npu, npv) = (npu as usize, npv as usize);
        let w = if rational { 4 } else { 3 };
        let mut grid = Vec::new();
        let mut wts = Vec::new();
        for _ in 0..npv {
            let mut row = Vec::new();
            let mut wr = Vec::new();
            for _ in 0..npu {
                let v = t.get(q..q + w)?;
                if !v.iter().all(|x| x.is_float()) {
                    return None;
                }
                let f: Vec<f64> = v.iter().map(|x| x.as_f64().unwrap()).collect();
                row.push(self.s([f[0], f[1], f[2]]));
                if rational {
                    wr.push(f[3]);
                }
                q += w;
            }
            grid.push(row);
            wts.push(wr);
        }
        if !t.get(q).map(|x| x.is_float()).unwrap_or(false) {
            return None;
        }
        let poles: Vec<Vec<P3>> = (0..npu).map(|i| (0..npv).map(|j| grid[j][i]).collect()).collect();
        let weights = if rational {
            Some((0..npu).map(|i| (0..npv).map(|j| wts[j][i]).collect()).collect())
        } else {
            None
        };
        Some((du, dv, kn[0].clone(), kn[1].clone(), poles, weights))
    }

    pub fn point(&self, vref: Option<&Tok>) -> P3 {
        let p = self.rec_tok(vref).and_then(|v| self.rec_tok(v.f(2)));
        p.map(|p| self.s(Self::fp3(p, 0))).unwrap_or([0.0; 3])
    }

    pub fn edge(&self, r: i64) -> Option<Rc<Edge>> {
        let rec = self.rec(r)?;
        if let Some(e) = self.edges.borrow().get(&rec.index) {
            return Some(e.clone());
        }
        let e = Rc::new(Edge {
            index: rec.index,
            start: self.point(rec.f(0)),
            end: self.point(rec.f(2)),
            curve: rec.f(5).and_then(|t| t.as_int()).and_then(|c| self.curve(c)),
            params: (Self::ff(rec, 1), Self::ff(rec, 3)),
            sense_reversed: rec.f(6).map(|t| t.truthy()).unwrap_or(false),
        });
        self.edges.borrow_mut().insert(rec.index, e.clone());
        Some(e)
    }

    pub fn attribs_of(&self, r: Option<&Tok>) -> Vec<Vec<Tok>> {
        let mut out = Vec::new();
        let mut seen = std::collections::HashSet::new();
        let mut a = self.rec_tok(r);
        while let Some(rec) = a {
            if seen.contains(&rec.index) || !rec.kind.contains("attrib") {
                break;
            }
            seen.insert(rec.index);
            out.push(rec.tokens.iter().skip(3).filter(|t| !matches!(t, Tok::Ref(_))).cloned().collect());
            a = self.rec_tok(rec.f(0));
        }
        out
    }

    fn chain(&self, r: Option<&Tok>, slot: usize) -> Vec<&Record> {
        let mut out = Vec::new();
        let mut seen = std::collections::HashSet::new();
        let mut cur = self.rec_tok(r);
        while let Some(rec) = cur {
            if !seen.insert(rec.index) {
                break;
            }
            out.push(rec);
            cur = self.rec_tok(rec.f(slot));
        }
        out
    }

    pub fn bodies(&self) -> Vec<Body> {
        let mut out = Vec::new();
        for r in &self.records {
            if r.kind != "body" {
                continue;
            }
            let mut faces = Vec::new();
            let mut wires = Vec::new();
            for lump in self.chain(r.f(0), 0) {
                for shell in self.chain(lump.f(1), 0) {
                    for face in self.chain(shell.f(2), 0) {
                        faces.push(Rc::new(self.face(face)));
                    }
                    for w in self.chain(shell.f(3), 0) {
                        wires.extend(self.wire_edges(w));
                    }
                }
            }
            for w in self.chain(r.f(1), 0) {
                wires.extend(self.wire_edges(w));
            }
            out.push(Body {
                index: r.index,
                faces,
                wire_edges: wires,
                attribs: self.attribs_of(r.tokens.first()),
                transform: self.rec_tok(r.f(2)).map(|x| x.tokens.get(2..7).map(|s| s.to_vec()).unwrap_or_default()),
            });
        }
        out
    }

    pub fn face(&self, fr: &Record) -> Face {
        let loops = self.chain(fr.f(1), 0).into_iter().map(|l| self.loop_(l)).collect();
        Face {
            index: fr.index,
            surface: fr.f(4).and_then(|t| t.as_int()).and_then(|s| self.surface(s)),
            reversed: fr.f(5).map(|t| t.truthy()).unwrap_or(false),
            loops,
        }
    }

    fn loop_(&self, lr: &Record) -> Vec<(Rc<Edge>, bool)> {
        let mut out = Vec::new();
        for c in self.chain(lr.f(1), 0) {
            if let Some(e) = c.f(3).and_then(|t| t.as_int()).and_then(|e| self.edge(e)) {
                out.push((e, c.f(4).map(|t| t.truthy()).unwrap_or(false)));
            }
        }
        out
    }

    fn wire_edges(&self, wr: &Record) -> Vec<Rc<Edge>> {
        let mut out = Vec::new();
        let mut seen = std::collections::HashSet::new();
        let mut stack = vec![self.rec_tok(wr.f(1))];
        while let Some(c) = stack.pop() {
            let Some(c) = c else { continue };
            if c.kind != "coedge" || !seen.insert(c.index) {
                continue;
            }
            if let Some(e) = c.f(3).and_then(|t| t.as_int()).and_then(|e| self.edge(e)) {
                out.push(e);
            }
            for k in 0..3 {
                stack.push(self.rec_tok(c.f(k)));
            }
        }
        out
    }
}

pub fn load(data: &[u8]) -> Result<Model> {
    Model::new(data)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bs3_surface_layout() {
        // nubs du dv (closures, singularities) nku nkv, knots with
        // multiplicities, the poles along u for each v, then the fit
        // tolerance: an extruded cubic, 4 x 2 poles; poles scaled cm -> mm
        let row0 = [[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [2.0, 0.0, 1.0], [3.0, 0.0, 0.0]];
        let mut t = vec![Tok::Id("nubs".into())];
        for v in [3, 1, 0, 0, 0, 0, 2, 2] {
            t.push(Tok::Int(v));
        }
        for (k, m) in [(0.0, 3), (1.0, 3), (0.0, 1), (0.5, 1)] {
            t.push(Tok::F(k));
            t.push(Tok::Int(m));
        }
        for y in [0.0, 1.0] {
            for p in row0 {
                t.extend([Tok::F(p[0]), Tok::F(y), Tok::F(p[2])]);
            }
        }
        t.extend([Tok::F(0.0), Tok::Close]);
        let m = Model::from_records(vec![], vec![]);
        let (du, dv, uk, vk, poles, w) = m.bs3_surface(&t, 0).unwrap();
        assert_eq!((du, dv), (3, 1));
        assert_eq!(uk, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
        assert_eq!(vk, vec![0.0, 0.0, 0.5, 0.5]);
        assert_eq!(poles.len(), 4);
        assert_eq!(poles[1][0], [10.0, 0.0, 10.0]);
        assert_eq!(poles[1][1], [10.0, 10.0, 10.0]);
        assert!(w.is_none());
    }

    #[test]
    fn bs3_surface_rejects_a_curve() {
        // a B-spline curve (nubs degree closure nknots knot mult ...) is not
        // a surface
        let mut t = vec![Tok::Id("nubs".into()), Tok::Int(3), Tok::Int(0), Tok::Int(2), Tok::F(0.0), Tok::Int(3), Tok::F(1.0), Tok::Int(3)];
        t.extend((0..13).map(|_| Tok::F(0.0)));
        let m = Model::from_records(vec![], vec![]);
        assert!(m.bs3_surface(&t, 0).is_none());
    }

    #[test]
    fn bs3_surface_rational() {
        // nurbs carries the rational directions after the degrees (an end
        // knot's multiplicity is the degree)
        let mut t = vec![Tok::Id("nurbs".into()), Tok::Int(1), Tok::Int(1), Tok::Id("both".into())];
        for v in [0, 0, 0, 0, 2, 2] {
            t.push(Tok::Int(v));
        }
        for (k, m) in [(0.0, 1), (1.0, 1), (0.0, 1), (1.0, 1)] {
            t.push(Tok::F(k));
            t.push(Tok::Int(m));
        }
        for p in [[0.0, 0.0, 0.0, 1.0], [1.0, 0.0, 0.0, 0.5], [0.0, 1.0, 0.0, 1.0], [1.0, 1.0, 0.0, 0.5]] {
            t.extend(p.iter().map(|x| Tok::F(*x)));
        }
        t.push(Tok::F(0.0));
        let m = Model::from_records(vec![], vec![]);
        let (du, dv, _, _, poles, w) = m.bs3_surface(&t, 0).unwrap();
        assert_eq!((du, dv), (1, 1));
        assert_eq!((poles.len(), poles[0].len()), (2, 2));
        assert_eq!(w, Some(vec![vec![1.0, 1.0], vec![0.5, 0.5]]));
    }
}
