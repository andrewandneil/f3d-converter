//! The `.f3d` container: a ZIP of "assets". The active design asset holds
//! segments; the design segment carries the parametric document as a
//! Meta/Bulk stream pair, and `Breps.BlobParts` holds the evaluated ASM
//! geometry. Folder names contain brackets ("FusionAssetName[Active]").

use std::collections::BTreeMap;
use std::io::Read;

use anyhow::{Context, Result};

#[derive(Debug, Default, Clone)]
pub struct Segment {
    pub name: String,
    pub meta: Option<Vec<u8>>,
    pub bulk: Option<Vec<u8>>,
}

#[derive(Debug, Default)]
pub struct Container {
    pub asset_dir: String,
    /// segment folder name -> segment, in file order
    pub segments: Vec<Segment>,
    /// blob file name -> bytes (`.smb` per-feature caches, `.smbh` final bodies)
    pub breps: BTreeMap<String, Vec<u8>>,
    pub proteins: BTreeMap<String, Vec<u8>>,
    pub preview_png: Option<Vec<u8>>,
    pub doc_manifest: Option<Vec<u8>>,
    pub asset_manifest: Option<Vec<u8>>,
    /// every member name, in ZIP order
    pub names: Vec<String>,
}

impl Container {
    /// The design segment: `FusionDesignSegment*`, or (newer files name its
    /// folder after the design) the largest segment that is neither the ACT
    /// nor the Browser segment.
    pub fn design(&self) -> Option<&Segment> {
        if let Some(s) = self.segments.iter().find(|s| s.name.starts_with("FusionDesignSegment")) {
            return Some(s);
        }
        self.segments
            .iter()
            .filter(|s| {
                s.bulk.is_some()
                    && !s.name.starts_with("FusionACTSegment")
                    && !s.name.starts_with("FusionBrowserSegment")
            })
            .max_by_key(|s| s.bulk.as_ref().map(|b| b.len()).unwrap_or(0))
    }

    pub fn design_bulk(&self) -> Result<&[u8]> {
        self.design()
            .and_then(|s| s.bulk.as_deref())
            .context("no design segment in this F3D")
    }

    pub fn segment(&self, prefix: &str) -> Option<&Segment> {
        self.segments.iter().find(|s| s.name.starts_with(prefix))
    }

    fn seg_mut(&mut self, name: &str) -> &mut Segment {
        if let Some(i) = self.segments.iter().position(|s| s.name == name) {
            return &mut self.segments[i];
        }
        self.segments.push(Segment { name: name.to_string(), ..Default::default() });
        self.segments.last_mut().unwrap()
    }
}

pub fn open(path: &str) -> Result<Container> {
    let f = std::fs::File::open(path).with_context(|| format!("opening {path}"))?;
    let mut z = zip::ZipArchive::new(f).with_context(|| format!("{path} is not an F3D (ZIP)"))?;
    let names: Vec<String> = (0..z.len())
        .map(|i| z.by_index_raw(i).map(|e| e.name().to_string()).unwrap_or_default())
        .collect();
    let mut asset_dir = names
        .iter()
        .find(|n| n.contains("[Active]"))
        .map(|n| format!("{}[Active]", n.split("[Active]").next().unwrap()));
    if asset_dir.is_none() {
        asset_dir = names.iter().find(|n| n.contains('/')).map(|n| n.split('/').next().unwrap().to_string());
    }
    let asset_dir = asset_dir.unwrap_or_default();
    let mut c = Container { asset_dir: asset_dir.clone(), names: names.clone(), ..Default::default() };
    for (i, n) in names.iter().enumerate() {
        if n.ends_with('/') {
            continue;
        }
        let mut data = Vec::new();
        z.by_index(i)?.read_to_end(&mut data)?;
        let base: &str = if !asset_dir.is_empty() && n.starts_with(&asset_dir) {
            n.get(asset_dir.len() + 1..).unwrap_or("")
        } else {
            n
        };
        let last = base.rsplit('/').next().unwrap_or(base).to_string();
        if n == "Manifest.dat" {
            c.doc_manifest = Some(data);
        } else if base == "Manifest.dat" {
            c.asset_manifest = Some(data);
        } else if base.contains("/BulkStream.dat") || base.ends_with("BulkStream.dat") {
            let seg = base.split('/').next().unwrap().to_string();
            c.seg_mut(&seg).bulk = Some(data);
        } else if base.ends_with("MetaStream.dat") {
            let seg = base.split('/').next().unwrap().to_string();
            c.seg_mut(&seg).meta = Some(data);
        } else if base.ends_with(".smb") || base.ends_with(".smbh") {
            c.breps.insert(last, data);
        } else if base.ends_with(".protein") {
            c.proteins.insert(last, data);
        } else if base.ends_with("small.png") {
            c.preview_png = Some(data);
        }
    }
    for s in &c.segments {
        if let (Some(b), Some(m)) = (&s.bulk, &s.meta) {
            crate::sketchdb::register_classes(b, m);
        }
    }
    Ok(c)
}
