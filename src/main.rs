use anyhow::Result;
use clap::{Parser, Subcommand};
use serde_json::{json, Value};

use f3dconv::{container, facerefs, features, fusion, neutron, replay, sab, sc, xref};

#[derive(Parser)]
#[command(name = "f3dconv", about = "Convert an Autodesk Fusion .f3d to a parametric SolidCraft .sc document")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Convert an .f3d to a parametric SolidCraft .sc document (Fusion's
    /// timeline replayed: sketches, features, parameters, names)
    Convert {
        f3d: String,
        /// output .sc path
        #[arg(short, long)]
        out: String,
        /// drive a running SolidCraft (host:port) instead of a headless one
        #[arg(long)]
        connect: Option<String>,
    },
    /// Decode an .f3d and print its timeline and parameters
    Inspect { f3d: String },
    /// Internal: dump one decoded layer as JSON (for debugging the decoder)
    #[command(hide = true)]
    Dump { layer: String, f3d: String },
}

/// FNV-1a of a text, as a hex string
fn fnv(s: &str) -> String {
    let mut h: u64 = 0xcbf29ce484222325;
    for b in s.bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    format!("{h:016x}")
}

fn r6(x: f64) -> f64 {
    (x * 1e6).round() / 1e6
}

fn dump(layer: &str, path: &str) -> Result<Value> {
    let c = container::open(path)?;
    Ok(match layer {
        "container" => json!({
            "segments": c.segments.iter().map(|s| json!([s.name, s.meta.as_ref().map(|m| m.len()), s.bulk.as_ref().map(|b| b.len())])).collect::<Vec<_>>(),
            "breps": c.breps.iter().map(|(k, v)| json!([k, v.len()])).collect::<Vec<_>>(),
            "design_bulk": c.design_bulk()?.len(),
        }),
        "neutron" => {
            let b = c.design_bulk()?;
            let table = neutron::find_parameter_table(b).map(|t| t.0).unwrap_or_default();
            json!({
                "table": table.iter().map(|p| json!([p.name, p.entity_id])).collect::<Vec<_>>(),
                "user": neutron::extract_user_parameters(b).iter().map(|(n, e)| json!([n, e.expression, e.unit])).collect::<Vec<_>>(),
                "dims": neutron::extract_dimension_expressions(b).iter().map(|(n, e)| json!([n, e.expression, e.unit])).collect::<Vec<_>>(),
                "census": neutron::parse_feature_census(b),
            })
        }
        "sab" => {
            let mut out = serde_json::Map::new();
            for (name, data) in &c.breps {
                let m = sab::Model::new(data)?;
                let bodies = m.bodies();
                let mut faces = Vec::new();
                for b in &bodies {
                    for f in &b.faces {
                        let s = f.surface.as_ref();
                        let mut pts = 0.0;
                        let mut n = 0;
                        for l in &f.loops {
                            for (e, r) in l {
                                pts += e.start.iter().sum::<f64>() + e.end.iter().sum::<f64>() + if *r { 1.0 } else { 0.0 };
                                n += 1;
                                if let Some(cv) = &e.curve {
                                    pts += cv.poles.iter().map(|p| p.iter().sum::<f64>()).sum::<f64>();
                                }
                            }
                        }
                        faces.push(json!([f.index, s.map(|s| s.kind.clone()), f.reversed, n, r6(pts),
                            s.map(|s| r6(s.poles.iter().flatten().map(|p| p.iter().sum::<f64>()).sum::<f64>() + s.r + s.major_r + s.minor_r + s.sin_half))]));
                    }
                }
                out.insert(name.clone(), json!({"records": m.records.len(), "bodies": bodies.len(), "faces": faces}));
            }
            Value::Object(out)
        }
        "fusion" => {
            let d = fusion::load(path)?;
            let src = fusion::Source::open(path)?;
            let mut v = design_json(&d, src.bulk());
            v["materials"] = json!(fusion::material_names(&src.container));
            v
        }
        "xref" => {
            let bulk = c.design_bulk()?;
            let ix = features::Index::new(bulk);
            let placed = xref::find(&ix);
            let occs = xref::tree(&ix);
            let at = xref::created_at(&ix, &occs);
            let dir = std::env::temp_dir().join(format!("f3dconv-parity-{}", std::process::id()));
            let todo: Vec<(u64, String, Option<String>)> = occs.iter().map(|o| (o.comp, o.name.clone(), o.guid.clone())).collect();
            let w = xref::write_steps(&c, &todo, dir.to_str().unwrap());
            let mut steps = serde_json::Map::new();
            let mut keys: Vec<&u64> = w.keys().collect();
            keys.sort();
            for k in keys {
                let x = &w[k];
                let text = std::fs::read_to_string(&x.path)?;
                steps.insert(k.to_string(), json!([text.len(), fnv(&text), x.written, x.skipped]));
            }
            if std::env::var("F3D_KEEP").is_err() { let _ = std::fs::remove_dir_all(&dir); } else { eprintln!("kept {}", dir.display()); }
            json!({
                "placed": placed.iter().map(|p| json!([p.comp, p.name, p.ancestors, p.matrix.iter().map(|x| r6(*x)).collect::<Vec<_>>(), p.guid])).collect::<Vec<_>>(),
                "timeline_placements": xref::timeline_placements(&ix).iter().map(|(n, m)| json!([n, m.map(|m| m.iter().map(|x| r6(*x)).collect::<Vec<_>>())])).collect::<Vec<_>>(),
                "tree": occs.iter().map(|o| json!([o.occ, o.comp, o.name, o.parent, o.local.map(|m| m.iter().map(|x| r6(*x)).collect::<Vec<_>>()), o.shown, o.guid, at.get(&o.occ)])).collect::<Vec<_>>(),
                "steps": steps,
            })
        }
        "facerefs" => {
            let d = fusion::load(path)?;
            let bulk = c.design_bulk()?;
            let ix = features::Index::new(bulk);
            let smb: Vec<String> = c.names.iter().filter(|n| n.ends_with(".smb")).map(|n| n.rsplit('/').next().unwrap().to_string()).collect();
            let key = |n: &String| neutron::find(bulk, &neutron::utf16(n), 0).unwrap_or(bulk.len());
            let own = smb.iter().min_by_key(|n| key(n)).cloned();
            let fi = facerefs::FaceIndex::new(&c, own.as_deref());
            let rj = |rc: &facerefs::Recipe| json!([rc.kind, rc.rec, rc.groups,
                rc.groups.first().map(|g| fi.faces(g).iter().map(|f| f.index).collect::<Vec<_>>())]);
            let mut feats = Vec::new();
            let mut known = indexmap::IndexMap::new();
            let mut order = Vec::new();
            for f in &d.features {
                let Some(rec) = f.rec else { continue };
                let mut tags: Vec<i128> = facerefs::feature_tags(&ix, rec).into_iter().collect();
                tags.sort();
                if f.kind == "extrude" {
                    order.push(f.eid.unwrap_or(0));
                    if tags.len() == 1 {
                        known.insert(f.eid.unwrap_or(0), tags[0]);
                    }
                }
                feats.push(json!([f.name(), rec, tags,
                    facerefs::feature_recipes(&ix, rec, &[]).iter().map(rj).collect::<Vec<_>>(),
                    f.face_input.map(|x| facerefs::input_recipes(&ix, x, 3).iter().map(rj).collect::<Vec<_>>())]));
            }
            let assigned = facerefs::assign_tags(&order, &known, fi.tools.keys().copied());
            let mut at: Vec<(u64, i128)> = assigned.into_iter().collect();
            at.sort();
            json!({
                "own": own,
                "by_tags": fi.by_tags.iter().map(|(k, v)| json!([k, v.iter().map(|f| f.index).collect::<Vec<_>>()])).collect::<Vec<_>>(),
                "tools": fi.tools.iter().map(|(k, v)| json!([k, v.iter().map(|(b, p)| json!([b.index, p.as_ref().map(|p| p.index)])).collect::<Vec<_>>()])).collect::<Vec<_>>(),
                "features": feats, "assigned": at,
            })
        }
        _ => anyhow::bail!("unknown layer {layer}"),
    })
}

fn p3(p: [f64; 3]) -> Value {
    json!(p.iter().map(|x| r6(*x)).collect::<Vec<_>>())
}

fn p2(p: (f64, f64)) -> Value {
    json!([r6(p.0), r6(p.1)])
}

fn design_json(d: &fusion::Design, bulk: &[u8]) -> Value {
    let feats: Vec<Value> = d.features.iter().map(|f| json!({
        "name": f.name(), "kind": f.kind, "eid": f.eid, "state": f.state, "offset": f.offset, "end": f.end,
        "params": f.params, "guids": f.guids, "creates": f.creates, "sketch": f.sketch, "face_ref": f.face_ref,
        "param_names": f.param_names, "rec": f.rec, "suppressed": f.suppressed, "tpos": f.tpos,
        "rolled_back": f.rolled_back,
        "frame": f.frame.map(|(o, x, y)| json!([p3(o), p3(x), p3(y)])),
        "angle_axis": f.angle_axis, "face_input": f.face_input,
        "spec": f.spec.as_ref().map(|s| json!([s.operation, s.symmetric, s.extent, s.start, p3(s.direction), s.from_ref,
            s.profiles.len(), s.profiles.iter().map(|p| p.regions.len()).sum::<usize>(), s.sketch, s.targets])),
    })).collect();
    let sketches: Vec<Value> = d.sketches.values().map(|sk| json!({
        "id": sk.id,
        "xform": sk.xform.iter().map(|r| r.iter().map(|x| r6(*x)).collect::<Vec<_>>()).collect::<Vec<_>>(),
        "points": sk.points.values().map(|p| json!([p.id, p2(p.xy), p.origin, p.projected])).collect::<Vec<_>>(),
        "curves": sk.curves.values().map(|c| json!([c.id, c.kind, c.construction, c.projected, c.start, c.end, c.center,
            r6(c.radius), p2(c.c), p2(c.xdir), r6(c.a0), r6(c.sweep), r6(c.nz), p2(c.p0), p2(c.p1), c.pid, c.degree, c.knots.len(),
            c.poles.len(), r6(c.minor)])).collect::<Vec<_>>(),
        "constraints": sk.constraints.iter().map(|c| json!([c.id, c.kind, c.refs])).collect::<Vec<_>>(),
        "dimensions": sk.dimensions.iter().map(|m| json!([m.id, m.kind, m.refs, m.text, m.param, m.orient,
            m.text_at.map(p2), m.driven, m.param_rec])).collect::<Vec<_>>(),
        "texts": sk.texts.iter().map(|t| json!([t.id, t.text, t.font, r6(t.height), p2(t.origin), p2(t.xdir), p2(t.ydir), t.frame, t.centre])).collect::<Vec<_>>(),
        "members": sk.members.len(), "unknown": sk.unknown,
    })).collect();
    let cache = d.cache.as_ref().map(|c| json!({
        "tools": c.tools.iter().map(|t| json!([t.tool.index, t.profile.as_ref().map(|b| b.index), t.regions.as_ref().map(|b| b.index)])).collect::<Vec<_>>(),
        "snapshots": c.snapshots.iter().map(|b| b.index).collect::<Vec<_>>(),
        "ref_faces": c.ref_faces.iter().map(|b| b.index).collect::<Vec<_>>(),
        "finals": c.finals.iter().map(|b| b.index).collect::<Vec<_>>(),
        "seq": c.seq.iter().map(|(k, b)| json!([k, b.index])).collect::<Vec<_>>(),
    }));
    json!({
        "features": feats, "sketch_ids": d.sketch_ids, "bodies": d.bodies, "params": d.params,
        "sketches": sketches, "param_names": d.param_names.iter().map(|(k, v)| json!([k, v])).collect::<Vec<_>>(),
        "component": d.component, "marker": d.marker, "cache": cache,
        "material": fusion::design_material(bulk, &d.features),
        "others": d.others.iter().map(|o| design_json(o, bulk)).collect::<Vec<_>>(),
    })
}

fn inspect(path: &str) -> Result<()> {
    let d = fusion::load(path)?;
    println!("source         : {path}");
    println!("component      : {}", d.component.as_deref().unwrap_or("(root)"));
    let order = replay::Replay::order_of(&d);
    println!("timeline       : {} items (Fusion timeline order)", order.len());
    for (i, k) in order.iter().enumerate() {
        let f = &d.features[*k];
        let ps: Vec<String> = f
            .params
            .iter()
            .filter(|(k, _)| !["TaperAngle", "TangencyWeight", "countU", "mirrorStitchTolerance"].contains(&k.as_str()))
            .map(|(k, v)| format!("{k}={v}"))
            .collect();
        let mk = f.creates.as_ref().map(|c| format!(" -> {c}")).unwrap_or_default();
        println!("    {:2}. {:<10}{}  {}", i + 1, f.name(), mk, ps.join(", "));
    }
    for e in &d.others {
        println!("component      : {} ({} items)", e.component.as_deref().unwrap_or("?"), replay::Replay::order_of(e).len());
    }
    println!("parameters     : {} named user params", d.params.len());
    for (n, e) in &d.params {
        println!("    - {n} = {e}");
    }
    Ok(())
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Dump { layer, f3d } => println!("{}", serde_json::to_string(&dump(&layer, &f3d)?)?),
        Cmd::Convert { f3d, out, connect } => {
            // SolidCraft writes the document, and reads the parts' STEP files,
            // in the output's folder
            let dir = std::path::absolute(&out)?.parent().map(|p| p.to_string_lossy().into_owned()).unwrap_or_else(|| ".".into());
            let allow = vec![dir];
            let session = match connect {
                Some(a) => sc::Session::connect(&a, &allow)?,
                None => sc::Session::headless(&allow)?,
            };
            let rep = replay::run::build(&f3d, &out, session).map_err(|e| anyhow::anyhow!(e))?;
            println!("{}", serde_json::to_string_pretty(&serde_json::Value::Object(rep))?);
            println!("\nWrote parametric SolidCraft document: {out}");
        }
        Cmd::Inspect { f3d } => inspect(&f3d)?,
    }
    Ok(())
}
