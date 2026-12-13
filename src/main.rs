use anyhow::Result;
use clap::{Parser, Subcommand};
use serde_json::{json, Value};

use f3dconv::{container, fusion, neutron, sab};

#[derive(Parser)]
#[command(name = "f3dconv", about = "Convert an Autodesk Fusion .f3d to a parametric SolidCraft .sc document")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Internal: dump one decoded layer as JSON (for parity checks)
    #[command(hide = true)]
    Dump { layer: String, f3d: String },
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

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Dump { layer, f3d } => println!("{}", serde_json::to_string(&dump(&layer, &f3d)?)?),
    }
    Ok(())
}
