use anyhow::Result;
use clap::{Parser, Subcommand};
use serde_json::{json, Value};

use f3dconv::{container, neutron, sab};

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
        _ => anyhow::bail!("unknown layer {layer}"),
    })
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Dump { layer, f3d } => println!("{}", serde_json::to_string(&dump(&layer, &f3d)?)?),
    }
    Ok(())
}
