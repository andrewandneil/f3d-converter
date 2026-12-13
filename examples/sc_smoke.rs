//! Drives a headless SolidCraft: a box, its volume, an error.
use serde_json::json;

fn main() {
    let mut s = f3dconv::sc::Session::headless(&[]).expect("start");
    println!("server {}", s.server_version);
    let r = s.cmd("solid.box", json!({"length": 10, "width": 20, "height": 5, "name": null})).expect("box");
    println!("box -> {}", r.to_string().chars().take(160).collect::<String>());
    let m = s.tool("measure", json!({"summary": true})).expect("measure");
    println!("volume {}", m.pointer("/bodies/0/volume_mm3").unwrap_or(&json!(null)));
    println!("bad -> {:?}", s.cmd("solid.no_such_thing", json!({})).err());
}
