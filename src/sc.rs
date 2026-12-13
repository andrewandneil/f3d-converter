//! A SolidCraft session over MCP: `solidcraft-cli mcp --structured`, one
//! JSON-RPC message per line on stdio. `--structured` makes every tool result
//! carry its reply as data (`structuredContent: {"result", "notes"?}`).

use std::io::{BufRead, BufReader, Write};
use std::path::Path;
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};

use serde_json::{json, Map, Value};

const PROTOCOL: &str = "2025-06-18";

/// A tool or command that SolidCraft refused or that failed; the message is
/// SolidCraft's.
#[derive(Debug, Clone)]
pub struct ScError(pub String);

impl std::fmt::Display for ScError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ScError {}

pub type ScResult<T = Value> = Result<T, ScError>;

/// The `solidcraft-cli` to run: `$SOLIDCRAFT_CLI`, then PATH, then the
/// installed app's.
pub fn find_cli() -> ScResult<String> {
    if let Ok(p) = std::env::var("SOLIDCRAFT_CLI") {
        if !p.is_empty() {
            return Ok(p);
        }
    }
    if let Some(paths) = std::env::var_os("PATH") {
        for d in std::env::split_paths(&paths) {
            let p = d.join("solidcraft-cli");
            if p.is_file() {
                return Ok(p.to_string_lossy().into_owned());
            }
        }
    }
    let home = std::env::var("HOME").unwrap_or_default();
    for p in [
        "/usr/bin/solidcraft-cli".to_string(),
        "/usr/local/bin/solidcraft-cli".into(),
        "/snap/bin/solidcraft.cli".into(),
        format!("{home}/.local/bin/solidcraft-cli"),
        "/Applications/SolidCraft.app/Contents/MacOS/solidcraft-cli".into(),
    ] {
        if Path::new(&p).is_file() {
            return Ok(p);
        }
    }
    Err(ScError("solidcraft-cli not found: install SolidCraft or set SOLIDCRAFT_CLI".into()))
}

pub struct Session {
    child: Child,
    stdin: Option<ChildStdin>,
    stdout: BufReader<ChildStdout>,
    next: u64,
    pub server_version: String,
    /// the notes of the last call
    pub notes: Vec<String>,
    /// `$F3DCONV_CMDLOG`: every tool call, one JSON line each
    log: Option<std::fs::File>,
}

impl Session {
    /// A session on its own headless SolidCraft, allowed to read and write
    /// under `allow` (and the working directory).
    pub fn headless(allow: &[String]) -> ScResult<Session> {
        let mut args = vec!["--headless".to_string()];
        let cwd = std::env::current_dir().map(|p| p.to_string_lossy().into_owned()).unwrap_or_else(|_| ".".into());
        for p in std::iter::once(&cwd).chain(allow.iter()) {
            args.push("--allow-path".into());
            args.push(p.clone());
        }
        Session::start(&args)
    }

    /// A session on a running SolidCraft window (its control channel).
    pub fn connect(address: &str, allow: &[String]) -> ScResult<Session> {
        let mut args = vec!["--connect".to_string(), address.to_string()];
        for p in allow {
            args.push("--allow-path".into());
            args.push(p.clone());
        }
        Session::start(&args)
    }

    fn start(args: &[String]) -> ScResult<Session> {
        let cli = find_cli()?;
        let mut child = Command::new(&cli)
            .arg("mcp")
            .arg("--structured")
            .args(args)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .map_err(|e| ScError(format!("cannot start {cli}: {e}")))?;
        let stdin = child.stdin.take();
        let stdout = BufReader::new(child.stdout.take().unwrap());
        let log = std::env::var("F3DCONV_CMDLOG")
            .ok()
            .filter(|p| !p.is_empty())
            .and_then(|p| std::fs::OpenOptions::new().create(true).append(true).open(p).ok());
        let mut s = Session { child, stdin, stdout, next: 0, server_version: String::new(), notes: vec![], log };
        let init = s.rpc(
            "initialize",
            json!({"protocolVersion": PROTOCOL, "capabilities": {}, "clientInfo": {"name": "f3dconv", "version": env!("CARGO_PKG_VERSION")}}),
        )?;
        s.server_version = init.pointer("/serverInfo/version").and_then(|v| v.as_str()).unwrap_or("").to_string();
        s.send(&json!({"jsonrpc": "2.0", "method": "notifications/initialized"}))?;
        Ok(s)
    }

    fn send(&mut self, msg: &Value) -> ScResult<()> {
        let w = self.stdin.as_mut().ok_or_else(|| ScError("the SolidCraft MCP server has no input".into()))?;
        let mut line = serde_json::to_string(msg).unwrap();
        line.push('\n');
        w.write_all(line.as_bytes()).and_then(|_| w.flush()).map_err(|e| ScError(format!("the SolidCraft MCP server: {e}")))
    }

    fn rpc(&mut self, method: &str, params: Value) -> ScResult {
        self.next += 1;
        let n = self.next;
        self.send(&json!({"jsonrpc": "2.0", "id": n, "method": method, "params": params}))?;
        let mut line = String::new();
        loop {
            line.clear();
            let k = self.stdout.read_line(&mut line).map_err(|e| ScError(format!("the SolidCraft MCP server: {e}")))?;
            if k == 0 {
                return Err(ScError("the SolidCraft MCP server exited".into()));
            }
            let Ok(msg) = serde_json::from_str::<Value>(&line) else { continue };
            if msg.get("id").and_then(|v| v.as_u64()) != Some(n) {
                continue;
            }
            if let Some(err) = msg.get("error") {
                let m = err.get("message").and_then(|m| m.as_str()).map(str::to_string).unwrap_or_else(|| err.to_string());
                return Err(ScError(m));
            }
            return Ok(msg.get("result").cloned().unwrap_or_else(|| json!({})));
        }
    }

    /// An MCP tool by name; null arguments are left out.
    pub fn tool(&mut self, name: &str, args: Value) -> ScResult {
        let args = drop_nulls(args);
        let r = self.rpc("tools/call", json!({"name": name, "arguments": args}));
        if let Some(f) = self.log.as_mut() {
            let err = r.as_ref().map(|r| r.get("isError").and_then(|v| v.as_bool()).unwrap_or(false)).unwrap_or(true);
            let _ = writeln!(f, "{}", json!({"tool": name, "args": args, "err": err}));
        }
        let r = r?;
        let is_err = r.get("isError").and_then(|v| v.as_bool()).unwrap_or(false);
        if r.get("structuredContent").is_none() && !is_err {
            return Err(ScError(format!(
                "solidcraft-cli {} sends no structured results (`mcp --structured` needs a newer SolidCraft)",
                self.server_version
            )));
        }
        let data = r.get("structuredContent").cloned().unwrap_or(Value::Null);
        let result = data.get("result").cloned().unwrap_or(Value::Null);
        self.notes = data
            .get("notes")
            .and_then(|n| n.as_array())
            .map(|a| a.iter().map(|x| x.as_str().map(str::to_string).unwrap_or_else(|| x.to_string())).collect())
            .unwrap_or_default();
        if is_err {
            let msg = match &result {
                Value::String(s) => s.clone(),
                v => serde_json::to_string(v).unwrap(),
            };
            return Err(ScError(format!("{name}: {msg}")));
        }
        Ok(result)
    }

    /// An engine command by id (`solid.extrude`); null parameters are left out.
    pub fn cmd(&mut self, id: &str, params: Value) -> ScResult {
        self.tool("execute", json!({"command": id, "params": drop_nulls(params)}))
    }

    pub fn close(&mut self) {
        drop(self.stdin.take());
        let t = std::time::Instant::now();
        while t.elapsed() < std::time::Duration::from_secs(10) {
            if let Ok(Some(_)) = self.child.try_wait() {
                return;
            }
            std::thread::sleep(std::time::Duration::from_millis(20));
        }
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

impl Drop for Session {
    fn drop(&mut self) {
        if self.stdin.is_some() {
            self.close();
        }
    }
}

/// A params object without its null members (Python drops `None` values).
/// A command's parameters as the Python bindings send them: no nulls, and a
/// parameter named after a Python keyword spelled as SolidCraft names it
/// (`from_` is `from`).
fn drop_nulls(v: Value) -> Value {
    const KW: &[&str] = &["from_", "in_", "is_", "as_", "and_", "or_", "not_", "if_", "else_", "for_", "with_", "lambda_", "global_", "import_", "class_", "def_", "return_", "pass_", "raise_", "del_", "try_", "while_"];
    match v {
        Value::Object(m) => Value::Object(
            m.into_iter()
                .filter(|(_, v)| !v.is_null())
                .map(|(k, v)| if KW.contains(&k.as_str()) { (k[..k.len() - 1].to_string(), v) } else { (k, v) })
                .collect::<Map<String, Value>>(),
        ),
        v => v,
    }
}
