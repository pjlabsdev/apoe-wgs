//! `apoe-wgs mcp`: Model Context Protocol server over stdio (JSON-RPC 2.0, one message per line), so
//! that Claude and other agents can run apoe-wgs and read what it did. It shows the same data as the
//! result files and the run log, never other data, and works only on this computer: it starts the
//! program itself as a child process and reads files, nothing goes over the network.
//! Tools: run_start, run_status, run_cancel (stops a run: the only changing action), result_read,
//! log_read, explain, version. Resources: the manual pages and the files of the runs it started.

use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::io::{BufRead, Write};
use std::process::{Child, Command, Stdio};

const PROTOCOL: &str = "2025-06-18";

/// manual pages, compiled in
pub const PAGES: &[(&str, &str)] = &[
    ("index", include_str!("../docs/manual/README.md")),
    ("run", include_str!("../docs/manual/run.md")),
    ("build-refpack", include_str!("../docs/manual/build-refpack.md")),
    ("extract", include_str!("../docs/manual/extract.md")),
    ("method", include_str!("../docs/manual/method.md")),
    ("output", include_str!("../docs/manual/output.md")),
    ("report", include_str!("../docs/manual/report.md")),
    ("log", include_str!("../docs/manual/log.md")),
    ("mcp", include_str!("../docs/manual/mcp.md")),
    ("diag", include_str!("../docs/manual/diag.md")),
    ("update", include_str!("../docs/manual/update.md")),
    ("switches", include_str!("../docs/manual/switches.md")),
    ("errors", include_str!("../docs/manual/errors.md")),
    ("validate", include_str!("../docs/manual/validate.md")),
];

struct Run {
    prefix: String,
    child: Child,
    cancelled: bool,
}

struct Server {
    runs: BTreeMap<String, Run>,
    next: u64,
}

fn tools() -> Value {
    let s = |props: Value, req: &[&str]| json!({"type": "object", "properties": props, "required": req});
    json!([
        {"name": "run_start", "title": "Start an APOE run",
         "description": "Start apoe-wgs on this computer. inputs = [R1.fq.gz, R2.fq.gz], [reads.fq.gz] or [file.bam|file.cram] (CRAM: GRCh38 and GRCh37 decode with the reference built into the program; give reference only for a CRAM made against another reference). Results and the run log are written to PREFIX.*. Returns a run_id.",
         "inputSchema": s(json!({"inputs": {"type": "array", "items": {"type": "string"}}, "prefix": {"type": "string", "description": "output prefix, e.g. /data/out/SAMPLE"}, "threads": {"type": "integer", "description": "BAM/CRAM decompression threads, or counting threads for two FASTQ files"}, "reference": {"type": "string"}, "trace": {"type": "string", "description": "subjects to follow in detail: rs429358, rs7412, phase, reads"}}), &["inputs", "prefix"]),
         "annotations": {"readOnlyHint": false, "destructiveHint": false, "openWorldHint": false}},
        {"name": "run_status", "title": "Status and progress of a run",
         "description": "State (running, finished, failed, interrupted, cancelled), last step, progress with estimated time left, and the error with its code if the run failed. Give run_id, or prefix for any run with a log.",
         "inputSchema": s(json!({"run_id": {"type": "string"}, "prefix": {"type": "string"}}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "run_cancel", "title": "Stop a run",
         "description": "Stops a run that this server started. Its partial files stay; the log ends without end_run.",
         "inputSchema": s(json!({"run_id": {"type": "string"}}), &["run_id"]),
         "annotations": {"readOnlyHint": false, "destructiveHint": true, "openWorldHint": false}},
        {"name": "result_read", "title": "Read the result",
         "description": "The result of a finished run: PREFIX.json (schema genome.apoe.v1): APOE diplotype (e2/e2 ... e4/e4) with quality, genotypes of rs429358 and rs7412 with reads and GQ, the phase from fragments over both sites. Optional site filter (rsID).",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "site": {"type": "string"}}), &["prefix"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "log_read", "title": "Read and filter the run log",
         "description": "Events of PREFIX.log.jsonl (schema genome.log.v1), filtered by kind (header, begin, end, progress, decision, trace, note, warn, error, end_run), step, text contained, and events after a sequence number. At most limit events (default 200), the last ones when more match.",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "kind": {"type": "string"}, "step": {"type": "string"}, "contains": {"type": "string"}, "after_seq": {"type": "integer"}, "limit": {"type": "integer"}}), &["prefix"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "explain", "title": "Explain a result",
         "description": "Everything the run recorded about one subject: APOE (the diplotype and why), phase (fragments over both sites, likelihood ratio, prior), or a site rsID (genotype, read counts, likelihoods, quality): its decisions with reason and values, trace events and errors.",
         "inputSchema": s(json!({"prefix": {"type": "string"}, "subject": {"type": "string", "description": "APOE, phase, rs429358 or rs7412"}}), &["prefix", "subject"]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}},
        {"name": "version", "title": "Program and panel version",
         "description": "Version and commit of apoe-wgs, the schemas it writes, and its built-in reference (GRCh38 APOE window, anchor 31-mers, genome filter).",
         "inputSchema": s(json!({}), &[]),
         "annotations": {"readOnlyHint": true, "openWorldHint": false}}
    ])
}

fn read_log(prefix: &str) -> Result<Vec<Value>, String> {
    let p = format!("{prefix}.log.jsonl");
    let s = std::fs::read_to_string(&p).map_err(|e| format!("{p}: {e}"))?;
    Ok(s.lines().filter_map(|l| serde_json::from_str(l).ok()).collect())
}

fn str_arg<'a>(a: &'a Value, k: &str) -> Option<&'a str> {
    a.get(k).and_then(|v| v.as_str()).filter(|s| !s.is_empty())
}

impl Server {
    fn status_of(&mut self, run_id: Option<&str>, prefix: Option<&str>) -> Result<Value, String> {
        let (prefix, mut state) = match run_id {
            Some(id) => {
                let r = self.runs.get_mut(id).ok_or(format!("unknown run_id {id}"))?;
                let st = match r.child.try_wait() {
                    Ok(None) => "running",
                    Ok(Some(_)) if r.cancelled => "cancelled",
                    Ok(Some(e)) if e.success() => "finished",
                    Ok(Some(_)) => "failed",
                    Err(_) => "unknown",
                };
                (r.prefix.clone(), Some(st))
            }
            None => (prefix.ok_or("give run_id or prefix")?.to_string(), None),
        };
        let ev = read_log(&prefix).unwrap_or_default();
        let last = |k: &str| ev.iter().rev().find(|e| e["kind"] == k).cloned();
        let err = last("error");
        let end = last("end_run");
        if state.is_none() {
            state = Some(if err.is_some() { "failed" } else if end.is_some() { "finished" } else if ev.is_empty() { "no log" } else { "running or interrupted" });
        }
        let step = ev.iter().rev().find(|e| e["kind"] == "begin" || e["kind"] == "end").map(|e| json!({"step": e["step"], "kind": e["kind"], "t": e["t"]}));
        Ok(json!({"prefix": prefix, "state": state, "progress": last("progress"), "last_step": step, "error": err, "end": end, "events": ev.len()}))
    }

    fn call(&mut self, name: &str, a: &Value) -> Result<Value, String> {
        match name {
            "run_start" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let inputs: Vec<String> = a.get("inputs").and_then(|v| v.as_array()).ok_or("inputs missing")?.iter().filter_map(|x| x.as_str().map(|s| s.to_string())).collect();
                let mut args: Vec<String> = vec![];
                match inputs.len() {
                    1 if inputs[0].to_ascii_lowercase().ends_with(".bam") || inputs[0].to_ascii_lowercase().ends_with(".cram") => {
                        let threads = a.get("threads").and_then(|v| v.as_u64()).unwrap_or(4).to_string();
                        args.extend([inputs[0].clone(), prefix.into(), threads]);
                        if let Some(r) = str_arg(a, "reference") {
                            args.push(r.into());
                        }
                    }
                    1 => args.extend([inputs[0].clone(), prefix.into()]),
                    2 => {
                        let threads = a.get("threads").and_then(|v| v.as_u64()).unwrap_or(4).to_string();
                        args.extend([inputs[0].clone(), inputs[1].clone(), prefix.into(), threads]);
                    }
                    _ => return Err("give two FASTQ files, one FASTQ, or one BAM/CRAM".into()),
                }
                if let Some(t) = str_arg(a, "trace") {
                    args.extend(["--trace".into(), t.into()]);
                }
                let exe = std::env::current_exe().map_err(|e| e.to_string())?;
                let child = Command::new(exe).args(&args).stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::null()).spawn().map_err(|e| e.to_string())?;
                self.next += 1;
                let id = format!("run{}", self.next);
                self.runs.insert(id.clone(), Run { prefix: prefix.into(), child, cancelled: false });
                Ok(json!({"run_id": id, "prefix": prefix, "log": format!("{prefix}.log.jsonl")}))
            }
            "run_status" => self.status_of(str_arg(a, "run_id"), str_arg(a, "prefix")),
            "run_cancel" => {
                let id = str_arg(a, "run_id").ok_or("run_id missing")?;
                let r = self.runs.get_mut(id).ok_or(format!("unknown run_id {id}"))?;
                let was = matches!(r.child.try_wait(), Ok(None));
                if was {
                    r.cancelled = true;
                    let _ = r.child.kill();
                    let _ = r.child.wait();
                }
                Ok(json!({"run_id": id, "stopped": was, "note": if was { "run stopped; partial files stay" } else { "the run had already ended" }}))
            }
            "result_read" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let t = std::fs::read_to_string(format!("{prefix}.json")).map_err(|e| format!("no result for {prefix}: {e}"))?;
                let mut j: Value = serde_json::from_str(&t).map_err(|e| format!("{prefix}.json: {e}"))?;
                if let Some(v) = str_arg(a, "site") {
                    if let Some(arr) = j.get_mut("sites").and_then(|x| x.as_array_mut()) {
                        arr.retain(|x| x["id"] == v);
                    }
                }
                Ok(j)
            }
            "log_read" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let ev = read_log(prefix)?;
                let limit = a.get("limit").and_then(|v| v.as_u64()).unwrap_or(200) as usize;
                let after = a.get("after_seq").and_then(|v| v.as_u64()).unwrap_or(0);
                let (kind, step, contains) = (str_arg(a, "kind"), str_arg(a, "step"), str_arg(a, "contains"));
                let m: Vec<&Value> = ev
                    .iter()
                    .filter(|e| e["seq"].as_u64().unwrap_or(0) > after)
                    .filter(|e| kind.map_or(true, |k| e["kind"] == k))
                    .filter(|e| step.map_or(true, |s| e["step"].as_str().map_or(false, |x| x == s || x.starts_with(&format!("{s} ")))))
                    .filter(|e| contains.map_or(true, |c| e.to_string().contains(c)))
                    .collect();
                let n = m.len();
                Ok(json!({"matched": n, "returned": n.min(limit), "events": m[n.saturating_sub(limit)..]}))
            }
            "explain" => {
                let prefix = str_arg(a, "prefix").ok_or("prefix missing")?;
                let g = str_arg(a, "subject").ok_or("subject missing")?;
                let ev = read_log(prefix)?;
                let key = g.to_ascii_lowercase().replace('-', "");
                let mine = |e: &&Value| {
                    let sub = e["subject"].as_str().unwrap_or("").to_ascii_lowercase().replace('-', "");
                    sub == key || sub.starts_with(&format!("{key} "))
                };
                let decisions: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "decision").filter(mine).collect();
                let traces: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "trace").filter(mine).collect();
                let errors: Vec<&Value> = ev.iter().filter(|e| e["kind"] == "error").collect();
                let result = std::fs::read_to_string(format!("{prefix}.json")).ok().and_then(|t| serde_json::from_str::<Value>(&t).ok()).map(|j| match key.as_str() {
                    "apoe" => j["apoe"].clone(),
                    "phase" => j["phase"].clone(),
                    _ => j["sites"].as_array().and_then(|a| a.iter().find(|x| x["id"].as_str().map(|s| s.to_ascii_lowercase()) == Some(key.clone())).cloned()).unwrap_or(Value::Null),
                });
                if decisions.is_empty() && traces.is_empty() {
                    return Err(format!("nothing recorded about {g}; subjects are APOE, phase, rs429358, rs7412 and the rs numbers of the rare variants"));
                }
                let summary: Vec<String> = decisions.iter().map(|d| format!("{}: {} because {}", d["subject"].as_str().unwrap_or(""), d["decision"].as_str().unwrap_or(""), d["reason"].as_str().unwrap_or(""))).collect();
                Ok(json!({"subject": g, "summary": summary, "decisions": decisions, "trace": traces, "errors": errors, "result": result}))
            }
            "version" => {
                let db = crate::db::Db::load();
                Ok(json!({
                    "tool": "apoe-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": option_env!("APOE_WGS_COMMIT").unwrap_or("unknown"),
                    "log_schema": crate::runlog::SCHEMA, "result_schema": "genome.apoe.v1",
                    "reference": {"window": "GRCh38 chr19:44904001-44911000 (= GRCh37 19:45407258-45414257)", "anchor_31mers": db.anchors.len(),
                              "sites": crate::db::SITES.iter().map(|s| json!({"id": s.id, "pos_grch38": s.pos, "ref": (s.refb as char).to_string(), "alt": (s.alt as char).to_string()})).collect::<Vec<_>>(),
                              "genome_filter": crate::db::genome_filter_on(), "genome_filter_31mers_removed": db.filtered},
                }))
            }
            _ => Err(format!("unknown tool {name}")),
        }
    }

    fn resources(&self) -> Value {
        let mut v: Vec<Value> = PAGES.iter().map(|(n, _)| json!({"uri": format!("apoe-wgs://manual/{n}"), "name": format!("manual: {n}"), "mimeType": "text/markdown"})).collect();
        for (id, r) in &self.runs {
            for (ext, mime) in [("json", "application/json"), ("details.json", "application/json"), ("report.json", "application/json"), ("html", "text/html"), ("tsv", "text/tab-separated-values"), ("log.jsonl", "application/jsonl"), ("log.txt", "text/plain")] {
                let p = format!("{}.{ext}", r.prefix);
                if std::path::Path::new(&p).is_file() {
                    v.push(json!({"uri": format!("file://{}", abs(&p)), "name": format!("{id}: {ext}"), "mimeType": mime}));
                }
            }
        }
        json!(v)
    }

    fn read_resource(&self, uri: &str) -> Result<Value, String> {
        if let Some(n) = uri.strip_prefix("apoe-wgs://manual/") {
            let (_, t) = PAGES.iter().find(|(k, _)| *k == n).ok_or(format!("no manual page {n}"))?;
            return Ok(json!({"contents": [{"uri": uri, "mimeType": "text/markdown", "text": t}]}));
        }
        let p = uri.strip_prefix("file://").ok_or("unknown resource")?;
        // only the result and log files of runs started here
        let ok = self.runs.values().any(|r| {
            let rp = abs(&r.prefix);
            ["json", "details.json", "report.json", "html", "tsv", "log.jsonl", "log.txt"].iter().any(|e| p == format!("{rp}.{e}"))
        });
        if !ok {
            return Err("only the result and log files of runs started by this server can be read".into());
        }
        let t = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
        Ok(json!({"contents": [{"uri": uri, "text": t}]}))
    }

    fn handle(&mut self, m: &Value) -> Option<Value> {
        let id = m.get("id").cloned();
        let method = m["method"].as_str().unwrap_or("");
        let p = &m["params"];
        let res: Result<Value, (i64, String)> = match method {
            "initialize" => Ok(json!({
                "protocolVersion": p["protocolVersion"].as_str().unwrap_or(PROTOCOL),
                "capabilities": {"tools": {"listChanged": false}, "resources": {"listChanged": false}},
                "serverInfo": {"name": "apoe-wgs", "title": "apoe-wgs APOE genotype", "version": env!("CARGO_PKG_VERSION")},
                "instructions": "APOE genotype (rs429358, rs7412, e2/e3/e4 diplotype with read-based phase) from whole-genome sequencing reads on this computer. Start with run_start, follow with run_status, then read result_read and explain (subjects APOE, phase or an rsID). Research use only."
            })),
            "ping" => Ok(json!({})),
            "tools/list" => Ok(json!({"tools": tools()})),
            "tools/call" => {
                let name = p["name"].as_str().unwrap_or("");
                let args = p.get("arguments").cloned().unwrap_or(json!({}));
                Ok(match self.call(name, &args) {
                    Ok(v) => json!({"content": [{"type": "text", "text": serde_json::to_string_pretty(&v).unwrap_or_default()}], "structuredContent": v, "isError": false}),
                    Err(e) => json!({"content": [{"type": "text", "text": e}], "isError": true}),
                })
            }
            "resources/list" => Ok(json!({"resources": self.resources()})),
            "resources/read" => self.read_resource(p["uri"].as_str().unwrap_or("")).map_err(|e| (-32002, e)),
            _ if id.is_none() => return None,
            _ => Err((-32601, format!("method not found: {method}"))),
        };
        let id = id?;
        Some(match res {
            Ok(r) => json!({"jsonrpc": "2.0", "id": id, "result": r}),
            Err((c, e)) => json!({"jsonrpc": "2.0", "id": id, "error": {"code": c, "message": e}}),
        })
    }
}

fn abs(p: &str) -> String {
    let pb = std::path::Path::new(p);
    let full = if pb.is_absolute() { pb.to_path_buf() } else { std::env::current_dir().map(|d| d.join(pb)).unwrap_or(pb.to_path_buf()) };
    full.to_string_lossy().into_owned()
}

pub fn run() {
    let mut s = Server { runs: BTreeMap::new(), next: 0 };
    let stdin = std::io::stdin();
    let mut out = std::io::stdout().lock();
    for line in stdin.lock().lines() {
        let Ok(line) = line else { break };
        if line.trim().is_empty() {
            continue;
        }
        let reply = match serde_json::from_str::<Value>(&line) {
            Ok(Value::Array(batch)) => {
                let r: Vec<Value> = batch.iter().filter_map(|m| s.handle(m)).collect();
                if r.is_empty() { None } else { Some(json!(r)) }
            }
            Ok(m) => s.handle(&m),
            Err(e) => Some(json!({"jsonrpc": "2.0", "id": null, "error": {"code": -32700, "message": format!("parse error: {e}")}})),
        };
        if let Some(r) = reply {
            let _ = writeln!(out, "{r}");
            let _ = out.flush();
        }
    }
    // runs started here end with the server
    for r in s.runs.values_mut() {
        if matches!(r.child.try_wait(), Ok(None)) {
            let _ = r.child.kill();
        }
    }
}

#[cfg(test)]
pub fn tool_names() -> Vec<String> {
    tools().as_array().map(|a| a.iter().filter_map(|t| t["name"].as_str().map(|s| s.to_string())).collect()).unwrap_or_default()
}

#[cfg(test)]
mod tests {
    #[test]
    fn every_tool_has_a_manual_section() {
        let doc = include_str!("../docs/manual/mcp.md");
        for t in super::tool_names() {
            assert!(doc.contains(&format!("## {t}")), "tool {t} missing in docs/manual/mcp.md");
        }
    }
}
