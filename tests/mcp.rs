//! Starts `apoe-wgs mcp`, calls every tool on a synthetic sample (read pairs tiled from the
//! built-in GRCh38 window, so APOE e3/e3) and checks the answers.
use serde_json::{Value, json};
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => x }).collect()
}

fn fastq(dir: &std::path::Path) -> (String, String) {
    let w = apoewgs::db::window();
    let (mut a, mut b) = (String::new(), String::new());
    let mut n = 0;
    let mut i = 0;
    while i + 400 <= w.len() {
        let f = &w[i..i + 400];
        n += 1;
        let q = "I".repeat(150);
        a += &format!("@p{n}/1\n{}\n+\n{q}\n", String::from_utf8_lossy(&f[..150]));
        b += &format!("@p{n}/2\n{}\n+\n{q}\n", String::from_utf8_lossy(&rc(&f[250..])));
        i += 7;
    }
    let (p1, p2) = (dir.join("s_R1.fq"), dir.join("s_R2.fq"));
    std::fs::write(&p1, a).unwrap();
    std::fs::write(&p2, b).unwrap();
    (p1.to_string_lossy().into_owned(), p2.to_string_lossy().into_owned())
}

#[test]
fn every_tool_answers() {
    let dir = std::env::temp_dir().join(format!("apoewgs_mcp_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (r1, r2) = fastq(&dir);
    let prefix = dir.join("S").to_string_lossy().into_owned();
    let mut child = Command::new(env!("CARGO_BIN_EXE_apoe-wgs")).arg("mcp").stdin(Stdio::piped()).stdout(Stdio::piped()).spawn().unwrap();
    let mut inp = child.stdin.take().unwrap();
    let mut out = BufReader::new(child.stdout.take().unwrap());
    let mut id = 0;
    let mut call = |method: &str, params: Value| -> Value {
        id += 1;
        writeln!(inp, "{}", json!({"jsonrpc": "2.0", "id": id, "method": method, "params": params})).unwrap();
        let mut l = String::new();
        out.read_line(&mut l).unwrap();
        let v: Value = serde_json::from_str(&l).unwrap();
        assert_eq!(v["id"], id);
        v
    };
    let init = call("initialize", json!({"protocolVersion": "2025-06-18"}));
    assert_eq!(init["result"]["serverInfo"]["name"], "apoe-wgs");
    let tools = call("tools/list", json!({}));
    let names: Vec<String> = tools["result"]["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap().to_string()).collect();
    assert_eq!(names, ["run_start", "run_status", "run_cancel", "result_read", "log_read", "explain", "version"]);
    let tool = |call: &mut dyn FnMut(&str, Value) -> Value, name: &str, args: Value| -> Value {
        let r = call("tools/call", json!({"name": name, "arguments": args}));
        r["result"].clone()
    };
    let st = tool(&mut call, "run_start", json!({"inputs": [r1, r2], "prefix": prefix, "trace": "rs429358,phase"}));
    assert_eq!(st["isError"], false, "{st}");
    let run_id = st["structuredContent"]["run_id"].as_str().unwrap().to_string();
    let mut state = String::new();
    for _ in 0..600 {
        let s = tool(&mut call, "run_status", json!({"run_id": run_id}));
        state = s["structuredContent"]["state"].as_str().unwrap_or("").to_string();
        if state != "running" {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    assert_eq!(state, "finished");
    let r = tool(&mut call, "result_read", json!({"prefix": prefix, "site": "rs7412"}));
    let j = &r["structuredContent"];
    assert_eq!(j["schema"], "genome.apoe.v1");
    assert_eq!(j["apoe"]["call"], "e3/e3");
    assert_eq!(j["sites"].as_array().unwrap().len(), 1);
    assert_eq!(j["sites"][0]["genotype"], "C/C");
    let l = tool(&mut call, "log_read", json!({"prefix": prefix, "kind": "decision"}));
    assert_eq!(l["structuredContent"]["matched"], 17);
    let e = tool(&mut call, "explain", json!({"prefix": prefix, "subject": "rs121918393"}));
    assert!(e["structuredContent"]["decisions"][0]["decision"].is_string(), "{e}");
    let e = tool(&mut call, "explain", json!({"prefix": prefix, "subject": "rs429358"}));
    assert_eq!(e["structuredContent"]["decisions"][0]["decision"], "T/T");
    assert_eq!(e["structuredContent"]["trace"].as_array().unwrap().len(), 1);
    let e = tool(&mut call, "explain", json!({"prefix": prefix, "subject": "APOE"}));
    assert!(e["structuredContent"]["summary"][0].as_str().unwrap().starts_with("APOE: e3/e3"), "{e}");
    let c = tool(&mut call, "run_cancel", json!({"run_id": run_id}));
    assert_eq!(c["structuredContent"]["stopped"], false);
    let v = tool(&mut call, "version", json!({}));
    assert_eq!(v["structuredContent"]["reference"]["sites"][1]["id"], "rs7412");
    let res = call("resources/list", json!({}));
    assert!(res["result"]["resources"].as_array().unwrap().iter().any(|r| r["uri"] == "apoe-wgs://manual/log"));
    drop(inp);
    let _ = child.wait();
    let _ = std::fs::remove_dir_all(&dir);
}
