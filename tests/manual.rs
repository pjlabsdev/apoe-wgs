//! The manual is checked like code: every relative link in README.md, docs/manual and
//! validation/README.md points to a file that exists, and every command of the usage text has a
//! section in the manual.
const ROOT: &str = env!("CARGO_MANIFEST_DIR");

fn links(text: &str) -> Vec<String> {
    let mut v = vec![];
    let mut rest = text;
    while let Some(i) = rest.find("](") {
        let r = &rest[i + 2..];
        let Some(j) = r.find(')') else { break };
        v.push(r[..j].to_string());
        rest = &r[j..];
    }
    v
}

#[test]
fn every_link_resolves() {
    let mut files = vec![format!("{ROOT}/README.md"), format!("{ROOT}/validation/README.md")];
    for e in std::fs::read_dir(format!("{ROOT}/docs/manual")).unwrap() {
        files.push(e.unwrap().path().to_string_lossy().into_owned());
    }
    for f in files.iter().filter(|f| f.ends_with(".md")) {
        let dir = std::path::Path::new(f).parent().unwrap();
        for l in links(&std::fs::read_to_string(f).unwrap()) {
            if l.starts_with("http") || l.starts_with('#') || l.starts_with("mailto:") {
                continue;
            }
            let p = l.split('#').next().unwrap();
            assert!(dir.join(p).exists(), "{f}: link {l} does not resolve");
        }
    }
}

#[test]
fn every_command_has_a_manual_section() {
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_apoe-wgs")).output().unwrap();
    let usage = String::from_utf8_lossy(&o.stdout).to_string() + &String::from_utf8_lossy(&o.stderr);
    let mut manual = String::new();
    for e in std::fs::read_dir(format!("{ROOT}/docs/manual")).unwrap() {
        manual += &std::fs::read_to_string(e.unwrap().path()).unwrap();
    }
    for cmd in ["html", "report", "diag", "mcp", "--trace", "--version"] {
        assert!(usage.contains(&format!(" {cmd}")), "usage lacks {cmd}");
        assert!(manual.contains(&format!("apoe-wgs {cmd}")) || manual.contains(&format!("`{cmd}`")), "manual has no section for {cmd}");
    }
}
