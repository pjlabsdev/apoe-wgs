//! The validation table in README.md must show the numbers in validation/results, so that no old
//! number stays behind after a new measurement.
const ROOT: &str = env!("CARGO_MANIFEST_DIR");

/// value after `key` in the line of `tool` in a apoe-wgs-validate result file
fn res(file: &str, tool: &str, key: &str) -> String {
    let t = std::fs::read_to_string(format!("{ROOT}/validation/results/{file}.txt")).unwrap();
    let line = t.lines().find(|l| l.starts_with(&format!("{tool}\t"))).unwrap_or_else(|| panic!("{file}: no {tool}"));
    let f = line.split('\t').find(|f| f.starts_with(&format!("{key} "))).unwrap_or_else(|| panic!("{file}: {tool} has no {key}"));
    f[key.len() + 1..].to_string()
}

#[test]
fn readme_table_matches_results() {
    let t = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap().replace("\r\n", "\n");
    let mut rows = 0;
    for l in t.lines().filter(|l| l.starts_with("| ") && !l.starts_with("| id ")) {
        let c: Vec<&str> = l.trim_matches('|').split('|').map(|x| x.trim()).collect();
        if c.len() != 7 || !std::path::Path::new(&format!("{ROOT}/validation/results/{}.txt", c[0])).exists() {
            continue;
        }
        let want = [res(c[0], "apoe-wgs", "n"), res(c[0], "apoe-wgs", "right"), res(c[0], "apoe-wgs", "wrong"), res(c[0], "apoe-wgs", "uncertain"), res(c[0], "bcftools", "right"), res(c[0], "bcftools", "wrong")];
        assert_eq!(c[1..].to_vec(), want.iter().map(|s| s.as_str()).collect::<Vec<_>>(), "README row {}", c[0]);
        rows += 1;
    }
    assert_eq!(rows, 6, "README validation table");
}
