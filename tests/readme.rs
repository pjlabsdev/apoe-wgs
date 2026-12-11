//! The copy-number tables in README.md must show the numbers in validation/results, so that no old
//! number stays behind after a new measurement.
const ROOT: &str = env!("CARGO_MANIFEST_DIR");

/// value after `key` in the line of `tool` in a apoe-wgs-validate result file
fn res(file: &str, tool: &str, key: &str) -> String {
    let t = std::fs::read_to_string(format!("{ROOT}/validation/results/{file}")).unwrap();
    let line = t.lines().find(|l| l.starts_with(&format!("{tool}\t"))).unwrap_or_else(|| panic!("{file}: no {tool}"));
    let f = line.split('\t').find(|f| f.starts_with(&format!("{key} "))).unwrap_or_else(|| panic!("{file}: {tool} has no {key}"));
    let v = f[key.len() + 1..].to_string();
    // "CI95 covers 143/145" -> 143
    v.split('/').next().unwrap().trim_start_matches('+').to_string()
}

/// the cells of the README row `row` in the table whose header starts with `table`
fn row(table: &str, row: &str) -> Vec<String> {
    let t = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap();
    let i = t.find(&format!("| {table}")).unwrap_or_else(|| panic!("README: no table {table}"));
    let line = t[i..].lines().find(|l| l.starts_with(&format!("| {row} |"))).unwrap_or_else(|| panic!("README {table}: no row {row}"));
    line.trim_matches('|').split('|').skip(1).map(|c| c.trim().replace('−', "-")).collect()
}

#[test]
fn readme_tables_match_results() {
    let sets = [("145 check samples", "check.txt"), ("78 development samples", "dev.txt"), ("57 unseen samples", "unseen.txt")];
    let tools = ["apoe-wgs KIV-2", "KILDA KIV-2"];
    for (table, file) in sets {
        for (r, key) in [("mean absolute error", "MAE"), ("within 1 copy", "within 1"), ("within 2 copies", "within 2")] {
            let cells = row(table, r);
            for (k, tool) in tools.iter().enumerate() {
                assert_eq!(cells[k], res(file, tool, key), "README {table} / {r} / {tool}");
            }
        }
        let t = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap();
        if t[t.find(&format!("| {table}")).unwrap()..].lines().take(8).any(|l| l.starts_with("| median error |")) {
            let cells = row(table, "median error");
            for (k, tool) in tools.iter().enumerate() {
                assert_eq!(cells[k], res(file, tool, "median error"), "README {table} / median / {tool}");
            }
        }
        assert_eq!(row(table, "95 % interval covers the truth")[0], res(file, "apoe-wgs KIV-2", "CI95 covers"), "README {table} / interval");
    }
}
