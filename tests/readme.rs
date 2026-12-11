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
    assert_eq!(rows, 14, "README validation tables (six sets, four mixes and four unseen mixes)");
}

/// the stress-test table (thinned copies) shows validation/results/replicates.txt at the default quality
#[test]
fn readme_replicates_match_results() {
    let t = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap().replace("\r\n", "\n");
    let r = std::fs::read_to_string(format!("{ROOT}/validation/results/replicates.txt")).unwrap();
    let get = |d: &str, tool: &str, thr: &str| -> [u64; 3] {
        let l = r.lines().find(|l| l.starts_with(&format!("{d}\t{tool}\t{thr}\t"))).unwrap_or_else(|| panic!("{d} {tool} {thr}"));
        let v: Vec<u64> = l.split('\t').skip(4).map(|f| f.rsplit(' ').next().unwrap().parse().unwrap()).collect();
        [v[0], v[1], v[2]]
    };
    let call = std::fs::read_to_string(format!("{ROOT}/src/call.rs")).unwrap();
    assert!(call.contains("unwrap_or(if joint_on() { 30 } else { 20 })") && t.contains("quality 30 or more"));
    for d in ["15x", "10x", "5x", "3x"] {
        let (a, b) = (get(d, "apoe-wgs", "min_quality 30"), get(d, "bcftools", "min_depth 1"));
        let row = format!("| {d} | {} | {} | {} | {} |", a.iter().sum::<u64>(), a[0] + a[1], a[1], b[1]);
        assert!(t.contains(&row), "README needs the row {row}");
    }
    let w40: u64 = ["15x", "10x", "5x", "3x"].iter().map(|d| get(d, "apoe-wgs", "min_quality 40")[1]).sum();
    assert_eq!(w40, 0, "README says that quality 40 left no wrong call");
}

/// the calibration table shows validation/results/calibration.txt, and no range has more wrong
/// diplotypes than its qualities state
#[test]
fn readme_calibration_matches_results() {
    let t = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap().replace("\r\n", "\n");
    let r = std::fs::read_to_string(format!("{ROOT}/validation/results/calibration.txt")).unwrap();
    let mut rows = 0;
    for l in r.lines().filter(|l| l.starts_with("quality ")) {
        let f: Vec<&str> = l.split('\t').collect();
        let v = |i: usize| f[i].rsplit(' ').next().unwrap();
        let (n, w, obs, stated, exp) = (v(1), v(2), v(3).parse::<f64>().unwrap(), v(6).parse::<f64>().unwrap(), v(7));
        assert!(obs <= stated, "{l}: more wrong diplotypes than stated");
        if f[0] == "quality all" {
            assert!(t.contains(&format!("({w} in all, {:.0} stated)", exp.parse::<f64>().unwrap())) && t.contains(&format!("({} {})", &n[..2], &n[2..])), "README needs the totals of {l}");
        } else {
            let row = format!("| {} | {n} | {w} | {exp} |", f[0].trim_start_matches("quality "));
            assert!(t.contains(&row), "README needs the row {row}");
            rows += 1;
        }
    }
    assert_eq!(rows, 6);
}
