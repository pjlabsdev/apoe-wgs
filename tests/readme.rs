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
/// diplotypes than its qualities state (below quality 20 within the 95 % interval)
#[test]
fn readme_calibration_matches_results() {
    let t = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap().replace("\r\n", "\n");
    let r = std::fs::read_to_string(format!("{ROOT}/validation/results/calibration.txt")).unwrap();
    let mut rows = 0;
    for l in r.lines().filter(|l| l.starts_with("quality ")) {
        let f: Vec<&str> = l.split('\t').collect();
        let v = |i: usize| f[i].rsplit(' ').next().unwrap();
        let (n, w, obs, stated, exp) = (v(1), v(2), v(3).parse::<f64>().unwrap(), v(6).parse::<f64>().unwrap(), v(7));
        let low = v(4).parse::<f64>().unwrap();
        assert!(low <= stated && (obs <= stated || ["quality 0-9", "quality 10-19"].contains(&f[0])), "{l}: more wrong diplotypes than stated");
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

/// the table of the other callers shows validation/results/callers/DEPTH.txt
#[test]
fn readme_callers_match_results() {
    let t = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap().replace("\r\n", "\n");
    let mut rows = 0;
    for (tool, rules) in [("apoe-wgs", &["as_called"][..]), ("bcftools", &["as_called"]), ("gatk", &["as_called", "quality_20", "quality_30"]), ("freebayes", &["as_called", "quality_20", "quality_30"])] {
        for rule in rules {
            let cells: Vec<String> = ["30x", "15x", "10x", "5x"]
                .iter()
                .map(|d| {
                    let r = std::fs::read_to_string(format!("{ROOT}/validation/results/callers/{d}.txt")).unwrap();
                    let l = r.lines().find(|l| l.starts_with(&format!("{tool}\t{rule}\t"))).unwrap_or_else(|| panic!("{d}: {tool} {rule}"));
                    let v: Vec<&str> = l.split('\t').skip(3).map(|f| f.rsplit(' ').next().unwrap()).collect();
                    format!("{} / {} / {}", v[0], v[1], v[2])
                })
                .collect();
            let want = format!("| {tool} | {rule} | {} |", cells.join(" | "));
            assert!(t.contains(&want), "README lacks {want:?}");
            rows += 1;
        }
    }
    assert_eq!(rows, 8);
    // the text: all agree at 30x and on the unseen set, apoe-wgs without a wrong call
    for d in ["30x", "unseen", "15x", "10x", "5x"] {
        let r = std::fs::read_to_string(format!("{ROOT}/validation/results/callers/{d}.txt")).unwrap();
        for l in r.lines().filter(|l| !l.starts_with('#') && !l.starts_with("wrong")) {
            assert!(!(d == "30x" || d == "unseen" || l.starts_with("apoe-wgs")) || l.contains("\twrong 0\t"), "{d}: {l}");
            assert!(!(d == "30x" || d == "unseen") || l.contains("\tno_call 0"), "{d}: {l}");
        }
    }
}

/// the table of the other callers on the thinned copies shows validation/results/replicates_callers.txt
#[test]
fn readme_replicates_callers_match_results() {
    let t = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap().replace("\r\n", "\n");
    let r = std::fs::read_to_string(format!("{ROOT}/validation/results/replicates_callers.txt")).unwrap();
    let get = |d: &str, tool: &str, rule: &str| -> [u64; 3] {
        let l = r.lines().find(|l| l.starts_with(&format!("{d}\t{tool}\t{rule}\t"))).unwrap_or_else(|| panic!("{d} {tool} {rule}"));
        let v: Vec<u64> = l.split('\t').skip(3).map(|f| f.rsplit(' ').next().unwrap().parse().unwrap()).collect();
        [v[0], v[1], v[2]]
    };
    for tool in ["freebayes", "gatk"] {
        for rule in ["as_called", "quality_20", "quality_30"] {
            let cells: Vec<String> = ["15x", "10x", "5x", "3x"].iter().map(|d| format!("{} / {}", get(d, tool, rule)[1], get(d, tool, rule)[2])).collect();
            let want = format!("| {tool} | {rule} | {} | {} |", get("15x", tool, rule)[0], cells.join(" | "));
            assert!(t.contains(&want), "README lacks {want:?}");
        }
    }
    // the text: GATK with quality 20 without a wrong call in 1 776 copies; shares at quality 30
    let d = ["15x", "10x", "5x", "3x"];
    assert_eq!(d.iter().map(|d| get(d, "gatk", "quality_20")[2]).sum::<u64>(), 0);
    assert_eq!(d.iter().map(|d| get(d, "gatk", "quality_20")[0]).sum::<u64>(), 1776);
    let pct = |x: &str| (100.0 * get(x, "gatk", "quality_30")[1] as f64 / get(x, "gatk", "quality_30")[0] as f64).round() as u64;
    assert_eq!((pct("10x"), pct("5x")), (82, 11));
    let own = |d: &str| {
        let r = std::fs::read_to_string(format!("{ROOT}/validation/results/replicates.txt")).unwrap();
        let l = r.lines().find(|l| l.starts_with(&format!("{d}\tapoe-wgs\tmin_quality 30\t"))).unwrap().to_string();
        (100.0 * l.split('\t').nth(4).unwrap().trim_start_matches("right ").parse::<f64>().unwrap() / 4440.0).round() as u64
    };
    assert!(t.contains(&format!("10x 82 % against {} %, 5x 11 % against {} %", own("10x"), own("5x"))));
    assert!(t.contains(&format!("{} % of the copies at 10x and {} % at 5x", own("10x"), own("5x"))));
}

/// the table and the text on the number of e4 alleles show validation/results/e4
#[test]
fn readme_e4_count_matches_results() {
    let t = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap().replace("\r\n", "\n");
    let get = |file: &str, row: &str| -> [u64; 3] {
        let r = std::fs::read_to_string(format!("{ROOT}/validation/results/e4/{file}.txt")).unwrap();
        let l = r.lines().find(|l| l.starts_with(&format!("{row}\t"))).unwrap_or_else(|| panic!("{file} {row}"));
        let v: Vec<u64> = l.split('\t').rev().take(3).map(|f| f.rsplit(' ').next().unwrap().parse().unwrap()).collect();
        [v[2], v[1], v[0]]
    };
    let mut wrong = 0;
    for d in ["15x", "10x", "5x", "3x"] {
        let (dp, ec, bc) = (get("replicates", &format!("{d}\tapoe-wgs diplotype")), get("replicates", &format!("{d}\tapoe-wgs e4_count")), get("replicates", &format!("{d}\tbcftools e4_count")));
        let want = format!("| {d} | {} | {} | {} | {} | {} |", ec.iter().sum::<u64>(), dp[0] + dp[1], ec[0] + ec[1], ec[1], bc[1]);
        assert!(t.contains(&want), "README lacks {want:?}");
        wrong += ec[1];
    }
    assert_eq!(wrong, 0, "README: no certain e4 count is wrong");
    // the one thinned set per genome, and every other set: no wrong count of apoe-wgs anywhere
    let want = format!("{} of 222 genomes at 10x (diplotype {}) and for {} at 5x (diplotype {}), all right", get("10x", "apoe-wgs e4_count")[0], get("10x", "apoe-wgs diplotype")[0], get("5x", "apoe-wgs e4_count")[0], get("5x", "apoe-wgs diplotype")[0]);
    assert!(t.replace('\n', " ").contains(&want), "README lacks {want:?}");
    // certain wrong counts of all sets: two simulated e2/e4 genomes at 5x, and samples with 20 %
    // reads of a second genome below 30x
    let mut sim = 0;
    for e in std::fs::read_dir(format!("{ROOT}/validation/results/e4")).unwrap() {
        let p = e.unwrap().path();
        let name = p.file_name().unwrap().to_string_lossy().to_string();
        let n = std::fs::read_to_string(&p).unwrap().lines().filter(|l| l.starts_with("wrong\tapoe-wgs")).count();
        if name == "sim_5x_e2e4.txt" {
            sim = n;
        } else {
            assert!(n == 0 || ["mix_20_15x.txt", "mix_20_10x.txt", "mix_20_5x.txt"].contains(&name.as_str()), "{name}: {n} wrong counts");
        }
    }
    assert!(sim == 2 && t.contains("two of the simulated ε2/ε4 genomes at 5x"));
}

/// the tables of the mixes at lower depth and of the fourth unseen set
#[test]
fn readme_mixes_and_fourth_unseen_set() {
    let t = std::fs::read_to_string(format!("{ROOT}/README.md")).unwrap().replace("\r\n", "\n");
    let cell = |f: &str| ["right", "wrong", "uncertain"].map(|k| res(f, "apoe-wgs", k)).join(" / ");
    let row = |p: &str, dir: &str| format!("| {} % | {} |", p.trim_start_matches('0'), ["", "_15x", "_10x", "_5x"].map(|d| cell(&format!("{dir}{p}{d}"))).join(" | "));
    for p in ["02", "05", "10", "20"] {
        assert!(t.contains(&row(p, "mix/")), "README lacks {}", row(p, "mix/"));
    }
    let (mut own, mut bcf, mut now) = (0u64, 0u64, 0u64);
    for p in ["05", "10", "20"] {
        assert!(t.contains(&row(p, "unseen2/mix_")), "README lacks {}", row(p, "unseen2/mix_"));
        for d in ["", "_15x", "_10x", "_5x"] {
            let w = res(&format!("unseen2/mix_{p}{d}"), "apoe-wgs", "wrong").parse::<u64>().unwrap();
            assert!(w == 0 || p == "20");
            own += w;
            bcf += res(&format!("unseen2/mix_{p}{d}"), "bcftools", "wrong").parse::<u64>().unwrap();
            now += res(&format!("unseen2_current/mix_{p}{d}"), "apoe-wgs", "wrong").parse::<u64>().unwrap();
        }
    }
    let flat = t.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(flat.contains(&format!("The {own} certain wrong calls all have 20 % foreign reads; bcftools was wrong {bcf} times")), "{own} {bcf}");
    assert!(flat.contains(&format!("is the current version on it: {now} wrong")), "{now}");
    for d in ["30x", "15x", "10x", "5x"] {
        let f = format!("unseen2/{d}");
        let want = format!("| {d} | 815 | {} |", ["right", "wrong", "uncertain"].map(|k| res(&f, "apoe-wgs", k)).join(" | "));
        let l = t.lines().find(|l| l.starts_with(&want)).unwrap_or_else(|| panic!("README lacks {want}"));
        assert!(l.ends_with(&format!("| {} | {} |", res(&format!("version-1.0.0/unseen2_{d}"), "apoe-wgs", "right"), res(&f, "bcftools", "wrong"))), "{l}");
    }
    let old = |pre: &str, ps: &[&str], ds: &[&str]| -> u64 { ps.iter().flat_map(|p| ds.iter().map(move |d| format!("version-1.0.0/{pre}{p}{d}"))).map(|f| res(&f, "apoe-wgs", "wrong").parse::<u64>().unwrap()).sum() };
    let (o1, o2) = (old("mix_", &["02", "05", "10", "20"], &["_15x", "_10x", "_5x"]), old("unseen2_mix_", &["05", "10", "20"], &["", "_15x", "_10x", "_5x"]));
    let low: u64 = ["02", "05", "10", "20"].iter().flat_map(|p| ["15x", "10x", "5x"].map(|d| format!("mix/{p}_{d}"))).map(|f| res(&f, "apoe-wgs", "wrong").parse::<u64>().unwrap()).sum();
    assert!(flat.contains(&format!("Here {low} of these 2 664 results below 30x are certain and wrong (version 1.0.0: {o1},")), "{low} {o1}");
    assert!(flat.contains(&format!("and version 1.0.0 {o2} times")), "{o2}");
    // the fifth unseen set: the frozen version, the version before and the current one
    let sum = |set: &str, tool: &str, k: &str| -> u64 { ["05", "10", "20"].iter().flat_map(|p| ["", "_15x", "_10x", "_5x"].map(|d| format!("{set}/mix_{p}{d}"))).map(|f| res(&f, tool, k).parse::<u64>().unwrap()).sum() };
    let sp = |n: u64| if n >= 1000 { format!("{} {:03}", n / 1000, n % 1000) } else { n.to_string() };
    for d in ["30x", "15x", "10x", "5x"] {
        let want = format!("| {d} | 808 | {} | {} | {} |", ["right", "wrong", "uncertain"].map(|k| res(&format!("hgdp/{d}"), "apoe-wgs", k)).join(" | "), res(&format!("hgdp_before/{d}"), "apoe-wgs", "right"), res(&format!("hgdp/{d}"), "bcftools", "wrong"));
        assert!(t.contains(&want), "README lacks {want}");
        assert_eq!(res(&format!("hgdp_current/{d}"), "apoe-wgs", "wrong"), "0");
    }
    let (w, b) = (sum("hgdp", "apoe-wgs", "wrong"), sum("hgdp_before", "apoe-wgs", "wrong"));
    let want = format!("Of these 4 848 results {w} are certain and wrong (version before: {b}, bcftools: {}). The price: {} are right and certain instead of {}.", sum("hgdp", "bcftools", "wrong"), sp(sum("hgdp", "apoe-wgs", "right")), sp(sum("hgdp_before", "apoe-wgs", "right")));
    assert!(flat.contains(&want), "README lacks {want}");
    let want = format!("and in the mixtures {} right and {} wrong", sp(sum("hgdp_current", "apoe-wgs", "right")), sum("hgdp_current", "apoe-wgs", "wrong"));
    assert!(flat.contains(&want), "README lacks {want}");
    let cur = ["02", "05", "10", "20"].map(|p| res(&format!("trio_mix/{p}"), "apoe-wgs", "right"));
    assert!(flat.contains(&format!("version calls {}, {}, {} and {} of them right and certain", cur[0], cur[1], cur[2], cur[3])));
    assert!(["02", "05", "10", "20"].iter().all(|p| res(&format!("trio_mix/{p}"), "apoe-wgs", "wrong") == "0"));
}
