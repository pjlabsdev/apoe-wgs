//! The result page has the tabs "Result / Details" and the language switch, both working without
//! JavaScript (radio fields and CSS, e.g. in the macOS preview), and a figure for every core result.
//! The measurements behind it are in PREFIX.details.json.
use std::process::Command;

#[test]
fn page_with_details_tab_figures_and_switches_without_script() {
    let dir = std::env::temp_dir().join(format!("apoewgs_page_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let d = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/");
    let out = dir.join("p");
    let o = Command::new(env!("CARGO_BIN_EXE_apoe-wgs")).arg(format!("{d}no_unplaced.bam")).arg(&out).env("APOE_WGS_NO_UPDATE", "1").output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let p = out.to_str().unwrap();
    let j: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(format!("{p}.json")).unwrap()).unwrap();
    assert_eq!(j["schema"], "genome.apoe.v1");
    assert_eq!(j["apoe"]["call"], "e2/e4");
    assert_eq!(j["phase"]["decided_by"], "reads");
    let det: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(format!("{p}.details.json")).unwrap()).unwrap();
    assert_eq!(det["schema"], "genome.apoe.details.v1");
    assert_eq!(det["window"]["depth"].as_array().unwrap().len(), 140, "7000 bases in bins of 50");
    assert_eq!(det["window"]["exons"].as_array().unwrap().len(), 4);
    assert_eq!(det["qualities"].as_array().unwrap().len(), 2);
    // reads used per site: the sum over the base-quality histogram is the depth of the result
    for k in 0..2 {
        let n: u64 = det["qualities"][k]["by_quality"].as_array().unwrap().iter().map(|r| r[1].as_u64().unwrap() + r[2].as_u64().unwrap() + r[3].as_u64().unwrap()).sum();
        assert_eq!(n, j["sites"][k]["depth"].as_u64().unwrap());
    }
    let h = std::fs::read_to_string(format!("{p}.html")).unwrap();
    for id in ["L-de", "L-en", "T-r", "T-d"] {
        assert_eq!(h.matches(&format!("id=\"{id}\"")).count(), 1, "{id}");
        assert!(h.contains(&format!("for=\"{id}\"")), "label for {id}");
    }
    for css in ["body:has(#L-de:checked) main.l-en", "body:has(#L-en:checked) main.l-de", "body:has(#T-r:checked) section.tab-d", "body:has(#T-d:checked) section.tab-r"] {
        assert!(h.contains(css), "{css}");
    }
    assert!(!h.contains("<button"), "no switch that needs a script");
    assert_eq!(h.matches("<section class=\"tab-d\">").count(), 2, "details tab in both languages");
    // figures per language: reads per allele, phase, gene map, base quality at both sites
    assert_eq!(h.matches("<svg").count() / 2, 5);
    // matrix of the nine genotype pairs in the details tab: every diplotype once per language, the result outlined
    assert_eq!(h.matches("<table class=\"mx mx2\">").count(), 2);
    for d in ["ε2/ε2", "ε2/ε3", "ε3/ε3", "ε3/ε4", "ε4/ε4", "ε2/ε4", "ε1/ε3", "ε1/ε2", "ε1/ε4", "ε1/ε1"] {
        assert_eq!(h.matches(&format!("<span class=\"dx\">{d}")).count() + h.matches(&format!("<span class=\"dx on\">{d}")).count(), 2, "{d}");
    }
    assert_eq!(h.matches("<td class=\"hit\">").count(), 2);
    assert_eq!(h.matches("<span class=\"dx on\">ε2/ε4").count(), 2);
    // rare variants: all seven in the JSON and as a table in both languages
    assert_eq!(j["rare_variants"].as_array().unwrap().len(), 7);
    assert_eq!(h.matches("rs121918393").count(), 4, "per language one table row and one decision in the details tab");
    assert!(h.contains("Seltene Varianten in APOE") && h.contains("Rare variants in APOE"));
    let post = det["posterior"].as_array().unwrap();
    assert_eq!(post.len(), 10);
    assert!((post.iter().map(|x| x["probability"].as_f64().unwrap()).sum::<f64>() - 1.0).abs() < 1e-6);
    for want in ["ε2/ε4", "Reads je Allel", "Reads per allele", "Phase: Fragmente über beiden Stellen", "APOE gene and read depth", "Basenqualität je Allel", "Entscheidungen des Programms", "Decisions of the program", "Parameter des Laufs", "Bedeutung", "Meaning"] {
        assert!(h.contains(want), "{want} missing");
    }
    assert!(!h.contains("{ $") && !h.contains("[why") && !h.contains("[mean"), "unresolved message");
    assert!(h.contains("no_unplaced.bam <span class=\"nw\">·&nbsp;GRCh38</span> <span class=\"nw\">·&nbsp;Referenz: eingebaut</span>"), "input line (de)");
    let _ = std::fs::remove_dir_all(&dir);
}

/// the same reads as BAM and as CRAM (without FASTA) give the same result
#[test]
fn bam_and_cram_give_the_same_result() {
    let dir = std::env::temp_dir().join(format!("apoewgs_same_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let d = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/");
    let want = std::fs::read_to_string(format!("{d}no_unplaced.expected.tsv")).unwrap();
    // grch37.cram: the same reads moved to GRCh37 places (the APOE window is base-identical in both)
    for f in ["no_unplaced.bam", "no_unplaced.cram", "grch37.cram"] {
        let out = dir.join("x");
        let o = Command::new(env!("CARGO_BIN_EXE_apoe-wgs")).arg(format!("{d}{f}")).arg(&out).arg("3").env("APOE_WGS_NO_UPDATE", "1").output().unwrap();
        assert!(o.status.success(), "{f}: {}", String::from_utf8_lossy(&o.stderr));
        let t = std::fs::read_to_string(dir.join("x.tsv")).unwrap();
        let row: Vec<&str> = t.lines().nth(1).unwrap().split('\t').skip(1).collect();
        assert_eq!(row.join("\t") + "\n", want, "{f}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// paired FASTQ and a BAM with exactly the same pairs give the same result
#[test]
fn fastq_and_bam_give_the_same_result() {
    let dir = std::env::temp_dir().join(format!("apoewgs_fq_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let d = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/");
    let want = std::fs::read_to_string(format!("{d}pairs.expected.tsv")).unwrap();
    let runs: [Vec<String>; 2] = [vec![format!("{d}pairs_R1.fq.gz"), format!("{d}pairs_R2.fq.gz")], vec![format!("{d}pairs.bam")]];
    for args in runs {
        let o = Command::new(env!("CARGO_BIN_EXE_apoe-wgs")).args(&args).arg(dir.join("x")).arg("2").env("APOE_WGS_NO_UPDATE", "1").output().unwrap();
        assert!(o.status.success(), "{args:?}: {}", String::from_utf8_lossy(&o.stderr));
        let t = std::fs::read_to_string(dir.join("x.tsv")).unwrap();
        let row: Vec<&str> = t.lines().nth(1).unwrap().split('\t').skip(1).collect();
        assert_eq!(row.join("\t") + "\n", want, "{args:?}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
