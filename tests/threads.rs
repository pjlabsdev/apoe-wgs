//! Reads of a BAM or CRAM are aligned on several threads, and the text of a BAM header is not
//! parsed. Neither may change a result: TSV and details are the same for one and four threads
//! and with the switches `APOE_PAR_ALIGN=0` and `APOE_FAST_HEADER=0`.

fn run(input: &str, threads: &str, env: &[(&str, &str)], tag: &str) -> (Vec<u8>, Vec<u8>) {
    let dir = env!("CARGO_MANIFEST_DIR");
    let out = std::env::temp_dir().join(format!("apoe-wgs-threads-{}-{tag}", std::process::id()));
    std::fs::create_dir_all(&out).unwrap();
    // the prefix is the same in every run, because the TSV names the sample after it
    let prefix = out.join("s");
    let mut c = std::process::Command::new(env!("CARGO_BIN_EXE_apoe-wgs"));
    c.args([&format!("{dir}/tests/data/{input}"), prefix.to_str().unwrap(), threads]).env("APOE_WGS_NO_UPDATE", "1");
    for (k, v) in env {
        c.env(k, v);
    }
    let o = c.output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let r = (std::fs::read(out.join("s.tsv")).unwrap(), std::fs::read(out.join("s.details.json")).unwrap());
    let _ = std::fs::remove_dir_all(&out);
    r
}

#[test]
fn same_result_for_threads_and_switches() {
    for input in ["pairs.bam", "no_unplaced.bam", "no_unplaced.cram"] {
        let one = run(input, "1", &[], "a");
        assert!(one == run(input, "4", &[], "b"), "{input}: 4 threads differ from 1");
        assert!(one == run(input, "4", &[("APOE_PAR_ALIGN", "0")], "c"), "{input}: APOE_PAR_ALIGN=0 differs");
        assert!(one == run(input, "4", &[("APOE_FAST_HEADER", "0")], "d"), "{input}: APOE_FAST_HEADER=0 differs");
    }
}
