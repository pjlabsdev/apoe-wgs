//! Input errors end with their stable code, without retries.
use std::process::Command;

#[test]
fn bam_without_index_is_e013() {
    let dir = std::env::temp_dir().join(format!("apoewgs_err_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let bam = dir.join("x.bam");
    std::fs::write(&bam, b"not really a bam").unwrap();
    let t = std::time::Instant::now();
    let o = Command::new(env!("CARGO_BIN_EXE_apoe-wgs")).arg(&bam).arg(dir.join("out")).output().unwrap();
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("AW-E013"));
    assert!(t.elapsed().as_secs() < 5, "no retries for a missing index");
    let log = std::fs::read_to_string(dir.join("out.log.jsonl")).unwrap();
    assert!(log.lines().last().unwrap().contains("\"code\":\"AW-E013\""));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn missing_fastq_is_e010() {
    let dir = std::env::temp_dir().join(format!("apoewgs_err2_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_apoe-wgs")).arg(dir.join("no_R1.fq.gz")).arg(dir.join("no_R2.fq.gz")).arg(dir.join("out")).output().unwrap();
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("AW-E010"));
    let _ = std::fs::remove_dir_all(&dir);
}
