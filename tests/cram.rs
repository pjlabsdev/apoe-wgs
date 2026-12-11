//! A CRAM decodes without reference FASTA through the reference built into the program
//! (refpack.rs) and gives the same reads as with the FASTA. The test file holds 250 records of the
//! 1000 Genomes 30x CRAM of HG02717 (GRCh38 chr19:44,908,550-44,908,950, APOE e2/e4, re-compressed
//! with samtools 1.19); the expected MD5 is that of `apoe-wgs extract` with the GRCh38 FASTA
//! (Homo_sapiens_assembly38.fasta), which is too large for the repository.
use md5::{Digest, Md5};

#[test]
fn cram_without_fasta_gives_the_reads_of_the_fasta() {
    let dir = env!("CARGO_MANIFEST_DIR");
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_apoe-wgs"))
        .args(["extract", &format!("{dir}/tests/data/apoe_hg02717.cram")])
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let md5: String = Md5::digest(&out.stdout).iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(md5, "29c12f1c95d71c6d46ceedea3be0df49");
    assert!(String::from_utf8_lossy(&out.stderr).contains("250 records, 59 pairs, 132 unpaired"));
}
