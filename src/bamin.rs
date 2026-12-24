//! Direct BAM/CRAM input: read the APOE window of chromosome 19 (and, with APOE_WINDOW_ONLY=0, all unplaced unmapped reads)
//! through the index, drop secondary/supplementary records, pair mates by name and hand pairs
//! (sequencing orientation) to the collector; mates whose partner is not in this read set, and
//! single-end reads, go to the collector as single reads. Same read set as
//! `samtools view REGION` + `samtools view '*'` | `view -F 0x900` | collate | fastq.
use crate::reads::Collector;
use ahash::AHashMap;
use noodles::sam::alignment::record::Flags;

pub const GRCH38_CHR19: usize = 58_617_616;
pub const GRCH37_CHR19: usize = 59_128_983;
/// GRCh38 window (1-based, inclusive): the built-in window around APOE (db.rs)
pub const GRCH38_WINDOW: (usize, usize) = (crate::db::OFFSET, crate::db::OFFSET + 6_999);
pub use crate::db::GRCH37_SHIFT;

static ASSEMBLY: std::sync::OnceLock<String> = std::sync::OnceLock::new();

/// the assembly a BAM/CRAM was aligned to (from the length of chromosome 19); "none" for FASTQ
pub fn assembly() -> &'static str {
    ASSEMBLY.get().map_or("none (FASTQ)", |s| s.as_str())
}

/// regions to query for a GRCh38 span, as "name:start-end" strings (1-based, inclusive)
pub fn regions(refs: &[(String, usize)], (start, end): (usize, usize)) -> Vec<String> {
    let mut out = vec![];
    for (name, len) in refs {
        let n = name.as_str();
        if n == "chr19" || n == "19" {
            let (s, e, build) = match *len {
                GRCH38_CHR19 => (start, end, "GRCh38"),
                GRCH37_CHR19 => (start + GRCH37_SHIFT, end + GRCH37_SHIFT, "GRCh37"),
                _ => crate::errors::fail("AW-E019", &format!("chromosome {n} has length {len}, neither GRCh38 ({GRCH38_CHR19}) nor GRCh37 ({GRCH37_CHR19})")),
            };
            let _ = ASSEMBLY.set(build.to_string());
            crate::runlog::decision(
                "reads",
                "reference",
                &format!("{build}, window {n}:{s}-{e}"),
                &format!("length of {n} in the header is {len}"),
                serde_json::json!({"chromosome": n, "length": len, "build": build, "start": s, "end": e}),
            );
            out.push(format!("{n}:{s}-{e}"));
        }
    }
    if out.is_empty() {
        crate::errors::fail("AW-E019", "no chromosome 19 (chr19 or 19) in the header");
    }
    out
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            x => x,
        })
        .collect()
}

/// Only the reads aligned to the APOE window are read. Before (APOE_WINDOW_ONLY=0), the unplaced
/// reads at the end of the file were scanned too. On five 1000 Genomes 30x genomes (84 000 to
/// 347 000 unplaced reads each) not one unplaced read had an anchor 31-mer and the result was
/// byte-identical; on a 70-GB BAM with 30 million unplaced reads the scan took 27 of 27.6 s.
pub fn window_only() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_WINDOW_ONLY").as_deref() != Ok("0"))
}

/// how often an I/O error on the input is retried (env APOE_IO_RETRIES, default 6)
pub fn io_retries() -> u32 {
    std::env::var("APOE_IO_RETRIES").ok().and_then(|v| v.parse().ok()).unwrap_or(6)
}

/// Test hook: env APOE_TEST_IO_FAULT=N makes the first read pass fail once after N records, so
/// that the retry path can be checked without pulling a disk.
fn test_fault(n: u64) -> bool {
    use std::sync::atomic::{AtomicBool, Ordering};
    static FIRED: AtomicBool = AtomicBool::new(false);
    match std::env::var("APOE_TEST_IO_FAULT").ok().and_then(|v| v.parse::<u64>().ok()) {
        Some(at) if n >= at && !FIRED.swap(true, Ordering::SeqCst) => true,
        _ => false,
    }
}

/// pause before retry k (1-based): 5, 10, 20, 40, 80, 160 s, at most 300 s
fn backoff(k: u32) -> u64 {
    if std::env::var("APOE_TEST_IO_FAULT").is_ok() {
        return 1;
    }
    (5u64 << (k.saturating_sub(1)).min(6)).min(300)
}

fn permanent(e: &std::io::Error) -> bool {
    matches!(e.kind(), std::io::ErrorKind::InvalidData | std::io::ErrorKind::InvalidInput)
}

/// bases and qualities in sequencing orientation; 0xFF marks a record without qualities
fn orient(flags: Flags, seq: Vec<u8>, qual: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let mut qual: Vec<u8> = if qual.len() == seq.len() && qual.first() != Some(&0xFF) { qual.to_vec() } else { vec![] };
    if flags.is_reverse_complemented() {
        qual.reverse();
        (revcomp(&seq), qual)
    } else {
        (seq, qual)
    }
}

struct Pairer<'a> {
    open: AHashMap<Vec<u8>, [Option<(Vec<u8>, Vec<u8>)>; 2]>,
    col: &'a mut Collector,
    pub records: u64,
    pub pairs: u64,
    /// mates waiting for their partner: current bytes, and the largest count and bytes seen
    open_bytes: usize,
    pub peak_open: usize,
    pub peak_bytes: usize,
}

impl Pairer<'_> {
    /// what is read of chromosome 19: the window, or the region around it
    fn region(&self) -> (usize, usize) {
        if self.col.only_around() { crate::around::REGION } else { GRCH38_WINDOW }
    }
    fn add(&mut self, name: &[u8], flags: Flags, seq: Vec<u8>, qual: &[u8]) {
        self.records += 1;
        if flags.intersects(Flags::SECONDARY.union(Flags::SUPPLEMENTARY)) {
            return;
        }
        if !flags.is_segmented() {
            let (seq, qual) = orient(flags, seq, qual);
            self.col.add_single(&String::from_utf8_lossy(name), &seq, &qual);
            return;
        }
        let mate = if flags.is_first_segment() { 0 } else if flags.is_last_segment() { 1 } else { return };
        let (seq, qual) = orient(flags, seq, qual);
        let sz = name.len() + seq.len() + qual.len();
        let e = self.open.entry(name.to_vec()).or_insert([None, None]);
        e[mate] = Some((seq, qual));
        self.open_bytes += sz;
        if e[0].is_some() && e[1].is_some() {
            let [a, b] = self.open.remove(name).unwrap();
            let done = |x: &Option<(Vec<u8>, Vec<u8>)>| x.as_ref().map_or(0, |(s, q)| name.len() + s.len() + q.len());
            self.open_bytes -= done(&a) + done(&b);
            let nm = String::from_utf8_lossy(name).into_owned();
            let ((s1, q1), (s2, q2)) = (a.unwrap(), b.unwrap());
            self.col.add(&nm, &s1, &q1, &s2, &q2);
            self.pairs += 1;
        } else if self.open.len() > self.peak_open {
            self.peak_open = self.open.len();
        }
        self.peak_bytes = self.peak_bytes.max(self.open_bytes);
    }
}

/// stream all pairs of an indexed BAM or CRAM into the collector; returns (records seen, pairs, singletons).
/// An I/O error (USB disk dropping out, volume briefly unmounted) does not abort the run: the
/// file is reopened after a pause and reading resumes after the last record already consumed.
/// Records arrive in the same order as in an uninterrupted pass, so results are unchanged.
pub fn stream(path: &str, reference: Option<&str>, threads: usize, col: &mut Collector) -> (u64, u64, usize) {
    // a missing index is a fixable input error, not an I/O fault to retry
    let lc = path.to_ascii_lowercase();
    let cands: Vec<String> = if lc.ends_with(".cram") {
        vec![format!("{path}.crai")]
    } else {
        let stem = path.strip_suffix(".bam").or_else(|| path.strip_suffix(".BAM")).unwrap_or(path);
        vec![format!("{path}.bai"), format!("{path}.csi"), format!("{stem}.bai")]
    };
    if !cands.iter().any(|c| std::path::Path::new(c).is_file()) {
        crate::errors::fail("AW-E013", &format!("{path}: no index ({})", cands.join(", ")));
    }
    col.parallel(threads);
    let mut p = Pairer { open: AHashMap::new(), col, records: 0, pairs: 0, open_bytes: 0, peak_open: 0, peak_bytes: 0 };
    let tries = io_retries();
    let mut attempt = 0;
    let mut last_eof: Option<u64> = None;
    loop {
        let skip = p.records;
        match pass(path, reference, threads, skip, &mut p) {
            Ok(()) => break,
            Err(e) => {
                // nothing read yet and the content is at fault (no index, not a BAM, cut short):
                // a pause does not help
                let eof = e.kind() == std::io::ErrorKind::UnexpectedEof;
                if permanent(&e) || (eof && p.records == 0) {
                    crate::errors::fail("AW-E014", &format!("{path}: not a valid or complete BAM/CRAM with index ({e})"));
                }
                // the same early end at the same record after a reopen: the file itself is cut short
                if eof && last_eof == Some(p.records) {
                    crate::errors::fail("AW-E014", &format!("{path}: file ends early after {} records ({e}); it is truncated or damaged", p.records));
                }
                last_eof = if eof { Some(p.records) } else { None };
                attempt += 1;
                if attempt > tries {
                    crate::errors::fail("AW-E015", &format!("{path}: {e} (gave up after {tries} retries)"));
                }
                let wait = backoff(attempt);
                eprintln!("[input] {path}: I/O error after {} records: {e}; retry {attempt}/{tries} in {wait}s", p.records);
                crate::runlog::warn("reads", &format!("I/O error after {} records: {e}; retry {attempt}/{tries} in {wait}s", p.records));
                std::thread::sleep(std::time::Duration::from_secs(wait));
            }
        }
    }
    eprintln!("[input] mates waiting for their partner: at most {} reads, {:.1} MB of names, bases and qualities", p.peak_open, p.peak_bytes as f64 / 1e6);
    // mates without partner in the read set (partner mapped elsewhere): single reads, by name
    let mut rest: Vec<_> = p.open.drain().collect();
    rest.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    let single = rest.len();
    for (name, m) in rest {
        let nm = String::from_utf8_lossy(&name).into_owned();
        for (s, q) in m.into_iter().flatten() {
            p.col.add_single(&nm, &s, &q);
        }
    }
    p.col.flush();
    (p.records, p.pairs, single)
}

/// the records of the window of a BAM (and its unplaced reads, unless only the window is read)
fn bam_records<R>(mut rd: noodles::bam::io::Reader<R>, path: &str, skip: u64, mut seen: u64, p: &mut Pairer) -> std::io::Result<()>
where
    R: noodles::bgzf::io::BufRead + noodles::bgzf::io::Seek,
{
    use noodles::bam;
    // The header text (thousands of @SQ lines in a WGS BAM) is skipped: the names and lengths
    // of the contigs are read from the binary list behind it, which is what the index and
    // the records refer to (APOE_FAST_HEADER=0: the text is parsed as before).
    let header = if fast_header_on() {
        let mut hr = rd.header_reader();
        if hr.read_magic_number()? != *b"BAM\x01" {
            return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "invalid BAM header"));
        }
        hr.raw_sam_header_reader()?.discard_to_end()?;
        let refs = hr.read_reference_sequences()?;
        noodles::sam::Header::builder().set_reference_sequences(refs).build()
    } else {
        rd.read_header()?
    };
    let refs: Vec<(String, usize)> = header.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get())).collect();
    let regs = regions(&refs, p.region());
    let small = if window_only() && fast_index_on() { bai_of_regions(path, &refs, &regs) } else { None };
    let index = match small { Some(i) => Ok(i), None => bam::fs::read_associated_index(path) }
        .or_else(|_| {
            let alt = path.strip_suffix(".bam").map(|b| format!("{b}.bai")).unwrap_or_default();
            noodles::bam::bai::fs::read(&alt).map(noodles::bam::Index::Bai)
        })
        .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, format!("index .bam.bai/.bai/.csi needed: {e}")))?;
    for reg in regs {
        let region = reg.parse().unwrap();
        for r in rd.query(&header, &index, &region)?.records() {
            let r = r?;
            seen += 1;
            if seen <= skip {
                continue;
            }
            if test_fault(seen) {
                return Err(err("injected test fault (APOE_TEST_IO_FAULT)"));
            }
            let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
            let seq: Vec<u8> = r.sequence().iter().collect();
            p.add(&nm, r.flags(), seq, r.quality_scores().as_ref());
        }
    }
    if window_only() {
        return Ok(());
    }
    for r in rd.query_unmapped(&index)? {
        let r = r?;
        seen += 1;
        if seen <= skip {
            continue;
        }
        if test_fault(seen) {
            return Err(err("injected test fault (APOE_TEST_IO_FAULT)"));
        }
        let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
        let seq: Vec<u8> = r.sequence().iter().collect();
        p.add(&nm, r.flags(), seq, r.quality_scores().as_ref());
    }
    Ok(())
}

fn fast_index_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_FAST_INDEX").as_deref() != Ok("0"))
}

/// The .bai index with only what the regions need. The index of a whole-genome BAM holds about
/// a million bins, and building all of them takes longer than everything else in a run; and
/// the library reads every chunk of the larger bins over a region, also those far behind it.
/// The file is walked once: the other contigs are written as empty, the contigs of the regions
/// keep their bins without the chunks that begin behind the region, and the library reads this
/// smaller index. The records that reach the regions are the same. None (no .bai, or the file
/// is not as expected): the caller reads the whole index as before. Only for the window (the
/// unplaced reads need the whole index).
fn bai_of_regions(path: &str, refs: &[(String, usize)], regs: &[String]) -> Option<noodles::bam::Index> {
    let stem = path.strip_suffix(".bam").or_else(|| path.strip_suffix(".BAM")).unwrap_or(path);
    let file = [format!("{path}.bai"), format!("{stem}.bai")].into_iter().find(|c| std::path::Path::new(c).is_file())?;
    let b = std::fs::read(file).ok()?;
    // contig -> last base of the regions on it (1-based)
    let mut keep: Vec<(usize, usize)> = vec![];
    for r in regs {
        let (name, span) = r.rsplit_once(':')?;
        let end: usize = span.rsplit_once('-')?.1.parse().ok()?;
        let id = refs.iter().position(|(n, _)| n == name)?;
        match keep.iter_mut().find(|k| k.0 == id) {
            Some(k) => k.1 = k.1.max(end),
            None => keep.push((id, end)),
        }
    }
    let u32_at = |o: usize| -> Option<usize> { Some(u32::from_le_bytes(b.get(o..o + 4)?.try_into().ok()?) as usize) };
    let u64_at = |o: usize| -> Option<u64> { Some(u64::from_le_bytes(b.get(o..o + 8)?.try_into().ok()?)) };
    if b.get(..4)? != b"BAI\x01" {
        return None;
    }
    let n_ref = u32_at(4)?;
    if n_ref != refs.len() {
        return None;
    }
    // bins of 16 kb are numbered from LEAF on; META is the bin with the counts, not a real bin
    const LEAF: usize = 4681;
    const META: usize = 37450;
    let mut out = Vec::with_capacity(8 + 8 * n_ref);
    out.extend_from_slice(&b[..8]);
    let mut o = 8;
    for id in 0..n_ref {
        let end = keep.iter().find(|k| k.0 == id).map(|k| k.1);
        let n_bin = u32_at(o)?;
        o += 4;
        // (bin, offset of its chunks, number of chunks)
        let mut bins: Vec<(usize, usize, usize)> = vec![];
        for _ in 0..n_bin {
            let (bin, n_chunk) = (u32_at(o)?, u32_at(o + 4)?);
            if end.is_some() {
                bins.push((bin, o + 8, n_chunk));
            }
            o = o.checked_add(8 + 16 * n_chunk)?;
        }
        let lin = o;
        let n_intv = u32_at(o)?;
        o = o.checked_add(4 + 8 * n_intv)?;
        if o > b.len() {
            return None;
        }
        let Some(end) = end else {
            out.extend_from_slice(&[0u8; 8]);
            continue;
        };
        // Records are sorted by position. A 16-kb bin behind the region holds only records
        // that start behind it, so from the first chunk of such a bin on no record reaches the
        // region: chunks that begin there or later are left out (the library would read each
        // of them and drop every record).
        let last = LEAF + ((end - 1) >> 14);
        let mut stop = u64::MAX;
        for &(bin, at, n) in &bins {
            if bin > last && bin < META {
                for c in 0..n {
                    stop = stop.min(u64_at(at + 16 * c)?);
                }
            }
        }
        let mut kept: Vec<u8> = vec![];
        let mut n_kept = 0u32;
        for &(bin, at, n) in &bins {
            let mut chunks: Vec<u8> = vec![];
            let mut m = 0u32;
            for c in 0..n {
                if bin == META || u64_at(at + 16 * c)? < stop {
                    chunks.extend_from_slice(&b[at + 16 * c..at + 16 * c + 16]);
                    m += 1;
                }
            }
            if m > 0 {
                kept.extend_from_slice(&(bin as u32).to_le_bytes());
                kept.extend_from_slice(&m.to_le_bytes());
                kept.extend_from_slice(&chunks);
                n_kept += 1;
            }
        }
        out.extend_from_slice(&n_kept.to_le_bytes());
        out.extend_from_slice(&kept);
        out.extend_from_slice(&b[lin..o]);
    }
    noodles::bam::bai::io::Reader::new(&out[..]).read_index().ok().map(noodles::bam::Index::Bai)
}

fn fast_header_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_FAST_HEADER").as_deref() != Ok("0"))
}

fn err<E: std::fmt::Display>(e: E) -> std::io::Error {
    std::io::Error::other(e.to_string())
}

/// one pass over regions and unmapped tail; records 1..=skip are read but not handed on
fn pass(path: &str, reference: Option<&str>, threads: usize, skip: u64, p: &mut Pairer) -> std::io::Result<()> {
    let mut seen: u64 = 0;
    let lower = path.to_ascii_lowercase();
    if lower.ends_with(".cram") {
        use noodles::{cram, fasta};
        // without a reference FASTA the reference windows built into the program decode the
        // CRAM (refpack.rs); APOE_BUILTIN_REF=0 restores the old behaviour (FASTA required)
        let builtin = reference.is_none() && std::env::var("APOE_BUILTIN_REF").map_or(true, |v| v != "0");
        let repo = match reference {
            Some(src) => fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(
                fasta::io::indexed_reader::Builder::default().build_from_path(src).unwrap_or_else(|e| crate::errors::fail("AW-E017", &format!("{src}: reference FASTA with .fai index needed ({e})"))),
            )),
            None if builtin => {
                let h = cram::io::reader::Builder::default().build_from_path(path)?.read_header()?;
                crate::refpack::repository(&h).unwrap_or_else(|m| {
                    crate::errors::fail("AW-E017", &format!("{path}: {m}; give the reference FASTA the CRAM was made with"))
                })
            }
            None => Default::default(),
        };
        let mut rd = cram::io::reader::Builder::default().set_reference_sequence_repository(repo).build_from_path(path)?;
        let header = rd.read_header()?;
        let index = cram::fs::read_associated_index(path).map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, format!("index .cram.crai needed: {e}")))?;
        let refs: Vec<(String, usize)> = header.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get())).collect();
        for reg in regions(&refs, p.region()) {
            let region = reg.parse().unwrap();
            for r in rd.query(&header, &index, &region)?.records() {
                let r = r.map_err(|e| std::io::Error::new(e.kind(), format!("{reg}: {e}")))?;
                seen += 1;
                if seen <= skip {
                    continue;
                }
                let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
                if builtin && r.sequence().as_ref().contains(&0) {
                    // the record copies reference bases from outside the built-in windows
                    crate::errors::fail("AW-E017", &format!(
                        "{path}: read {} at {reg} needs reference bases that are not built into apoe-wgs; give the reference FASTA the CRAM was made with",
                        String::from_utf8_lossy(&nm)
                    ));
                }
                p.add(&nm, r.flags(), r.sequence().as_ref().to_vec(), r.quality_scores().as_ref());
            }
        }
        // noodles seeks to the end of the file when the index has no unplaced container,
        // and the read then fails: query the unplaced reads only when the index has them
        let has_unplaced = !window_only() && index.iter().any(|r| r.reference_sequence_id().is_none());
        let unplaced = if has_unplaced { Some(rd.query_unmapped(&header, &index)?) } else { None };
        for r in unplaced.into_iter().flatten() {
            let r = r?;
            seen += 1;
            if seen <= skip {
                continue;
            }
            let nm = r.name().map(|n| n.to_vec()).unwrap_or_default();
            p.add(&nm, r.flags(), r.sequence().as_ref().to_vec(), r.quality_scores().as_ref());
        }
    } else {
        use noodles::{bam, bgzf};
        let f = std::fs::File::open(path)?;
        if window_only() && fast_index_on() {
            // only the window is read: one thread and a small buffer, so that nothing is read
            // or unpacked ahead in a file of many GB
            let rd = bam::io::Reader::from(bgzf::io::Reader::new(std::io::BufReader::with_capacity(256 << 10, f)));
            return bam_records(rd, path, skip, seen, p);
        }
        // multithreaded BGZF decompression over a large read buffer: the unmapped tail of a WGS
        // BAM is several GB, and USB disks like large sequential reads
        let workers = std::num::NonZero::new(threads.clamp(1, 8)).unwrap();
        let rd = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(
            workers,
            std::io::BufReader::with_capacity(8 << 20, f),
        ));
        return bam_records(rd, path, skip, seen, p);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The smaller index gives the same records as the whole one, for windows of several sizes
    /// and places: reads that span 16-kb bins and reads that lie in the larger bins included.
    #[test]
    fn smaller_index_gives_the_same_records() {
        use noodles::sam::alignment::io::Write as _;
        use noodles::{bam, sam};
        let dir = std::env::temp_dir().join(format!("apoe-wgs-bai-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.bam");
        // reads of 100 bases every 37 bases over 1.2 Mb of chr19, each 13th spliced over
        // 20 kb, each 101st over 300 kb (those lie in the larger bins); some on the contigs
        // before and after
        let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000000\n@SQ\tSN:chr19\tLN:58617616\n@SQ\tSN:chr20\tLN:1000000\n");
        let (seq, qual) = ("ACGT".repeat(25), "I".repeat(100));
        let mut n = 0u32;
        let mut line = |text: &mut String, chrom: &str, pos: u32| {
            n += 1;
            let cigar = if n % 101 == 0 { "50M300000N50M" } else if n % 13 == 0 { "50M20000N50M" } else { "100M" };
            text.push_str(&format!("r{n}\t0\t{chrom}\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}\n"));
        };
        for i in 0..2000 {
            line(&mut text, "chr1", 1000 + 97 * i);
        }
        for i in 0..32000 {
            line(&mut text, "chr19", 44_300_000 + 37 * i);
        }
        for i in 0..2000 {
            line(&mut text, "chr20", 1000 + 97 * i);
        }
        let mut sr = sam::io::Reader::new(text.as_bytes());
        let header = sr.read_header().unwrap();
        let mut w = bam::io::Writer::new(std::fs::File::create(&path).unwrap());
        w.write_header(&header).unwrap();
        for r in sr.records() {
            w.write_alignment_record(&header, &r.unwrap()).unwrap();
        }
        w.try_finish().unwrap();
        drop(w);
        let bam::Index::Bai(whole) = bam::fs::index(&path).unwrap() else { panic!("a .bai is expected") };
        let p = path.to_str().unwrap();
        bam::bai::fs::write(format!("{p}.bai"), &whole).unwrap();
        let whole = bam::Index::Bai(whole);
        let refs: Vec<(String, usize)> = header.reference_sequences().iter().map(|(n, m)| (n.to_string(), m.length().get())).collect();
        let names = |index: &bam::Index, reg: &str| -> Vec<Vec<u8>> {
            let mut rd = bam::io::Reader::new(std::fs::File::open(&path).unwrap());
            let header = rd.read_header().unwrap();
            let region = reg.parse().unwrap();
            rd.query(&header, index, &region).unwrap().records().map(|r| r.unwrap().name().unwrap().to_vec()).collect()
        };
        let chunks = |index: &bam::Index| -> usize {
            use noodles::csi::BinningIndex;
            let bam::Index::Bai(i) = index else { unreachable!() };
            let _ = i.min_shift();
            i.reference_sequences().iter().map(|r| r.bins().values().map(|b| b.chunks().len()).sum::<usize>()).sum()
        };
        let n_whole = chunks(&whole);
        for reg in [
            "chr19:44904001-44911000",
            "chr19:44300000-44300100",
            "chr19:44400000-44416384",
            "chr19:44416385-44416385",
            "chr19:44650000-44950000",
            "chr19:45400000-45484000",
            "chr19:45600000-45700000",
            "chr1:1-50000",
            "chr20:100000-190000",
        ] {
            let small = bai_of_regions(p, &refs, &[reg.to_string()]).expect("a smaller index");
            let (a, b) = (names(&whole, reg), names(&small, reg));
            assert_eq!(a, b, "{reg}");
            assert!(!a.is_empty() || reg.starts_with("chr19:456"), "{reg}: no records");
            assert!(chunks(&small) < n_whole, "{reg}: nothing left out");
        }
        // two windows on one contig: the later one decides what is left out
        let two = ["chr19:44400000-44410000".to_string(), "chr19:45000000-45010000".to_string()];
        let small = bai_of_regions(p, &refs, &two).unwrap();
        for reg in &two {
            assert_eq!(names(&whole, reg), names(&small, reg), "{reg}");
        }
        // a file that is not a .bai: the caller reads the index as before
        std::fs::write(format!("{p}.bai"), b"CSI\x01....").unwrap();
        assert!(bai_of_regions(p, &refs, &two).is_none());
        std::fs::remove_dir_all(&dir).ok();
    }
}
