//! Read input: every read of two FASTQ files, of one FASTQ file (single-end or interleaved) or of
//! the BAM/CRAM read set is placed on the APOE window (align.rs). Fragments (read pairs, or single
//! reads) with at least one placed read are kept with their alignments. Both inputs feed the same
//! collector, so they treat the same reads the same way.
use crate::align::{self, Aln};
use crate::db::{Db, K, kmers2};
use std::io::{BufRead, BufReader, Read};
use std::sync::Arc;

/// a fragment with at least one read on the window: alignments of mate 1 and mate 2 (None: the
/// mate is not on the window or there is no mate)
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Frag {
    pub name: String,
    pub mates: [Option<Aln>; 2],
    pub paired: bool,
}

#[derive(Default, Clone, Copy, Debug, serde::Serialize)]
pub struct Stats {
    /// fragments (read pairs or single reads) and reads seen
    pub fragments: u64,
    pub reads: u64,
    /// reads with an anchor 31-mer, reads aligned with at least the minimum score, reads longer
    /// than align::MAX_LEN that were not aligned
    pub anchored: u64,
    pub aligned: u64,
    pub too_long: u64,
}

pub struct Collected {
    pub stats: Stats,
    pub frags: Vec<Frag>,
    /// what the fragments show at the variants around the window (around.rs)
    pub around: Vec<crate::around::Frag>,
}

/// bytes of the input files read so far, for the progress events
static READ_BYTES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

struct Counting<R>(R);

impl<R: Read> Read for Counting<R> {
    fn read(&mut self, b: &mut [u8]) -> std::io::Result<usize> {
        let n = self.0.read(b)?;
        READ_BYTES.fetch_add(n as u64, std::sync::atomic::Ordering::Relaxed);
        Ok(n)
    }
}

/// progress event every 2 million fragments: bytes read of the input files against their size
struct Progress {
    total: u64,
    since: f64,
}

impl Progress {
    fn new(paths: &[&str]) -> Progress {
        let total = paths.iter().filter(|p| **p != "-").filter_map(|p| std::fs::metadata(p).ok()).map(|m| m.len()).sum();
        Progress { total, since: crate::runlog::secs() }
    }
    fn tick(&self, n: u64) {
        if n % 2_000_000 == 0 && n > 0 {
            let done = READ_BYTES.load(std::sync::atomic::Ordering::Relaxed);
            if self.total > 0 {
                crate::runlog::progress("reads", (done >> 20) as usize, (self.total >> 20).max(1) as usize, self.since);
            } else {
                crate::runlog::note("reads", &format!("{n} fragments so far"));
            }
            eprintln!("[reads] {n} fragments");
        }
    }
}

type Fail = (&'static str, String);

pub struct Collector {
    db: Arc<Db>,
    c: Collected,
    /// `apoe-wgs extract`: every pair goes here as interleaved FASTQ instead of being aligned
    dump: Option<Box<dyn std::io::Write + Send>>,
    /// threads for aligning (BAM/CRAM input; the FASTQ pool has its own workers): with more
    /// than one, fragments wait in `pend` and are aligned in batches
    par: usize,
    pend: Vec<Waiting>,
    /// the 31-mers over the variants around the window, when those are read
    marks: Option<Arc<ahash::AHashMap<u64, crate::around::Mark>>>,
    /// false: only the variants around the window are read (second pass over a BAM or CRAM)
    window: bool,
    /// FASTQ input: tells at once that a read shows none of the 31-mers looked for
    screen: Option<Arc<Screen>>,
}

/// Nearly every read of a whole-genome FASTQ comes from elsewhere. One pass over its 31-mers and a
/// small bit table (two bits per 31-mer) sort it out before the tables of the window and of the
/// variants around it are asked; a read that may show one of their 31-mers goes on as before, so the
/// result is the same. 0.8 million reads: 1.4 s instead of 2.4 s with both look-ups one after the
/// other (1.3 s with the look-up of the window alone). APOE_SCREEN=0: off.
struct Screen(Vec<u64>);

const SCREEN_BITS: u32 = 19;

impl Screen {
    fn new(col: &Collector) -> Option<Arc<Screen>> {
        if std::env::var("APOE_SCREEN").as_deref() == Ok("0") {
            return None;
        }
        let mut t = vec![0u64; 1 << (SCREEN_BITS - 6)];
        for &k in col.db.anchors.keys().chain(col.marks.iter().flat_map(|m| m.keys())) {
            for b in Screen::bits(k) {
                t[b >> 6] |= 1 << (b & 63);
            }
        }
        Some(Arc::new(Screen(t)))
    }

    fn bits(k: u64) -> [usize; 2] {
        let h = k.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        [(h >> (64 - SCREEN_BITS)) as usize, (h >> (64 - 2 * SCREEN_BITS)) as usize & ((1 << SCREEN_BITS) - 1)]
    }

    /// may the read show a 31-mer of the tables (at the positions that place and see look up)
    fn any(&self, s: &[u8]) -> bool {
        if s.len() < K {
            return false;
        }
        let (last, mut hit) = (s.len() - K, false);
        kmers2(s, |i, f, r| {
            if i % align::STRIDE == 0 || i == last {
                hit |= Screen::bits(f.min(r)).iter().all(|&b| self.0[b >> 6] >> (b & 63) & 1 == 1);
            }
        });
        hit
    }
}

/// a fragment waiting for alignment: name, first read, second read (bases and qualities)
type Waiting = (String, Vec<u8>, Vec<u8>, Option<(Vec<u8>, Vec<u8>)>);

/// a fragment after alignment: name, first read, second read (each with its counts)
type Done = (String, (Option<Aln>, [u64; 3]), Option<(Option<Aln>, [u64; 3])>);

/// fragments per batch of the parallel alignment
const PAR_BATCH: usize = 4096;

/// APOE_PAR_ALIGN=0: reads of a BAM or CRAM are aligned one after the other on one thread, as
/// before (the result is the same)
fn par_align_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_PAR_ALIGN").as_deref() != Ok("0"))
}

/// one read: its alignment and what it adds to the counts (anchored, aligned, too long)
fn align_one(db: &Db, s: &[u8], q: &[u8]) -> (Option<Aln>, [u64; 3]) {
    if s.len() > align::MAX_LEN {
        return (None, [0, 0, align::place(db, s).is_some() as u64]);
    }
    let Some((rev, diag, _)) = align::place(db, s) else { return (None, [0, 0, 0]) };
    let a = align::align_placed(db, s, q, rev, diag);
    let n = a.is_some() as u64;
    (a, [1, n, 0])
}

impl Collector {
    /// a collector that writes every pair as interleaved FASTQ (Phred+33) and aligns nothing
    pub fn dump(db: Arc<Db>, w: Box<dyn std::io::Write + Send>) -> Collector {
        Collector { db, c: Collected { stats: Stats::default(), frags: vec![], around: vec![] }, dump: Some(w), par: 1, pend: vec![], marks: None, window: true, screen: None }
    }

    pub fn new(db: Arc<Db>) -> Collector {
        Collector { db, c: Collected { stats: Stats::default(), frags: vec![], around: vec![] }, dump: None, par: 1, pend: vec![], marks: None, window: true, screen: None }
    }

    /// a collector that also reads the variants around the window; with `window` false only those
    pub fn with_around(db: Arc<Db>, window: bool) -> Collector {
        Collector { marks: Some(Arc::new(crate::around::marks())), window, ..Collector::new(db) }
    }

    /// is only the region around the window asked for
    pub fn only_around(&self) -> bool {
        !self.window
    }

    /// a fragment without any of the 31-mers looked for is only counted
    fn elsewhere(&mut self, reads: &[&[u8]]) -> bool {
        let no = self.screen.as_ref().is_some_and(|x| !reads.iter().any(|s| x.any(s)));
        if no {
            self.c.stats.fragments += 1;
            self.c.stats.reads += reads.len() as u64;
        }
        no
    }

    fn look_around(&mut self, name: &str, r1: (&[u8], &[u8]), r2: Option<(&[u8], &[u8])>) {
        if let Some(m) = &self.marks {
            self.c.around.extend(crate::around::fragment(name, m, r1, r2));
        }
    }

    fn one(&mut self, s: &[u8], q: &[u8]) -> Option<Aln> {
        let (a, n) = align_one(&self.db, s, q);
        self.count(n);
        a
    }

    fn count(&mut self, n: [u64; 3]) {
        let st = &mut self.c.stats;
        st.reads += 1;
        st.anchored += n[0];
        st.aligned += n[1];
        st.too_long += n[2];
    }

    /// align with `threads` threads from now on (BAM/CRAM input)
    pub fn parallel(&mut self, threads: usize) {
        if par_align_on() && self.dump.is_none() {
            self.par = threads.max(1);
        }
    }

    /// align the waiting fragments: the batch is split among the threads (the fragments are
    /// sorted at the end, so the result does not depend on the number of threads)
    pub fn flush(&mut self) {
        if self.pend.is_empty() {
            return;
        }
        let pend = std::mem::take(&mut self.pend);
        let db = self.db.clone();
        let chunk = pend.len().div_ceil(self.par).max(64);
        let work = |part: Vec<Waiting>| -> Vec<Done> {
            part.into_iter()
                .map(|(name, s1, q1, m)| {
                    let a = align_one(&db, &s1, &q1);
                    let b = m.map(|(s2, q2)| align_one(&db, &s2, &q2));
                    (name, a, b)
                })
                .collect()
        };
        let res: Vec<Vec<Done>> = if pend.len() <= chunk {
            vec![work(pend)]
        } else {
            let mut parts: Vec<Vec<Waiting>> = vec![];
            let mut it = pend.into_iter();
            loop {
                let part: Vec<Waiting> = it.by_ref().take(chunk).collect();
                if part.is_empty() {
                    break;
                }
                parts.push(part);
            }
            let work = &work;
            std::thread::scope(|sc| {
                let hs: Vec<_> = parts.into_iter().map(|part| sc.spawn(move || work(part))).collect();
                hs.into_iter().map(|h| h.join().expect("alignment thread")).collect()
            })
        };
        for (name, (a, n), b) in res.into_iter().flatten() {
            self.c.stats.fragments += 1;
            self.count(n);
            match b {
                Some((b, n)) => {
                    self.count(n);
                    if a.is_some() || b.is_some() {
                        self.c.frags.push(Frag { name, mates: [a, b], paired: true });
                    }
                }
                None => {
                    if a.is_some() {
                        self.c.frags.push(Frag { name, mates: [a, None], paired: false });
                    }
                }
            }
        }
    }

    fn wait(&mut self, name: &str, s1: &[u8], q1: &[u8], m: Option<(&[u8], &[u8])>) {
        self.pend.push((name.to_string(), s1.to_vec(), q1.to_vec(), m.map(|(s, q)| (s.to_vec(), q.to_vec()))));
        if self.pend.len() >= PAR_BATCH {
            self.flush();
        }
    }

    /// one read pair (qualities: Phred without offset, or empty)
    pub fn add(&mut self, name: &str, s1: &[u8], q1: &[u8], s2: &[u8], q2: &[u8]) {
        if let Some(w) = self.dump.as_mut() {
            for (s, q) in [(s1, q1), (s2, q2)] {
                let q: Vec<u8> = if q.len() == s.len() { q.iter().map(|q| q + 33).collect() } else { vec![b'I'; s.len()] };
                writeln!(w, "@{name}\n{}\n+\n{}", String::from_utf8_lossy(s), String::from_utf8_lossy(&q)).expect("write FASTQ");
            }
            return;
        }
        if self.elsewhere(&[s1, s2]) {
            return;
        }
        self.look_around(name, (s1, q1), Some((s2, q2)));
        if !self.window {
            return;
        }
        if self.par > 1 {
            return self.wait(name, s1, q1, Some((s2, q2)));
        }
        self.c.stats.fragments += 1;
        let a = self.one(s1, q1);
        let b = self.one(s2, q2);
        if a.is_some() || b.is_some() {
            self.c.frags.push(Frag { name: name.to_string(), mates: [a, b], paired: true });
        }
    }

    /// one read without mate
    pub fn add_single(&mut self, name: &str, s: &[u8], q: &[u8]) {
        if let Some(w) = self.dump.as_mut() {
            let q: Vec<u8> = if q.len() == s.len() { q.iter().map(|q| q + 33).collect() } else { vec![b'I'; s.len()] };
            writeln!(w, "@{name}\n{}\n+\n{}", String::from_utf8_lossy(s), String::from_utf8_lossy(&q)).expect("write FASTQ");
            return;
        }
        if self.elsewhere(&[s]) {
            return;
        }
        self.look_around(name, (s, q), None);
        if !self.window {
            return;
        }
        if self.par > 1 {
            return self.wait(name, s, q, None);
        }
        self.c.stats.fragments += 1;
        if let Some(a) = self.one(s, q) {
            self.c.frags.push(Frag { name: name.to_string(), mates: [Some(a), None], paired: false });
        }
    }

    /// the fragments sorted by name (and content), so the result is the same for every thread
    /// number and input order
    pub fn finish(mut self) -> Collected {
        self.flush();
        self.c.frags.sort_unstable();
        self.c
    }

    fn fork(&self) -> Collector {
        Collector { marks: self.marks.clone(), window: self.window, screen: self.screen.clone(), ..Collector::new(self.db.clone()) }
    }

    fn merge(&mut self, o: Collected) {
        let (s, t) = (&mut self.c.stats, o.stats);
        s.fragments += t.fragments;
        s.reads += t.reads;
        s.anchored += t.anchored;
        s.aligned += t.aligned;
        s.too_long += t.too_long;
        self.c.frags.extend(o.frags);
        self.c.around.extend(o.around);
    }
}

/// records per batch handed from the readers to the worker threads
const BATCH: usize = 4096;

/// one batch of records of one file: read names, sequences and qualities (Phred+33), packed
#[derive(Default)]
struct Batch {
    names: Vec<String>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    ends: Vec<usize>,
}

impl Batch {
    fn push(&mut self, x: &[String; 4]) {
        self.names.push(qname(&x[0]));
        self.seq.extend_from_slice(x[1].as_bytes());
        // a quality line of another length than the sequence is dropped (no qualities)
        if x[3].len() == x[1].len() {
            self.qual.extend(x[3].bytes().map(|b| b.saturating_sub(33)));
        } else {
            self.qual.extend(std::iter::repeat_n(0xFF, x[1].len()));
        }
        self.ends.push(self.seq.len());
    }
    fn rec(&self, i: usize) -> (&str, &[u8], &[u8]) {
        let s = if i == 0 { 0 } else { self.ends[i - 1] };
        let e = self.ends[i];
        let q = &self.qual[s..e];
        (&self.names[i], &self.seq[s..e], if q.first() == Some(&0xFF) { &[] } else { q })
    }
}

/// reads a FASTQ file in a thread of its own and sends batches; an error ends the stream. With
/// `keep_pairs`, a batch never ends between two records of the same name (interleaved pairs).
fn reader(path: String, keep_pairs: bool) -> std::sync::mpsc::Receiver<Result<Batch, Fail>> {
    let (tx, rx) = std::sync::mpsc::sync_channel(8);
    std::thread::spawn(move || {
        let mut r = match open(&path) {
            Ok(r) => r,
            Err(e) => {
                let _ = tx.send(Err(e));
                return;
            }
        };
        let mut x: [String; 4] = Default::default();
        let mut pending = false;
        loop {
            let mut b = Batch::default();
            if pending {
                b.push(&x);
                pending = false;
            }
            let mut last = false;
            loop {
                match next_rec(&mut *r, &mut x) {
                    Ok(true) => {
                        if b.ends.len() >= BATCH && !(keep_pairs && b.names.last().is_some_and(|n| *n == qname(&x[0]))) {
                            pending = true;
                            break;
                        }
                        b.push(&x);
                    }
                    Ok(false) => {
                        last = true;
                        break;
                    }
                    Err((c, e)) => {
                        let _ = tx.send(Err((c, format!("{path}: {e}"))));
                        return;
                    }
                }
            }
            if !b.ends.is_empty() && tx.send(Ok(b)).is_err() {
                return;
            }
            if last {
                return;
            }
        }
    });
    rx
}

/// worker threads: each takes batches (two files' worth of pairs, or one file whose consecutive
/// records of the same name are pairs) and aligns them in a collector of its own
struct Pool {
    tx: Option<std::sync::mpsc::SyncSender<Vec<Batch>>>,
    handles: Vec<std::thread::JoinHandle<Collected>>,
}

impl Pool {
    fn new(col: &Collector, threads: usize) -> Pool {
        let (tx, rx) = std::sync::mpsc::sync_channel::<Vec<Batch>>(2 * threads);
        let rx = Arc::new(std::sync::Mutex::new(rx));
        let handles = (0..threads.max(1))
            .map(|_| {
                let mut w = col.fork();
                let rx = rx.clone();
                std::thread::spawn(move || {
                    loop {
                        let job = rx.lock().unwrap().recv();
                        let Ok(bs) = job else { break };
                        if bs.len() == 2 {
                            for i in 0..bs[0].ends.len() {
                                let (n, s1, q1) = bs[0].rec(i);
                                let (_, s2, q2) = bs[1].rec(i);
                                w.add(n, s1, q1, s2, q2);
                            }
                        } else {
                            let b = &bs[0];
                            let mut i = 0;
                            while i < b.ends.len() {
                                let (n, s1, q1) = b.rec(i);
                                if i + 1 < b.ends.len() && b.names[i + 1] == n {
                                    let (_, s2, q2) = b.rec(i + 1);
                                    w.add(n, s1, q1, s2, q2);
                                    i += 2;
                                } else {
                                    w.add_single(n, s1, q1);
                                    i += 1;
                                }
                            }
                        }
                    }
                    w.c
                })
            })
            .collect();
        Pool { tx: Some(tx), handles }
    }
    fn send(&self, b: Vec<Batch>) {
        self.tx.as_ref().unwrap().send(b).expect("worker thread");
    }
    fn finish(mut self, col: &mut Collector) {
        self.tx = None;
        for h in self.handles.drain(..) {
            col.merge(h.join().expect("worker thread"));
        }
    }
}

fn open(path: &str) -> Result<Box<dyn BufRead>, Fail> {
    if path == "-" {
        return Ok(Box::new(BufReader::with_capacity(1 << 20, Counting(std::io::stdin()))));
    }
    let io = |e: std::io::Error| (if e.kind() == std::io::ErrorKind::NotFound { "AW-E010" } else { "AW-E015" }, format!("{path}: {e}"));
    let mut f = std::fs::File::open(path).map_err(io)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic).map_err(io)?;
    drop(f);
    let f = std::fs::File::open(path).map_err(io)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(BufReader::with_capacity(1 << 20, Counting(f))))))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, Counting(f))))
    }
}

fn next_rec(r: &mut dyn BufRead, buf: &mut [String; 4]) -> Result<bool, Fail> {
    for (i, b) in buf.iter_mut().enumerate() {
        b.clear();
        let n = r.read_line(b).map_err(|e| (if e.kind() == std::io::ErrorKind::InvalidData { "AW-E016" } else { "AW-E015" }, e.to_string()))?;
        if n == 0 {
            if i == 0 {
                return Ok(false);
            }
            return Err(("AW-E016", "FASTQ ends inside a record".into()));
        }
        while b.ends_with('\n') || b.ends_with('\r') {
            b.pop();
        }
    }
    if !buf[0].starts_with('@') {
        return Err(("AW-E016", format!("not a FASTQ record: {}", buf[0].chars().take(80).collect::<String>())));
    }
    Ok(true)
}

fn qname(h: &str) -> String {
    let n = h[1..].split_whitespace().next().unwrap_or("");
    n.strip_suffix("/1").or_else(|| n.strip_suffix("/2")).unwrap_or(n).to_string()
}

/// all pairs of two FASTQ files: one reader thread per file, `threads` worker threads
pub fn read_fastq(db: Arc<Db>, r1: &str, r2: &str, threads: usize) -> Result<Collected, Fail> {
    let mut col = if crate::around::on() { Collector::with_around(db, true) } else { Collector::new(db) };
    col.screen = Screen::new(&col);
    let prog = Progress::new(&[r1, r2]);
    let (a, b) = (reader(r1.to_string(), false), reader(r2.to_string(), false));
    let pool = Pool::new(&col, threads);
    let mut pairs: u64 = 0;
    let res = (|| {
        loop {
            let (x, y) = (a.recv().ok().transpose()?, b.recv().ok().transpose()?);
            let (x, y) = match (x, y) {
                (None, None) => return Ok(()),
                (Some(x), Some(y)) if x.ends.len() == y.ends.len() => (x, y),
                _ => return Err(("AW-E016", format!("{r1} and {r2} have a different number of reads"))),
            };
            for (i, (n1, n2)) in x.names.iter().zip(&y.names).enumerate() {
                if n1 != n2 {
                    return Err(("AW-E016", format!("{r1} and {r2} are not in the same order: read {} is {n1} in R1 and {n2} in R2", pairs + i as u64 + 1)));
                }
            }
            let n = x.ends.len() as u64;
            pool.send(vec![x, y]);
            for p in pairs + 1..=pairs + n {
                prog.tick(p);
            }
            pairs += n;
        }
    })();
    pool.finish(&mut col);
    res.map(|_| col.finish())
}

/// every read of one FASTQ file (single-end, interleaved, or "-" for standard input); consecutive
/// records of the same name are one pair
pub fn read_single(db: Arc<Db>, path: &str, threads: usize) -> Result<Collected, Fail> {
    let mut col = if crate::around::on() { Collector::with_around(db, true) } else { Collector::new(db) };
    col.screen = Screen::new(&col);
    let prog = Progress::new(&[path]);
    let a = reader(path.to_string(), true);
    let pool = Pool::new(&col, threads);
    let mut n: u64 = 0;
    let res = (|| {
        while let Some(x) = a.recv().ok().transpose()? {
            let k = x.ends.len() as u64;
            pool.send(vec![x]);
            for r in n + 1..=n + k {
                if r % 2 == 0 {
                    prog.tick(r / 2);
                }
            }
            n += k;
        }
        Ok(())
    })();
    pool.finish(&mut col);
    res.map(|_| col.finish())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter().rev().map(|&b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => x }).collect()
    }

    /// pairs tiling the built-in window (public domain), written as R1/R2 and as one interleaved
    /// file, with enough foreign pairs around them for more than two batches
    fn files(dir: &std::path::Path) -> (String, String, String) {
        let w = Db::load().window;
        let (mut a, mut b, mut il) = (String::new(), String::new(), String::new());
        let mut n = 0;
        let q = "I".repeat(150);
        let mut add = |s1: &str, s2: &str, n: usize| {
            a += &format!("@r{n}/1\n{s1}\n+\n{q}\n");
            b += &format!("@r{n}/2\n{s2}\n+\n{q}\n");
            il += &format!("@r{n}/1\n{s1}\n+\n{q}\n@r{n}/2\n{s2}\n+\n{q}\n");
        };
        let foreign: String = (0..150).map(|i| b"ACGT"[(i * 7 + i / 3) % 4] as char).collect();
        for k in 0..9000 {
            if k % 10 == 0 && (k / 10) * 7 + 400 <= w.len() {
                let i = (k / 10) * 7;
                let f = &w[i..i + 400];
                add(&String::from_utf8(f[..150].to_vec()).unwrap(), &String::from_utf8(rc(&f[250..])).unwrap(), n);
            } else {
                add(&foreign, &foreign, n);
            }
            n += 1;
        }
        let p = |x: &str, t: &str| {
            let p = dir.join(x);
            std::fs::write(&p, t).unwrap();
            p.to_string_lossy().into_owned()
        };
        (p("r1.fq", &a), p("r2.fq", &b), p("il.fq", &il))
    }

    fn key(c: &Collected) -> String {
        format!("{:?} {:?}", c.stats, c.frags)
    }

    /// the bit table lets every read through that shows a 31-mer of the window or of the variants
    /// around it, so the collected reads are the same with and without it; most others it stops
    #[test]
    fn screen_changes_nothing() {
        let mut a = Collector::with_around(Arc::new(Db::load()), true);
        let mut b = Collector::with_around(a.db.clone(), true);
        a.screen = Screen::new(&a);
        let screen = a.screen.clone().expect("on by default");
        let (w, mut stopped, mut seed) = (a.db.window.clone(), 0, 7u64);
        let mut other = || -> Vec<u8> {
            (0..150)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(seed >> 60) as usize & 3]
                })
                .collect()
        };
        let q = [30u8; 150];
        for i in (0..w.len() - 150).step_by(3) {
            let (x, y) = (w[i..i + 150].to_vec(), other());
            stopped += !screen.any(&y) as usize;
            for (n, (s, t)) in [(&x, &y), (&y, &rc(&x)), (&y, &other())].into_iter().enumerate() {
                a.add(&format!("p{i}.{n}"), s, &q, t, &q);
                b.add(&format!("p{i}.{n}"), s, &q, t, &q);
            }
            a.add_single(&format!("s{i}"), &x[..60], &q[..60]);
            b.add_single(&format!("s{i}"), &x[..60], &q[..60]);
        }
        for v in crate::around::variants() {
            let s = v.context.to_vec();
            assert!(screen.any(&s), "{}", v.pos);
            a.add_single("v", &s, &q[..s.len()]);
            b.add_single("v", &s, &q[..s.len()]);
        }
        let (a, b) = (a.finish(), b.finish());
        assert_eq!(key(&a), key(&b));
        assert!(!a.around.is_empty() && a.around.len() == b.around.len());
        let n = (w.len() - 150).div_ceil(3);
        assert!(stopped * 10 > n * 8, "{stopped} of {n} reads stopped");
    }

    #[test]
    fn same_result_for_every_thread_number() {
        let dir = std::env::temp_dir().join(format!("apoe-wgs-threads-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (r1, r2, il) = files(&dir);
        let db = Arc::new(Db::load());
        let one = read_fastq(db.clone(), &r1, &r2, 1).unwrap();
        assert!(one.frags.len() > 800, "{}", one.frags.len());
        let one = key(&one);
        for t in [2, 3, 8] {
            assert_eq!(key(&read_fastq(db.clone(), &r1, &r2, t).unwrap()), one, "{t} threads");
        }
        assert_eq!(key(&read_single(db.clone(), &il, 3).unwrap()), one, "interleaved");
        let short = dir.join("short.fq");
        let t = std::fs::read_to_string(&r2).unwrap();
        std::fs::write(&short, t.lines().take(t.lines().count() - 4).collect::<Vec<_>>().join("\n") + "\n").unwrap();
        let Err(e) = read_fastq(db, &r1, &short.to_string_lossy(), 4) else { panic!("no error for a missing mate") };
        assert!(e.1.contains("different number of reads"), "{}", e.1);
        std::fs::remove_dir_all(&dir).ok();
    }
}
