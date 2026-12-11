//! Built-in reference data: the GRCh38 window chr19:44 904 001-44 911 000 around APOE (public
//! domain; identical base for base to GRCh37 19:45 407 258-45 414 257), the two sites that define
//! the APOE alleles, and the anchor 31-mers derived from the window at start.
//!
//! Anchors are the canonical 31-mers of the window (2 bits a base, the smaller of a 31-mer and its
//! reverse complement) that occur once in the window and nowhere else in GRCh38. A read with an
//! anchor is aligned to the window (align.rs); the anchor only says where to look.
use ahash::AHashMap;
use std::io::Read;

pub const K: usize = 31;
const MASK: u64 = (1u64 << (2 * K)) - 1;
/// 1-based GRCh38 position of the first base of the window
pub const OFFSET: usize = 44_904_001;
/// the same window in GRCh37 starts 503 257 bp later (both sites and the whole window shift by
/// this amount; the 7 000 bases are identical, checked against hg19/hs37d5 chr19)
pub const GRCH37_SHIFT: usize = 503_257;
/// APOE gene (GRCh38, 1-based, inclusive, Ensembl ENSG00000130203) and its exon 4
pub const APOE_GENE: (usize, usize) = (44_905_754, 44_909_393);
pub const EXON4: (usize, usize) = (44_908_533, 44_909_393);

pub struct Site {
    pub id: &'static str,
    /// GRCh38 1-based position, reference and alternative base on the plus strand
    pub pos: usize,
    pub refb: u8,
    pub alt: u8,
    /// codon change of the alternative allele (APOE protein numbering without signal peptide)
    pub change: &'static str,
}

/// rs429358 (Cys112Arg) and rs7412 (Arg158Cys): together they give the APOE alleles
/// e2 = T,T  e3 = T,C  e4 = C,C  e1 = C,T  (bases at rs429358, rs7412 on the plus strand)
pub const SITES: [Site; 2] = [
    Site { id: "rs429358", pos: 44_908_684, refb: b'T', alt: b'C', change: "Cys112Arg (c.388T>C)" },
    Site { id: "rs7412", pos: 44_908_822, refb: b'C', alt: b'T', change: "Arg158Cys (c.526C>T)" },
];

/// APOE allele of a haplotype from its bases at rs429358 and rs7412
pub fn allele(b1: u8, b2: u8) -> &'static str {
    match (b1, b2) {
        (b'T', b'T') => "e2",
        (b'T', b'C') => "e3",
        (b'C', b'C') => "e4",
        (b'C', b'T') => "e1",
        _ => "?",
    }
}

pub struct Db {
    pub window: Vec<u8>,
    /// anchor 31-mer -> (0-based window position, the window's forward 31-mer is the canonical one)
    pub anchors: AHashMap<u64, (u32, bool)>,
    /// distinct window 31-mers left out because they occur twice in the window or elsewhere in GRCh38
    pub repeated: usize,
    pub filtered: usize,
}

/// APOE_GENOME_FILTER=0 keeps the window 31-mers that also occur elsewhere in GRCh38
pub fn genome_filter_on() -> bool {
    std::env::var("APOE_GENOME_FILTER").as_deref() != Ok("0")
}

#[inline]
pub fn code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// every 31-mer of a sequence with its start position, as (forward, reverse complement);
/// 31-mers with N are skipped
pub fn kmers2(s: &[u8], mut f: impl FnMut(usize, u64, u64)) {
    let (mut fw, mut rv, mut len) = (0u64, 0u64, 0usize);
    for (i, &b) in s.iter().enumerate() {
        match code(b) {
            Some(c) => {
                fw = ((fw << 2) | c) & MASK;
                rv = (rv >> 2) | ((3 - c) << (2 * (K - 1)));
                len += 1;
                if len >= K {
                    f(i + 1 - K, fw, rv);
                }
            }
            None => len = 0,
        }
    }
}

/// every canonical 31-mer of a sequence with its start position
pub fn kmers(s: &[u8], mut f: impl FnMut(usize, u64)) {
    kmers2(s, |i, a, b| f(i, a.min(b)))
}

pub fn window() -> Vec<u8> {
    let gz: &[u8] = include_bytes!("../data/grch38_apoe_window.fa.gz");
    let mut txt = String::new();
    flate2::read::GzDecoder::new(gz).read_to_string(&mut txt).expect("built-in window");
    txt.lines().filter(|l| !l.starts_with('>')).flat_map(|l| l.trim().bytes()).map(|b| b.to_ascii_uppercase()).collect()
}

/// window positions whose 31-mer also occurs elsewhere in GRCh38 (full analysis set with ALT,
/// decoy and HLA contigs; `apoe-wgs-validate outside` writes the list). Mostly Alu and other
/// repeats in the introns and flanks of APOE; none of them touches exon 4.
fn outside_offsets() -> ahash::AHashSet<usize> {
    if !genome_filter_on() {
        return Default::default();
    }
    let gz: &[u8] = include_bytes!("../data/grch38_outside_offsets.txt.gz");
    let mut txt = String::new();
    flate2::read::GzDecoder::new(gz).read_to_string(&mut txt).expect("built-in offsets");
    txt.lines().filter(|l| !l.starts_with('#')).filter_map(|l| l.trim().parse().ok()).collect()
}

impl Db {
    pub fn load() -> Db {
        let window = window();
        for s in &SITES {
            assert_eq!(window[s.pos - OFFSET], s.refb, "{}: reference base in the built-in window", s.id);
        }
        let mut seen: AHashMap<u64, (u32, bool, u32)> = AHashMap::new();
        kmers2(&window, |i, f, r| {
            let e = seen.entry(f.min(r)).or_insert((i as u32, f <= r, 0));
            e.2 += 1;
        });
        let outside = outside_offsets();
        let mut anchors = AHashMap::new();
        let (mut repeated, mut filtered) = (0, 0);
        for (k, (p, fwd, n)) in seen {
            if n > 1 {
                repeated += 1;
            } else if outside.contains(&(p as usize)) {
                filtered += 1;
            } else {
                anchors.insert(k, (p, fwd));
            }
        }
        Db { window, anchors, repeated, filtered }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn window_and_sites() {
        let db = Db::load();
        assert_eq!(db.window.len(), 7000);
        assert_eq!(&db.window[SITES[0].pos - OFFSET - 5..SITES[0].pos - OFFSET + 6], b"ACGTGTGCGGC");
        // exon 4 is free of repeats: every 31-mer around both sites is an anchor
        for s in &SITES {
            let i = s.pos - OFFSET;
            let mut n = 0;
            kmers(&db.window[i - 30..i + 31], |_, k| n += db.anchors.contains_key(&k) as usize);
            assert_eq!(n, 31, "{}", s.id);
        }
        assert_eq!(allele(b'T', b'C'), "e3");
        assert_eq!(allele(b'C', b'T'), "e1");
    }

    #[test]
    fn canonical() {
        let s = b"ACGTTGCATGCATGCAAACCCGGGTTTACGTAGCT";
        let mut f = vec![];
        kmers(s, |_, k| f.push(k));
        let rc: Vec<u8> = s.iter().rev().map(|&b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect();
        let mut r = vec![];
        kmers(&rc, |_, k| r.push(k));
        r.reverse();
        assert_eq!(f, r);
    }
}
