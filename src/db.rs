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

/// Rare protein-changing APOE variants that change what an e2/e3/e4 result means (APOE_RARE=0:
/// not read). Positions follow from the coding sequence of NM_000041.4 in the window (test
/// `rare_variants_are_the_named_codon_changes`); names are the usual ones without signal peptide.
pub struct Rare {
    pub id: &'static str,
    pub name: &'static str,
    pub pos: usize,
    pub refb: u8,
    pub alt: u8,
    pub change: &'static str,
}

pub const RARE: [Rare; 8] = [
    Rare { id: "rs769452", name: "Leu28Pro", pos: 44_907_853, refb: b'T', alt: b'C', change: "p.Leu46Pro (c.137T>C)" },
    Rare { id: "rs121918393", name: "Arg136Ser (Christchurch)", pos: 44_908_756, refb: b'C', alt: b'A', change: "p.Arg154Ser (c.460C>A)" },
    Rare { id: "rs769455", name: "Arg145Cys", pos: 44_908_783, refb: b'C', alt: b'T', change: "p.Arg163Cys (c.487C>T)" },
    Rare { id: "rs199768005", name: "Val236Glu (Jacksonville)", pos: 44_909_057, refb: b'T', alt: b'A', change: "p.Val254Glu (c.761T>A)" },
    Rare { id: "rs267606661", name: "Arg251Gly", pos: 44_909_101, refb: b'C', alt: b'G', change: "p.Arg269Gly (c.805C>G)" },
    // e7 (Maeda 1989: Glu244,245 -> Lys244,245): two changes three bases apart that travel together
    // (all 5 carriers of the 1000 Genomes panel carry both on one chromosome); each is called on
    // its own. They stay the last entries: APOE_E7=0 reads the first RARE_BEFORE_E7 only.
    Rare { id: "rs140808909", name: "Glu244Lys (ε7)", pos: 44_909_080, refb: b'G', alt: b'A', change: "p.Glu262Lys (c.784G>A)" },
    Rare { id: "rs190853081", name: "Glu245Lys (ε7)", pos: 44_909_083, refb: b'G', alt: b'A', change: "p.Glu263Lys (c.787G>A)" },
    // Leu167del (legacy name Leu149del; c.500_502del, chr19:44908791 GCTC>G in a VCF): one of the two
    // TCC units of CTCCTCC (44 908 792-798) is missing. It is no single base: `pos` is the base
    // before the repeat, and refb/alt are the codes of the observation of a read (DEL_REF: the
    // whole repeat without a gap, DEL_ALT: exactly three bases of it missing), see align.rs.
    Rare { id: "rs515726148", name: "Leu149del (Leu167del)", pos: 44_908_791, refb: DEL_REF, alt: DEL_ALT, change: "p.Leu167del (c.500_502del)" },
];

/// index of the deletion in RARE, its repeat (first and last base, GRCh38) and its length
pub const RARE_DEL: usize = 7;
pub const DEL_SPAN: (usize, usize) = (44_908_792, 44_908_798);
pub const DEL_LEN: usize = 3;
pub const DEL_REF: u8 = b'R';
pub const DEL_ALT: u8 = b'D';
/// aligned bases needed on each side of the repeat. A gap of three bases costs 9, so with 10
/// matching bases and more beyond the repeat the alignment opens the gap instead of ending the
/// read there; a read that ends closer says nothing about the deletion.
pub const DEL_FLANK: usize = 10;

/// APOE_DEL167=0: the deletion Leu167del is not read and not reported (the output of the version before)
pub fn del_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_DEL167").as_deref() != Ok("0"))
}

/// is entry k of RARE called and reported
pub fn rare_used(k: usize) -> bool {
    if k == RARE_DEL { del_on() } else { k < rare_n() }
}

/// reference and variant allele of entry k as text (a VCF-like pair for the deletion)
pub fn rare_alleles(k: usize) -> (String, String) {
    if k == RARE_DEL { ("GCTC".to_string(), "G".to_string()) } else { ((RARE[k].refb as char).to_string(), (RARE[k].alt as char).to_string()) }
}

/// the rare variants before e7 was added
pub const RARE_BEFORE_E7: usize = 5;

/// APOE_E7=0: the two changes of e7 are not reported (the output of the version before)
pub fn e7_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_E7").as_deref() != Ok("0"))
}

/// how many of the single-base entries of RARE are called and reported
pub fn rare_n() -> usize {
    if e7_on() { RARE_DEL } else { RARE_BEFORE_E7 }
}

/// Three common variants in the promoter of APOE, named by their distance from the start of
/// transcription. They are among the known variants of PANEL (the same reads); `af` is the
/// frequency of the other allele in the 1000 Genomes panel, the prior of the genotype.
pub struct Promoter {
    pub id: &'static str,
    pub name: &'static str,
    pub pos: usize,
    pub refb: u8,
    pub alt: u8,
    pub af: f64,
}

pub const PROMOTER: [Promoter; 3] = [
    Promoter { id: "rs449647", name: "-491 A/T", pos: 44_905_307, refb: b'A', alt: b'T', af: 0.205 },
    Promoter { id: "rs769446", name: "-427 T/C", pos: 44_905_371, refb: b'T', alt: b'C', af: 0.064 },
    Promoter { id: "rs405509", name: "-219 T/G", pos: 44_905_579, refb: b'T', alt: b'G', af: 0.535 },
];

/// APOE_PROMOTER=0: the three promoter variants are not reported (the output of the version
/// before). They are read with the known variants of the window, so APOE_MIXTURE=0 also leaves
/// them out.
pub fn promoter_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_PROMOTER").as_deref() != Ok("0") && mixture_on())
}

/// APOE_RARE=0: only rs429358 and rs7412 are read and reported (the output of the version before)
pub fn rare_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_RARE").as_deref() != Ok("0"))
}

/// Known single-base variants of the window, for the mixture test (call::mixture): the biallelic
/// SNVs of the 1000 Genomes phased panel (3202 genomes, 30x) in the window with an allele frequency
/// of at least 0.1 %, without the two sites and the rare variants above. (GRCh38 position, reference
/// base, other base). Reads of a second genome show here as unequal allele counts.
pub const PANEL: [(usize, u8, u8); 52] = [
    (44_904_069, b'G', b'A'),
    (44_904_087, b'G', b'A'),
    (44_904_152, b'C', b'T'),
    (44_904_180, b'G', b'T'),
    (44_904_232, b'C', b'T'),
    (44_904_398, b'C', b'T'),
    (44_904_418, b'C', b'T'),
    (44_904_463, b'C', b'G'),
    (44_904_531, b'G', b'A'),
    (44_904_688, b'C', b'T'),
    (44_904_820, b'C', b'T'),
    (44_904_920, b'A', b'G'),
    (44_905_055, b'C', b'T'),
    (44_905_218, b'A', b'G'),
    (44_905_241, b'C', b'T'),
    (44_905_307, b'A', b'T'),
    (44_905_371, b'T', b'C'),
    (44_905_579, b'T', b'G'),
    (44_905_755, b'G', b'C'),
    (44_905_856, b'C', b'T'),
    (44_905_910, b'C', b'G'),
    (44_905_978, b'G', b'A'),
    (44_906_026, b'C', b'A'),
    (44_906_225, b'A', b'G'),
    (44_906_286, b'A', b'G'),
    (44_906_322, b'C', b'T'),
    (44_906_351, b'A', b'C'),
    (44_906_745, b'G', b'A'),
    (44_906_819, b'G', b'A'),
    (44_907_016, b'G', b'A'),
    (44_907_187, b'G', b'A'),
    (44_907_291, b'A', b'G'),
    (44_907_338, b'T', b'A'),
    (44_907_414, b'T', b'C'),
    (44_907_654, b'T', b'G'),
    (44_908_301, b'G', b'T'),
    (44_908_420, b'C', b'G'),
    (44_908_421, b'G', b'A'),
    (44_909_484, b'C', b'G'),
    (44_909_598, b'C', b'A'),
    (44_909_698, b'A', b'C'),
    (44_909_867, b'T', b'A'),
    (44_909_971, b'G', b'C'),
    (44_909_976, b'G', b'T'),
    (44_909_979, b'T', b'G'),
    (44_910_109, b'T', b'C'),
    (44_910_319, b'C', b'T'),
    (44_910_687, b'T', b'C'),
    (44_910_688, b'T', b'C'),
    (44_910_852, b'T', b'C'),
    (44_910_884, b'C', b'T'),
    (44_910_967, b'G', b'A'),
];

/// Panel positions that are not used: in two or more of the 111 HPRC development genomes at 30x
/// they showed at least three fragments of each allele with the rarer one below a quarter
/// (44 909 979 in 2 genomes, 44 910 688 in 6; next to a repeat), which one genome does not explain.
pub const PANEL_SKIP: [usize; 2] = [44_909_979, 44_910_688];

/// The panel variant chr19:44 909 976 G>T, 1 154 bases from rs7412 and read by other fragments. In
/// the 1000 Genomes phased panel (6 404 haplotypes) T is on 492 of 494 e2 haplotypes, on 20 of
/// 4 942 e3 and on 0 of 968 e4 haplotypes.
pub const LINKED: usize = 44_909_976;
/// share of haplotypes with T at LINKED by APOE haplotype e1 to e4 (e1: no carrier in the panel,
/// so one half; e4: 1 of 970 instead of 0)
pub const LINKED_T: [f64; 4] = [0.5, 492.0 / 494.0, 20.0 / 4942.0, 1.0 / 970.0];

/// APOE_LINKED=0: the linked variant is not used (the output of the version before). It is read
/// with the known variants, so APOE_MIXTURE=0 switches it off as well.
pub fn linked_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| mixture_on() && std::env::var("APOE_LINKED").as_deref() != Ok("0"))
}

/// APOE_MIXTURE=0: the known variants of the window are not read and the mixture test is off (the
/// output of the version before)
pub fn mixture_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_MIXTURE").as_deref() != Ok("0"))
}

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
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_GENOME_FILTER").as_deref() != Ok("0"))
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

    /// the coding sequence of NM_000041.4 from the window (ATG in exon 2 at 44 906 625) gives the
    /// named amino acids at the two sites and at every rare variant
    #[test]
    fn rare_variants_are_the_named_codon_changes() {
        let w = window();
        let exons = [(44_906_625usize, 44_906_667usize), (44_907_760, 44_907_952), EXON4];
        let pos: Vec<usize> = exons.iter().flat_map(|&(a, b)| a..=b).collect();
        let cds: Vec<u8> = pos.iter().map(|&p| w[p - OFFSET]).collect();
        assert_eq!(&cds[..3], b"ATG");
        let aa = |c: &[u8]| match c {
            b"CTG" => "Leu", b"CCG" => "Pro", b"CGC" | b"CGT" => "Arg", b"AGC" => "Ser", b"TGC" | b"TGT" => "Cys", b"GTG" => "Val", b"GAG" => "Glu", b"GGC" => "Gly", b"AAG" => "Lys",
            _ => "?",
        };
        // (position, alternative base, protein position with signal peptide, amino acids)
        let mut all: Vec<(usize, u8, usize, &str, &str)> = vec![(SITES[0].pos, SITES[0].alt, 130, "Cys", "Arg"), (SITES[1].pos, SITES[1].alt, 176, "Arg", "Cys")];
        for (r, want) in RARE.iter().zip([(46, "Leu", "Pro"), (154, "Arg", "Ser"), (163, "Arg", "Cys"), (254, "Val", "Glu"), (269, "Arg", "Gly"), (262, "Glu", "Lys"), (263, "Glu", "Lys")]) {
            assert_eq!(w[r.pos - OFFSET], r.refb, "{}", r.id);
            assert!(r.change.contains(&format!("p.{}{}{}", want.1, want.0, want.2)), "{}", r.change);
            assert!(r.name.starts_with(&format!("{}{}{}", want.1, want.0 - 18, want.2)), "{}", r.name);
            all.push((r.pos, r.alt, want.0, want.1, want.2));
        }
        for (p, alt, codon, from, to) in all {
            let c = pos.iter().position(|&x| x == p).unwrap();
            assert_eq!(c / 3 + 1, codon, "codon of {p}");
            let mut cd = cds[c - c % 3..c - c % 3 + 3].to_vec();
            assert_eq!(aa(&cd), from, "reference codon at {p}");
            cd[c % 3] = alt;
            assert_eq!(aa(&cd), to, "changed codon at {p}");
        }
    }

    /// the deletion: the window shows CTCCTCC at DEL_SPAN (codons 166 and 167 are CTC CTC, then
    /// CGC), and three bases less leave one leucine
    #[test]
    fn deletion_repeat() {
        let w = window();
        assert_eq!(&w[DEL_SPAN.0 - OFFSET..=DEL_SPAN.1 - OFFSET], b"CTCCTCC");
        assert_eq!(&w[RARE[RARE_DEL].pos - OFFSET..RARE[RARE_DEL].pos - OFFSET + 4], rare_alleles(RARE_DEL).0.as_bytes());
        // c.500 is the 500th coding base: exon 2 has 43, exon 3 has 193 coding bases
        assert_eq!(EXON4.0 + (500 - 43 - 193 - 1), DEL_SPAN.0 + 4);
        for first in DEL_SPAN.0..=DEL_SPAN.1 + 1 - DEL_LEN {
            let mut x = w[DEL_SPAN.0 - 1 - OFFSET..=DEL_SPAN.1 + 1 - OFFSET].to_vec();
            x.drain(first - (DEL_SPAN.0 - 1)..first - (DEL_SPAN.0 - 1) + DEL_LEN);
            assert_eq!(x, b"GCTCCG");
        }
    }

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
