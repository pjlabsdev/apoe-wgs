//! Foreign DNA from the surroundings of APOE. The window of 7 kb around the two sites often looks
//! the same in two people, so reads of a second person can stay unseen there. The common variants
//! up to 27 kb to each side (data/surroundings.tsv) show the second person much more often. They
//! say how much DNA of another person is in the sample and which APOE alleles usually travel with
//! what is seen (data/linkage.tsv); both go into the model of the whole window (haps.rs).
//! Reads are recognised by exact 31-mers over the variant, for both of its bases, that occur
//! nowhere else in GRCh38: no alignment, and the same reads count from FASTQ, BAM and CRAM.
//! Used only where the model of the window is used. APOE_SURROUNDINGS=0: off.
use crate::db::{K, code, kmers2};
use ahash::AHashMap;
use std::sync::OnceLock;

/// one line per variant: GRCh38 position, reference base, other base, frequency of the other base
/// in the 1000 Genomes panel, the 61 reference bases around it, and for each of the 31 starts of a
/// 31-mer over it whether that 31-mer may be used (`apoe-wgs-validate surroundings`)
static TABLE: &str = include_str!("../data/surroundings.tsv");

/// region that is read from a BAM or CRAM for these variants (GRCh38, 1-based, inclusive)
pub const REGION: (usize, usize) = (44_880_001, 44_940_000);

pub fn on() -> bool {
    static V: OnceLock<bool> = OnceLock::new();
    *V.get_or_init(|| crate::haps::on() && std::env::var("APOE_SURROUNDINGS").as_deref() != Ok("0"))
}

/// one line per variant of TABLE: position and how many chromosomes of the 1000 Genomes panel with
/// e1, e2, e3 and e4 have its other base; the first line ("all") counts the chromosomes of each kind
/// (`apoe-wgs-validate linkage`)
static LINKAGE: &str = include_str!("../data/linkage.tsv");

/// APOE_LINKAGE=0: the variants say nothing about the APOE alleles (the output of the version before)
pub fn linkage_on() -> bool {
    static V: OnceLock<bool> = OnceLock::new();
    *V.get_or_init(|| on() && std::env::var("APOE_LINKAGE").as_deref() != Ok("0"))
}

/// Per variant the frequency of the other base among all chromosomes and among those with e1, e2, e3
/// and e4. An allele with few chromosomes says little: LINK_PSEUDO chromosomes of the whole panel are
/// added to each. APOE_LINKAGE_TABLE=FILE takes another table: the genomes of the validation are in
/// the panel, so each is measured with a table without itself and its family.
fn linkage() -> &'static Vec<(f64, [f64; 4])> {
    static T: OnceLock<Vec<(f64, [f64; 4])>> = OnceLock::new();
    T.get_or_init(|| match std::env::var("APOE_LINKAGE_TABLE") {
        Ok(p) => match std::fs::read_to_string(&p) {
            Ok(t) => parse_linkage(&t),
            Err(e) => crate::errors::fail("AW-E010", &format!("linkage table not found: {p} ({e})")),
        },
        Err(_) => parse_linkage(LINKAGE),
    })
}

const LINK_PSEUDO: f64 = 5.0;

fn parse_linkage(t: &str) -> Vec<(f64, [f64; 4])> {
    let rows: Vec<(&str, [f64; 4])> = t
        .lines()
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            assert!(c.len() == 5, "linkage table: {l}");
            (c[0], [1, 2, 3, 4].map(|k| c[k].parse().expect("linkage table: count")))
        })
        .collect();
    assert!(rows.len() == variants().len() + 1 && rows[0].0 == "all", "linkage table: lines");
    let all = rows[0].1;
    variants()
        .iter()
        .zip(&rows[1..])
        .map(|(v, (pos, n))| {
            assert!(*pos == v.pos.to_string(), "linkage table: {pos} instead of {}", v.pos);
            let p = (n.iter().sum::<f64>() / all.iter().sum::<f64>()).clamp(0.002, 0.998);
            (p, [0, 1, 2, 3].map(|k| (n[k] + LINK_PSEUDO * p) / (all[k] + LINK_PSEUDO)))
        })
        .collect()
}

pub struct Variant {
    pub pos: usize,
    pub refb: u8,
    pub alt: u8,
    pub freq: f64,
    pub(crate) context: &'static [u8],
    usable: &'static [u8],
}

pub fn variants() -> &'static Vec<Variant> {
    static T: OnceLock<Vec<Variant>> = OnceLock::new();
    T.get_or_init(|| {
        TABLE
            .lines()
            .map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                assert!(c.len() == 6 && c[4].len() == 2 * K - 1 && c[5].len() == K, "table of the surroundings: {l}");
                Variant { pos: c[0].parse().expect("position"), refb: c[1].as_bytes()[0], alt: c[2].as_bytes()[0], freq: c[3].parse().expect("frequency"), context: c[4].as_bytes(), usable: c[5].as_bytes() }
            })
            .collect()
    })
}

/// what a 31-mer shows: variant, other base (else reference base), offset of the variant in the
/// 31-mer as it stands on the plus strand, and whether that strand is the canonical one
#[derive(Clone, Copy)]
pub struct Mark {
    variant: u16,
    alt: bool,
    offset: u8,
    forward: bool,
}

pub fn marks() -> AHashMap<u64, Mark> {
    let mut m = AHashMap::with_capacity(variants().len() * 2 * K);
    for (v, x) in variants().iter().enumerate() {
        for alt in [false, true] {
            let mut s = x.context.to_vec();
            debug_assert!(s[K - 1] == x.refb);
            s[K - 1] = if alt { x.alt } else { x.refb };
            kmers2(&s, |i, f, r| {
                if x.usable[i] == b'1' {
                    m.insert(f.min(r), Mark { variant: v as u16, alt, offset: (K - 1 - i) as u8, forward: f <= r });
                }
            });
        }
    }
    m
}

/// one base over a variant: variant, other base, base quality
pub type Seen = (u16, bool, u8);

/// a fragment that shows at least one of the variants
pub struct Frag {
    name: String,
    /// first 31 bases of both mates (smaller one first): fragments with the same starts are copies
    starts: Option<(u64, u64)>,
    seen: Vec<Seen>,
}

/// the variants a read shows, each once; every STRIDE-th 31-mer is looked up, as for the window
pub fn see(marks: &AHashMap<u64, Mark>, s: &[u8], q: &[u8], out: &mut Vec<Seen>) {
    if s.len() < K {
        return;
    }
    let last = s.len() - K;
    kmers2(s, |i, f, r| {
        if i % crate::align::STRIDE != 0 && i != last {
            return;
        }
        if let Some(m) = marks.get(&f.min(r)) {
            let at = i + if (f <= r) == m.forward { m.offset as usize } else { K - 1 - m.offset as usize };
            // no qualities: as reads.rs, Phred 30
            let x = (m.variant, m.alt, q.get(at).copied().unwrap_or(30));
            if !out.iter().any(|y| y.0 == x.0) {
                out.push(x);
            }
        }
    });
}

fn start_of(s: &[u8]) -> Option<u64> {
    s.get(..K)?.iter().try_fold(0u64, |a, &b| Some((a << 2) | code(b)?))
}

/// a fragment from one or two reads; mates that show the same variant count once (the better
/// quality), and not at all when they disagree
pub fn fragment(name: &str, marks: &AHashMap<u64, Mark>, r1: (&[u8], &[u8]), r2: Option<(&[u8], &[u8])>) -> Option<Frag> {
    let (mut a, mut b) = (vec![], vec![]);
    see(marks, r1.0, r1.1, &mut a);
    if let Some((s, q)) = r2 {
        see(marks, s, q, &mut b);
    }
    if a.is_empty() && b.is_empty() {
        return None;
    }
    let mut seen: Vec<Seen> = vec![];
    for x in &a {
        match b.iter().find(|y| y.0 == x.0) {
            None => seen.push(*x),
            Some(y) if y.1 == x.1 => seen.push((x.0, x.1, x.2.max(y.2))),
            Some(_) => {}
        }
    }
    seen.extend(b.iter().filter(|y| !a.iter().any(|x| x.0 == y.0)));
    let starts = r2.and_then(|r| Some((start_of(r1.0)?, start_of(r.0)?))).map(|(x, y)| (x.min(y), x.max(y)));
    Some(Frag { name: name.to_string(), starts, seen })
}

/// probability of every share of foreign DNA in SHARES (logarithm, relative to a sample of one
/// person), and the same for unequal shares of the two own chromosomes (haps::LESS)
#[derive(serde::Serialize, Clone, Debug)]
pub struct Evidence {
    #[serde(skip)]
    pub foreign: Vec<f64>,
    #[serde(skip)]
    pub uneven: Vec<f64>,
    /// per share: how well each pair of APOE alleles (e1/e1, e1/e2 ... e4/e4) explains what the
    /// variants show, against a person whose alleles are not known (logarithm); empty without linkage
    #[serde(skip)]
    pub own: Vec<[f64; 10]>,
    /// variants with at least two fragments, and fragments on any of them
    pub variants: usize,
    pub fragments: usize,
    /// share of foreign DNA that explains the reads best, and the logarithm (base 10) of its
    /// likelihood ratio against one person
    pub fraction: f64,
    pub lr: f64,
}

impl Evidence {
    /// the surroundings show one person with two equal chromosomes: every larger share of foreign
    /// DNA and every unequal share of the own chromosomes explains them at least 1 000 times worse
    pub fn one_person(&self, shares: &[f64]) -> bool {
        let worse = -1000f64.ln();
        shares.iter().zip(&self.foreign).all(|(s, l)| *s < 0.1 || *l < worse) && self.uneven.iter().all(|l| *l < worse)
    }
}

/// share of variants whose counts mean nothing (a copy of the place elsewhere, a new variant)
const JUNK: f64 = 0.001;
/// a base is wrong with at least this probability, whatever its quality says
const LEAST_ERR: f64 = 0.001;

/// Every variant on its own: genotype of the sample and of the foreign person each by their
/// frequency, reads drawn from both by the share. Neighbouring variants travel together, so their
/// evidence is not independent; WEIGHT makes up for that.
pub fn weigh(mut frags: Vec<Frag>, shares: &[f64], less: &[f64], dedup: bool, min_bq: u8) -> Evidence {
    frags.sort_unstable_by(|a, b| a.name.cmp(&b.name).then_with(|| a.seen.cmp(&b.seen)));
    let mut known = ahash::AHashSet::new();
    // per variant: how often each base was seen with each quality
    let mut n: Vec<std::collections::BTreeMap<(bool, u8), i32>> = vec![Default::default(); variants().len()];
    let mut fragments = 0;
    for f in &frags {
        if dedup && f.starts.is_some_and(|s| !known.insert(s)) {
            continue;
        }
        fragments += 1;
        for &(v, alt, q) in f.seen.iter().filter(|x| x.2 >= min_bq) {
            *n[v as usize].entry((alt, q.min(40))).or_default() += 1;
        }
    }
    let mut e = Evidence { foreign: vec![0.0; shares.len()], uneven: vec![0.0; less.len()], variants: 0, fragments, fraction: 0.0, lr: 0.0, own: vec![[0.0; 10]; if linkage_on() { shares.len() } else { 0 }] };
    for (i, (v, n)) in variants().iter().zip(&n).enumerate() {
        let depth: i32 = n.values().sum();
        if depth == 0 {
            continue;
        }
        let genotypes = |p: f64, q: f64| [(1.0 - p) * (1.0 - q), p * (1.0 - q) + q * (1.0 - p), p * q];
        // probability of the reads when a share x of the DNA has the other base
        let reads = |x: f64| -> f64 {
            n.iter()
                .map(|(&(alt, q), &k)| {
                    let err = 10f64.powf(-(q as f64) / 10.0).max(LEAST_ERR);
                    let (hit, miss) = if alt { (x, 1.0 - x) } else { (1.0 - x, x) };
                    (hit * (1.0 - err) + miss * err).powi(k)
                })
                .product()
        };
        let noise = JUNK * 0.5f64.powi(depth);
        let one = [reads(0.0), reads(0.5), reads(1.0)];
        if !e.own.is_empty() {
            let (p, of) = &linkage()[i];
            let hw = genotypes(*p, *p);
            for (s, l) in shares.iter().zip(e.own.iter_mut()) {
                // probability of the reads for each genotype of the sample
                let t = [0, 1, 2].map(|o| if *s == 0.0 { one[o] } else { (0..3).map(|t| hw[t] * reads((1.0 - s) * o as f64 / 2.0 + s * t as f64 / 2.0)).sum::<f64>() });
                let ln = |g: [f64; 3]| ((0..3).map(|o| g[o] * t[o]).sum::<f64>() * (1.0 - JUNK) + noise).ln();
                let any = ln(hw);
                let mut k = 0;
                for a in 0..4 {
                    for b in a..4 {
                        l[k] += ln(genotypes(of[a], of[b])) - any;
                        k += 1;
                    }
                }
            }
        }
        // one read alone says nothing about the share of foreign DNA
        if depth < 2 {
            continue;
        }
        e.variants += 1;
        let p = v.freq;
        let hw = [(1.0 - p) * (1.0 - p), 2.0 * p * (1.0 - p), p * p];
        let own = |f: &dyn Fn(usize) -> f64| ((0..3).map(|o| hw[o] * f(o)).sum::<f64>() * (1.0 - JUNK) + noise).ln();
        let base = own(&|o| one[o]);
        for (s, l) in shares.iter().zip(e.foreign.iter_mut()) {
            *l += WEIGHT * (own(&|o| if *s == 0.0 { one[o] } else { (0..3).map(|t| hw[t] * reads((1.0 - s) * o as f64 / 2.0 + s * t as f64 / 2.0)).sum() }) - base);
        }
        for (s, l) in less.iter().zip(e.uneven.iter_mut()) {
            *l += WEIGHT * (own(&|o| if o == 1 { 0.5 * reads(*s) + 0.5 * reads(1.0 - s) } else { one[o] }) - base);
        }
    }
    // No chromosome of the panel has e1, so nothing is known about its surroundings: they must not make a
    // pair with e1 more likely. It gets the least of the pairs with another allele instead, and e1/e3
    // no more than e2/e4, which has the same bases at the two sites (otherwise e2/e4 on typical e3
    // surroundings became e1/e3).
    for l in e.own.iter_mut() {
        // e1/e1 e1/e2 e1/e3 e1/e4 | e2/e2 e2/e3 e2/e4 | e3/e3 e3/e4 | e4/e4
        let least = |k: &[usize]| k.iter().map(|k| l[*k]).fold(f64::MAX, f64::min);
        let e1 = [least(&[4, 5, 6, 7, 8, 9]), least(&[4, 5, 6]), least(&[5, 6, 7, 8]), least(&[6, 8, 9])];
        l[..4].copy_from_slice(&e1);
    }
    for (s, l) in shares.iter().zip(&e.foreign) {
        if *l / std::f64::consts::LN_10 > e.lr {
            (e.fraction, e.lr) = (*s, l / std::f64::consts::LN_10);
        }
    }
    e.lr = (e.lr * 100.0).round() / 100.0;
    e
}

/// the evidence of a variant counts this much
const WEIGHT: f64 = 0.8;

#[cfg(test)]
pub mod tests {
    use super::*;

    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter().rev().map(|b| match b { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect()
    }

    /// a person who is heterozygous at every fourth common variant and has the reference base twice
    /// elsewhere, 20 fragments deep; with `every` > 0 one fragment in so many comes from a second
    /// person, who has the other base at the common variants on one or on both chromosomes in turn
    pub fn person_with_foreign(every: usize) -> Vec<Frag> {
        let (mut v, mut common) = (vec![], 0);
        for (k, x) in variants().iter().enumerate() {
            common += (x.freq > 0.2) as usize;
            for i in 0..20 {
                let alt = x.freq > 0.2 && if every > 0 && i % every == 0 { common % 2 == 0 || (i / every) % 2 == 0 } else { common % 4 == 0 && i % 2 == 0 };
                v.push(Frag { name: format!("f{k}.{i}"), starts: None, seen: vec![(k as u16, alt, 30)] });
            }
        }
        v
    }

    /// one person who has a fifth of the reads from one chromosome: at every second common variant
    /// one read in five, or four in five, show the other base; 40 fragments deep
    pub fn person_with_unequal_chromosomes() -> Vec<Frag> {
        let (mut v, mut common) = (vec![], 0);
        for (k, x) in variants().iter().enumerate() {
            common += (x.freq > 0.1) as usize;
            for i in 0..40 {
                let alt = x.freq > 0.1 && common % 2 == 0 && (i % 5 == 0) == (common % 4 == 0);
                v.push(Frag { name: format!("f{k}.{i}"), starts: None, seen: vec![(k as u16, alt, 30)] });
            }
        }
        v
    }

    /// a read over a variant shows it with its base and the quality of that base, on both strands
    #[test]
    fn reads_show_the_variant() {
        let marks = marks();
        assert!(variants().len() > 100);
        for (k, x) in variants().iter().enumerate() {
            assert!((x.pos < crate::db::OFFSET || x.pos >= crate::db::OFFSET + 7000) && (REGION.0..=REGION.1).contains(&x.pos));
            for alt in [false, true] {
                let mut s = x.context.to_vec();
                s[K - 1] = if alt { x.alt } else { x.refb };
                let q: Vec<u8> = (0..s.len() as u8).collect();
                for (s, at) in [(s.clone(), K - 1), (rc(&s), s.len() - K)] {
                    let mut seen = vec![];
                    see(&marks, &s, &q, &mut seen);
                    assert_eq!(seen, vec![(k as u16, alt, at as u8)], "{}", x.pos);
                }
            }
        }
    }

    /// mates that disagree say nothing, mates that agree count once; copies of a fragment count once
    #[test]
    fn one_observation_per_fragment() {
        let marks = marks();
        let x = &variants()[0];
        let (a, mut b) = (x.context.to_vec(), x.context.to_vec());
        b[K - 1] = x.alt;
        let (q, r) = (vec![20; a.len()], vec![35; a.len()]);
        assert_eq!(fragment("a", &marks, (&a, &q), Some((&a, &r))).unwrap().seen, vec![(0, false, 35)]);
        assert!(fragment("a", &marks, (&a, &q), Some((&b, &r))).unwrap().seen.is_empty());
        let copies = || (0..3).map(|i| fragment(&format!("n{i}"), &marks, (&a, &q), Some((&a, &r))).unwrap()).collect::<Vec<_>>();
        assert_eq!((weigh(copies(), &[0.0], &[], true, 13).fragments, weigh(copies(), &[0.0], &[], false, 13).fragments), (1, 3));
    }

    /// `depth` fragments per variant of a person with the APOE alleles `a` and `b`, each chromosome with
    /// the base that most chromosomes with this allele have
    pub fn person_with(a: usize, b: usize, depth: usize) -> Vec<Frag> {
        let mut v = vec![];
        for (k, x) in linkage().iter().enumerate() {
            for i in 0..depth {
                v.push(Frag { name: format!("f{k}.{i}"), starts: None, seen: vec![(k as u16, x.1[if i % 2 == 0 { a } else { b }] > 0.5, 30)] });
            }
        }
        v
    }

    /// typical surroundings speak for the alleles they travel with, also with foreign DNA in the model
    #[test]
    fn surroundings_know_the_alleles() {
        assert_eq!(linkage().len(), variants().len());
        assert!(variants().iter().zip(linkage()).all(|(v, l)| (v.freq - l.0).abs() < 0.002));
        // e2/e2, e2/e3, e2/e4, e3/e3, e3/e4, e4/e4 in the order of `own`
        for (d, better, worse) in [((1, 1), 4, 7), ((1, 2), 5, 7), ((2, 2), 7, 5), ((2, 2), 7, 8), ((2, 3), 8, 7), ((2, 3), 8, 5), ((3, 3), 9, 8), ((3, 3), 9, 7)] {
            let e = crate::haps::weigh_around(person_with(d.0, d.1, 10), true, 13);
            assert!(e.own[0][better] > e.own[0][worse] + 2.0, "{d:?} {:?}", e.own[0]);
            // pairs with e1 are never favoured
            assert!(e.own.iter().all(|l| l[2] <= l[6] && l[..4].iter().all(|x| l[4..].iter().any(|y| x <= y))));
        }
    }

    /// one person: every share of foreign DNA explains the reads worse; two persons: about the
    /// right share explains them best
    #[test]
    fn share_of_foreign_dna() {
        let e = crate::haps::weigh_around(person_with_foreign(0), true, 13);
        assert!(e.lr == 0.0 && e.fraction == 0.0 && e.foreign.iter().skip(3).all(|l| *l < -5.0), "{e:?}");
        let e = crate::haps::weigh_around(person_with_foreign(5), true, 13);
        assert!(e.lr > 5.0 && (0.15..=0.25).contains(&e.fraction) && !crate::haps::one_person(&e), "{e:?}");
        assert!(crate::haps::weigh_around(vec![], true, 13).variants == 0);
    }
}
