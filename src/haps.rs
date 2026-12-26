//! The whole window as evidence: with few reads the two sites alone cannot decide, but the reads on
//! the 52 known variants around them show which of the chromosomes known from the 1000 Genomes
//! panel the sample carries. Every pair of known chromosomes is a candidate; its probability is its
//! frequency times the probability of all fragments, and the pairs are summed per diplotype.
//! Used only where the two sites leave the diplotype uncertain for want of reads (call.rs).
use crate::align::Obs;
use crate::call::HAPS;
use crate::db::{PANEL, PANEL_SKIP};
use crate::around::Evidence;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

/// distinct chromosomes of the window in the 1000 Genomes phased panel (3 202 genomes, 6 404
/// chromosomes): one digit per entry of db::PANEL (0 reference base, 1 other base), then how many
/// chromosomes with e1, e2, e3 and e4 carry it
static TABLE: &str = include_str!("../data/haplotypes.tsv");

/// A chromosome of the sample can combine known surroundings with another APOE allele than the
/// panel shows (NA21144: e3 on surroundings seen only with e4; NA19036 the other way round). So
/// every surrounding carries all four alleles: the counted ones plus PSEUDO chromosomes spread by
/// the allele frequencies, and NOVEL of its weight spread the same way however often it was seen.
/// Without this, two of 222 genomes were certain and wrong even at 30x. The panel itself (each
/// chromosome against the others, families left out) would allow less (0.1 and 0.001).
const PSEUDO: f64 = 0.5;
const NOVEL: f64 = 0.01;
/// weight of chromosomes with surroundings the panel does not know (89 of 6 404 are of this kind
/// when their family is left out): the known variants drawn one by one by their frequency
const UNKNOWN: f64 = 0.01;
/// a read shows the other allele of a known variant although the chromosome is right (a new
/// recombination, a second mutation, an alignment error), beyond its base quality
const SITE_ERR: f64 = 0.002;
/// share of fragments that do not come from this place at all
const FRAG_OFF: f64 = 0.01;

/// APOE_HAPLOTYPES=0: the known chromosomes are not used (the output of the version before). They
/// need the reads on the known variants, so APOE_MIXTURE=0 switches them off as well.
pub fn on() -> bool {
    static V: OnceLock<bool> = OnceLock::new();
    *V.get_or_init(|| crate::db::mixture_on() && std::env::var("APOE_HAPLOTYPES").as_deref() != Ok("0"))
}

/// fragments multiplied before the logarithm is taken: a factor is at least FRAG_OFF / 2^variants,
/// so the product stays far inside f64
const PART: usize = 32;

/// one fragment: what it shows at the two sites and at the known variants (index into PANEL)
#[derive(Default, Clone)]
pub struct Shown {
    pub sites: [Option<Obs>; 2],
    pub panel: Vec<(usize, Obs)>,
}

struct Row {
    alleles: Vec<bool>,
    counts: [f64; 4],
}

/// the table; APOE_HAPLOTYPE_TABLE=FILE takes another one. The validation needs this: the test
/// genomes are in the panel, so each is measured with a table without itself and its family.
fn table() -> &'static Vec<Row> {
    static T: OnceLock<Vec<Row>> = OnceLock::new();
    T.get_or_init(|| match std::env::var("APOE_HAPLOTYPE_TABLE") {
        Ok(p) => match std::fs::read_to_string(&p) {
            Ok(t) => parse(&t),
            Err(e) => crate::errors::fail("AW-E010", &format!("haplotype table not found: {p} ({e})")),
        },
        Err(_) => parse(TABLE),
    })
}

fn parse(t: &str) -> Vec<Row> {
    t.lines()
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            assert!(c.len() == 5 && c[0].len() == PANEL.len(), "haplotype table: {l}");
            Row { alleles: c[0].bytes().map(|b| b == b'1').collect(), counts: [1, 2, 3, 4].map(|k| c[k].parse().expect("haplotype table: count")) }
        })
        .collect()
}

/// the most frequent surroundings of one APOE allele (index into HAPS), for the tests
#[cfg(test)]
pub fn common(allele: usize) -> Vec<bool> {
    table().iter().max_by(|a, b| a.counts[allele].total_cmp(&b.counts[allele])).unwrap().alleles.clone()
}

/// surroundings of the same allele that differ from the most frequent ones at the most variants,
/// among those seen at least 20 times, for the tests
#[cfg(test)]
pub fn another(allele: usize) -> Vec<bool> {
    let c = common(allele);
    table().iter().filter(|h| h.counts[allele] >= 20.0).max_by_key(|h| h.alleles.iter().zip(&c).filter(|(x, y)| x != y).count()).unwrap().alleles.clone()
}

/// what is asked: the APOE alleles, or the genotype of one known variant (index into PANEL)
#[derive(Clone, Copy, PartialEq)]
pub enum Target {
    Apoe,
    Variant(usize),
}

/// a candidate chromosome: its surroundings (None = unknown ones), its allele of the target (e1 to
/// e4, or 0 reference base and 1 other base) and its weight
struct Cand {
    around: Option<Vec<bool>>,
    allele: usize,
    weight: f64,
    /// weight as a chromosome of another person: only combinations that were counted, and the
    /// unknown surroundings
    foreign: f64,
}

fn candidates(t: &[Row], target: Target) -> Vec<Cand> {
    let all: f64 = t.iter().flat_map(|r| r.counts).sum();
    // surroundings without the target, and how many chromosomes with each of its alleles they have
    let mut groups: std::collections::BTreeMap<Vec<bool>, Vec<f64>> = Default::default();
    let mut freq: Vec<f64> = match target {
        Target::Apoe => HAPS.iter().map(|h| h.3).collect(),
        Target::Variant(_) => vec![0.0; 2],
    };
    for r in t {
        match target {
            Target::Apoe => {
                let g = groups.entry(r.alleles.clone()).or_insert_with(|| vec![0.0; 4]);
                (0..4).for_each(|k| g[k] += r.counts[k]);
            }
            Target::Variant(v) => {
                let mut key = r.alleles.clone();
                key[v] = false;
                let n = r.counts.iter().sum::<f64>();
                groups.entry(key).or_insert_with(|| vec![0.0; 2])[r.alleles[v] as usize] += n;
                freq[r.alleles[v] as usize] += n / all;
            }
        }
    }
    if target == Target::Apoe {
        freq[0] = crate::call::E1_CAUTIOUS;
    }
    let mut v = vec![];
    for (around, counts) in groups {
        let n: f64 = counts.iter().sum();
        for (k, f) in freq.iter().enumerate() {
            let share = (1.0 - NOVEL) * (counts[k] + PSEUDO * f) / (n + PSEUDO) + NOVEL * f;
            v.push(Cand { around: Some(around.clone()), allele: k, weight: (1.0 - UNKNOWN) * n / all * share, foreign: (1.0 - UNKNOWN) * counts[k] / all });
        }
    }
    for (k, f) in freq.iter().enumerate() {
        v.push(Cand { around: None, allele: k, weight: UNKNOWN * f, foreign: UNKNOWN * f });
    }
    v
}

/// shares of foreign DNA that are tried; together they have the probability FOREIGN before the
/// reads are seen
const SHARES: [f64; 5] = [0.02, 0.05, 0.1, 0.2, 0.3];
const FOREIGN: f64 = 0.1;

fn shares() -> Vec<(f64, f64)> {
    std::iter::once((0.0, 1.0 - FOREIGN)).chain(SHARES.map(|x| (x, FOREIGN / SHARES.len() as f64))).collect()
}

/// The shares when the variants around the window are read too: they tell the share more exactly,
/// so the steps are finer.
const FINE: [f64; 8] = [0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4];
/// Probability of foreign DNA beforehand when the variants around the window are read. A small
/// share is much more common than a large one: each share counts with its power of -1.5. With 0.1
/// spread evenly over the shares, 696 instead of 711 of 798 thinned genomes at 5x were certain.
const FOREIGN_FINE: f64 = 0.05;

/// the evidence of the variants around the window for the shares used here
pub fn weigh_around(frags: Vec<crate::around::Frag>, dedup: bool, min_bq: u8) -> Evidence {
    let s: Vec<f64> = std::iter::once(0.0).chain(FINE).collect();
    crate::around::weigh(frags, &s, &LESS, dedup, min_bq)
}

/// the variants around the window show one person only
pub fn one_person(e: &Evidence) -> bool {
    e.one_person(&std::iter::once(0.0).chain(FINE).collect::<Vec<_>>())
}

/// shares with the logarithm of their probability before the reads of the window are seen
fn grid_of(around: Option<&Evidence>) -> Vec<(f64, f64)> {
    match around {
        None => shares().into_iter().map(|(g, p)| (g, p.ln())).collect(),
        Some(e) => std::iter::once((0.0, 1.0 - FOREIGN_FINE)).chain(FINE.map(|x| (x, x.powf(-1.5) * FOREIGN_FINE / FINE.iter().map(|y| y.powf(-1.5)).sum::<f64>()))).zip(&e.foreign).map(|((g, p), l)| (g, p.ln() + l)).collect(),
    }
}

/// How far the sums over own pairs of chromosomes and over foreign persons go: the best `own` own
/// pairs beside every foreign pair with one of the `first` best chromosomes, and every own pair
/// beside the best `persons` foreign persons found that way.
struct Effort {
    own: usize,
    first: usize,
    persons: usize,
}

/// Enough while foreign DNA is unlikely. Where it is likely, the short sums were up to 15 Phred too
/// sure in 5 of 156 mixtures (the right own pair stood far down), the long ones cost about a second.
const SHORT: Effort = Effort { own: 3, first: 6, persons: 5 };
const LONG: Effort = Effort { own: 16, first: 16, persons: 40 };
/// probability of foreign DNA after the short sums from which on the long ones are taken
const LONG_FROM: f64 = 0.2;

/// Natural logarithm of a normal positive number, accurate to f32 (polynomial of Cephes logf). No branch
/// and no library call, so the loop over many values runs on whole registers, and every platform gives
/// the same bits.
#[inline(always)]
fn ln(x: f32) -> f32 {
    let e = (x.to_bits() as i32).wrapping_sub(0x3f35_04f3) >> 23;
    let f = f32::from_bits((x.to_bits() as i32).wrapping_sub(e << 23) as u32) - 1.0;
    let (e, z) = (e as f32, f * f);
    let y = 7.037_683_6e-2 * f - 1.151_461e-1;
    let y = y * f + 1.167_699_9e-1;
    let y = y * f - 1.242_014_1e-1;
    let y = y * f + 1.424_932_3e-1;
    let y = y * f - 1.666_805_8e-1;
    let y = y * f + 2.000_071_5e-1;
    let y = y * f - 2.499_999_4e-1;
    let y = y * f + 3.333_333_1e-1;
    f + (y * f * z - 2.121_944_4e-4 * e - 0.5 * z) + 0.693_359_4 * e
}

/// terms this far (1e-17) below the best one so far are left out: thousands of them together stay below
/// 1e-12, so no quality changes (with 30 some above 75 did, by 1)
const FAR: f64 = 39.0;

/// Logarithm of the product over all fragments of `with` plus each entry of the line, plus the entry of
/// `prior`; only those above `floor`, as (entry, logarithm). One line of the matrix after the other, so
/// that the loop runs on whole registers. `most`: largest entry of each line; `times`: how many
/// fragments the line stands for.
fn products(lines: &[Vec<f32>], times: &[u32], most: &[f64], prior: &[f64], floor: f64, with: impl Fn(usize) -> f64) -> Vec<(usize, f64)> {
    // every line is divided by its largest possible value: the logarithm is needed only now and then,
    // and what an entry has so far is the most it can reach
    let mut scale = 0.0;
    let tops: Vec<(f32, f32)> = (0..lines.len())
        .map(|i| {
            let w = with(i);
            let top = w + most[i];
            scale += times[i] as f64 * top.ln();
            ((w / top) as f32, (1.0 / top) as f32)
        })
        .collect();
    let mut l: Vec<f64> = prior.iter().map(|p| p + scale).collect();
    let mut p = vec![1f32; prior.len()];
    // the entries still in, once they are few
    let mut left: Option<Vec<usize>> = None;
    let mut open = 0;
    for (i, (r, &(w, t))) in lines.iter().zip(&tops).enumerate() {
        for many in (0..times[i]).step_by(2) {
            let twice = many + 1 < times[i];
            let one = |p: &mut f32, x: f32| {
                let y = w + x * t;
                *p *= if twice { y * y } else { y };
            };
            match &left {
                None if twice => p.iter_mut().zip(r).for_each(|(p, x)| { let y = w + x * t; *p *= y * y }),
                None => p.iter_mut().zip(r).for_each(|(p, x)| *p *= w + x * t),
                Some(k) => p.iter_mut().zip(k).for_each(|(p, &d)| one(p, r[d])),
            }
            open += 1 + twice as usize;
        }
        // what falls below f32 on the way is far too small to matter
        if open >= 32 || i + 1 == lines.len() {
            open = 0;
            for (l, p) in l.iter_mut().zip(p.iter_mut()) {
                *l += ln(p.max(f32::MIN_POSITIVE)) as f64;
                *p = 1.0;
            }
            let n = l.iter().filter(|l| **l > floor).count();
            if n == 0 {
                return vec![];
            }
            // single entries cost about four times as much as whole registers
            if 4 * n < prior.len() && n < l.len() {
                let old = left.take();
                left = Some((0..l.len()).filter(|&j| l[j] > floor).map(|j| old.as_ref().map_or(j, |o| o[j])).collect());
                l.retain(|l| *l > floor);
                p.truncate(n);
            }
        }
    }
    match left {
        None => l.into_iter().enumerate().filter(|x| x.1 > floor).collect(),
        Some(k) => k.into_iter().zip(l).filter(|x| x.1 > floor).collect(),
    }
}

fn largest(lines: &[Vec<f32>]) -> Vec<f64> {
    lines.iter().map(|r| r.iter().cloned().fold(0.0, f32::max) as f64).collect()
}

/// the chromosomes a foreign person can have: index of the candidate, logarithm of its share among them
struct Others {
    cand: Vec<usize>,
    ln: Vec<f64>,
}

impl Others {
    fn new(cand: &[Cand]) -> Others {
        let other: Vec<usize> = (0..cand.len()).filter(|&a| cand[a].foreign > 0.0).collect();
        let all: f64 = other.iter().map(|&a| cand[a].foreign).sum();
        Others { ln: other.iter().map(|&a| (cand[a].foreign / all).ln()).collect(), cand: other }
    }

    /// logarithm of the frequency of a pair; every pair of different ones counts twice
    fn pair(&self, c: usize, d: usize) -> f64 {
        self.ln[c] + self.ln[d] + if c == d { 0.0 } else { std::f64::consts::LN_2 }
    }
}

/// all fragments beside the foreign person: per kind of fragment the probability from each foreign
/// chromosome with half the foreign share, the largest of them, the same for the average chromosome,
/// and how many fragments of the kind there are
struct Beside<'a> {
    each: &'a [Vec<f32>],
    most: &'a [f64],
    mean: &'a [f64],
    times: &'a [u32],
}

/// The foreign DNA comes from one person with two chromosomes, not read by read from the whole
/// population: a foreign e4/e4 at 20 % puts e4 on every fifth read. All pairs of known chromosomes
/// of that person beside one own pair (`own`: probability of each kind of fragment from the own
/// chromosomes with their share; `prior`: logarithm of its frequency), as logarithm and pair; those
/// far below `best` or the best one here are left out.
fn persons(own: &[f64], prior: f64, f: &Beside, others: &Others, n: usize, mut best: f64) -> Vec<(f64, usize, usize)> {
    // the best first chromosomes, each beside an average second one
    let mut first = products(f.each, f.times, f.most, &others.ln, f64::MIN, |i| own[i] + f.mean[i]);
    first.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
    first.truncate(n);
    let mut out = vec![];
    for (i, &(c, _)) in first.iter().enumerate() {
        let weight: Vec<f64> = (0..others.cand.len()).map(|d| prior + others.pair(c, d)).collect();
        for (d, l) in products(f.each, f.times, f.most, &weight, best - FAR, |i| own[i] + f.each[i][c] as f64) {
            // a pair of two of the best comes up once
            if !first[..i].iter().any(|x| x.0 == d) {
                out.push((l, c.min(d), c.max(d)));
                best = best.max(l);
            }
        }
    }
    out
}

/// threads for the sums over the foreign person (main.rs sets the number given on the command line)
pub static THREADS: AtomicUsize = AtomicUsize::new(1);

/// Own chromosomes per allele that are paired with each other (the best ones beside their best partner)
const OWN_FIRST: usize = 24;

/// Foreign share `g` from one person: per diplotype the logarithm of the largest term and the sum
/// relative to it; None for those that are not wanted or far below `best`.
fn people(rows: &[Vec<f64>], times: &[u32], mean: &[f64], cand: &[Cand], others: &Others, dips: &[(usize, usize)], g: f64, best_so_far: f64, effort: &Effort, wanted: &dyn Fn(usize) -> bool) -> Vec<Option<(f64, f64)>> {
    let k = (1.0 - g) / 2.0;
    let max: Vec<f64> = rows.iter().map(|r| r.iter().cloned().fold(0.0, f64::max)).collect();
    let rank: Vec<f64> = (0..cand.len()).map(|a| rows.iter().zip(&max).zip(mean).map(|((r, m), f)| (k * (r[a] + m) + g * f).ln()).zip(times).map(|(l, n)| l * *n as f64).sum::<f64>() + cand[a].weight.ln()).collect();
    let mut own: Vec<Vec<usize>> = vec![];
    for x in 0..=cand.iter().map(|c| c.allele).max().unwrap() {
        let mut v: Vec<usize> = (0..cand.len()).filter(|&a| cand[a].allele == x).collect();
        v.sort_by(|&a, &b| rank[b].total_cmp(&rank[a]).then(a.cmp(&b)));
        v.truncate(OWN_FIRST);
        own.push(v);
    }
    let each: Vec<Vec<f32>> = rows.iter().map(|r| others.cand.iter().map(|&a| (g / 2.0 * r[a]) as f32).collect()).collect();
    let most = largest(&each);
    let half: Vec<f64> = mean.iter().map(|f| g / 2.0 * f).collect();
    let foreign = Beside { each: &each, most: &most, mean: &half, times };
    let n = others.cand.len();
    let lnc: Vec<f64> = cand.iter().map(|c| c.weight.ln()).collect();
    let one = |&(x, y): &(usize, usize)| -> Option<(f64, f64)> {
        let mut pairs: Vec<(usize, usize)> = vec![];
        for (i, &a) in own[x].iter().enumerate() {
            pairs.extend((if x == y { &own[y][i..] } else { &own[y][..] }).iter().map(|&b| (a, b)));
        }
        let prior: Vec<f64> = pairs.iter().map(|&(a, b)| lnc[a] + lnc[b] + if a == b { 0.0 } else { std::f64::consts::LN_2 }).collect();
        let lines: Vec<Vec<f32>> = rows.iter().map(|r| pairs.iter().map(|&(a, b)| (k * (r[a] + r[b])) as f32).collect()).collect();
        let high = largest(&lines);
        // all own pairs beside a foreign person
        let beside = |f: &dyn Fn(usize) -> f64| -> Vec<f64> { products(&lines, times, &high, &prior, f64::MIN, f).into_iter().map(|x| x.1).collect() };
        let best = |l: &[f64], skip: &[usize]| (0..l.len()).filter(|i| !skip.contains(i)).max_by(|&a, &b| l[a].total_cmp(&l[b]).then(b.cmp(&a)));
        let mut done: Vec<usize> = vec![];
        let mut terms: Vec<f64> = vec![];
        // best term of every foreign pair that came up
        let mut found = vec![f64::MIN; n * n];
        let mut seen: Vec<usize> = vec![];
        let mut t = best_so_far;
        let mut look = |o: usize, done: &mut Vec<usize>, terms: &mut Vec<f64>| -> (usize, usize) {
            let l = persons(&lines.iter().map(|r| r[o] as f64).collect::<Vec<_>>(), prior[o], &foreign, others, effort.first, t);
            done.push(o);
            let mut top = (f64::MIN, 0, 0);
            for &(l, c, d) in &l {
                t = t.max(l);
                terms.push(l);
                if l > top.0 {
                    top = (l, c, d);
                }
                let e = &mut found[c * n + d];
                if *e == f64::MIN {
                    seen.push(c * n + d);
                }
                *e = e.max(l);
            }
            (top.1, top.2)
        };
        // Ranked beside the average foreign person alone, the right own pair can stand far
        // down: the best one finds its most likely foreign person, then the others are ranked
        // beside that person
        let (c, d) = look(best(&beside(&|i| 2.0 * half[i]), &[]).unwrap(), &mut done, &mut terms);
        if terms.is_empty() {
            return None;
        }
        let l = beside(&|i| (each[i][c] + each[i][d]) as f64);
        while done.len() < effort.own {
            let Some(o) = best(&l, &done) else { break };
            look(o, &mut done, &mut terms);
        }
        let order = |a: &usize, b: &usize| found[*b].total_cmp(&found[*a]).then(a.cmp(b));
        if seen.len() > effort.persons {
            seen.select_nth_unstable_by(effort.persons, order);
            seen.truncate(effort.persons);
        }
        seen.sort_unstable_by(order);
        for (c, d) in seen.into_iter().map(|x| (x / n, x % n)) {
            let w = others.pair(c, d);
            for (o, l) in products(&lines, times, &high, &prior, t - FAR - w, |i| (each[i][c] + each[i][d]) as f64) {
                if !done.contains(&o) {
                    terms.push(l + w);
                    t = t.max(l + w);
                }
            }
        }
        let t = terms.iter().cloned().fold(f64::MIN, f64::max);
        Some((t, terms.iter().filter(|x| **x > t - FAR).map(|x| (x - t).exp()).sum()))
    };
    // the diplotypes are shared among the threads; the result does not depend on their number
    let todo: Vec<usize> = (0..dips.len()).filter(|&i| wanted(i)).collect();
    let mut out = vec![None; dips.len()];
    let next = AtomicUsize::new(0);
    let work = || -> Vec<(usize, Option<(f64, f64)>)> { std::iter::from_fn(|| todo.get(next.fetch_add(1, Relaxed)).map(|&i| (i, one(&dips[i])))).collect() };
    let done: Vec<(usize, Option<(f64, f64)>)> = match THREADS.load(Relaxed).min(todo.len()) {
        0 | 1 => work(),
        n => std::thread::scope(|sc| {
            let hs: Vec<_> = (0..n).map(|_| sc.spawn(work)).collect();
            hs.into_iter().flat_map(|h| h.join().expect("model thread")).collect()
        }),
    };
    for (i, r) in done {
        out[i] = r;
    }
    out
}

/// What the variants around the window say about the pair of APOE alleles (`own` of one share of
/// foreign DNA). They travel with the APOE alleles, but not always: with the probability APART the
/// surroundings are those of some other pair. So no pair falls more than 7 Phred behind the best one,
/// and the window has to decide. LINK_WEIGHT: neighbours travel together, so the variants are not
/// independent.
const LINK_WEIGHT: f64 = 0.4;
const APART: f64 = 0.2;

fn linked(own: &[f64; 10]) -> [f64; 10] {
    let best = own.iter().cloned().fold(f64::MIN, f64::max) * LINK_WEIGHT;
    own.map(|l| best + ((LINK_WEIGHT * l - best).exp() * (1.0 - APART) + APART).ln())
}

/// The result must also hold where foreign DNA is likely beforehand: once more with shares of 10 % and
/// more SUSPECT times as probable. A few reads of a second person that happen to look like one
/// chromosome of the sample were certain otherwise (four of 7 900 mixtures).
const SUSPECT: f64 = 300.0;

pub struct Posterior {
    /// the genotypes of the target as pairs of its alleles a <= b (for APOE the ten diplotypes in
    /// the order of call::joint)
    pub genotypes: Vec<((usize, usize), f64)>,
    /// share of foreign DNA and its probability
    pub foreign: Vec<(f64, f64)>,
    /// probability that not foreign DNA but unequal shares of the two own chromosomes explain the
    /// reads, with another genotype than the most likely one (see `uneven`)
    pub uneven: f64,
}

/// Two chromosomes of one person can have unequal shares (part of the cells lost or doubled one of
/// them; HG02887 of the 1000 Genomes shows 82 to 18 along the whole window). That looks like
/// foreign DNA in a genome with two equal chromosomes and would hide the rarer allele. It is an
/// objection only: foreign DNA of a person with two equal chromosomes looks the same. The weight is
/// low on purpose, so that it speaks up only when unequal shares explain the reads 100 000 times
/// better than foreign DNA. Of 399 genomes each with 10 and 20 % foreign DNA 13 and 59 are uncertain
/// with it (without 6 and 50; weight 0.000001: 24 and 65, 0.01: 47 and 96); HG02887 is found with
/// each of these weights.
const UNEVEN: f64 = 1e-8;
const LESS: [f64; 3] = [0.1, 0.2, 0.3];

/// weight of every genotype under unequal shares, relative to exp(`total`); terms below 1e-7 of it
/// are left out
fn uneven(rows: &[Vec<f64>], cand: &[Cand], dips: &[(usize, usize)], total: f64, around: Option<&Evidence>) -> Vec<f64> {
    let mut w = vec![0f64; dips.len()];
    let cut = total - 16.1;
    let max: Vec<f64> = rows.iter().map(|r| r.iter().cloned().fold(0.0, f64::max)).collect();
    let heaviest = cand.iter().map(|c| c.weight).fold(0.0, f64::max);
    for (i, s) in LESS.into_iter().enumerate() {
        let prior = UNEVEN / LESS.len() as f64;
        // the variants around the window for these unequal shares
        let far = around.map_or(0.0, |e| e.uneven[i]);
        let cut = cut - far;
        // candidates for the common and for the rare chromosome that can reach the limit at all
        let can = |share: f64| -> Vec<usize> { (0..cand.len()).filter(|&a| ln_prod(rows.iter().zip(&max).map(|(r, m)| share * r[a] + (1.0 - share) * m)) + (cand[a].weight * heaviest * prior).ln() > cut).collect() };
        let (more, less) = (can(1.0 - s), can(s));
        for &a in &more {
            for &b in &less {
                let (ca, cb) = (&cand[a], &cand[b]);
                let mut l = (ca.weight * cb.weight * prior).ln();
                for part in rows.chunks(PART) {
                    l += part.iter().map(|r| (1.0 - s) * r[a] + s * r[b]).product::<f64>().ln();
                    if l < cut {
                        break;
                    }
                }
                if l >= cut {
                    let k = (ca.allele.min(cb.allele), ca.allele.max(cb.allele));
                    w[dips.iter().position(|x| *x == k).unwrap()] += (l + far - total).exp();
                }
            }
        }
    }
    w
}

fn ln_prod(it: impl Iterator<Item = f64>) -> f64 {
    let (mut l, mut p) = (0f64, 1f64);
    for x in it {
        p *= x;
        if p < 1e-200 {
            l += p.ln();
            p = 1.0;
        }
    }
    l + p.ln()
}

/// Probability of each genotype of the target and of each share of foreign DNA from all fragments
/// and the known chromosomes. A foreign fragment is one of a chromosome drawn from the panel.
pub fn posterior(frags: &[Shown], target: Target, around: Option<&Evidence>) -> Posterior {
    let t = table();
    let cand = candidates(t, target);
    let all: f64 = t.iter().flat_map(|r| r.counts).sum();
    let freq: Vec<f64> = (0..PANEL.len()).map(|i| t.iter().filter(|r| r.alleles[i]).flat_map(|r| r.counts).sum::<f64>() / all).collect();
    let total: f64 = cand.iter().map(|c| c.weight).sum();
    // P(fragment | candidate), one row per fragment
    let mut rows: Vec<Vec<f64>> = vec![];
    let mut foreign: Vec<f64> = vec![];
    for f in frags {
        let panel: Vec<(usize, Obs)> = f.panel.iter().filter(|x| !PANEL_SKIP.contains(&PANEL[x.0].0) && (x.1.base == PANEL[x.0].1 || x.1.base == PANEL[x.0].2)).copied().collect();
        // the two sites say nothing about another variant that the known variants do not say better,
        // and an unusual APOE allele on known surroundings would mislead
        let sites = if target == Target::Apoe { f.sites } else { [None, None] };
        let n = panel.len() + sites.iter().flatten().count();
        if n == 0 {
            continue;
        }
        let off = FRAG_OFF * 0.5f64.powi(n as i32);
        let row: Vec<f64> = cand
            .iter()
            .map(|c| {
                let h = &HAPS[c.allele];
                let mut p = 1.0;
                for (o, base) in sites.iter().zip([h.1, h.2]) {
                    if let Some(o) = o {
                        p *= crate::call::p_base(o.base, base, o.qual.min(30));
                    }
                }
                for (i, o) in &panel {
                    let (_, r, a) = PANEL[*i];
                    let (pr, pa) = (crate::call::p_base(o.base, r, o.qual.min(30)), crate::call::p_base(o.base, a, o.qual.min(30)));
                    let share = match &c.around {
                        _ if target == Target::Variant(*i) => c.allele as f64,
                        Some(x) if x[*i] => 1.0 - SITE_ERR,
                        Some(_) => SITE_ERR,
                        None => freq[*i],
                    };
                    p *= share * pa + (1.0 - share) * pr;
                }
                (1.0 - FRAG_OFF) * p + off
            })
            .collect();
        foreign.push(row.iter().zip(&cand).map(|(x, c)| x * c.weight).sum::<f64>() / total);
        rows.push(row);
    }
    // the fragments that tell the chromosomes apart come first: hopeless pairs then drop out early
    let spread = |r: &Vec<f64>| r.iter().cloned().fold(0.0, f64::max) / r.iter().cloned().fold(f64::MAX, f64::min);
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by(|&a, &b| spread(&rows[b]).total_cmp(&spread(&rows[a])).then(a.cmp(&b)));
    let rows: Vec<Vec<f64>> = order.iter().map(|&i| rows[i].clone()).collect();
    let foreign: Vec<f64> = order.iter().map(|&i| foreign[i]).collect();
    let mut dips = vec![];
    let alleles = if target == Target::Apoe { 4 } else { 2 };
    for a in 0..alleles {
        for b in a..alleles {
            dips.push((a, b));
        }
    }
    let grid = grid_of(around);
    let max: Vec<f64> = rows.iter().map(|r| r.iter().cloned().fold(0.0, f64::max)).collect();
    let nf = rows.len();
    // (diplotype, share) -> logarithm of the largest term and the sum relative to it
    let mut top = vec![f64::MIN; dips.len() * grid.len()];
    let mut sum = vec![0f64; dips.len() * grid.len()];
    // a lower bound of the largest term, to leave out candidates that cannot matter
    let mut bound = f64::MIN;
    let mut upper: Vec<Vec<f64>> = vec![];
    let likely = grid.iter().map(|x| x.1).fold(f64::MIN, f64::max);
    for &(g, pg) in &grid {
        // with one foreign person only the sample without foreign DNA is summed here; the most likely
        // share tells how much that sample can matter
        if around.is_some() && g > 0.0 && pg < likely {
            upper.push(vec![]);
            continue;
        }
        let k = (1.0 - g) / 2.0;
        let up: Vec<f64> = (0..cand.len()).map(|a| ln_prod((0..nf).map(|f| k * (rows[f][a] + max[f]) + g * foreign[f])) + (2.0 * cand[a].weight).ln() + pg).collect();
        let mut a = (0..cand.len()).max_by(|&x, &y| up[x].total_cmp(&up[y])).unwrap();
        for _ in 0..3 {
            let with: Vec<f64> = (0..cand.len()).map(|b| ln_prod((0..nf).map(|f| k * (rows[f][a] + rows[f][b]) + g * foreign[f])) + (cand[a].weight * cand[b].weight).ln() + pg).collect();
            let b = (0..cand.len()).max_by(|&x, &y| with[x].total_cmp(&with[y])).unwrap();
            bound = bound.max(with[b]);
            a = b;
        }
        upper.push(up);
    }
    for (gi, &(g, pg)) in grid.iter().enumerate() {
        if around.is_some() && g > 0.0 {
            continue;
        }
        let k = (1.0 - g) / 2.0;
        // 1e-9 of the largest term
        let cut = bound - 20.7;
        let keep: Vec<usize> = (0..cand.len()).filter(|&a| upper[gi][a] > cut).collect();
        let m: Vec<Vec<f64>> = (0..nf).map(|f| keep.iter().map(|&a| k * rows[f][a] + g * foreign[f] / 2.0).collect()).collect();
        let most: Vec<f64> = m.iter().map(|r| r.iter().cloned().fold(0.0, f64::max)).collect();
        let mut rest = vec![0f64; nf.div_ceil(PART) + 1];
        let (mut prod, mut logs, mut left, mut line) = (vec![], vec![], vec![], vec![0f64; keep.len()]);
        for a in 0..keep.len() {
            // the partners of a that can still matter; after each part of the fragments the others go
            left.clear();
            left.extend(0..=a);
            // what the fragments from each part on can add at most with a and the best partner
            for (i, part) in m.chunks(PART).enumerate().rev() {
                rest[i] = rest[i + 1] + part.iter().zip(&most[i * PART..]).map(|(r, x)| r[a] + x).product::<f64>().ln();
            }
            logs.clear();
            logs.extend((0..=a).map(|b| (cand[keep[a]].weight * cand[keep[b]].weight * if a == b { 1.0 } else { 2.0 }).ln() + pg));
            for (i, part) in m.chunks(PART).enumerate() {
                prod.clear();
                prod.resize(left.len(), 1f64);
                for r in part {
                    let x = r[a];
                    if left.len() == a + 1 {
                        for (p, y) in prod.iter_mut().zip(r) {
                            *p *= x + y;
                        }
                    } else {
                        for (l, &b) in line.iter_mut().zip(&left) {
                            *l = r[b];
                        }
                        for (p, y) in prod.iter_mut().zip(&line) {
                            *p *= x + y;
                        }
                    }
                }
                let mut n = 0;
                for q in 0..left.len() {
                    let l = logs[q] + prod[q].ln();
                    if l + rest[i + 1] > cut {
                        left[n] = left[q];
                        logs[n] = l;
                        n += 1;
                    }
                }
                left.truncate(n);
                logs.truncate(n);
                if n == 0 {
                    break;
                }
            }
            for (&b, &l) in left.iter().zip(&logs) {
                let (ca, cb) = (&cand[keep[a]], &cand[keep[b]]);
                let k = (ca.allele.min(cb.allele), ca.allele.max(cb.allele));
                let i = dips.iter().position(|x| *x == k).unwrap() * grid.len() + gi;
                if l > top[i] {
                    sum[i] = sum[i] * (top[i] - l).exp() + 1.0;
                    top[i] = l;
                } else {
                    sum[i] += (l - top[i]).exp();
                }
            }
        }
    }
    if around.is_some() {
        // fragments that show the same bases with the same qualities are one kind, counted once
        let mut kinds: Vec<(Vec<f64>, f64, u32)> = vec![];
        let mut known: ahash::AHashMap<Vec<u64>, usize> = Default::default();
        for (r, f) in rows.iter().zip(&foreign) {
            let k = *known.entry(r.iter().map(|x| x.to_bits()).collect()).or_insert(kinds.len());
            if k == kinds.len() {
                kinds.push((r.clone(), *f, 0));
            }
            kinds[k].2 += 1;
        }
        let (kind, mean, times): (Vec<Vec<f64>>, Vec<f64>, Vec<u32>) = kinds.into_iter().fold(Default::default(), |mut v: (Vec<_>, Vec<_>, Vec<_>), x| { v.0.push(x.0); v.1.push(x.1); v.2.push(x.2); v });
        let others = Others::new(&cand);
        for (round, effort) in [SHORT, LONG].into_iter().enumerate() {
            // the long sums only where the short ones are within 1e-11 of the best
            let least = top.iter().cloned().fold(f64::MIN, f64::max) - 25.0;
            let before = top.clone();
            // 1e-9 beforehand: such a share does not matter
            // the likely shares first: what is far below the best term so far drops out early
            let mut order: Vec<usize> = (0..grid.len()).filter(|&gi| grid[gi].0 > 0.0 && grid[gi].1 > likely - 20.7).collect();
            order.sort_by(|&a, &b| grid[b].1.total_cmp(&grid[a].1).then(a.cmp(&b)));
            for gi in order {
                let (g, pg) = grid[gi];
                let best = top.iter().cloned().fold(f64::MIN, f64::max);
                for (d, r) in people(&kind, &times, &mean, &cand, &others, &dips, g, best - pg, &effort, &|d| round == 0 || before[d * grid.len() + gi] > least).into_iter().enumerate() {
                    let Some((t, s)) = r else { continue };
                    (top[d * grid.len() + gi], sum[d * grid.len() + gi]) = (t + pg, s);
                }
            }
            let m = top.iter().cloned().fold(f64::MIN, f64::max);
            let of = |own: bool| (0..top.len()).filter(|i| (grid[i % grid.len()].0 == 0.0) == own && sum[*i] > 0.0).map(|i| (top[i] - m).exp() * sum[i]).sum::<f64>();
            let (one, two) = (of(true), of(false));
            if two < LONG_FROM * (one + two) {
                break;
            }
            // a variant that stays uncertain with the short sums does not become certain with the long
            // ones, which mostly lower the quality; the promoter variants took more than half of the time
            if target != Target::Apoe && crate::around::linkage_on() {
                let each: Vec<f64> = (0..dips.len()).map(|d| (0..grid.len()).map(|g| d * grid.len() + g).filter(|i| sum[*i] > 0.0).map(|i| (top[i] - m).exp() * sum[i]).sum()).collect();
                let best = each.iter().cloned().fold(0.0, f64::max);
                if 1.0 - best / each.iter().sum::<f64>() > 10f64.powf((5.0 - crate::call::min_gq() as f64) / 10.0) {
                    break;
                }
            }
        }
    }
    let alone = {
        let m = top.iter().cloned().fold(f64::MIN, f64::max);
        m + top.iter().zip(&sum).filter(|x| *x.1 > 0.0).map(|(t, s)| (t - m).exp() * s).sum::<f64>().ln()
    };
    if let Some(e) = around.filter(|e| target == Target::Apoe && !e.own.is_empty()) {
        for g in 0..grid.len() {
            for (d, l) in linked(&e.own[g]).into_iter().enumerate() {
                top[d * grid.len() + g] += l;
            }
        }
    }
    let m = top.iter().cloned().fold(f64::MIN, f64::max);
    let w: Vec<f64> = top.iter().zip(&sum).map(|(t, s)| if *s > 0.0 { (t - m).exp() * s } else { 0.0 }).collect();
    let z: f64 = w.iter().sum();
    let n = grid.len();
    let mut genotypes: Vec<((usize, usize), f64)> = dips.iter().enumerate().map(|(i, d)| (*d, w[i * n..(i + 1) * n].iter().sum::<f64>() / z)).collect();
    let foreign: Vec<(f64, f64)> = (0..n).map(|g| (grid[g].0, (0..dips.len()).map(|i| w[i * n + g]).sum::<f64>() / z)).collect();
    if target == Target::Apoe && around.is_some_and(|e| !e.own.is_empty()) {
        let best = (0..dips.len()).max_by(|&a, &b| genotypes[a].1.total_cmp(&genotypes[b].1)).unwrap();
        let of = |d: usize| (0..n).map(|g| w[d * n + g] * if grid[g].0 >= 0.1 { SUSPECT } else { 1.0 }).sum::<f64>();
        // it lowers the quality of the most likely genotype and never replaces it
        let p = (of(best) / (0..dips.len()).map(of).sum::<f64>()).max(0.5);
        let had = genotypes[best].1;
        if p < had {
            let rest: f64 = (0..dips.len()).filter(|d| *d != best).map(of).sum();
            for (d, x) in genotypes.iter_mut().enumerate() {
                x.1 = if d == best { p } else { (1.0 - p) * of(d) / rest };
            }
        }
    }
    let mut objection = 0.0;
    if foreign[0].1 < 0.5 {
        let best = (0..dips.len()).max_by(|&a, &b| genotypes[a].1.total_cmp(&genotypes[b].1)).unwrap();
        let mut u = uneven(&rows, &cand, &dips, alone, around);
        // unequal shares that lead to the same genotype are no objection to it: HG02602 is e4/e4 with
        // 58 of 58 reads, although one of its chromosomes has a share of about 0.2 only
        let same = if around.is_some() { u[best] } else { 0.0 };
        u[best] = 0.0;
        let all: f64 = u.iter().sum::<f64>() / (1.0 + same);
        for x in u.iter_mut() {
            *x /= 1.0 + same;
        }
        objection = all / (1.0 + all);
        // it lowers the quality of the most likely genotype and never replaces it
        let scale = if all > 0.0 { (0.9 * genotypes[best].1 / all).min(1.0) } else { 0.0 };
        for (x, u) in genotypes.iter_mut().zip(&u) {
            x.1 = (x.1 + u * scale) / (1.0 + all * scale);
        }
    }
    Posterior { genotypes, foreign, uneven: objection }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// what the variants around the window say is limited: no pair falls more than 7 Phred behind the
    /// best, and the order stays
    #[test]
    fn linkage_is_bounded() {
        let l = linked(&[0.0, -1.0, -5.0, -500.0, -20.0, 3.0, -3.0, -8.0, -100.0, -1000.0]);
        assert!((l[5] - 3.0 * LINK_WEIGHT).abs() < 1e-9 && l[9] >= l[5] - 1.61 && l[0] > l[1] && l[1] > l[2] && l[4] >= l[3], "{l:?}");
    }
}
