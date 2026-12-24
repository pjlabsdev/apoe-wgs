//! The whole window as evidence: with few reads the two sites alone cannot decide, but the reads on
//! the 52 known variants around them show which of the chromosomes known from the 1000 Genomes
//! panel the sample carries. Every pair of known chromosomes is a candidate; its probability is its
//! frequency times the probability of all fragments, and the pairs are summed per diplotype.
//! Used only where the two sites leave the diplotype uncertain for want of reads (call.rs).
use crate::align::Obs;
use crate::call::HAPS;
use crate::db::{PANEL, PANEL_SKIP};
use std::sync::OnceLock;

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
            v.push(Cand { around: Some(around.clone()), allele: k, weight: (1.0 - UNKNOWN) * n / all * share });
        }
    }
    for (k, f) in freq.iter().enumerate() {
        v.push(Cand { around: None, allele: k, weight: UNKNOWN * f });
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
fn uneven(rows: &[Vec<f64>], cand: &[Cand], dips: &[(usize, usize)], total: f64) -> Vec<f64> {
    let mut w = vec![0f64; dips.len()];
    let cut = total - 16.1;
    let max: Vec<f64> = rows.iter().map(|r| r.iter().cloned().fold(0.0, f64::max)).collect();
    let heaviest = cand.iter().map(|c| c.weight).fold(0.0, f64::max);
    for s in LESS {
        let prior = UNEVEN / LESS.len() as f64;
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
                    w[dips.iter().position(|x| *x == k).unwrap()] += (l - total).exp();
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
pub fn posterior(frags: &[Shown], target: Target) -> Posterior {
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
    let grid = shares();
    let max: Vec<f64> = rows.iter().map(|r| r.iter().cloned().fold(0.0, f64::max)).collect();
    let nf = rows.len();
    // (diplotype, share) -> logarithm of the largest term and the sum relative to it
    let mut top = vec![f64::MIN; dips.len() * grid.len()];
    let mut sum = vec![0f64; dips.len() * grid.len()];
    // a lower bound of the largest term, to leave out candidates that cannot matter
    let mut bound = f64::MIN;
    let mut upper: Vec<Vec<f64>> = vec![];
    for &(g, pg) in &grid {
        let k = (1.0 - g) / 2.0;
        let up: Vec<f64> = (0..cand.len()).map(|a| ln_prod((0..nf).map(|f| k * (rows[f][a] + max[f]) + g * foreign[f])) + (2.0 * cand[a].weight * pg).ln()).collect();
        let mut a = (0..cand.len()).max_by(|&x, &y| up[x].total_cmp(&up[y])).unwrap();
        for _ in 0..3 {
            let with: Vec<f64> = (0..cand.len()).map(|b| ln_prod((0..nf).map(|f| k * (rows[f][a] + rows[f][b]) + g * foreign[f])) + (cand[a].weight * cand[b].weight * pg).ln()).collect();
            let b = (0..cand.len()).max_by(|&x, &y| with[x].total_cmp(&with[y])).unwrap();
            bound = bound.max(with[b]);
            a = b;
        }
        upper.push(up);
    }
    for (gi, &(g, pg)) in grid.iter().enumerate() {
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
            logs.extend((0..=a).map(|b| (cand[keep[a]].weight * cand[keep[b]].weight * pg * if a == b { 1.0 } else { 2.0 }).ln()));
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
    let m = top.iter().cloned().fold(f64::MIN, f64::max);
    let w: Vec<f64> = top.iter().zip(&sum).map(|(t, s)| if *s > 0.0 { (t - m).exp() * s } else { 0.0 }).collect();
    let z: f64 = w.iter().sum();
    let n = grid.len();
    let mut genotypes: Vec<((usize, usize), f64)> = dips.iter().enumerate().map(|(i, d)| (*d, w[i * n..(i + 1) * n].iter().sum::<f64>() / z)).collect();
    let foreign: Vec<(f64, f64)> = (0..n).map(|g| (grid[g].0, (0..dips.len()).map(|i| w[i * n + g]).sum::<f64>() / z)).collect();
    let mut objection = 0.0;
    if foreign[0].1 < 0.5 {
        let best = (0..dips.len()).max_by(|&a, &b| genotypes[a].1.total_cmp(&genotypes[b].1)).unwrap();
        let mut u = uneven(&rows, &cand, &dips, m + z.ln());
        u[best] = 0.0;
        let all: f64 = u.iter().sum();
        objection = all / (1.0 + all);
        // it lowers the quality of the most likely genotype and never replaces it
        let scale = if all > 0.0 { (0.9 * genotypes[best].1 / all).min(1.0) } else { 0.0 };
        for (x, u) in genotypes.iter_mut().zip(&u) {
            x.1 = (x.1 + u * scale) / (1.0 + all * scale);
        }
    }
    Posterior { genotypes, foreign, uneven: objection }
}
