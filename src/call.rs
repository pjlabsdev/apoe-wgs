//! From the fragments on the window to the result: duplicates out, one observation per fragment
//! and site, genotype likelihoods at rs429358 and rs7412, the phase of a double heterozygote from
//! fragments that cover both sites, and the APOE diplotype (e2/e2 ... e4/e4).
use crate::align::Obs;
use crate::around::Evidence;
use crate::db::{SITES, allele};
use crate::reads::Frag;
use serde::Serialize;
use serde_json::json;

/// bases below this quality are not used (bcftools mpileup's default --min-BQ)
pub fn min_bq() -> u8 {
    std::env::var("APOE_MIN_BQ").ok().and_then(|v| v.parse().ok()).unwrap_or(13)
}

/// smallest diplotype quality (and genotype and phase quality) that counts as a call. 30 = at most
/// 0.1 % wrong: on 17 760 thinned copies (validation/results/replicates.txt) 1 of 11 124 certain calls
/// was wrong, with 20 it was 11 of 14 282; at 30x nothing changes (lowest quality 70).
pub fn min_gq() -> u32 {
    std::env::var("APOE_MIN_GQ").ok().and_then(|v| v.parse().ok()).unwrap_or(if joint_on() { 30 } else { 20 })
}

/// APOE_DEDUP=0 keeps fragments with the same outer ends (PCR and optical duplicates)
pub fn dedup_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_DEDUP").as_deref() != Ok("0"))
}

/// share of fragments over both sites assumed to be wrong as a whole (phase evidence of one
/// fragment is at most log10(0.95 / 0.0125) = 1.9, Phred 19: two agreeing fragments are needed)
const FRAG_ERR: f64 = 0.05;

/// APOE_PRIOR=0: genotype quality from the likelihoods alone (flat prior), as in the first version
pub fn prior_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_PRIOR").as_deref() != Ok("0"))
}

/// alternative allele frequencies for the genotype prior (Hardy-Weinberg): rs429358 C 0.15 and
/// rs7412 T 0.08, the worldwide frequencies of the 1000 Genomes 30x panel (3202 samples: AC 968 and
/// 494 of 6404 haplotypes, rounded up). On the 222 HPRC genomes thinned to 5x the prior made 176
/// instead of 133 diplotypes certain, none of them wrong (flat prior: APOE_PRIOR=0).
const ALT_FREQ: [f64; 2] = [0.15, 0.08];

/// largest quality of a genotype or diplotype (as GATK and bcftools cap GQ)
const MAX_Q: u32 = 99;

/// population allele frequencies used only for the prior odds of e2/e4 against e1/e3 when the
/// reads do not show the phase: e2 7 %, e3 78 %, e4 14 %, e1 0.03 % (worldwide ranges of the
/// 1000 Genomes and gnomAD v4 haplotypes; e1 is seen in about 1 of 3 000 haplotypes)
const FREQ: [(&str, f64); 4] = [("e1", 0.0003), ("e2", 0.07), ("e3", 0.78), ("e4", 0.14)];

/// APOE_JOINT=0: the first model (each site called on its own with ALT_FREQ, diplotype quality =
/// the smallest of the two genotype qualities and the phase quality). Default: one posterior over
/// the ten diplotypes of e1 to e4 (joint()).
pub fn joint_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_JOINT").as_deref() != Ok("0"))
}

/// APOE_BALANCE=0: a heterozygous genotype is not checked for its allele balance, as before.
/// Default: when the two alleles of a heterozygous genotype are too unequal for one diploid genome
/// (balance(), Phred at least min_gq()), the genotype and the diplotype are uncertain. Measured on
/// 222 genomes mixed with 10 % reads of another genome: 8 certain wrong diplotypes without the
/// check (validation/results/mix).
pub fn balance_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| joint_on() && std::env::var("APOE_BALANCE").as_deref() != Ok("0"))
}

/// Phred of the two-sided binomial probability of an allele split at least as unequal as `a` and
/// `b` fragments when both alleles are equally likely (a real heterozygous site), at most MAX_Q
pub fn balance(a: u32, b: u32) -> u32 {
    let (k, n) = (a.min(b), a + b);
    if n == 0 {
        return 0;
    }
    // ln of sum_{i<=k} C(n,i) 0.5^n, terms built up from C(n,0)
    let mut lc = 0f64;
    let mut terms = vec![0f64];
    for i in 1..=k {
        lc += (((n - i + 1) as f64) / i as f64).ln();
        terms.push(lc);
    }
    let m = terms.iter().cloned().fold(f64::MIN, f64::max);
    let ln_p = m + terms.iter().map(|t| (t - m).exp()).sum::<f64>().ln() - n as f64 * std::f64::consts::LN_2;
    let p = (2.0 * ln_p.exp()).min(1.0);
    phred(p)
}

/// haplotypes as (base at rs429358, base at rs7412) with the frequencies of the joint model:
/// rs429358 C = e4 + e1 = 0.15 and rs7412 T = e2 + e1 = 0.08 as in ALT_FREQ, e1 as in FREQ
pub(crate) const HAPS: [(&str, u8, u8, f64); 4] = [("e1", b'C', b'T', 0.0003), ("e2", b'T', b'T', 0.0797), ("e3", b'T', b'C', 0.7703), ("e4", b'C', b'C', 0.1497)];

/// frequency of e1 for the question whether a result would also stand if e1 were not that rare.
/// With 0.0003 one read of the common allele is nearly enough to rule e1 out, so an e1/e3 sample
/// with few reads became a certain e3/e4 or e2/e3 (simulated: 3 420 thinned e1/e3 copies).
pub(crate) const E1_CAUTIOUS: f64 = 0.03;

fn freq(a: &str) -> f64 {
    FREQ.iter().find(|x| x.0 == a).map_or(1e-6, |x| x.1)
}

#[derive(Serialize, Clone, Debug)]
pub struct SiteCall {
    pub id: &'static str,
    pub pos_grch38: usize,
    pub ref_base: String,
    pub alt_base: String,
    /// "T/T", "T/C", "C/C" ... (plus-strand bases, reference first), or "uncertain"
    pub genotype: String,
    /// the most likely genotype, also when it is not a call
    pub best: String,
    /// Phred-scaled genotype likelihoods of ref/ref, ref/alt, alt/alt (best = 0)
    pub pl: [u32; 3],
    /// genotype quality: Phred of the posterior probability that the best genotype is wrong
    /// (Hardy-Weinberg prior of the site, see ALT_FREQ), at most 99
    pub gq: u32,
    /// fragments that read the site with a base of at least min_bq: reference, alternative,
    /// another base; fragments whose two mates disagree there; bases below min_bq or deletions
    pub depth: u32,
    pub ref_count: u32,
    pub alt_count: u32,
    pub other_count: u32,
    pub mate_conflicts: u32,
    pub low_quality: u32,
    pub mean_qual: f64,
    /// heterozygous best genotype: Phred of the allele balance (balance()); at min_gq() or more the
    /// split does not fit one diploid genome and the genotype is uncertain. Absent otherwise and
    /// with APOE_BALANCE=0.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub balance: Option<u32>,
    /// in a mixed sample (mixture quality from min_gq), for a heterozygous best genotype: log10 of
    /// how much better the fraction of the second genome explains the two allele counts than an
    /// even split; from MIX_MIN_LR the genotype is uncertain. Absent otherwise.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mixture_lr: Option<f64>,
    /// alternative alleles of the best genotype (0, 1, 2)
    #[serde(skip)]
    pub best_alt: usize,
}

#[derive(Serialize, Clone, Debug)]
pub struct Phase {
    /// fragments that read both sites: haplotypes T-T, T-C, C-C, C-T (rs429358-rs7412)
    pub tt: u32,
    pub tc: u32,
    pub cc: u32,
    pub ct: u32,
    /// fragments with another base at one of the sites
    pub other: u32,
    /// only for double heterozygotes: log10 likelihood ratio of e2/e4 against e1/e3 from the
    /// reads alone, and the Phred quality of the decision with the population prior
    pub read_lod: Option<f64>,
    pub quality: Option<u32>,
    /// "reads" (the fragments decide), "reads_and_population" (the fragments reach the quality
    /// only together with the population frequencies), "population" (no or too few fragments:
    /// the prior decides, never a certain call), or null
    pub decided_by: Option<&'static str>,
}

#[derive(Serialize, Clone, Debug)]
pub struct Diplotype {
    /// "e3/e4" etc. (e = epsilon), or "uncertain"
    pub call: String,
    pub best: String,
    pub quality: u32,
    /// for a double heterozygote: the other diplotype with the same genotypes
    pub alternative: Option<String>,
    pub note_key: &'static str,
}

#[derive(Serialize, Clone, Debug, Default)]
pub struct FragStats {
    pub fragments: usize,
    pub duplicates: usize,
    pub kept: usize,
}

/// alternative allele frequency assumed for every rare variant: one value for all, not that of
/// a population (they differ between populations and are below 1 % in most)
const RARE_FREQ: f64 = 0.001;
/// fragments with the variant base needed to report it
const RARE_MIN_ALT: u32 = 2;

#[derive(Serialize, Clone, Debug)]
pub struct RareCall {
    pub id: &'static str,
    pub name: &'static str,
    pub change: &'static str,
    pub pos_grch38: usize,
    pub ref_base: String,
    pub alt_base: String,
    /// "found" (the variant is there, heterozygous or homozygous: the reference genotype is
    /// excluded with the quality needed and at least RARE_MIN_ALT fragments show the variant), "not_found" (the reads alone exclude a heterozygous carrier with the quality
    /// needed), "uncertain" (too few reads for either) or "not_covered" (no read)
    pub status: &'static str,
    /// most likely genotype ("C/C", "C/A", "A/A") and its quality with the prior RARE_FREQ
    pub best: String,
    pub gq: u32,
    /// Phred-scaled genotype likelihoods of ref/ref, ref/alt, alt/alt (best = 0)
    pub pl: [u32; 3],
    pub depth: u32,
    pub ref_count: u32,
    pub alt_count: u32,
    pub other_count: u32,
}

/// Known variants of the window with unequal alleles: the sign of reads from a second genome
/// (contamination, sample mix). APOE_MIXTURE=0 switches the test off.
#[derive(Serialize, Clone, Debug, Default)]
pub struct Mixture {
    /// Phred of the chance that the allele counts of all tested positions come from one diploid
    /// genome (chi-square of the summed likelihood ratios against an even split, one degree of
    /// freedom per position)
    pub quality: u32,
    /// positions with at least MIX_MIN_READS fragments of each allele
    pub tested: u32,
    /// share of the rarer allele, pooled over the tested positions where it is below MIX_MINOR
    pub fraction: Option<f64>,
    /// every panel position with a second allele: (GRCh38 position, reference fragments, other fragments)
    pub sites: Vec<(usize, u32, u32)>,
}

/// fragments of each allele that a panel position needs to be tested (measured on the HPRC
/// development genomes: with 3, single sequencing errors do not reach the test)
pub const MIX_MIN_READS: u32 = 3;
/// a rarer allele below this share counts for the pooled fraction of the second genome
pub const MIX_MINOR: f64 = 0.35;
/// a heterozygous site is uncertain in a mixed sample when the pooled fraction explains its allele
/// counts at least a tenth as well as an even split (log10 likelihood ratio from -1)
pub const MIX_MIN_LR: f64 = -1.0;

/// upper tail of the chi-square distribution with k degrees of freedom (regularised incomplete
/// gamma function: series below a + 1, continued fraction above)
pub fn chi2_sf(x: f64, k: u32) -> f64 {
    let (a, x) = (k as f64 / 2.0, x / 2.0);
    if x <= 0.0 || k == 0 {
        return 1.0;
    }
    let lg = ln_gamma(a);
    if x < a + 1.0 {
        let (mut sum, mut t, mut n) = (1.0 / a, 1.0 / a, a);
        for _ in 0..10_000 {
            n += 1.0;
            t *= x / n;
            sum += t;
            if t.abs() < sum.abs() * 1e-15 {
                break;
            }
        }
        (1.0 - sum * (-x + a * x.ln() - lg).exp()).max(0.0)
    } else {
        let tiny = 1e-300;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / tiny;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..10_000 {
            let an = -(i as f64) * (i as f64 - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < tiny { d = tiny; }
            c = b + an / c;
            if c.abs() < tiny { c = tiny; }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-15 {
                break;
            }
        }
        (-x + a * x.ln() - lg).exp() * h
    }
}

/// ln of the gamma function (Lanczos, g = 7)
fn ln_gamma(x: f64) -> f64 {
    const C: [f64; 9] = [0.999_999_999_999_809_9, 676.520_368_121_885_1, -1_259.139_216_722_402_8, 771.323_428_777_653_1, -176.615_029_162_140_6, 12.507_343_278_686_905, -0.138_571_095_265_720_12, 9.984_369_578_019_572e-6, 1.505_632_735_149_311_6e-7];
    let x = x - 1.0;
    let mut a = C[0];
    let t = x + 7.5;
    for (i, c) in C.iter().enumerate().skip(1) {
        a += c / (x + i as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

/// log10 of how much better the pooled fraction `g` of a second genome explains `a` and `b`
/// fragments of the two alleles of a heterozygous site than an even split
pub fn mix_lr(a: u32, b: u32, g: f64) -> f64 {
    let (m, n) = (a.min(b) as f64, (a + b) as f64);
    (m * g.ln() + (n - m) * (1.0 - g).ln() - n * 0.5f64.ln()) / std::f64::consts::LN_10
}

/// the mixture test from (reference, other) fragments per panel position
pub fn mixture_of(counts: &[(usize, u32, u32)]) -> Mixture {
    let (mut x, mut k, mut mi, mut to) = (0f64, 0u32, 0u32, 0u32);
    let mut sites = vec![];
    for &(pos, r, a) in counts {
        if a > 0 {
            sites.push((pos, r, a));
        }
        if r < MIX_MIN_READS || a < MIX_MIN_READS {
            continue;
        }
        let (n, f) = ((r + a) as f64, a as f64 / (r + a) as f64);
        x += 2.0 * (a as f64 * (f / 0.5).ln() + r as f64 * ((1.0 - f) / 0.5).ln());
        k += 1;
        if (r.min(a) as f64) < MIX_MINOR * n {
            mi += r.min(a);
            to += r + a;
        }
    }
    let quality = if k == 0 { 0 } else { phred(chi2_sf(x, k)) };
    Mixture { quality, tested: k, fraction: if to > 0 { Some((mi as f64 / to as f64 * 10_000.0).round() / 10_000.0) } else { None }, sites }
}

/// The variant linked to rs7412 (db::LINKED) in the result
#[derive(Serialize, Clone, Debug)]
pub struct Linked {
    pub pos_grch38: usize,
    pub ref_count: u32,
    pub alt_count: u32,
    /// log10 of the factor that the fragments at the linked variant put on every diplotype
    /// without T at rs7412 (0: no objection; -2: such a diplotype is 100 times less likely)
    pub objection: f64,
}

/// assumed share of wrong bases at the linked variant
const LINKED_ERR: f64 = 0.01;

/// log10 factor (at most 0) on the diplotype of haplotypes `a` and `b` from `r` reference and
/// `al` other fragments at the linked variant: 0 for a diplotype with T at rs7412; otherwise how
/// much worse it explains the fragments than a carrier of e2 would, never better
pub fn linked_objection(a: usize, b: usize, r: u32, al: u32) -> f64 {
    if HAPS[a].2 == b'T' || HAPS[b].2 == b'T' {
        return 0.0;
    }
    let q = crate::db::LINKED_T;
    let (r, al, e) = (r as f64, al as f64, LINKED_ERR);
    let lg = [r * (1.0 - e).log10() + al * e.log10(), (r + al) * 0.5f64.log10(), r * e.log10() + al * (1.0 - e).log10()];
    let m = lg.iter().cloned().fold(f64::MIN, f64::max);
    let lp = |qa: f64, qb: f64| {
        let g = [(1.0 - qa) * (1.0 - qb), qa * (1.0 - qb) + qb * (1.0 - qa), qa * qb];
        m + (0..3).map(|i| g[i] * 10f64.powf(lg[i] - m)).sum::<f64>().log10()
    };
    (lp(q[a], q[b]) - lp(q[1], q[2]).max(lp(q[1], q[1]))).min(0.0)
}

/// what a fragment shows at the panel positions: one base per position, mates must agree, bases
/// from min_bq (as at the two sites)
fn panel_obs(f: &Frag, bq: u8) -> Vec<(usize, Obs)> {
    (0..crate::db::PANEL.len())
        .filter_map(|k| {
            let v: Vec<Obs> = f.mates.iter().flatten().filter_map(|m| m.panel.get(k).copied().flatten()).filter(|x| x.qual >= bq).collect();
            match v.as_slice() {
                [x] => Some((k, *x)),
                [x, y] if x.base == y.base => Some((k, if x.qual >= y.qual { *x } else { *y })),
                _ => None,
            }
        })
        .collect()
}

/// fragments per allele at every used panel position: one base per fragment, mates must agree,
/// bases from min_bq (as at the two sites)
fn panel_counts(kept: &[&Frag], bq: u8) -> Vec<(usize, u32, u32)> {
    crate::db::PANEL
        .iter()
        .enumerate()
        .filter(|(_, p)| !crate::db::PANEL_SKIP.contains(&p.0))
        .map(|(k, &(pos, refb, alt))| {
            let (mut r, mut a) = (0u32, 0u32);
            for f in kept {
                let v: Vec<Obs> = f.mates.iter().flatten().filter_map(|m| m.panel.get(k).copied().flatten()).filter(|x| x.qual >= bq).collect();
                let b = match v.as_slice() {
                    [x] => x.base,
                    [x, y] if x.base == y.base => x.base,
                    _ => continue,
                };
                if b == refb {
                    r += 1
                } else if b == alt {
                    a += 1
                }
            }
            (pos, r, a)
        })
        .collect()
}

/// One rare variant from the kept fragments: the same counting as at the two sites (one base per
/// fragment, mates must agree, bases from min_bq). "found" needs the posterior, "not_found" the
/// reads alone (about ten reference reads), so the rarity never stands in for reads.
fn rare_call(k: usize, kept: &[&Frag], bq: u8, mix: Option<&Mixture>) -> RareCall {
    let s = &crate::db::RARE[k];
    let mut ll = [0f64; 3];
    let (mut r, mut a, mut o) = (0u32, 0u32, 0u32);
    for f in kept {
        let v: Vec<Obs> = f.mates.iter().flatten().filter_map(|m| m.rare[k]).filter(|x| x.base != b'-' && x.base != b'N' && x.qual >= bq).collect();
        let x = match v.as_slice() {
            [x] => *x,
            [x, y] if x.base == y.base => if x.qual >= y.qual { *x } else { *y },
            _ => continue,
        };
        let (pr, pa) = (p_base(x.base, s.refb, x.qual), p_base(x.base, s.alt, x.qual));
        ll[0] += pr.log10();
        ll[1] += (0.5 * pr + 0.5 * pa).log10();
        ll[2] += pa.log10();
        if x.base == s.refb {
            r += 1
        } else if x.base == s.alt {
            a += 1
        } else {
            o += 1
        }
    }
    let top = ll.iter().cloned().fold(f64::MIN, f64::max);
    let pl = ll.map(|l| ((-10.0 * (l - top)).round() as u32).min(9999));
    let p = RARE_FREQ;
    let pri = [(1.0 - p) * (1.0 - p), 2.0 * p * (1.0 - p), p * p];
    let lp: Vec<f64> = (0..3).map(|i| ll[i] + pri[i].log10()).collect();
    let m = lp.iter().cloned().fold(f64::MIN, f64::max);
    let post: Vec<f64> = lp.iter().map(|x| 10f64.powf(x - m)).collect();
    let z: f64 = post.iter().sum();
    let bi = (0..3).max_by(|&a, &b| post[a].total_cmp(&post[b]).then(b.cmp(&a))).unwrap();
    let gq = quality((z - post[bi]) / z);
    let (rb, ab) = crate::db::rare_alleles(k);
    let gts = [format!("{rb}/{rb}"), format!("{rb}/{ab}"), format!("{ab}/{ab}")];
    let depth = r + a + o;
    let status = if depth == 0 {
        "not_covered"
    } else if bi == 1 && balance_on() && balance(r, a) >= min_gq() {
        // far too few fragments with the variant for a heterozygous carrier, far too many for
        // errors: reads of another genome, or an artefact
        "uncertain"
    } else if bi == 1 && mix.is_some_and(|m| m.quality >= min_gq() && m.fraction.is_some_and(|g| mix_lr(r, a, g) >= MIX_MIN_LR)) {
        // a mixed sample, and the second genome explains these fragments about as well as a carrier
        "uncertain"
    } else if bi > 0 && quality(post[0] / z) >= min_gq() && a >= RARE_MIN_ALT {
        // the variant is there (heterozygous or homozygous); which of the two is `best` with `gq`
        "found"
    } else if bi == 0 && pl[1].min(pl[2]) >= min_gq() {
        "not_found"
    } else {
        "uncertain"
    };
    RareCall { id: s.id, name: s.name, change: s.change, pos_grch38: s.pos, ref_base: rb, alt_base: ab, status, best: gts[bi].clone(), gq, pl, depth, ref_count: r, alt_count: a, other_count: o }
}

/// the genotype of one promoter variant of db::PROMOTER
#[derive(Clone, Debug, serde::Serialize)]
pub struct PromoterCall {
    pub id: &'static str,
    pub name: &'static str,
    pub pos_grch38: usize,
    pub ref_base: String,
    pub alt_base: String,
    /// the genotype ("A/A", "A/T", "T/T") when its quality reaches min_gq, the reads alone reach
    /// PROMOTER_MIN_READS_Q for the same genotype and a heterozygous genotype passes the allele
    /// balance and shows no sign of a second genome, otherwise "uncertain"
    pub genotype: String,
    /// most likely genotype ("no reads" without a fragment) and its quality
    pub best: String,
    pub gq: u32,
    /// quality of the most likely genotype from the reads alone (needed PROMOTER_MIN_READS_Q)
    pub reads_quality: u32,
    /// the genotype and gq are from the model of the whole window (haps.rs), because the reads at
    /// this variant are few or the sample shows a trace of a second genome
    #[serde(skip_serializing_if = "without_window")]
    pub by_haplotypes: bool,
    /// Phred-scaled likelihoods of the three genotypes from the reads alone (0 = most likely)
    pub pl: [u32; 3],
    pub depth: u32,
    pub ref_count: u32,
    pub alt_count: u32,
    pub other_count: u32,
}

/// One promoter variant from the kept fragments, counted as at the two sites (one base per
/// fragment, mates must agree, bases from min_bq): likelihoods of the three genotypes, prior from
/// the allele frequency (Hardy-Weinberg), quality of the most likely genotype.
/// Lowest quality from the reads alone for a promoter genotype. Measured on the 17,760 thinned
/// copies (53,280 genotypes): with the limit of 30 alone 4 wrong genotypes (a heterozygous site
/// that showed one allele), with 40 none (validation/results/promoter/replicates.txt).
pub const PROMOTER_MIN_READS_Q: u32 = 40;
/// Mixture quality from which a heterozygous promoter genotype must be well balanced
/// (PROMOTER_MIX_BALANCE); from min_gq() it is not given at all. Measured on the mixed samples:
/// the six wrong genotypes at 10 % and 20 % foreign reads were all heterozygous with a mixture
/// quality of 12 or more (validation/results/promoter/mix_*.txt).
pub const PROMOTER_MIX_Q: u32 = 10;
/// Highest Phred of the allele balance (balance()) of a heterozygous promoter genotype when the
/// mixture quality is PROMOTER_MIX_Q or more: 5 means a split as unequal has a probability of
/// about 0.28 or more in one genome. Measured: with 7, one wrong genotype in the HPRC samples
/// with 20 % foreign reads; with 6 and 5 none there, none in the thinned copies and none in
/// the mixed trio children, which were not used to set it (validation/results/promoter).
pub const PROMOTER_MIX_BALANCE: u32 = 5;
/// The same balance is asked of a heterozygous genotype from the model of the whole window when the
/// mixture quality reaches this or the model itself finds foreign DNA more likely than not.
/// Measured on the mixed samples: without it 7 wrong genotypes at 30x with 20 % foreign reads.
pub const PROMOTER_TRACE: u32 = 20;

/// with APOE_HAPLOTYPES=0 the JSON has no field `by_haplotypes`, as before
fn without_window(_: &bool) -> bool {
    !crate::haps::on()
}

fn promoter_call<'a>(k: usize, kept: &[&Frag], bq: u8, mix: Option<&Mixture>, model: bool, foreign_seen: bool, around: &dyn Fn() -> Option<&'a Evidence>) -> PromoterCall {
    let s = &crate::db::PROMOTER[k];
    let pk = crate::db::PANEL.iter().position(|p| p.0 == s.pos).expect("promoter variant in PANEL");
    let mut ll = [0f64; 3];
    let (mut r, mut a, mut o) = (0u32, 0u32, 0u32);
    for f in kept {
        let v: Vec<Obs> = f.mates.iter().flatten().filter_map(|m| m.panel.get(pk).copied().flatten()).filter(|x| x.base != b'-' && x.base != b'N' && x.qual >= bq).collect();
        let x = match v.as_slice() {
            [x] => *x,
            [x, y] if x.base == y.base => if x.qual >= y.qual { *x } else { *y },
            _ => continue,
        };
        let (pr, pa) = (p_base(x.base, s.refb, x.qual), p_base(x.base, s.alt, x.qual));
        ll[0] += pr.log10();
        ll[1] += (0.5 * pr + 0.5 * pa).log10();
        ll[2] += pa.log10();
        if x.base == s.refb {
            r += 1
        } else if x.base == s.alt {
            a += 1
        } else {
            o += 1
        }
    }
    let top = ll.iter().cloned().fold(f64::MIN, f64::max);
    let pl = ll.map(|l| ((-10.0 * (l - top)).round() as u32).min(9999));
    let p = s.af;
    let pri = [(1.0 - p) * (1.0 - p), 2.0 * p * (1.0 - p), p * p];
    let lp: Vec<f64> = (0..3).map(|i| ll[i] + pri[i].log10()).collect();
    let m = lp.iter().cloned().fold(f64::MIN, f64::max);
    let post: Vec<f64> = lp.iter().map(|x| 10f64.powf(x - m)).collect();
    let z: f64 = post.iter().sum();
    let bi = (0..3).max_by(|&a, &b| post[a].total_cmp(&post[b]).then(b.cmp(&a))).unwrap();
    let gq = quality((z - post[bi]) / z);
    let (rb, ab) = (s.refb as char, s.alt as char);
    let gts = [format!("{rb}/{rb}"), format!("{rb}/{ab}"), format!("{ab}/{ab}")];
    let depth = r + a + o;
    // quality of the same genotype from the reads alone (all three genotypes equally likely
    // beforehand): the frequency of the variant must not carry a genotype the reads do not
    let fm: f64 = ll.iter().map(|l| 10f64.powf(l - top)).sum();
    let bf = (0..3).max_by(|&a, &b| ll[a].total_cmp(&ll[b]).then(b.cmp(&a))).unwrap();
    let rq = quality((fm - 1.0) / fm);
    // a heterozygous genotype needs balanced alleles and a sample without a sign of a second
    // genome (the window test at PROMOTER_MIX_Q, lower than the limit of the diplotype)
    let not_one = bi == 1 && ((balance_on() && balance(r, a) >= min_gq()) || mix.is_some_and(|m| m.quality >= min_gq() || (m.quality >= PROMOTER_MIX_Q && balance(r, a) > PROMOTER_MIX_BALANCE)));
    let called = depth > 0 && gq >= min_gq() && bf == bi && rq >= PROMOTER_MIN_READS_Q && !not_one;
    let by_reads = PromoterCall {
        id: s.id,
        name: s.name,
        pos_grch38: s.pos,
        ref_base: rb.to_string(),
        alt_base: ab.to_string(),
        genotype: if called { gts[bi].clone() } else { "uncertain".into() },
        best: if depth == 0 { "no reads".into() } else { gts[bi].clone() },
        gq: if depth == 0 { 0 } else { gq },
        reads_quality: if depth == 0 || bf != bi { 0 } else { rq },
        by_haplotypes: false,
        pl,
        depth,
        ref_count: r,
        alt_count: a,
        other_count: o,
    };
    let trace = mix.map_or(0, |m| m.quality);
    if !model || depth == 0 || (called && depth >= PLENTY && trace < NO_TRACE && !foreign_seen) {
        return by_reads;
    }
    // too few reads or a trace of a second genome: the model of the whole window decides
    let shown: Vec<crate::haps::Shown> = kept.iter().map(|f| crate::haps::Shown { sites: [None, None], panel: panel_obs(f, bq) }).collect();
    let m = crate::haps::posterior(&shown, crate::haps::Target::Variant(pk), around());
    let (i, q) = top_of(&m.genotypes.iter().map(|x| x.1).collect::<Vec<_>>());
    let bal = balance(r, a);
    let foreign = trace >= PROMOTER_TRACE || foreign_seen || m.foreign[0].1 < 0.5;
    let refused = (i == 1 && if foreign { bal > PROMOTER_MIX_BALANCE } else { bal >= MODEL_BALANCE }) || (i != bi && gq >= min_gq());
    PromoterCall {
        genotype: if q >= min_gq() && !refused { gts[i].clone() } else { "uncertain".into() },
        best: gts[i].clone(),
        gq: q,
        reads_quality: if bf == i { rq } else { 0 },
        by_haplotypes: true,
        ..by_reads
    }
}

pub struct Result {
    /// the promoter variants of db::PROMOTER (empty with APOE_PROMOTER=0 or APOE_MIXTURE=0)
    pub promoter: Vec<PromoterCall>,
    pub sites: Vec<SiteCall>,
    pub phase: Phase,
    pub diplotype: Diplotype,
    pub frags: FragStats,
    /// per kept fragment and site: the observation used (for the details page)
    pub used: Vec<[Option<Obs>; 2]>,
    /// window starts and ends of the kept reads (coverage along the window)
    pub spans: Vec<(u32, u32)>,
    /// probability of each of the ten diplotypes ("e1/e1" ... "e4/e4") after the reads (joint
    /// model; empty with APOE_JOINT=0)
    pub posterior: Vec<(String, f64)>,
    /// the rare variants of db::RARE (empty with APOE_RARE=0)
    pub rare: Vec<RareCall>,
    /// the mixture test over the known variants of the window (None with APOE_MIXTURE=0 or APOE_JOINT=0)
    pub mixture: Option<Mixture>,
    /// the variant linked to rs7412 (None with APOE_LINKED=0, APOE_MIXTURE=0 or APOE_JOINT=0)
    pub linked: Option<Linked>,
    /// the number of e4 alleles (None with APOE_E4COUNT=0 or APOE_JOINT=0)
    pub e4: Option<E4Count>,
    /// the known chromosomes of the window, where the two sites alone were not enough (else None)
    pub haplotypes: Option<Haplotypes>,
    /// the variants around the window, where they were read (around.rs)
    pub around: Option<Evidence>,
}

/// What all variants of the window together say (haps.rs), and what the result rests on.
#[derive(Serialize, Clone, Debug)]
pub struct Haplotypes {
    /// most likely diplotype and Phred of the probability that it is wrong
    pub best: String,
    pub quality: u32,
    /// the same from the two sites alone
    pub sites_best: String,
    pub sites_quality: u32,
    /// probability that the sample holds foreign DNA, and the expected share of it
    pub foreign_probability: f64,
    pub foreign_fraction: f64,
    /// probability that unequal shares of the two own chromosomes explain the reads instead, with
    /// another diplotype; it lowers `quality`
    pub uneven_probability: f64,
    /// "haplotypes": the diplotype is taken from here; "sites": the two sites decide and this does
    /// not object; "uncertain": neither is enough
    pub decision: &'static str,
}

/// How the diplotype and the number of e4 alleles are decided
struct Decided {
    post: Post,
    e4: Option<[f64; 3]>,
    haplotypes: Option<Haplotypes>,
    /// the model of the whole window has weighed foreign DNA: the single checks of the sites
    /// (allele balance, mixture) do not apply again
    settled: bool,
    /// the diplotype, the number of e4 alleles must stay uncertain
    refused: bool,
    e4_refused: bool,
}

/// probability of 0, 1 and 2 e4 alleles
fn e4_of(post: &[((usize, usize), f64)]) -> [f64; 3] {
    let mut m = [0f64; 3];
    for &((x, y), p) in post {
        m[(x == 3) as usize + (y == 3) as usize] += p;
    }
    m
}

/// index and Phred quality of the most likely entry (the first one of equals)
fn top_of(p: &[f64]) -> (usize, u32) {
    let i = (0..p.len()).max_by(|&a, &b| p[a].total_cmp(&p[b]).then(b.cmp(&a))).unwrap();
    (i, quality(1.0 - p[i]))
}

type Post = Vec<((usize, usize), f64)>;

/// The two sites say e2/e4 and the surroundings do not carry it: the sites decide alone only when
/// the probability that all reads come from one genome is at least this. Without it 3 of 4 788 runs
/// of mixed samples stated e2/e4 with certainty and were wrong (foreign DNA 0.09 to 0.39 there).
const OWN_ALONE: f64 = 0.95;

/// from this allele balance on a heterozygous site is not believed even if the model of the whole
/// window is certain (foreign DNA of the same surroundings shows only at the site itself)
const MODEL_BALANCE: u32 = 25;
/// the same when the model itself says that the sample holds foreign DNA. Three genomes of the 30x
/// samples with 20 % foreign DNA were certain and wrong between 19 and 22 (allele shares 0.27 to
/// 0.31); about one in a hundred right calls of such samples lies above 18 by chance
const MODEL_BALANCE_FOREIGN: u32 = 18;
/// Share of reads with the other allele from which a homozygous site is not certain. In 6 796
/// certain calls of the development mixtures it took away the wrong one above and 4 right ones.
const MOST_FOREIGN: f64 = 0.3;
/// Likelihood ratio (base 10) of foreign DNA around the window from which a heterozygous promoter
/// variant is not taken from its own reads alone.
const FOREIGN_SEEN: f64 = 3.0;
/// the model of the whole window is not needed when the two sites are certain with this many
/// fragments each, a heterozygous site is balanced and the known variants show no trace of a second
/// genome (Phred of the allele balance, mixture quality)
const PLENTY: u32 = 25;
const NO_TRACE: u32 = 10;

/// number of the haplotype's C at rs429358 (k = 0) or T at rs7412 (k = 1)
fn alt_of(h: usize, k: usize) -> usize {
    if k == 0 { (HAPS[h].1 == b'C') as usize } else { (HAPS[h].2 == b'T') as usize }
}

/// The two sites and the model of the whole window together. `cautious` is the posterior of the
/// two sites with a common e1.
/// - The model decides where it is certain, unless a heterozygous site is too unequal or the old
///   checks see a second genome that the model does not see.
/// - Where it is not, the two sites decide if they are certain and unsuspicious and the model
///   nearly agrees and sees no foreign DNA. Between e2/e4 and e1/e3 the model may be undecided.
/// - Otherwise the diplotype is uncertain.
fn decide<'a>(sites: Post, cautious: Post, kept: &[&Frag], used: &[[Option<Obs>; 2]], counts: [[u32; 2]; 2], bq: u8, mixture: Option<&Mixture>, model: bool, around: &dyn Fn() -> Option<&'a Evidence>) -> Decided {
    let of = |p: &Post| top_of(&p.iter().map(|x| x.1).collect::<Vec<_>>());
    if !model {
        return Decided { post: sites, e4: None, haplotypes: None, settled: false, refused: false, e4_refused: false };
    }
    let min = min_gq();
    // certain counts only if it stands with a common e1 too; the same for the number of e4 alleles.
    // Not for e2/e4: both sites are then seen with both alleles, nothing was missed, and only the
    // rarity of e1 tells e2/e4 from e1/e3 when few fragments cover both sites
    let cautious = if sites[of(&sites).0].0 == (1, 3) { sites.clone() } else { cautious };
    let (e_sites, e_cautious) = (e4_of(&sites), e4_of(&cautious));
    let e_sites = if top_of(&e_sites).1 < min || top_of(&e_cautious).1 >= min { e_sites } else { e_cautious };
    let sites = if of(&sites).1 < min || of(&cautious).1 >= min { sites } else { cautious };
    let (i, q) = of(&sites);
    let old = sites[i].0;
    let bal = |k: usize| balance(counts[k][0], counts[k][1]);
    let het = |d: (usize, usize), k: usize| alt_of(d.0, k) + alt_of(d.1, k) == 1;
    // the checks of the two sites: does a heterozygous site look like two genomes?
    let suspicious = |d: (usize, usize), k: usize| {
        het(d, k)
            && ((balance_on() && bal(k) >= min)
                || mixture.filter(|m| m.quality >= min).and_then(|m| m.fraction).is_some_and(|g| mix_lr(counts[k][0], counts[k][1], g) >= MIX_MIN_LR))
    };
    let flagged = suspicious(old, 0) || suspicious(old, 1);
    let depth = used.iter().fold([0u32; 2], |a, o| [a[0] + o[0].is_some() as u32, a[1] + o[1].is_some() as u32]);
    let tilted = (0..2).any(|k| het(old, k) && bal(k) >= NO_TRACE);
    let clean = q >= min && !flagged && !tilted && depth.iter().all(|d| *d >= PLENTY) && mixture.is_none_or(|m| m.quality < NO_TRACE);
    if clean || depth.contains(&0) {
        return Decided { post: sites, e4: Some(e_sites), haplotypes: None, settled: false, refused: false, e4_refused: false };
    }
    let shown: Vec<crate::haps::Shown> = kept.iter().zip(used).map(|(f, o)| crate::haps::Shown { sites: *o, panel: panel_obs(f, bq) }).collect();
    let model = crate::haps::posterior(&shown, crate::haps::Target::Apoe, around());
    let (hi, hq) = of(&model.genotypes);
    let new = model.genotypes[hi].0;
    let own = model.foreign[0].1;
    let limit = if own < 0.5 { MODEL_BALANCE_FOREIGN } else { MODEL_BALANCE };
    // a homozygous site where nearly a third of the reads or more show the other allele: a second
    // person at such a share can no longer be told from the second chromosome (HG02800 with 20 % of
    // an e2/e2 genome, 29 to 38 reads: called e2/e2 with 36 % foreign DNA, is e2/e3)
    let hidden = |d: (usize, usize), k: usize| {
        let other = if alt_of(d.0, k) == 0 { counts[k][1] } else { counts[k][0] };
        crate::around::on() && !het(d, k) && other as f64 >= MOST_FOREIGN * (counts[k][0] + counts[k][1]).max(1) as f64
    };
    let unequal = |k: usize| (het(new, k) && bal(k) >= limit) || hidden(new, k);
    // the old checks see a second genome where the model sees one genome only
    // (unless the variants around the window show one person as well, then only the unequal site counts)
    let alone_around = around().is_some_and(crate::haps::one_person);
    let unseen = |k: usize| new == old && own >= 0.5 && if alone_around { het(old, k) && balance_on() && bal(k) >= min } else { suspicious(old, k) };
    // with the surroundings a quality just below the limit counts as below it: of the 7 calls in the
    // mixtures of the HPRC genomes that lived on this margin one was wrong (HG02071, 20 % at 5x)
    let near = if crate::around::on() { min } else { min.saturating_sub(5) };
    let by_model = hq >= min && !(0..2).any(|k| unequal(k) || unseen(k));
    // e2/e4 without the support of the surroundings only where nothing speaks for a second genome: a
    // little foreign DNA with the other allele looks exactly like that
    let alone = old == (1, 3) && own >= OWN_ALONE;
    let by_sites = !by_model && q >= min && !flagged && own >= 0.5 && ((new == old && !unequal(0) && !unequal(1) && (hq >= near || alone)) || (alone && new == (0, 2) && hq < min));
    let (e_model, e_old) = (top_of(&e4_of(&model.genotypes)), top_of(&e_sites));
    // rs7412 matters for the count only when rs429358 shows C (then it decides between e4 and e1)
    let touches = |d: (usize, usize), k: usize| k == 0 || alt_of(d.0, 0) + alt_of(d.1, 0) > 0;
    let e_by_model = e_model.1 >= min && !(0..2).any(|k| touches(new, k) && (unequal(k) || unseen(k)));
    let e_by_sites = !e_by_model && (by_sites || (e_old.1 >= min && own >= 0.5 && e_old.0 == e_model.0 && e_model.1 >= near && !(0..2).any(|k| touches(old, k) && suspicious(old, k) || touches(new, k) && unequal(k))));
    let name = |d: (usize, usize)| format!("{}/{}", HAPS[d.0].0, HAPS[d.1].0);
    let round = |x: f64| (x * 1e4).round() / 1e4;
    let out = Haplotypes {
        best: name(new),
        quality: hq,
        sites_best: name(old),
        sites_quality: q,
        foreign_probability: round(1.0 - own),
        foreign_fraction: round(model.foreign.iter().map(|x| x.0 * x.1).sum()),
        uneven_probability: round(model.uneven),
        decision: if by_model { "haplotypes" } else if by_sites { "sites" } else { "uncertain" },
    };
    crate::runlog::decision(
        "haplotypes",
        "APOE",
        out.decision,
        &format!("two sites {} quality {}, all variants of the window {} quality {}, probability of foreign DNA {}", out.sites_best, q, out.best, hq, out.foreign_probability),
        json!(&out),
    );
    let e4 = if e_by_sites { e_sites } else { e4_of(&model.genotypes) };
    Decided { post: if by_sites { sites } else { model.genotypes }, e4: Some(e4), haplotypes: Some(out), settled: true, refused: !by_model && !by_sites, e4_refused: !e_by_model && !e_by_sites }
}

/// APOE_E4COUNT=0: the number of e4 alleles is not stated on its own (the output of the version
/// before).
pub fn e4count_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| joint_on() && std::env::var("APOE_E4COUNT").as_deref() != Ok("0"))
}

/// The number of e4 alleles (0, 1 or 2) as a statement of its own: the diplotype posterior summed
/// over the diplotypes with that many e4. It is often certain where the diplotype is not, because
/// an open rs7412 (e3 or e2 as the second allele) does not change it. Measured on the thinned
/// copies of the HPRC genomes (4 440 per depth, quality 30): certain and right at 5x 2 581 against
/// 1 839 for the diplotype, at 3x 1 241 against 588, none wrong (validation/results/e4).
#[derive(Serialize, Clone, Debug)]
pub struct E4Count {
    /// 0, 1 or 2; None = uncertain
    pub count: Option<u8>,
    pub best: u8,
    /// Phred of the probability that `best` is wrong
    pub quality: u32,
    /// probability of 0, 1 and 2 e4 alleles
    pub probabilities: [f64; 3],
    pub note_key: &'static str,
}

/// outer ends of a pair with both mates on the window: (reverse, 5' end) of each mate, sorted
fn dup_key(f: &Frag) -> Option<[(bool, u32); 2]> {
    let (Some(a), Some(b)) = (&f.mates[0], &f.mates[1]) else { return None };
    let e = |x: &crate::align::Aln| (x.reverse, if x.reverse { x.end } else { x.start });
    let mut k = [e(a), e(b)];
    k.sort_unstable();
    Some(k)
}

/// one observation per fragment and site: a single base of quality >= min_bq; two mates on the
/// same site count once (the higher quality), and not at all when they disagree
fn combine(f: &Frag, site: usize, bq: u8, conflicts: &mut u32, low: &mut u32) -> Option<Obs> {
    let mut v: Vec<Obs> = vec![];
    for m in f.mates.iter().flatten() {
        if let Some(o) = m.sites[site] {
            if o.base == b'-' || o.base == b'N' || o.qual < bq {
                *low += 1;
            } else {
                v.push(o);
            }
        }
    }
    match v.as_slice() {
        [] => None,
        [o] => Some(*o),
        [a, b] if a.base == b.base => Some(if a.qual >= b.qual { *a } else { *b }),
        _ => {
            *conflicts += 1;
            None
        }
    }
}

fn err(q: u8) -> f64 {
    10f64.powf(-(q.max(1) as f64) / 10.0).min(0.75)
}

/// P(base | true allele)
pub(crate) fn p_base(b: u8, a: u8, q: u8) -> f64 {
    let e = err(q);
    if b == a { 1.0 - e } else { e / 3.0 }
}

fn site_call(k: usize, obs: &[Obs], conflicts: u32, low: u32) -> SiteCall {
    let s = &SITES[k];
    let mut ll = [0f64; 3];
    let (mut r, mut a, mut o) = (0, 0, 0);
    for x in obs {
        let pr = p_base(x.base, s.refb, x.qual);
        let pa = p_base(x.base, s.alt, x.qual);
        ll[0] += pr.log10();
        ll[1] += (0.5 * pr + 0.5 * pa).log10();
        ll[2] += pa.log10();
        if x.base == s.refb {
            r += 1
        } else if x.base == s.alt {
            a += 1
        } else {
            o += 1
        }
    }
    let top = ll.iter().cloned().fold(f64::MIN, f64::max);
    let pl = ll.map(|l| ((-10.0 * (l - top)).round() as u32).min(9999));
    // posterior with the Hardy-Weinberg prior of the site (or a flat prior): best genotype and its
    // quality = Phred of the posterior probability that it is wrong
    let p = ALT_FREQ[k];
    let pri = if prior_on() { [(1.0 - p) * (1.0 - p), 2.0 * p * (1.0 - p), p * p] } else { [1.0; 3] };
    let lp: Vec<f64> = (0..3).map(|i| ll[i] + pri[i].log10()).collect();
    let m = lp.iter().cloned().fold(f64::MIN, f64::max);
    let post: Vec<f64> = lp.iter().map(|x| 10f64.powf(x - m)).collect();
    let z: f64 = post.iter().sum();
    let bi = (0..3).max_by(|&a, &b| post[a].total_cmp(&post[b]).then(b.cmp(&a))).unwrap();
    let wrong = ((z - post[bi]) / z).max(1e-30);
    let gq = quality(wrong);
    let (rb, ab) = (s.refb as char, s.alt as char);
    let gts = [format!("{rb}/{rb}"), format!("{rb}/{ab}"), format!("{ab}/{ab}")];
    let called = !obs.is_empty() && gq >= min_gq();
    let mq = if obs.is_empty() { 0.0 } else { obs.iter().map(|x| x.qual as f64).sum::<f64>() / obs.len() as f64 };
    SiteCall {
        id: s.id,
        pos_grch38: s.pos,
        ref_base: rb.to_string(),
        alt_base: ab.to_string(),
        genotype: if called { gts[bi].clone() } else { "uncertain".into() },
        best: if obs.is_empty() { "no reads".into() } else { gts[bi].clone() },
        pl,
        gq: if obs.is_empty() { 0 } else { gq },
        depth: obs.len() as u32,
        ref_count: r,
        alt_count: a,
        other_count: o,
        mate_conflicts: conflicts,
        low_quality: low,
        mean_qual: (mq * 10.0).round() / 10.0,
        balance: None,
        mixture_lr: None,
        best_alt: bi,
    }
}

/// number of alternative alleles of the best genotype
fn alt_n(c: &SiteCall) -> usize {
    c.best_alt
}

fn haps(n1: usize, n2: usize, cis24: bool) -> (String, Option<String>) {
    // n1 = C alleles at rs429358 (e4, e1), n2 = T alleles at rs7412 (e2, e1)
    let b1 = |i: usize| if i < n1 { b'C' } else { b'T' };
    let b2 = |i: usize| if i < n2 { b'T' } else { b'C' };
    let (h0, h1) = if n1 == 1 && n2 == 1 && cis24 {
        // e2/e4: T-T and C-C (the general rule below puts both alternatives on one haplotype: e1/e3)
        (allele(b'T', b'T'), allele(b'C', b'C'))
    } else {
        (allele(b1(0), b2(0)), allele(b1(1), b2(1)))
    };
    let mut v = [h0, h1];
    v.sort_by_key(|a| ["e1", "e2", "e3", "e4"].iter().position(|x| x == a));
    let d = format!("{}/{}", v[0], v[1]);
    let alt = if n1 == 1 && n2 == 1 { Some(if cis24 { "e1/e3".to_string() } else { "e2/e4".to_string() }) } else { None };
    (d, alt)
}

/// One posterior over the ten diplotypes (pairs of the haplotypes e1 to e4) from all fragments.
/// A fragment comes from one of the two haplotypes with probability 1/2 and shows that haplotype's
/// bases at the sites it covers; with FRAG_ERR a fragment over both sites carries no linkage
/// (chimera), then each site is drawn on its own. Prior: Hardy-Weinberg on HAPS. Unlike two
/// separate site calls, the prior knows that C at rs429358 and T at rs7412 almost never sit on
/// one chromosome (e1), and the quality is the probability of the whole diplotype, not the
/// smaller of two site qualities.
/// Returns the posterior of each diplotype as (haplotype index a <= b, probability).
fn joint(used: &[[Option<Obs>; 2]], linked_counts: Option<(u32, u32)>, e1: f64) -> Vec<((usize, usize), f64)> {
    let mut dips = vec![];
    for a in 0..4 {
        for b in a..4 {
            dips.push((a, b));
        }
    }
    let pb = |o: &Obs, base: u8| p_base(o.base, base, o.qual);
    let lp: Vec<f64> = dips
        .iter()
        .map(|&(a, b)| {
            let (mut ha, mut hb) = (HAPS[a], HAPS[b]);
            for h in [&mut ha, &mut hb] {
                if h.0 == "e1" {
                    h.3 = e1;
                }
            }
            let prior = if prior_on() { (if a == b { 1.0 } else { 2.0 }) * ha.3 * hb.3 } else { 1.0 };
            let mut l = prior.log10();
            for o in used {
                l += match (&o[0], &o[1]) {
                    (Some(x), None) => (0.5 * pb(x, ha.1) + 0.5 * pb(x, hb.1)).log10(),
                    (None, Some(y)) => (0.5 * pb(y, ha.2) + 0.5 * pb(y, hb.2)).log10(),
                    (Some(x), Some(y)) => {
                        let linked = 0.5 * pb(x, ha.1) * pb(y, ha.2) + 0.5 * pb(x, hb.1) * pb(y, hb.2);
                        let free = (0.5 * pb(x, ha.1) + 0.5 * pb(x, hb.1)) * (0.5 * pb(y, ha.2) + 0.5 * pb(y, hb.2));
                        ((1.0 - FRAG_ERR) * linked + FRAG_ERR * free).log10()
                    }
                    (None, None) => 0.0,
                };
            }
            if let Some((r, al)) = linked_counts {
                // the linked variant (db::LINKED) as an objection only: a diplotype without T at
                // rs7412 loses when the fragments there speak for a carrier of e2; reference
                // fragments there never speak against e2 (measured: the full use made more calls
                // certain, but one more wrong at 3x)
                l += linked_objection(a, b, r, al);
            }
            l
        })
        .collect();
    let m = lp.iter().cloned().fold(f64::MIN, f64::max);
    let w: Vec<f64> = lp.iter().map(|x| 10f64.powf(x - m)).collect();
    let z: f64 = w.iter().sum();
    dips.into_iter().zip(w.into_iter().map(|x| x / z)).collect()
}

/// Quality of a statement: Phred of the probability that it is wrong, rounded down, so that quality 30
/// is never more than 0.1 % (rounded to the nearest, 0.112 % was still certain: HGDP01412 with
/// 20 % foreign DNA had a wrong number of e4 alleles at 0.103 %). APOE_LINKAGE=0: to the nearest.
fn quality(wrong: f64) -> u32 {
    // 1e-9: 0.001 itself is quality 30
    if crate::around::linkage_on() { ((-10.0 * wrong.max(1e-30).log10() + 1e-9).max(0.0) as u32).min(MAX_Q) } else { phred(wrong) }
}

/// Phred of the probability `wrong`, at most MAX_Q
fn phred(wrong: f64) -> u32 {
    ((-10.0 * wrong.max(1e-30).log10()).round().max(0.0) as u32).min(MAX_Q)
}

/// `around`: reads the variants around the window; asked at most once, and only where the model of
/// the whole window is used
pub fn call(frags: &[crate::reads::Frag], around: &dyn Fn() -> Option<Vec<crate::around::Frag>>) -> Result {
    call_with(frags, crate::haps::on(), around)
}

/// `model`: use the model of the whole window (haps.rs), as APOE_HAPLOTYPES says
fn call_with(frags: &[crate::reads::Frag], model: bool, around: &dyn Fn() -> Option<Vec<crate::around::Frag>>) -> Result {
    let asked = std::cell::OnceCell::new();
    let around = || asked.get_or_init(|| around().map(|f| crate::haps::weigh_around(f, dedup_on(), min_bq()))).as_ref();
    let bq = min_bq();
    let dd = dedup_on();
    let mut seen = std::collections::HashSet::new();
    let mut fs = FragStats { fragments: frags.len(), ..Default::default() };
    let mut kept: Vec<&Frag> = vec![];
    // frags are sorted by name: among duplicates the one with the smallest name stays, on every input
    for f in frags {
        if dd {
            if let Some(k) = dup_key(f) {
                if !seen.insert(k) {
                    fs.duplicates += 1;
                    continue;
                }
            }
        }
        kept.push(f);
    }
    fs.kept = kept.len();
    let mut conflicts = [0u32; 2];
    let mut low = [0u32; 2];
    let mut used = vec![];
    let mut obs: [Vec<Obs>; 2] = [vec![], vec![]];
    let mut ph = Phase { tt: 0, tc: 0, cc: 0, ct: 0, other: 0, read_lod: None, quality: None, decided_by: None };
    let mut both: Vec<(Obs, Obs)> = vec![];
    let mut spans = vec![];
    for f in &kept {
        let o = [combine(f, 0, bq, &mut conflicts[0], &mut low[0]), combine(f, 1, bq, &mut conflicts[1], &mut low[1])];
        for k in 0..2 {
            if let Some(x) = o[k] {
                obs[k].push(x);
            }
        }
        if let (Some(a), Some(b)) = (o[0], o[1]) {
            match (a.base, b.base) {
                (b'T', b'T') => ph.tt += 1,
                (b'T', b'C') => ph.tc += 1,
                (b'C', b'C') => ph.cc += 1,
                (b'C', b'T') => ph.ct += 1,
                _ => ph.other += 1,
            }
            both.push((a, b));
        }
        for m in f.mates.iter().flatten() {
            spans.push((m.start, m.end));
        }
        used.push(o);
    }
    spans.sort_unstable();
    let mixture: Option<Mixture> = if crate::db::mixture_on() && joint_on() { Some(mixture_of(&panel_counts(&kept, bq))) } else { None };
    let mut promoter: Vec<PromoterCall> = if crate::db::promoter_on() { (0..crate::db::PROMOTER.len()).map(|k| promoter_call(k, &kept, bq, mixture.as_ref(), model, false, &around)).collect() } else { vec![] };
    let rare: Vec<RareCall> = if crate::db::rare_on() { (0..crate::db::RARE.len()).filter(|&k| crate::db::rare_used(k)).map(|k| rare_call(k, &kept, bq, mixture.as_ref())).collect() } else { vec![] };
    let sites: Vec<SiteCall> = (0..2).map(|k| site_call(k, &obs[k], conflicts[k], low[k])).collect();
    let (n1, n2) = (alt_n(&sites[0]), alt_n(&sites[1]));
    let mut q = sites[0].gq.min(sites[1].gq);
    let mut cis24 = true;
    let mut note = "phase_not_needed";
    if n1 == 1 && n2 == 1 {
        // e2/e4 = haplotypes T-T and C-C; e1/e3 = C-T and T-C. Each fragment comes from one of
        // the two haplotypes with probability 1/2.
        // A fragment can also be wrong as a whole (chimera, mismapped mate, sample cross-talk):
        // with FRAG_ERR it carries no phase, so one fragment never decides alone.
        let lik = |h: [(u8, u8); 2]| -> f64 {
            both.iter()
                .map(|(a, b)| {
                    let p = |hh: (u8, u8)| p_base(a.base, hh.0, a.qual) * p_base(b.base, hh.1, b.qual);
                    ((1.0 - FRAG_ERR) * (0.5 * p(h[0]) + 0.5 * p(h[1])) + FRAG_ERR * 0.25).log10()
                })
                .sum()
        };
        let lod = lik([(b'T', b'T'), (b'C', b'C')]) - lik([(b'C', b'T'), (b'T', b'C')]);
        let prior = (freq("e2") * freq("e4") / (freq("e1") * freq("e3"))).log10();
        let post = lod + prior;
        cis24 = post >= 0.0;
        let pq = ((10.0 * post.abs()).round() as u32).min(MAX_Q);
        let read_q = (10.0 * lod.abs()).round() as u32;
        let by_reads = read_q >= min_gq() && (lod >= 0.0) == cis24;
        ph.read_lod = Some((lod * 1000.0).round() / 1000.0);
        ph.quality = Some(pq);
        ph.decided_by = Some(if by_reads { "reads" } else { "population" });
        note = if by_reads { "phase_from_reads" } else { "phase_from_population" };
        q = q.min(pq);
    }
    let (mut best, mut alternative) = haps(n1, n2, cis24);
    let mut sites = sites;
    let mut posterior = vec![];
    let mut unbalanced = false;
    let mut mixed = false;
    let mut linked_out: Option<Linked> = None;
    let mut e4: Option<E4Count> = None;
    let mut haplotypes: Option<Haplotypes> = None;
    let mut refused = false;
    if joint_on() {
        let linked = if crate::db::linked_on() { panel_counts(&kept, bq).iter().find(|x| x.0 == crate::db::LINKED).map(|x| (x.1, x.2)) } else { None };
        let counts = [0, 1].map(|k: usize| [sites[k].ref_count, sites[k].alt_count]);
        let decided = decide(joint(&used, linked, HAPS[0].3), joint(&used, linked, E1_CAUTIOUS), &kept, &used, counts, bq, mixture.as_ref(), model, &around);
        // where the diplotype needed the variants around the window and they show a second person, a
        // heterozygous promoter variant has to stand against that person as well
        let found = asked.get().and_then(|e| e.as_ref()).is_some_and(|e| e.lr >= FOREIGN_SEEN);
        for (k, p) in promoter.iter_mut().enumerate().filter(|(_, p)| found && !p.by_haplotypes && p.genotype != "uncertain") {
            let s = &crate::db::PROMOTER[k];
            if p.genotype == format!("{}/{}", s.refb as char, s.alt as char) {
                *p = promoter_call(k, &kept, bq, mixture.as_ref(), model, true, &around);
            }
        }
        let post = decided.post;
        haplotypes = decided.haplotypes;
        let settled = decided.settled;
        refused = decided.refused;
        if let Some((r, al)) = linked {
            // what the objection takes from the diplotypes without e2 (log10, 0 = nothing), for the output
            linked_out = Some(Linked { pos_grch38: crate::db::LINKED, ref_count: r, alt_count: al, objection: (linked_objection(2, 2, r, al) * 100.0).round() / 100.0 });
        }
        posterior = post.iter().map(|&((x, y), p)| (format!("{}/{}", HAPS[x].0, HAPS[y].0), p)).collect();
        let bi = (0..post.len()).max_by(|&a, &b| post[a].1.total_cmp(&post[b].1).then(b.cmp(&a))).unwrap();
        let ((a, b), pbest) = post[bi];
        best = format!("{}/{}", HAPS[a].0, HAPS[b].0);
        q = quality(1.0 - pbest);
        // genotype of each site: the diplotype posterior summed over the diplotypes with 0, 1, 2
        // alternative alleles there
        // per site: a heterozygous genotype that does not look like one diploid genome
        let mut not_one = [false; 2];
        for (k, sc) in sites.iter_mut().enumerate() {
            if sc.depth == 0 {
                continue;
            }
            let alt_of = |h: usize| alt_of(h, k);
            let mut g = [0f64; 3];
            for &((x, y), p) in &post {
                g[alt_of(x) + alt_of(y)] += p;
            }
            let gi = alt_of(a) + alt_of(b);
            let (rb, ab) = (sc.ref_base.clone(), sc.alt_base.clone());
            let gts = [format!("{rb}/{rb}"), format!("{rb}/{ab}"), format!("{ab}/{ab}")];
            sc.gq = quality(1.0 - g[gi]);
            sc.best = gts[gi].clone();
            sc.best_alt = gi;
            sc.genotype = if sc.gq >= min_gq() { gts[gi].clone() } else { "uncertain".into() };
            if gi == 1 && balance_on() {
                let bal = balance(sc.ref_count, sc.alt_count);
                sc.balance = Some(bal);
                if bal >= min_gq() && !(settled && !refused) {
                    sc.genotype = "uncertain".into();
                    unbalanced = true;
                    not_one[k] = true;
                }
            }
            if gi == 1 {
                if let Some(g) = mixture.as_ref().filter(|m| m.quality >= min_gq()).and_then(|m| m.fraction) {
                    let lr = mix_lr(sc.ref_count, sc.alt_count, g);
                    sc.mixture_lr = Some((lr * 100.0).round() / 100.0);
                    if lr >= MIX_MIN_LR && !(settled && !refused) {
                        sc.genotype = "uncertain".into();
                        mixed = true;
                        not_one[k] = true;
                    }
                }
            }
        }
        if e4count_on() {
            let m = decided.e4.unwrap_or_else(|| e4_of(&post));
            let (bc, eq) = top_of(&m);
            // e4 is C at rs429358: what makes that site uncertain (no reads, unequal alleles, a
            // second genome) makes the count uncertain. The same findings at rs7412 do so only
            // when rs429358 shows C: then rs7412 decides between e4 and e1 on that chromosome
            // (measured: a mixed e3/e4 sample with T of the other genome at rs7412 was a certain
            // count of 0 as e1/e3 without this); with T/T at rs429358 they do not touch the count
            let s0 = &sites[0];
            let flagged = if settled { decided.e4_refused && eq >= min_gq() } else { not_one[0] || (not_one[1] && s0.best_alt > 0) };
            let note = if s0.depth == 0 { "no_reads" } else if flagged { "site_not_one_genome" } else if eq < min_gq() { "low_quality" } else { "certain" };
            e4 = Some(E4Count { count: if note == "certain" { Some(bc as u8) } else { None }, best: bc as u8, quality: eq, probabilities: m.map(|v| (v * 1e6).round() / 1e6), note_key: note });
        }
        let (n1, n2) = (sites[0].best_alt, sites[1].best_alt);
        ph.read_lod = None;
        ph.quality = None;
        ph.decided_by = None;
        alternative = None;
        note = "phase_not_needed";
        if n1 == 1 && n2 == 1 {
            // e2/e4 (haplotypes 1 and 3) against e1/e3 (0 and 2): from the fragments over both
            // sites alone (read_lod) and with the prior (quality), as in the first model
            let lik = |h: [(u8, u8); 2]| -> f64 {
                both.iter()
                    .map(|(x, y)| {
                        let p = |hh: (u8, u8)| p_base(x.base, hh.0, x.qual) * p_base(y.base, hh.1, y.qual);
                        ((1.0 - FRAG_ERR) * (0.5 * p(h[0]) + 0.5 * p(h[1])) + FRAG_ERR * 0.25).log10()
                    })
                    .sum()
            };
            let lod = lik([(b'T', b'T'), (b'C', b'C')]) - lik([(b'C', b'T'), (b'T', b'C')]);
            let p24 = post.iter().find(|x| x.0 == (1, 3)).unwrap().1;
            let p13 = post.iter().find(|x| x.0 == (0, 2)).unwrap().1;
            let is24 = (a, b) == (1, 3);
            let pq = quality(if is24 { p13 } else { p24 } / (p24 + p13));
            let read_q = (10.0 * lod.abs()).round() as u32;
            let by_reads = read_q >= min_gq() && (lod >= 0.0) == is24;
            ph.read_lod = Some((lod * 1000.0).round() / 1000.0);
            ph.quality = Some(pq);
            // reads alone, reads that reach the quality only together with the population
            // frequencies, or the population (no fragment over both sites, or too few)
            let helped = !by_reads && pq >= min_gq() && lod != 0.0 && (lod > 0.0) == is24;
            ph.decided_by = Some(if by_reads { "reads" } else if helped { "reads_and_population" } else { "population" });
            note = if by_reads { "phase_from_reads" } else if helped { "phase_from_reads_and_population" } else { "phase_from_population" };
            alternative = Some(if is24 { "e1/e3".to_string() } else { "e2/e4".to_string() });
        }
    }
    if sites.iter().any(|s| s.depth == 0) {
        note = "no_reads";
    } else if q < min_gq() {
        let phase_low = ph.quality.is_some_and(|p| p < min_gq());
        note = if sites.iter().any(|s| s.gq < min_gq()) || !phase_low { "low_genotype_quality" } else { "low_phase_quality" };
    }
    if unbalanced && sites.iter().all(|s| s.depth > 0) {
        // the reads do not look like one diploid genome: no call, whatever the model quality
        note = "allele_imbalance";
    }
    if mixed && !unbalanced && sites.iter().all(|s| s.depth > 0) {
        // known variants of the window show a second genome, and it explains a heterozygous site
        note = "mixture";
    }
    if refused && !unbalanced && !mixed && q >= min_gq() {
        note = "allele_imbalance";
    }
    if haplotypes.as_ref().is_some_and(|h| h.decision == "uncertain" && h.foreign_probability >= 0.5) && note != "no_reads" && note != "allele_imbalance" {
        note = "mixture";
    }
    let called = q >= min_gq() && sites.iter().all(|s| s.depth > 0) && !unbalanced && !mixed && !refused;
    crate::runlog::decision(
        "diplotype",
        "APOE",
        if called { &best } else { "uncertain" },
        note,
        if let Some(m) = &mixture {
            json!({"best": best, "quality": q, "rs429358_gq": sites[0].gq, "rs7412_gq": sites[1].gq, "rs429358_balance": sites[0].balance, "rs7412_balance": sites[1].balance, "mixture_quality": m.quality, "mixture_fraction": m.fraction, "mixture_positions": m.tested, "rs429358_mixture_lr": sites[0].mixture_lr, "rs7412_mixture_lr": sites[1].mixture_lr, "phase": &ph, "min_gq": min_gq()})
        } else if balance_on() {
            json!({"best": best, "quality": q, "rs429358_gq": sites[0].gq, "rs7412_gq": sites[1].gq, "rs429358_balance": sites[0].balance, "rs7412_balance": sites[1].balance, "phase": &ph, "min_gq": min_gq()})
        } else {
            json!({"best": best, "quality": q, "rs429358_gq": sites[0].gq, "rs7412_gq": sites[1].gq, "phase": &ph, "min_gq": min_gq()})
        },
    );
    Result {
        promoter,
        diplotype: Diplotype { call: if called { best.clone() } else { "uncertain".into() }, best, quality: q, alternative, note_key: note },
        sites,
        phase: ph,
        frags: fs,
        used,
        spans,
        posterior,
        rare,
        mixture,
        linked: linked_out,
        e4,
        haplotypes,
        around: asked.into_inner().flatten(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// the rules of the two sites alone (APOE_HAPLOTYPES=0)
    fn by_sites(frags: &[Frag]) -> Result {
        call_with(frags, false, &|| None)
    }

    /// fragments of one genome: chromosomes `a` and `b` (index into the haplotype table, APOE allele)
    /// and, for the share `foreign`, chromosome `c`; every fragment covers three neighbouring variants
    fn genome(a: (&[bool], usize), b: (&[bool], usize), c: Option<(&[bool], usize)>, n: usize, foreign: usize) -> Vec<Frag> {
        let np = crate::db::PANEL.len();
        // the two sites lie between the variants 37 and 38 of the panel
        let cut = crate::db::PANEL.iter().position(|p| p.0 > SITES[0].pos).unwrap();
        let mut v = vec![];
        for i in 0..n {
            for at in (0..np).step_by(3) {
                let h = match c {
                    Some(c) if (i + at) % foreign == 0 => c,
                    _ if (i + at / 3) % 2 == 0 => a,
                    _ => b,
                };
                let mut panel = vec![None; np];
                for k in at..(at + 3).min(np) {
                    let (_, r, x) = crate::db::PANEL[k];
                    panel[k] = Some(Obs { base: if h.0[k] { x } else { r }, qual: 30 });
                }
                let near = (at..at + 3).contains(&cut);
                let o = |base: u8| if near { Some(Obs { base, qual: 30 }) } else { None };
                let m = Aln { start: v.len() as u32, end: v.len() as u32 + 150, reverse: false, score: 150, edits: 0, sites: [o(HAPS[h.1].1), o(HAPS[h.1].2)], rare: Default::default(), panel };
                v.push(Frag { name: format!("g{:05}", v.len()), mates: [Some(m), None], paired: true });
            }
        }
        v
    }

    /// 5 fragments with e3 leave open whether a second allele was missed; the known chromosomes
    /// around the two sites decide
    #[test]
    fn surroundings_decide_with_few_reads() {
        let e3 = crate::haps::common(2);
        let v = genome((&e3, 2), (&e3, 2), None, 5, 1);
        assert_eq!(by_sites(&v).diplotype.call, "uncertain");
        let r = call_with(&v, true, &|| None);
        let h = r.haplotypes.as_ref().unwrap();
        assert_eq!((r.diplotype.call.as_str(), h.decision, r.e4.as_ref().unwrap().count), ("e3/e3", "haplotypes", Some(0)), "{h:?}");
        assert!(h.foreign_probability < 0.5);
    }

    /// an e4/e4 genome with one foreign fragment in seven (e3): not e3/e4, and the foreign DNA is seen
    #[test]
    fn foreign_dna_does_not_make_an_allele() {
        let (e3, e4) = (crate::haps::common(2), crate::haps::common(3));
        let v = genome((&e4, 3), (&e4, 3), Some((&e3, 2)), 28, 7);
        let old = by_sites(&v);
        assert_eq!(old.diplotype.best, "e3/e4", "{:?}", old.sites);
        let r = call_with(&v, true, &|| None);
        let h = r.haplotypes.as_ref().unwrap();
        assert_ne!(r.diplotype.call, "e3/e4", "{h:?}");
        assert!(h.best == "e4/e4" && h.foreign_probability > 0.9 && h.foreign_fraction > 0.1, "{h:?}");
    }

    /// The variants around the window: when they show 20 % of a second person, e4 on every fifth
    /// fragment is no allele of the sample; when they show one person, the same few reads stand
    #[test]
    fn variants_around_the_window_weigh_in() {
        let (e3, e4) = (crate::haps::common(2), crate::haps::common(3));
        let mixed = genome((&e3, 2), (&e3, 2), Some((&e4, 3)), 15, 5);
        let r = call_with(&mixed, true, &|| Some(crate::around::tests::person_with_foreign(5)));
        let h = r.haplotypes.as_ref().unwrap();
        assert!(r.diplotype.call != "e3/e4" && h.best == "e3/e3" && h.foreign_probability > 0.99 && (0.1..0.3).contains(&h.foreign_fraction), "{h:?}");
        assert!(r.around.as_ref().unwrap().lr > 3.0, "{:?}", r.around);
        let own = genome((&e3, 2), (&e4, 3), None, 5, 1);
        let r = call_with(&own, true, &|| Some(crate::around::tests::person_with_foreign(0)));
        let h = r.haplotypes.as_ref().unwrap();
        assert!(h.best == "e3/e4" && h.foreign_probability < 0.01, "{h:?}");
        // the reads around the window are not asked for when the two sites are clear
        let clear = genome((&e3, 2), (&e3, 2), None, 40, 1);
        assert!(call_with(&clear, true, &|| panic!("not needed")).haplotypes.is_none());
    }

    /// The variants around the window support the alleles they travel with, but cannot replace the
    /// reads: with surroundings of e3/e3 four e4 of ten reads stay e3/e4
    #[test]
    fn linkage_supports_and_does_not_overrule() {
        let (e3, e4) = (crate::haps::common(2), crate::haps::common(3));
        let v = genome((&e3, 2), (&e4, 3), None, 5, 1);
        let q = |a, b| {
            let r = call_with(&v, true, &|| Some(crate::around::tests::person_with(a, b, 10)));
            let h = r.haplotypes.unwrap();
            assert_eq!(h.best, "e3/e4");
            h.quality
        };
        assert!(q(2, 3) > q(2, 2), "{} {}", q(2, 3), q(2, 2));
    }

    /// One read in three shows e4 and nothing is known about foreign DNA: these reads could be those of a
    /// second person, so e3/e4 is the best guess and not certain (HGDP00815, HG00346: certain and wrong
    /// before). Every other read is enough.
    #[test]
    fn a_few_reads_of_an_allele_can_be_foreign() {
        let (e3, e4) = (crate::haps::common(2), crate::haps::common(3));
        let call = |n: usize, every: usize| call_with(&genome((&e3, 2), (&e3, 2), Some((&e4, 3)), n, every), true, &|| Some(vec![])).diplotype;
        for n in [8, 12, 16] {
            let d = call(n, 3);
            assert!(d.call == "uncertain" && d.best == "e3/e4", "{n} {d:?}");
        }
        assert_eq!(call(12, 2).call, "e3/e4");
    }

    /// certain (quality 30) means at most 0.1 %: 0.112 % is quality 29
    #[test]
    fn quality_is_rounded_down() {
        assert_eq!([0.001, 0.00103, 0.00112, 0.0009, 0.1, 1.0, 0.0].map(quality), [30, 29, 29, 30, 10, 0, MAX_Q]);
    }

    /// a third of the reads with the other allele: whatever the model says about foreign DNA, a
    /// homozygous diplotype is not certain (HG02800)
    #[test]
    fn a_third_of_other_reads_is_not_homozygous() {
        let (e3, e4) = (crate::haps::common(2), crate::haps::common(3));
        for (n, every) in [(30, 3), (60, 3), (60, 2)] {
            let v = genome((&e4, 3), (&e4, 3), Some((&e3, 2)), n, every);
            let r = call_with(&v, true, &|| Some(crate::around::tests::person_with_foreign(every)));
            assert!(r.diplotype.call != "e4/e4" && r.e4.as_ref().unwrap().count != Some(2), "{n} {every} {:?}", r.haplotypes);
        }
    }

    /// all 60 reads show e4: however unequal the two chromosomes are, both carry e4 (HG02602)
    #[test]
    fn unequal_chromosomes_with_the_same_allele_are_no_objection() {
        let e4 = crate::haps::common(3);
        // surroundings of another e4 chromosome, with a share of one fifth
        let other = crate::haps::another(3);
        let v = genome((&e4, 3), (&e4, 3), Some((&other, 3)), 60, 5);
        let r = call_with(&v, true, &|| Some(crate::around::tests::person_with_unequal_chromosomes()));
        assert_eq!(r.diplotype.call, "e4/e4", "{:?} {:?}", r.haplotypes, r.around);
    }

    /// the same reads could come from one person whose e3 chromosome is lost in part of the cells
    /// (HG02887): e4/e4 is the best explanation but never certain
    #[test]
    fn unequal_chromosomes_are_not_homozygous() {
        let (e3, e4) = (crate::haps::common(2), crate::haps::common(3));
        for every in [5, 7] {
            let v = genome((&e4, 3), (&e4, 3), Some((&e3, 2)), 40, every);
            let r = call_with(&v, true, &|| None);
            let h = r.haplotypes.as_ref().unwrap();
            assert!(h.uneven_probability > 0.01 && h.quality < 30 && r.diplotype.call == "uncertain" && r.diplotype.note_key == "mixture", "{h:?} {:?}", r.diplotype);
            assert!(r.promoter.iter().zip(crate::db::PROMOTER).all(|(p, s)| { let k = crate::db::PANEL.iter().position(|x| x.0 == s.pos).unwrap(); e3[k] == e4[k] || p.genotype == "uncertain" }));
        }
    }

    /// a chromosome with e3 on surroundings known only with e4 (as in NA21144) stays e3 when enough
    /// reads show it
    #[test]
    fn unknown_combination_is_not_overruled() {
        let (e3, e4) = (crate::haps::common(2), crate::haps::common(3));
        let v = genome((&e3, 2), (&e4, 2), None, 20, 1);
        let r = call_with(&v, true, &|| None);
        assert!(r.diplotype.best == "e3/e3", "{:?}", r.haplotypes);
    }

    /// chi-square tail against table values, and the mixture test on counts of one and of two genomes
    #[test]
    fn mixture_from_counts() {
        assert!((chi2_sf(3.841, 1) - 0.05).abs() < 1e-4 && (chi2_sf(18.307, 10) - 0.05).abs() < 1e-4 && (chi2_sf(23.209, 10) - 0.01).abs() < 1e-4);
        assert!(chi2_sf(0.0, 3) == 1.0 && chi2_sf(400.0, 4) < 1e-80);
        // one genome: heterozygous positions near an even split, homozygous ones, a single error
        let one = mixture_of(&[(1, 20, 22), (2, 0, 40), (3, 18, 15), (4, 39, 1), (5, 41, 0)]);
        assert!(one.quality < 10 && one.tested == 2 && one.fraction.is_none() && one.sites.len() == 4, "{one:?}");
        // 20 % of a second genome: its alleles at a fifth to a tenth of the fragments
        let two = mixture_of(&[(1, 36, 6), (2, 33, 9), (3, 20, 22), (4, 5, 38), (5, 41, 0)]);
        assert!(two.quality >= 30 && two.tested == 4 && (two.fraction.unwrap() - 20.0 / 127.0).abs() < 1e-3, "{two:?}");
        // the second genome explains 13 of 49 far better than an even split, and 25 of 50 far worse
        assert!(mix_lr(36, 13, 0.2) > 0.0 && mix_lr(25, 25, 0.2) < -3.0 && mix_lr(13, 36, 0.2) == mix_lr(36, 13, 0.2));
    }

    /// allele balance: an even split is fine, 4 of 40 is not a heterozygous site of one genome
    #[test]
    fn balance_of_a_heterozygous_site() {
        assert_eq!(balance(20, 20), 0);
        assert!(balance(12, 21) < 30 && balance(21, 12) == balance(12, 21));
        assert!(balance(4, 36) >= 30, "{}", balance(4, 36));
        assert!(balance(1, 4) < 30 && balance(0, 0) == 0);
        // exact value: P(X <= 1 | 10, 0.5) = 11/1024, two-sided 0.0215 -> Phred 17
        assert_eq!(balance(1, 9), 17);
        assert_eq!(balance(3, 3000), 99);
    }
    use crate::align::Aln;

    /// a fragment with only the rare variant k covered
    fn rfrag(name: &str, start: u32, k: usize, base: u8) -> Frag {
        let mut rare: [Option<Obs>; crate::db::RARE.len()] = Default::default();
        rare[k] = Some(Obs { base, qual: 30 });
        let a = Aln { start, end: start + 150, reverse: false, score: 150, edits: 0, sites: [None, None], rare, panel: vec![] };
        Frag { name: name.into(), mates: [Some(a), None], paired: true }
    }

    /// found needs two fragments with the variant; not found needs the reads alone (ten
    /// reference fragments), never the rarity; in between it is uncertain
    #[test]
    fn rare_variant_found_not_found_or_uncertain() {
        let st = |refs: usize, alts: usize| {
            let r = &crate::db::RARE[1];
            let fr: Vec<Frag> = (0..refs).map(|i| rfrag(&format!("r{i}"), i as u32, 1, r.refb)).chain((0..alts).map(|i| rfrag(&format!("a{i}"), 200 + i as u32, 1, r.alt))).collect();
            let kept: Vec<&Frag> = fr.iter().collect();
            let c = rare_call(1, &kept, 13, None);
            assert_eq!((c.ref_count, c.alt_count), (refs as u32, alts as u32));
            (c.status, c.best)
        };
        assert_eq!(st(0, 0).0, "not_covered");
        assert_eq!(st(9, 0).0, "uncertain");
        assert_eq!(st(10, 0), ("not_found", "C/C".to_string()));
        assert_eq!(st(12, 1).0, "uncertain", "one fragment with the variant is not enough");
        assert_eq!(st(12, 10), ("found", "C/A".to_string()));
        assert_eq!(st(3, 4), ("found", "C/A".to_string()));
        assert_eq!(st(0, 12), ("found", "A/A".to_string()));
    }

    #[test]
    fn deletion_is_called_like_a_rare_base() {
        use crate::db::{DEL_ALT, DEL_REF, RARE_DEL};
        let st = |refs: usize, alts: usize| {
            let fr: Vec<Frag> = (0..refs).map(|i| rfrag(&format!("r{i}"), i as u32, RARE_DEL, DEL_REF)).chain((0..alts).map(|i| rfrag(&format!("a{i}"), 200 + i as u32, RARE_DEL, DEL_ALT))).collect();
            let kept: Vec<&Frag> = fr.iter().collect();
            let c = rare_call(RARE_DEL, &kept, 13, None);
            assert_eq!((c.ref_count, c.alt_count, c.ref_base.as_str(), c.alt_base.as_str()), (refs as u32, alts as u32, "GCTC", "G"));
            (c.status, c.best)
        };
        assert_eq!(st(0, 0).0, "not_covered");
        assert_eq!(st(10, 0), ("not_found", "GCTC/GCTC".to_string()));
        assert_eq!(st(12, 1).0, "uncertain");
        assert_eq!(st(12, 10), ("found", "GCTC/G".to_string()));
    }

    /// a promoter genotype needs the reads alone (quality 40), never the frequency, and a
    /// heterozygous one needs balanced alleles and no sign of a second genome
    #[test]
    fn promoter_genotype_needs_the_reads() {
        use crate::db::{PANEL, PROMOTER};
        let st = |k: usize, refs: usize, alts: usize, mixq: Option<u32>| {
            let pk = PANEL.iter().position(|p| p.0 == PROMOTER[k].pos).unwrap();
            let fr: Vec<Frag> = (0..refs).map(|i| (i, PROMOTER[k].refb)).chain((0..alts).map(|i| (200 + i, PROMOTER[k].alt))).map(|(i, base)| {
                let mut panel = vec![None; PANEL.len()];
                panel[pk] = Some(Obs { base, qual: 30 });
                let a = Aln { start: i as u32, end: i as u32 + 150, reverse: false, score: 150, edits: 0, sites: [None, None], rare: Default::default(), panel };
                Frag { name: format!("p{i}"), mates: [Some(a), None], paired: true }
            }).collect();
            let kept: Vec<&Frag> = fr.iter().collect();
            let m = mixq.map(|quality| Mixture { quality, tested: 1, fraction: None, sites: vec![] });
            let c = promoter_call(k, &kept, 13, m.as_ref(), false, false, &|| None);
            assert_eq!((c.ref_count, c.alt_count), (refs as u32, alts as u32));
            (c.genotype, c.best)
        };
        assert_eq!(st(0, 0, 0, None), ("uncertain".to_string(), "no reads".to_string()));
        // rs449647 A>T: enough reads of one kind
        assert_eq!(st(0, 20, 0, None).0, "A/A");
        assert_eq!(st(0, 0, 20, None).0, "T/T");
        assert_eq!(st(0, 12, 11, None).0, "A/T");
        // few reads: the frequency alone would say A/A, the reads alone do not reach 40
        assert_eq!(st(0, 6, 0, None), ("uncertain".to_string(), "A/A".to_string()));
        // heterozygous: uneven alleles or a sign of a second genome make it uncertain
        assert_eq!(st(0, 30, 5, None), ("uncertain".to_string(), "A/T".to_string()));
        assert_eq!(st(0, 12, 11, Some(PROMOTER_MIX_Q)).0, "A/T");
        assert_eq!(st(0, 15, 8, Some(PROMOTER_MIX_Q)).0, "uncertain");
        assert_eq!(st(0, 15, 8, Some(PROMOTER_MIX_Q - 1)).0, "A/T");
        assert_eq!(st(0, 12, 11, Some(30)).0, "uncertain");
        // a homozygous genotype does not depend on the mixture test
        assert_eq!(st(2, 0, 20, Some(99)).0, "G/G");
    }

    fn frag(name: &str, start: u32, b1: Option<u8>, b2: Option<u8>) -> Frag {
        let o = |b: Option<u8>| b.map(|base| Obs { base, qual: 30 });
        let a = Aln { start, end: start + 150, reverse: false, score: 150, edits: 0, sites: [o(b1), o(b2)], rare: Default::default(), panel: vec![] };
        Frag { name: name.into(), mates: [Some(a), None], paired: true }
    }

    fn many(spec: &[(Option<u8>, Option<u8>, usize)]) -> Vec<Frag> {
        let mut v = vec![];
        let mut i = 0;
        for &(a, b, n) in spec {
            for _ in 0..n {
                v.push(frag(&format!("f{i:05}"), i as u32, a, b));
                i += 1;
            }
        }
        v.sort();
        v
    }

    #[test]
    fn homozygous_and_heterozygous() {
        let r = call(&many(&[(Some(b'T'), None, 15), (None, Some(b'C'), 15)]), &|| None);
        assert_eq!(r.diplotype.call, "e3/e3");
        assert_eq!(r.sites[0].genotype, "T/T");
        let r = call(&many(&[(Some(b'T'), None, 8), (Some(b'C'), None, 8), (None, Some(b'C'), 15)]), &|| None);
        assert_eq!(r.diplotype.call, "e3/e4");
        let r = call(&many(&[(Some(b'C'), None, 15), (None, Some(b'C'), 15)]), &|| None);
        assert_eq!(r.diplotype.call, "e4/e4");
        let r = call(&many(&[(Some(b'T'), None, 15), (None, Some(b'T'), 7), (None, Some(b'C'), 7)]), &|| None);
        assert_eq!(r.diplotype.call, "e2/e3");
    }

    /// 14 of 49 fragments with the other allele pass the allele balance test; with the same
    /// fragments carrying the other base at four known variants the sample is mixed and the site uncertain
    #[test]
    fn second_genome_at_known_variants_is_uncertain() {
        let spec = [(Some(b'T'), Some(b'C'), 35), (Some(b'C'), Some(b'C'), 14)];
        let r = by_sites(&many(&spec));
        assert_eq!((r.diplotype.call.as_str(), r.diplotype.note_key), ("e3/e4", "phase_not_needed"));
        assert!(r.mixture.as_ref().is_some_and(|m| m.quality == 0 && m.tested == 0) && r.sites[0].mixture_lr.is_none());
        let mut v = many(&spec);
        let used: Vec<usize> = (0..crate::db::PANEL.len()).filter(|k| !crate::db::PANEL_SKIP.contains(&crate::db::PANEL[*k].0)).take(4).collect();
        for f in v.iter_mut() {
            let foreign = f.mates[0].as_ref().unwrap().sites[0].unwrap().base == b'C';
            let m = f.mates[0].as_mut().unwrap();
            m.panel = vec![None; crate::db::PANEL.len()];
            for &k in &used {
                let (_, refb, alt) = crate::db::PANEL[k];
                m.panel[k] = Some(Obs { base: if foreign { alt } else { refb }, qual: 30 });
            }
        }
        let r = by_sites(&v);
        let m = r.mixture.as_ref().unwrap();
        assert!(m.quality >= 30 && m.tested == 4 && (m.fraction.unwrap() - 14.0 / 49.0).abs() < 1e-3, "{m:?}");
        assert_eq!((r.diplotype.call.as_str(), r.diplotype.best.as_str(), r.diplotype.note_key), ("uncertain", "e3/e4", "mixture"));
        assert!(r.sites[0].genotype == "uncertain" && r.sites[0].mixture_lr.unwrap() > 0.0 && r.sites[1].genotype == "C/C");
    }

    /// rs7412 shows C in all 8 fragments (as a heterozygous site does by chance once in 256
    /// genomes); 5 of 10 fragments with T at the linked variant object, and e3/e4 is not certain
    #[test]
    fn linked_variant_objects_to_a_missed_e2() {
        let spec = [(Some(b'T'), None, 4), (Some(b'C'), None, 6), (None, Some(b'C'), 8)];
        let r = by_sites(&many(&spec));
        assert_eq!((r.diplotype.call.as_str(), r.linked.as_ref().map(|l| l.objection)), ("e3/e4", Some(0.0)));
        let k = crate::db::PANEL.iter().position(|p| p.0 == crate::db::LINKED).unwrap();
        let mut v = many(&spec);
        for (i, f) in v.iter_mut().take(10).enumerate() {
            let m = f.mates[0].as_mut().unwrap();
            m.panel = vec![None; crate::db::PANEL.len()];
            m.panel[k] = Some(Obs { base: if i % 2 == 0 { b'T' } else { b'G' }, qual: 30 });
        }
        let r = by_sites(&v);
        let l = r.linked.as_ref().unwrap();
        assert!((l.ref_count, l.alt_count) == (5, 5) && l.objection < -1.5, "{l:?}");
        assert_eq!((r.diplotype.call.as_str(), r.diplotype.best.as_str()), ("uncertain", "e3/e4"));
        // reference fragments only: no objection, and nothing in favour of e3/e4 either
        assert_eq!(linked_objection(2, 3, 12, 0), 0.0);
        assert_eq!(linked_objection(1, 3, 0, 12), 0.0);
        assert!(linked_objection(2, 2, 11, 1) == 0.0 && linked_objection(2, 2, 20, 20) < -1.5);
    }

    /// 4 of 40 fragments with the other allele: the model says heterozygous, the allele balance
    /// says not one genome, and the result is uncertain with the reason; 16 of 40 is a call
    #[test]
    fn unequal_alleles_are_uncertain() {
        let r = by_sites(&many(&[(Some(b'T'), Some(b'C'), 36), (Some(b'C'), Some(b'C'), 4)]));
        assert_eq!((r.diplotype.call.as_str(), r.diplotype.note_key), ("uncertain", "allele_imbalance"));
        assert_eq!(r.sites[0].genotype, "uncertain");
        assert!(r.sites[0].balance.unwrap() >= 30 && r.sites[1].balance.is_none() && r.sites[1].genotype == "C/C");
        let r = by_sites(&many(&[(Some(b'T'), Some(b'C'), 24), (Some(b'C'), Some(b'C'), 16)]));
        assert_eq!((r.diplotype.call.as_str(), r.diplotype.note_key), ("e3/e4", "phase_not_needed"));
        assert!(r.sites[0].balance.unwrap() < 30);
    }

    #[test]
    fn double_heterozygote_phase() {
        // no fragment over both sites: population prior gives e2/e4, flagged
        let r = call(&many(&[(Some(b'T'), None, 8), (Some(b'C'), None, 8), (None, Some(b'C'), 8), (None, Some(b'T'), 8)]), &|| None);
        assert_eq!(r.diplotype.best, "e2/e4");
        assert_eq!(r.phase.decided_by, Some("population"));
        assert_eq!(r.diplotype.alternative.as_deref(), Some("e1/e3"));
        // fragments over both sites show C-T and T-C: e1/e3 from the reads
        let r = call(&many(&[(Some(b'C'), Some(b'T'), 8), (Some(b'T'), Some(b'C'), 8), (Some(b'T'), None, 3), (None, Some(b'T'), 3)]), &|| None);
        assert_eq!(r.diplotype.call, "e1/e3");
        assert_eq!(r.phase.decided_by, Some("reads"));
        let r = call(&many(&[(Some(b'C'), Some(b'C'), 8), (Some(b'T'), Some(b'T'), 8)]), &|| None);
        assert_eq!(r.diplotype.call, "e2/e4");
        assert_eq!(r.phase.decided_by, Some("reads"));
    }

    #[test]
    fn a_rare_e1_needs_more_than_ten_reads() {
        // rs429358 shows only C in 10 fragments, rs7412 is heterozygous: e1/e4, or e2/e4 with the
        // T allele of rs429358 missed by chance (1 in 1024). e2/e4 is 260 times as frequent as
        // e1/e4, so the reads do not decide; two separate site calls gave C/C with GQ 20 here.
        let spec = |n: usize| many(&[(Some(b'C'), None, n), (None, Some(b'C'), 8), (None, Some(b'T'), 8)]);
        let r = call(&spec(10), &|| None);
        assert_eq!((r.diplotype.call.as_str(), r.diplotype.best.as_str()), ("uncertain", "e1/e4"));
        assert_eq!(r.sites[0].genotype, "uncertain");
        assert_eq!(r.sites[1].genotype, "C/T");
        // with 25 fragments the missed allele is no explanation any more
        let r = call(&spec(25), &|| None);
        assert_eq!(r.diplotype.call, "e1/e4");
    }

    #[test]
    fn diplotype_quality_counts_both_sites() {
        // 5 reference fragments at each site: each site alone is nearly certain, but the chance
        // that one of the two is heterozygous after all is the sum of both
        let r = call(&many(&[(Some(b'T'), None, 5), (None, Some(b'C'), 5)]), &|| None);
        assert_eq!(r.diplotype.best, "e3/e3");
        assert!(r.diplotype.quality < r.sites[0].gq.min(r.sites[1].gq), "{} {:?}", r.diplotype.quality, (r.sites[0].gq, r.sites[1].gq));
    }

    /// the number of e4 alleles is certain where only rs7412 is open, and uncertain where
    /// rs429358 is open or does not look like one genome
    #[test]
    fn e4_count_of_its_own() {
        // rs7412 with 2 fragments: e3/e3 or e2/e3, but no e4 either way
        let r = by_sites(&many(&[(Some(b'T'), None, 15), (None, Some(b'C'), 2)]));
        let e = r.e4.unwrap();
        assert_eq!((r.diplotype.call.as_str(), e.count, e.note_key), ("uncertain", Some(0), "certain"));
        let r = by_sites(&many(&[(Some(b'T'), None, 8), (Some(b'C'), None, 7), (None, Some(b'C'), 2)]));
        assert_eq!((r.diplotype.call.as_str(), r.e4.as_ref().unwrap().count), ("uncertain", Some(1)));
        let r = by_sites(&many(&[(Some(b'C'), None, 15), (None, Some(b'C'), 15)]));
        assert_eq!((r.diplotype.call.as_str(), r.e4.as_ref().unwrap().count), ("e4/e4", Some(2)));
        // rs429358 with 2 fragments: the count is open
        let r = by_sites(&many(&[(Some(b'T'), None, 2), (None, Some(b'C'), 15)]));
        let e = r.e4.unwrap();
        assert_eq!((e.count, e.best, e.note_key), (None, 0, "low_quality"));
        // 4 of 40 at rs429358 is not a heterozygous site of one genome
        let r = by_sites(&many(&[(Some(b'T'), Some(b'C'), 36), (Some(b'C'), Some(b'C'), 4)]));
        let e = r.e4.unwrap();
        assert_eq!((e.count, e.note_key), (None, "site_not_one_genome"));
        // rs7412 does not look like one genome: open with C at rs429358 (e4 or e1), not with T/T
        let r = by_sites(&many(&[(Some(b'T'), None, 18), (Some(b'C'), None, 18), (None, Some(b'C'), 42), (None, Some(b'T'), 6)]));
        assert_eq!((r.diplotype.note_key, r.e4.as_ref().unwrap().count, r.e4.as_ref().unwrap().note_key), ("allele_imbalance", None, "site_not_one_genome"));
        let r = by_sites(&many(&[(Some(b'T'), None, 36), (None, Some(b'C'), 42), (None, Some(b'T'), 6)]));
        assert_eq!((r.diplotype.note_key, r.e4.as_ref().unwrap().count), ("allele_imbalance", Some(0)));
        // no read at rs429358
        let r = by_sites(&many(&[(None, Some(b'C'), 15)]));
        assert_eq!(r.e4.unwrap().note_key, "no_reads");
        // the three probabilities sum to 1
        let r = by_sites(&many(&[(Some(b'T'), None, 3), (Some(b'C'), None, 2), (None, Some(b'C'), 4)]));
        assert!((r.e4.unwrap().probabilities.iter().sum::<f64>() - 1.0).abs() < 1e-5);
    }

    #[test]
    fn too_few_reads_is_uncertain() {
        let r = call(&many(&[(Some(b'T'), None, 2), (None, Some(b'C'), 15)]), &|| None);
        assert_eq!(r.diplotype.call, "uncertain");
        assert_eq!(r.diplotype.best, "e3/e3");
        let r = call(&many(&[(None, Some(b'C'), 15)]), &|| None);
        assert_eq!(r.diplotype.note_key, "no_reads");
    }

    #[test]
    fn duplicates_count_once() {
        let mut v = vec![];
        for i in 0..6 {
            let mut f = frag(&format!("d{i}"), 100, Some(b'C'), None);
            f.mates[1] = Some(Aln { start: 400, end: 550, reverse: true, score: 150, edits: 0, sites: [None, None], rare: Default::default(), panel: vec![] });
            v.push(f);
        }
        let r = call(&v, &|| None);
        assert_eq!((r.frags.duplicates, r.sites[0].depth), (5, 1));
    }
}
