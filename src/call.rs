//! From the fragments on the window to the result: duplicates out, one observation per fragment
//! and site, genotype likelihoods at rs429358 and rs7412, the phase of a double heterozygote from
//! fragments that cover both sites, and the APOE diplotype (e2/e2 ... e4/e4).
use crate::align::Obs;
use crate::db::{SITES, allele};
use crate::reads::Frag;
use serde::Serialize;
use serde_json::json;

/// bases below this quality are not used (bcftools mpileup's default --min-BQ)
pub fn min_bq() -> u8 {
    std::env::var("APOE_MIN_BQ").ok().and_then(|v| v.parse().ok()).unwrap_or(13)
}

/// smallest genotype quality (and diplotype quality) that counts as a call
pub fn min_gq() -> u32 {
    std::env::var("APOE_MIN_GQ").ok().and_then(|v| v.parse().ok()).unwrap_or(20)
}

/// APOE_DEDUP=0 keeps fragments with the same outer ends (PCR and optical duplicates)
pub fn dedup_on() -> bool {
    std::env::var("APOE_DEDUP").as_deref() != Ok("0")
}

/// share of fragments over both sites assumed to be wrong as a whole (phase evidence of one
/// fragment is at most log10(0.95 / 0.0125) = 1.9, Phred 19: two agreeing fragments are needed)
const FRAG_ERR: f64 = 0.05;

/// APOE_PRIOR=0: genotype quality from the likelihoods alone (flat prior), as in the first version
pub fn prior_on() -> bool {
    std::env::var("APOE_PRIOR").as_deref() != Ok("0")
}

/// alternative allele frequencies for the genotype prior (Hardy-Weinberg): rs429358 C 0.15 and
/// rs7412 T 0.08, the worldwide frequencies of the 1000 Genomes 30x panel (3202 samples: AC 968 and
/// 494 of 6404 haplotypes, rounded up). On the 111 development genomes thinned to 5x the prior turns
/// 39 uncertain diplotypes into calls (84 instead of 45 called), all right; on the check set the
/// same (validation/results).
const ALT_FREQ: [f64; 2] = [0.15, 0.08];

/// largest quality of a genotype or diplotype (as GATK and bcftools cap GQ)
const MAX_Q: u32 = 99;

/// population allele frequencies used only for the prior odds of e2/e4 against e1/e3 when the
/// reads do not show the phase: e2 7 %, e3 78 %, e4 14 %, e1 0.03 % (worldwide ranges of the
/// 1000 Genomes and gnomAD v4 haplotypes; e1 is seen in about 1 of 3 000 haplotypes)
const FREQ: [(&str, f64); 4] = [("e1", 0.0003), ("e2", 0.07), ("e3", 0.78), ("e4", 0.14)];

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
    /// "reads" (the fragments decide), "population" (too few fragments: the prior decides), or null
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

pub struct Result {
    pub sites: Vec<SiteCall>,
    pub phase: Phase,
    pub diplotype: Diplotype,
    pub frags: FragStats,
    /// per kept fragment and site: the observation used (for the details page)
    pub used: Vec<[Option<Obs>; 2]>,
    /// window starts and ends of the kept reads (coverage along the window)
    pub spans: Vec<(u32, u32)>,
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
fn p_base(b: u8, a: u8, q: u8) -> f64 {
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
    let gq = ((-10.0 * wrong.log10()).round().max(0.0) as u32).min(MAX_Q);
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

pub fn call(frags: &[crate::reads::Frag]) -> Result {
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
    let (best, alternative) = haps(n1, n2, cis24);
    if sites.iter().any(|s| s.depth == 0) {
        note = "no_reads";
    } else if q < min_gq() {
        note = if sites.iter().any(|s| s.gq < min_gq()) { "low_genotype_quality" } else { "low_phase_quality" };
    }
    let called = q >= min_gq() && sites.iter().all(|s| s.depth > 0);
    crate::runlog::decision(
        "diplotype",
        "APOE",
        if called { &best } else { "uncertain" },
        note,
        json!({"best": best, "quality": q, "rs429358_gq": sites[0].gq, "rs7412_gq": sites[1].gq, "phase": &ph, "min_gq": min_gq()}),
    );
    Result {
        diplotype: Diplotype { call: if called { best.clone() } else { "uncertain".into() }, best, quality: q, alternative, note_key: note },
        sites,
        phase: ph,
        frags: fs,
        used,
        spans,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::Aln;

    fn frag(name: &str, start: u32, b1: Option<u8>, b2: Option<u8>) -> Frag {
        let o = |b: Option<u8>| b.map(|base| Obs { base, qual: 30 });
        let a = Aln { start, end: start + 150, reverse: false, score: 150, edits: 0, sites: [o(b1), o(b2)] };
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
        let r = call(&many(&[(Some(b'T'), None, 15), (None, Some(b'C'), 15)]));
        assert_eq!(r.diplotype.call, "e3/e3");
        assert_eq!(r.sites[0].genotype, "T/T");
        let r = call(&many(&[(Some(b'T'), None, 8), (Some(b'C'), None, 8), (None, Some(b'C'), 15)]));
        assert_eq!(r.diplotype.call, "e3/e4");
        let r = call(&many(&[(Some(b'C'), None, 15), (None, Some(b'C'), 15)]));
        assert_eq!(r.diplotype.call, "e4/e4");
        let r = call(&many(&[(Some(b'T'), None, 15), (None, Some(b'T'), 7), (None, Some(b'C'), 7)]));
        assert_eq!(r.diplotype.call, "e2/e3");
    }

    #[test]
    fn double_heterozygote_phase() {
        // no fragment over both sites: population prior gives e2/e4, flagged
        let r = call(&many(&[(Some(b'T'), None, 8), (Some(b'C'), None, 8), (None, Some(b'C'), 8), (None, Some(b'T'), 8)]));
        assert_eq!(r.diplotype.best, "e2/e4");
        assert_eq!(r.phase.decided_by, Some("population"));
        assert_eq!(r.diplotype.alternative.as_deref(), Some("e1/e3"));
        // fragments over both sites show C-T and T-C: e1/e3 from the reads
        let r = call(&many(&[(Some(b'C'), Some(b'T'), 8), (Some(b'T'), Some(b'C'), 8), (Some(b'T'), None, 3), (None, Some(b'T'), 3)]));
        assert_eq!(r.diplotype.call, "e1/e3");
        assert_eq!(r.phase.decided_by, Some("reads"));
        let r = call(&many(&[(Some(b'C'), Some(b'C'), 8), (Some(b'T'), Some(b'T'), 8)]));
        assert_eq!(r.diplotype.call, "e2/e4");
        assert_eq!(r.phase.decided_by, Some("reads"));
    }

    #[test]
    fn too_few_reads_is_uncertain() {
        let r = call(&many(&[(Some(b'T'), None, 2), (None, Some(b'C'), 15)]));
        assert_eq!(r.diplotype.call, "uncertain");
        assert_eq!(r.diplotype.best, "e3/e3");
        let r = call(&many(&[(None, Some(b'C'), 15)]));
        assert_eq!(r.diplotype.note_key, "no_reads");
    }

    #[test]
    fn duplicates_count_once() {
        let mut v = vec![];
        for i in 0..6 {
            let mut f = frag(&format!("d{i}"), 100, Some(b'C'), None);
            f.mates[1] = Some(Aln { start: 400, end: 550, reverse: true, score: 150, edits: 0, sites: [None, None] });
            v.push(f);
        }
        let r = call(&v);
        assert_eq!((r.frags.duplicates, r.sites[0].depth), (5, 1));
    }
}
