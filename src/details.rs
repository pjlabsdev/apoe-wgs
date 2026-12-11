//! `PREFIX.details.json` (schema `genome.apoe.details.v1`): the measurements behind the result, for
//! the figures and the tab "Details" of the result page: read depth along the window, base
//! qualities per allele at both sites and the counts of the read input.
use crate::call::Result;
use crate::db::{APOE_GENE, EXON4, OFFSET, SITES};
use crate::reads::Stats;
use serde_json::{Value, json};

pub const SCHEMA: &str = "genome.apoe.details.v1";
/// width of a depth bin along the window (bases)
pub const BIN: usize = 50;

/// APOE exons of the canonical transcript ENST00000252486 (NM_000041.4), GRCh38, 1-based, inclusive
pub const EXONS: [(usize, usize); 4] = [(44_905_796, 44_905_841), (44_906_602, 44_906_667), (44_907_760, 44_907_952), EXON4];

pub fn build(r: &Result, st: &Stats, len: usize) -> Value {
    // depth per base from the aligned parts of the kept reads (each mate once)
    let mut diff = vec![0i64; len + 1];
    for &(s, e) in &r.spans {
        diff[s as usize] += 1;
        diff[(e as usize).min(len)] -= 1;
    }
    let mut depth = vec![0u32; len];
    let mut c = 0i64;
    for i in 0..len {
        c += diff[i];
        depth[i] = c as u32;
    }
    let bins: Vec<f64> = depth.chunks(BIN).map(|b| (b.iter().map(|&x| x as f64).sum::<f64>() / b.len() as f64 * 10.0).round() / 10.0).collect();
    // base qualities per allele at each site: [quality, reads with the reference base, with the alternative]
    let quals: Vec<Value> = (0..2)
        .map(|k| {
            let mut h = std::collections::BTreeMap::<u8, (u32, u32, u32)>::new();
            for o in r.used.iter().filter_map(|u| u[k]) {
                let e = h.entry(o.qual).or_default();
                if o.base == SITES[k].refb {
                    e.0 += 1
                } else if o.base == SITES[k].alt {
                    e.1 += 1
                } else {
                    e.2 += 1
                }
            }
            json!({"id": SITES[k].id, "by_quality": h.iter().map(|(q, (a, b, c))| json!([q, a, b, c])).collect::<Vec<_>>()})
        })
        .collect();
    json!({
        "schema": SCHEMA,
        "window": {"start": OFFSET, "end": OFFSET + len - 1, "bin": BIN, "depth": bins,
            "gene": [APOE_GENE.0, APOE_GENE.1], "exons": EXONS, "sites": SITES.iter().map(|s| json!({"id": s.id, "pos": s.pos, "depth": depth[s.pos - OFFSET]})).collect::<Vec<_>>()},
        "qualities": quals,
        "reads": st,
        "fragments": r.frags,
        // probability of each diplotype after the reads, six significant digits
        "posterior": r.posterior.iter().map(|(d, p)| json!({"diplotype": d, "probability": format!("{p:.5e}").parse::<f64>().unwrap_or(*p)})).collect::<Vec<_>>(),
    })
}

#[cfg(test)]
mod tests {
    /// the exon borders lie at splice sites of the built-in window (AG before, GT after)
    #[test]
    fn exons_at_splice_sites() {
        let w = crate::db::window();
        let at = |p: usize| &w[p - super::OFFSET..p - super::OFFSET + 2];
        for (i, &(s, e)) in super::EXONS.iter().enumerate() {
            if i > 0 {
                assert_eq!(at(s - 2), b"AG", "exon {}", i + 1);
            }
            if i < 3 {
                assert_eq!(at(e + 1), b"GT", "exon {}", i + 1);
            }
        }
    }
}
