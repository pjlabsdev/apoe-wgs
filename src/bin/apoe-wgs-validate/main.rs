//! apoe-wgs-validate: builds the truth, measures apoe-wgs and the original tools against it and
//! writes every number of the paper and the README (validation/README.md).
use std::io::{BufRead, Write};

mod paper;
#[cfg(feature = "paper")]
mod typ;

fn die(m: &str) -> ! {
    eprintln!("apoe-wgs-validate: {m}");
    std::process::exit(1)
}

/// `outside GENOME.fa OUT.txt.gz`: window positions whose canonical 31-mer occurs anywhere in the
/// genome outside the APOE window itself (all contigs of the FASTA, ALT/decoy/HLA included)
fn outside(fa: &str, out: &str) {
    use apoewgs::db::{OFFSET, kmers, window};
    let w = window();
    let mut at: ahash::AHashMap<u64, Vec<usize>> = ahash::AHashMap::new();
    kmers(&w, |i, k| at.entry(k).or_default().push(i));
    let mut hit: std::collections::BTreeSet<usize> = Default::default();
    let f = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(fa).unwrap_or_else(|e| die(&format!("{fa}: {e}"))));
    let mut name = String::new();
    let mut seq: Vec<u8> = vec![];
    let scan = |name: &str, seq: &[u8], hit: &mut std::collections::BTreeSet<usize>| {
        if seq.is_empty() {
            return;
        }
        let own = name == "chr19" || name == "19";
        kmers(seq, |i, k| {
            if let Some(v) = at.get(&k) {
                // the window's own place on chr19 (1-based OFFSET) does not count
                let p = i + 1;
                if own && p >= OFFSET && p + 30 < OFFSET + w.len() && v.contains(&(p - OFFSET)) {
                    return;
                }
                hit.extend(v.iter().copied());
            }
        });
        eprintln!("{name}: {} bases, {} window positions so far", seq.len(), hit.len());
    };
    for l in f.split(b'\n') {
        let l = l.unwrap();
        if l.first() == Some(&b'>') {
            scan(&name, &seq, &mut hit);
            name = String::from_utf8_lossy(&l[1..]).split_whitespace().next().unwrap_or("").to_string();
            seq.clear();
        } else {
            seq.extend(l.iter().filter(|b| !b.is_ascii_whitespace()).map(|b| b.to_ascii_uppercase()));
        }
    }
    scan(&name, &seq, &mut hit);
    let mut gz = flate2::write::GzEncoder::new(std::fs::File::create(out).unwrap(), flate2::Compression::best());
    writeln!(gz, "# 0-based positions in the built-in window chr19:{OFFSET}-{} whose 31-mer also occurs elsewhere in {}", OFFSET + w.len() - 1, std::path::Path::new(fa).file_name().unwrap().to_string_lossy()).unwrap();
    for p in &hit {
        writeln!(gz, "{p}").unwrap();
    }
    gz.finish().unwrap();
    eprintln!("{} positions", hit.len());
}

/// `surroundings PANEL.vcf.gz GENOME.fa OUT.tsv`: data/surroundings.tsv, the common variants around
/// the window (around.rs). PANEL.vcf.gz: the phased 1000 Genomes panel in chr19:44.88-44.94 Mb.
/// Taken: single bases with a frequency of 2 % or more on both sides of the window. A 31-mer over
/// the variant may be used when it occurs nowhere else in GENOME.fa with either base (GRCh38 with
/// ALT, decoy and HLA contigs) and touches no other variant of 1 % or more; a variant needs 8 such
/// 31-mers in a row, so that a read over it is recognised.
fn surroundings(vcf: &str, fa: &str, out: &str) {
    use apoewgs::{around::REGION, bamin::GRCH38_WINDOW, db::{K, kmers}};
    // position, reference, other allele, frequency
    let mut all: Vec<(usize, String, String, f64)> = vec![];
    for l in read_text(vcf).lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = l.split('\t').collect();
        let g: Vec<u8> = f[9..].iter().flat_map(|g| g.split(':').next().unwrap().bytes().filter(|b| b.is_ascii_digit())).collect();
        let p = g.iter().filter(|b| **b == b'1').count() as f64 / g.len() as f64;
        all.push((f[1].parse().unwrap(), f[3].into(), f[4].into(), p));
    }
    let common = |p: f64, least: f64| p >= least && p <= 1.0 - least;
    let near: Vec<(usize, usize)> = all.iter().filter(|v| common(v.3, 0.01)).map(|v| (v.0, v.0 + v.1.len() - 1)).collect();
    let snvs: Vec<_> = all.iter().filter(|v| v.1.len() == 1 && v.2.len() == 1 && common(v.3, 0.02) && v.0 >= REGION.0 + K && v.0 + K <= REGION.1 && (v.0 < GRCH38_WINDOW.0 || v.0 > GRCH38_WINDOW.1)).filter(|v| all.iter().filter(|w| w.0 == v.0).count() == 1).collect();
    let mut chr19: Vec<u8> = vec![];
    each_contig(fa, |name, seq| {
        if name == "chr19" {
            chr19 = seq.to_vec();
        }
    });
    let context = |v: &(usize, String, String, f64), alt: bool| {
        let mut s = chr19[v.0 - K..v.0 + K - 1].to_vec();
        assert_eq!(s[K - 1], v.1.as_bytes()[0], "{}: reference base", v.0);
        if alt {
            s[K - 1] = v.2.as_bytes()[0];
        }
        s
    };
    let mut seen: ahash::AHashMap<u64, u32> = Default::default();
    for v in &snvs {
        for alt in [false, true] {
            kmers(&context(v, alt), |_, k| {
                seen.insert(k, 0);
            });
        }
    }
    each_contig(fa, |_, seq| {
        kmers(seq, |_, k| {
            if let Some(n) = seen.get_mut(&k) {
                *n += 1;
            }
        })
    });
    let mut t = String::new();
    let mut n = 0;
    for v in &snvs {
        let mut ok = [true; K];
        for alt in [false, true] {
            let mut there = [false; K];
            kmers(&context(v, alt), |i, k| {
                there[i] = true;
                ok[i] &= seen[&k] == !alt as u32;
            });
            (0..K).for_each(|i| ok[i] &= there[i]);
        }
        for (i, ok) in ok.iter_mut().enumerate() {
            let (a, b) = (v.0 + 1 + i - K, v.0 + i);
            *ok &= !near.iter().any(|x| x.0 != v.0 && x.0 <= b && x.1 >= a);
        }
        let bits: String = ok.iter().map(|b| if *b { '1' } else { '0' }).collect();
        if bits.contains("11111111") {
            t += &format!("{}\t{}\t{}\t{:.4}\t{}\t{bits}\n", v.0, v.1, v.2, v.3, String::from_utf8_lossy(&context(v, false)));
            n += 1;
        }
    }
    std::fs::write(out, t).unwrap_or_else(|e| die(&format!("{out}: {e}")));
    eprintln!("{n} of {} common variants", snvs.len());
}

/// every sequence of a FASTA file (upper case)
fn each_contig(fa: &str, mut f: impl FnMut(&str, &[u8])) {
    let r = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(fa).unwrap_or_else(|e| die(&format!("{fa}: {e}"))));
    let (mut name, mut seq) = (String::new(), vec![]);
    for l in r.split(b'\n') {
        let l = l.unwrap();
        if l.first() == Some(&b'>') {
            f(&name, &seq);
            name = String::from_utf8_lossy(&l[1..]).split_whitespace().next().unwrap_or("").to_string();
            seq.clear();
        } else {
            seq.extend(l.iter().filter(|b| !b.is_ascii_whitespace()).map(|b| b.to_ascii_uppercase()));
        }
    }
    f(&name, &seq);
}

/// truth table: sample, bases at rs429358 of haplotype 1 and 2, at rs7412, diplotype
fn truth(p: &str) -> std::collections::BTreeMap<String, ([u8; 2], [u8; 2], String)> {
    let t = std::fs::read_to_string(p).unwrap_or_else(|e| die(&format!("{p}: {e}")));
    t.lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let b = |x: &str| [x.as_bytes()[0], x.as_bytes()[1]];
            (f[0].to_string(), (b(f[1]), b(f[2]), f[3].to_string()))
        })
        .collect()
}

/// genotype "T/C" etc. from two bases, sorted as reference first
fn gt(b: [u8; 2], refb: u8) -> String {
    let (x, y) = if b[0] == refb || (b[1] != refb && b[0] < b[1]) { (b[0], b[1]) } else { (b[1], b[0]) };
    format!("{}/{}", x as char, y as char)
}

/// diplotype from the alternative allele counts at both sites (unphased tools: a double
/// heterozygote is read as e2/e4, the usual convention)
fn dip(n1: usize, n2: usize) -> String {
    if n1 == 1 && n2 == 1 {
        return "e2/e4".into();
    }
    let mut h: Vec<&str> = (0..2).map(|i| apoewgs::db::allele(if i < n1 { b'C' } else { b'T' }, if i < n2 { b'T' } else { b'C' })).collect();
    h.sort();
    h.join("/")
}

/// bcftools query lines (POS REF ALT GT GQ AD) -> diplotype and genotypes; None for no call
fn bcf(t: &str) -> Option<(String, [String; 2])> {
    let mut n = [None, None];
    let mut g = [String::new(), String::new()];
    for l in t.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let k = match f[0] {
            "44908684" => 0,
            "44908822" => 1,
            _ => continue,
        };
        let s = &apoewgs::db::SITES[k];
        if f[3].contains('.') {
            continue;
        }
        let alt: usize = f[3].split(['/', '|']).filter(|x| *x == "1").count();
        n[k] = Some(alt);
        let (r, a) = (s.refb as char, s.alt as char);
        g[k] = match alt { 0 => format!("{r}/{r}"), 1 => format!("{r}/{a}"), _ => format!("{a}/{a}") };
    }
    Some((dip(n[0]?, n[1]?), g))
}

/// apoe-wgs results: a directory with S.json per sample, or one file with one result JSON per
/// line (as kept in validation/results/calls)
fn apoe_calls(p: &str) -> std::collections::HashMap<String, serde_json::Value> {
    let mut m = std::collections::HashMap::new();
    if std::path::Path::new(p).is_dir() {
        for e in std::fs::read_dir(p).unwrap_or_else(|e| die(&format!("{p}: {e}"))) {
            let e = e.unwrap().path();
            let n = e.file_name().unwrap().to_string_lossy().into_owned();
            if let Some(s) = n.strip_suffix(".json").filter(|s| !s.contains('.')) {
                m.insert(s.to_string(), serde_json::from_str(&std::fs::read_to_string(&e).unwrap()).unwrap());
            }
        }
    } else {
        for l in read_text(p).lines().filter(|l| !l.is_empty()) {
            let j: serde_json::Value = serde_json::from_str(l).unwrap_or_else(|e| die(&format!("{p}: {e}")));
            m.insert(j["sample"].as_str().unwrap_or("").to_string(), j);
        }
    }
    m
}

/// bcftools results: a directory with S.txt per sample, or one file with lines "S<TAB>query line"
fn bcf_calls(p: &str) -> std::collections::HashMap<String, String> {
    let mut m: std::collections::HashMap<String, String> = Default::default();
    if std::path::Path::new(p).is_dir() {
        for e in std::fs::read_dir(p).unwrap_or_else(|e| die(&format!("{p}: {e}"))) {
            let e = e.unwrap().path();
            let n = e.file_name().unwrap().to_string_lossy().into_owned();
            if let Some(s) = n.strip_suffix(".txt") {
                m.insert(s.to_string(), std::fs::read_to_string(&e).unwrap());
            }
        }
    } else {
        for l in read_text(p).lines() {
            if let Some((s, r)) = l.split_once('\t') {
                let e = m.entry(s.to_string()).or_default();
                e.push_str(r);
                e.push('\n');
            }
        }
    }
    m
}

/// plain or gzip-compressed text file
fn read_text(p: &str) -> String {
    use std::io::Read;
    let b = std::fs::read(p).unwrap_or_else(|e| die(&format!("{p}: {e}")));
    if b.starts_with(&[0x1f, 0x8b]) {
        let mut s = String::new();
        flate2::read::MultiGzDecoder::new(&b[..]).read_to_string(&mut s).unwrap_or_else(|e| die(&format!("{p}: {e}")));
        s
    } else {
        String::from_utf8(b).unwrap_or_else(|e| die(&format!("{p}: {e}")))
    }
}

/// `eval TRUTH.tsv SAMPLES.txt APOE BCF OUT.txt [POINTS.tsv]`: apoe-wgs and bcftools results
/// (directories or collected files, see apoe_calls/bcf_calls) against the truth
fn eval(a: &[String]) {
    if a.len() < 5 {
        die("usage: apoe-wgs-validate eval TRUTH.tsv SAMPLES.txt APOE_DIR BCF_DIR OUT.txt [POINTS.tsv]");
    }
    let tr = truth(&a[0]);
    let samples: Vec<String> = std::fs::read_to_string(&a[1]).unwrap_or_else(|e| die(&format!("{}: {e}", a[1]))).lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty() && !l.starts_with('#')).collect();
    #[derive(Default)]
    struct C {
        n: u64,
        right: u64,
        wrong: u64,
        unc: u64,
        unc_best_right: u64,
        dh: u64,
        dh_right: u64,
        dh_reads: u64,
        site: [[u64; 3]; 2],
    }
    let (mut ap, mut bc) = (C::default(), C::default());
    let (aj, bj) = (apoe_calls(&a[2]), bcf_calls(&a[3]));
    let mut points = String::from("sample\ttruth\tapoe_wgs\tapoe_best\tapoe_quality\trs429358_depth\trs7412_depth\tphase_by\tbcftools\n");
    let mut wrong_list = vec![];
    for s in &samples {
        let Some((h1, h2, t)) = tr.get(s) else { die(&format!("{s}: no truth")) };
        let tg = [gt(*h1, b'T'), gt(*h2, b'C')];
        let dh = t == "e2/e4" || t == "e1/e3";
        let Some(j) = aj.get(s) else { die(&format!("{s}: no apoe-wgs result")) };
        let call = j["apoe"]["call"].as_str().unwrap_or("").to_string();
        let best = j["apoe"]["best"].as_str().unwrap_or("").to_string();
        ap.n += 1;
        if call == "uncertain" {
            ap.unc += 1;
            ap.unc_best_right += (best == *t) as u64;
        } else if call == *t {
            ap.right += 1;
        } else {
            ap.wrong += 1;
            wrong_list.push(format!("apoe-wgs {s} truth {t} call {call}"));
        }
        if dh {
            ap.dh += 1;
            ap.dh_right += (call == *t) as u64;
            ap.dh_reads += (j["phase"]["decided_by"] == "reads" && call == *t) as u64;
        }
        for k in 0..2 {
            let g = j["sites"][k]["genotype"].as_str().unwrap_or("");
            ap.site[k][if g == "uncertain" { 2 } else if g == tg[k] { 0 } else { 1 }] += 1;
        }
        let b = bj.get(s).and_then(|t| bcf(t));
        bc.n += 1;
        match &b {
            None => bc.unc += 1,
            Some((d, g)) => {
                if d == t {
                    bc.right += 1
                } else {
                    bc.wrong += 1;
                    wrong_list.push(format!("bcftools {s} truth {t} call {d}"));
                }
                if dh {
                    bc.dh += 1;
                    bc.dh_right += (d == t) as u64;
                }
                for k in 0..2 {
                    bc.site[k][if g[k].is_empty() { 2 } else if g[k] == tg[k] { 0 } else { 1 }] += 1;
                }
            }
        }
        points += &format!(
            "{s}\t{t}\t{call}\t{best}\t{}\t{}\t{}\t{}\t{}\n",
            j["apoe"]["quality"], j["sites"][0]["depth"], j["sites"][1]["depth"], j["phase"]["decided_by"].as_str().unwrap_or("NA"), b.map(|x| x.0).unwrap_or("nocall".into())
        );
    }
    let mut o = format!("# apoe-wgs-validate eval {}\n", a[..4].iter().map(|x| std::path::Path::new(x).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default()).collect::<Vec<_>>().join(" "));
    o += &format!("apoe-wgs\tn {}\tright {}\twrong {}\tuncertain {}\tuncertain_best_right {}\tdouble_het {}\tdouble_het_right {}\tphase_from_reads {}\n", ap.n, ap.right, ap.wrong, ap.unc, ap.unc_best_right, ap.dh, ap.dh_right, ap.dh_reads);
    o += &format!("bcftools\tn {}\tright {}\twrong {}\tuncertain {}\tdouble_het {}\tdouble_het_right {}\n", bc.n, bc.right, bc.wrong, bc.unc, bc.dh, bc.dh_right);
    for (k, s) in apoewgs::db::SITES.iter().enumerate() {
        for (name, c) in [("apoe-wgs", &ap), ("bcftools", &bc)] {
            o += &format!("site\t{}\t{name}\tright {}\twrong {}\tuncertain {}\n", s.id, c.site[k][0], c.site[k][1], c.site[k][2]);
        }
    }
    for w in &wrong_list {
        o += &format!("wrong\t{w}\n");
    }
    std::fs::write(&a[4], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[4])));
    print!("{o}");
    if let Some(p) = a.get(5) {
        std::fs::write(p, points).unwrap_or_else(|e| die(&format!("{p}: {e}")));
    }
}

/// `e4 TRUTH.tsv SAMPLES.txt APOE BCF OUT.txt`: the number of e4 alleles (field `e4` of the
/// result) against the truth, next to the diplotype call of the same results, and bcftools (the
/// number of C alleles in its genotype at rs429358, as called)
fn e4(a: &[String]) {
    let tr = truth(&a[0]);
    let samples: Vec<String> = read_text(&a[1]).lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty() && !l.starts_with('#')).collect();
    let (aj, bj) = (apoe_calls(&a[2]), bcf_calls(&a[3]));
    // [right, wrong, uncertain] of the diplotype, the e4 count, bcftools
    let mut c = [[0u64; 3]; 3];
    let mut gained = 0u64;
    let mut wrong = vec![];
    for s in &samples {
        let Some((_, _, t)) = tr.get(s) else { die(&format!("{s}: no truth")) };
        let te = t.matches("e4").count() as u64;
        let Some(j) = aj.get(s) else { die(&format!("{s}: no apoe-wgs result")) };
        let call = j["apoe"]["call"].as_str().unwrap_or("");
        let kd = if call == "uncertain" { 2 } else if call == t { 0 } else { 1 };
        c[0][kd] += 1;
        let e = &j["e4"];
        if !e.is_object() {
            die(&format!("{s}: result without e4 (written with APOE_E4COUNT=0 or by an older version)"));
        }
        let ke = match e["count"].as_u64() { None => 2, Some(n) if n == te => 0, Some(_) => 1 };
        c[1][ke] += 1;
        gained += (ke == 0 && kd == 2) as u64;
        if ke == 1 {
            wrong.push(format!("apoe-wgs\t{s}\ttruth {t}\te4 count {}\tquality {}\tdiplotype {call}", e["count"], e["quality"]));
        }
        let b = bj.get(s).and_then(|x| x.lines().find_map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[0] == "44908684" && !f[3].contains('.')).then(|| f[3].split(['/', '|']).filter(|x| *x == "1").count() as u64) }));
        match b {
            None => c[2][2] += 1,
            Some(n) if n == te => c[2][0] += 1,
            Some(n) => {
                c[2][1] += 1;
                wrong.push(format!("bcftools\t{s}\ttruth {t}\te4 count {n}"));
            }
        }
    }
    let mut o = format!("# apoe-wgs-validate e4 {}\n", a[..4].iter().map(|x| std::path::Path::new(x).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default()).collect::<Vec<_>>().join(" "));
    for (name, v) in [("apoe-wgs diplotype", c[0]), ("apoe-wgs e4_count", c[1]), ("bcftools e4_count", c[2])] {
        o += &format!("{name}\tn {}\tright {}\twrong {}\tuncertain {}\n", v.iter().sum::<u64>(), v[0], v[1], v[2]);
    }
    o += &format!("e4_count certain where the diplotype is uncertain\t{gained}\n");
    for w in &wrong {
        o += &format!("wrong\t{w}\n");
    }
    std::fs::write(&a[4], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[4])));
    print!("{o}");
}

/// `e4-reps TRUTH.tsv APOE_REPS.tsv[.gz] BCF_REPS.tsv[.gz] OUT.txt`: the number of e4 alleles in
/// the thinned replicates (columns e4_count, e4_best, e4_quality at the end of each line, as the
/// program decided at its quality limit), next to the diplotype call of the same line, and
/// bcftools (C alleles at rs429358, as called)
fn e4_reps(a: &[String]) {
    let tr = truth(&a[0]);
    let label = |f: &str| match f { "45" => "15x", "30" => "10x", "15" => "5x", "10" => "3x", _ => die(&format!("unknown fraction {f}")) };
    let order = ["15x", "10x", "5x", "3x"];
    let mut c: std::collections::BTreeMap<(usize, &str), [u64; 3]> = Default::default();
    let mut wrong = vec![];
    for l in read_text(&a[1]).lines().filter(|l| !l.starts_with("sample\t") && !l.is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        let Some((_, _, t)) = tr.get(f[0]) else { die(&format!("{}: no truth", f[0])) };
        let te = t.matches("e4").count().to_string();
        let d = order.iter().position(|x| *x == label(f[1])).unwrap();
        if f.len() < 32 {
            // no result (no read on a site): uncertain in both
            c.entry((d, "apoe-wgs diplotype")).or_default()[2] += 1;
            c.entry((d, "apoe-wgs e4_count")).or_default()[2] += 1;
            continue;
        }
        c.entry((d, "apoe-wgs diplotype")).or_default()[if f[3] == "uncertain" { 2 } else if f[3] == t { 0 } else { 1 }] += 1;
        let k = if f[29] == "uncertain" { 2 } else if f[29] == te { 0 } else { 1 };
        c.entry((d, "apoe-wgs e4_count")).or_default()[k] += 1;
        if k == 1 {
            wrong.push(format!("apoe-wgs\t{}\t{}\tseed {}\ttruth {t}\te4 count {}\tquality {}\tdiplotype {}\trs429358 {} reads {} ref {} alt", order[d], f[0], f[2], f[29], f[31], f[3], f[15], f[16], f[17]));
        }
    }
    let mut seen: std::collections::BTreeSet<(String, String, String)> = Default::default();
    for l in read_text(&a[2]).lines().filter(|l| !l.is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[3] != "44908684" || f[6].contains('.') {
            continue;
        }
        let Some((_, _, t)) = tr.get(f[0]) else { die(&format!("{}: no truth", f[0])) };
        let d = order.iter().position(|x| *x == label(f[1])).unwrap();
        seen.insert((f[0].to_string(), f[1].to_string(), f[2].to_string()));
        let n = f[6].split(['/', '|']).filter(|x| *x == "1").count();
        let k = (n != t.matches("e4").count()) as usize;
        c.entry((d, "bcftools e4_count")).or_default()[k] += 1;
        if k == 1 {
            wrong.push(format!("bcftools\t{}\t{}\tseed {}\ttruth {t}\te4 count {n}", order[d], f[0], f[2]));
        }
    }
    for l in read_text(&a[1]).lines().filter(|l| !l.starts_with("sample\t") && !l.is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        if !seen.contains(&(f[0].to_string(), f[1].to_string(), f[2].to_string())) {
            c.entry((order.iter().position(|x| *x == label(f[1])).unwrap(), "bcftools e4_count")).or_default()[2] += 1;
        }
    }
    let mut o = format!("# apoe-wgs-validate e4-reps {}\n", a[..3].iter().map(|x| std::path::Path::new(x).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default()).collect::<Vec<_>>().join(" "));
    for ((d, name), v) in &c {
        o += &format!("{}\t{name}\tn {}\tright {}\twrong {}\tuncertain {}\n", order[*d], v.iter().sum::<u64>(), v[0], v[1], v[2]);
    }
    wrong.sort();
    let nb = wrong.iter().filter(|w| w.starts_with("bcftools")).count();
    for w in wrong.iter().filter(|w| !w.starts_with("bcftools")) {
        o += &format!("wrong\t{w}\n");
    }
    o += &format!("# {nb} wrong bcftools counts are not listed\n");
    std::fs::write(&a[3], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[3])));
    print!("{o}");
}

/// `reps TRUTH.tsv APOE_REPS.tsv[.gz] BCF_REPS.tsv[.gz] OUT.txt`: thinned replicates (every genome
/// thinned many times with different seeds, validation/scripts/replicates.sh) against the truth.
/// For each depth: apoe-wgs calls that are certain at a smallest quality of 30, 40 and 50, and
/// bcftools as called and with a smallest read depth at both sites of 8 and 10. This measures how
/// often a certain call is wrong, which a single thinning per genome cannot show.
fn reps(a: &[String]) {
    let tr = truth(&a[0]);
    let label = |f: &str| match f { "45" => "15x", "30" => "10x", "15" => "5x", "10" => "3x", _ => die(&format!("unknown fraction {f}")) };
    let order = ["15x", "10x", "5x", "3x"];
    // (depth, tool, threshold) -> [right, wrong, uncertain]
    let mut c: std::collections::BTreeMap<(usize, &str, u32), [u64; 3]> = Default::default();
    let mut wrong: Vec<String> = vec![];
    let mut n: std::collections::BTreeMap<usize, u64> = Default::default();
    for l in read_text(&a[1]).lines().filter(|l| !l.starts_with("sample\t") && !l.is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        let Some((_, _, t)) = tr.get(f[0]) else { die(&format!("{}: no truth", f[0])) };
        let d = order.iter().position(|x| *x == label(f[1])).unwrap();
        *n.entry(d).or_default() += 1;
        let q: u32 = f[5].parse().unwrap_or_else(|_| die(&format!("{l}: quality")));
        // the call as the program states it (quality 30), and only the calls of a higher quality
        for thr in [30u32, 40, 50] {
            let k = if f[3] == "uncertain" || q < thr { 2 } else if f[3] == t { 0 } else { 1 };
            c.entry((d, "apoe-wgs", thr)).or_default()[k] += 1;
            if k == 1 {
                wrong.push(format!("apoe-wgs\t{}\t{}\tseed {}\tmin_quality {thr}\ttruth {t}\tcall {}\tquality {q}\trs429358 {} reads {} ref {} alt\trs7412 {} reads {} ref {} alt", order[d], f[0], f[2], f[4], f[15], f[16], f[17], f[22], f[23], f[24]));
            }
        }
    }
    // bcftools: both sites of one replicate
    let mut b: std::collections::BTreeMap<(String, String, String), [Option<(usize, u32)>; 2]> = Default::default();
    for l in read_text(&a[2]).lines().filter(|l| !l.is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        let k = match f[3] { "44908684" => 0, "44908822" => 1, _ => continue };
        let e = b.entry((f[0].to_string(), f[1].to_string(), f[2].to_string())).or_default();
        if !f[6].contains('.') {
            let alt = f[6].split(['/', '|']).filter(|x| *x == "1").count();
            let dp: u32 = f[8].split(',').filter_map(|x| x.parse::<u32>().ok()).sum();
            e[k] = Some((alt, dp));
        }
    }
    // every apoe-wgs replicate has a bcftools line, also when bcftools wrote nothing (no reads)
    for l in read_text(&a[1]).lines().filter(|l| !l.starts_with("sample\t") && !l.is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        b.entry((f[0].to_string(), f[1].to_string(), f[2].to_string())).or_default();
    }
    for ((s, fr, seed), g) in &b {
        let Some((_, _, t)) = tr.get(s) else { die(&format!("{s}: no truth")) };
        let d = order.iter().position(|x| *x == label(fr)).unwrap();
        for thr in [1u32, 8, 10] {
            let k = match g {
                [Some((n1, d1)), Some((n2, d2))] if *d1 >= thr && *d2 >= thr => {
                    let call = dip(*n1, *n2);
                    if call != *t {
                        wrong.push(format!("bcftools\t{}\t{s}\tseed {seed}\tmin_depth {thr}\ttruth {t}\tcall {call}\trs429358 {d1} reads\trs7412 {d2} reads", order[d]));
                    }
                    (call != *t) as usize
                }
                _ => 2,
            };
            c.entry((d, "bcftools", thr)).or_default()[k] += 1;
        }
    }
    let mut o = format!("# apoe-wgs-validate reps {}\n", a[..3].iter().map(|x| std::path::Path::new(x).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default()).collect::<Vec<_>>().join(" "));
    for ((d, tool, thr), v) in &c {
        let key = if *tool == "apoe-wgs" { "min_quality" } else { "min_depth" };
        o += &format!("{}\t{tool}\t{key} {thr}\tn {}\tright {}\twrong {}\tuncertain {}\n", order[*d], v.iter().sum::<u64>(), v[0], v[1], v[2]);
    }
    wrong.sort();
    for w in &wrong {
        o += &format!("wrong\t{w}\n");
    }
    std::fs::write(&a[3], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[3])));
    print!("{o}");
}

/// Wilson score interval (95 %) of k of n
pub fn wilson(k: u64, n: u64) -> (f64, f64) {
    if n == 0 { return (0.0, 1.0); }
    let (z, n, p) = (1.959964f64, n as f64, k as f64 / n as f64);
    let (d, c, h) = (1.0 + z * z / n, p + z * z / (2.0 * n), z * (p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt());
    (((c - h) / d).max(0.0), ((c + h) / d).min(1.0))
}

/// `calibration TRUTH.tsv APOE_REPS.tsv.gz OUT.txt`: is the stated quality of the diplotype true?
/// Every thinned copy with reads at both sites counts with its most likely diplotype (also when the
/// program says uncertain) and the quality the program gave it. Per quality range: copies, wrong
/// diplotypes, the observed share of wrong ones with its 95 % interval (Wilson), and the share the
/// qualities state (mean of 10^(-Q/10)) with the number of wrong diplotypes that this predicts.
fn calibration(a: &[String]) {
    let tr = truth(&a[0]);
    const BINS: [(u32, u32); 6] = [(0, 9), (10, 19), (20, 29), (30, 39), (40, 49), (50, 99)];
    let mut c = [(0u64, 0u64, 0f64); 6];
    let mut no_reads = 0u64;
    for l in read_text(&a[1]).lines().filter(|l| !l.starts_with("sample\t") && !l.is_empty()) {
        let f: Vec<&str> = l.split('\t').collect();
        let Some((_, _, t)) = tr.get(f[0]) else { die(&format!("{}: no truth", f[0])) };
        let num = |i: usize| f[i].parse::<u32>().unwrap_or(0);
        if num(15) == 0 || num(22) == 0 {
            no_reads += 1;
            continue;
        }
        let q: u32 = f[5].parse().unwrap_or_else(|_| die(&format!("{l}: quality")));
        let b = BINS.iter().position(|(lo, hi)| q >= *lo && q <= *hi).unwrap_or_else(|| die(&format!("{l}: quality {q}")));
        c[b].0 += 1;
        c[b].1 += (f[4] != t) as u64;
        c[b].2 += 10f64.powf(-(q as f64) / 10.0);
    }
    let name = |p: &String| std::path::Path::new(p).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default();
    let mut o = format!("# apoe-wgs-validate calibration {} {}\n", name(&a[0]), name(&a[1]));
    let row = |lab: String, (n, w, s): (u64, u64, f64)| {
        let (lo, hi) = wilson(w, n);
        format!("quality {lab}\tn {n}\twrong {w}\tobserved {:.6}\tlow {lo:.6}\thigh {hi:.6}\tstated {:.6}\texpected_wrong {s:.1}\n", if n == 0 { 0.0 } else { w as f64 / n as f64 }, if n == 0 { 0.0 } else { s / n as f64 })
    };
    for (i, (lo, hi)) in BINS.iter().enumerate() {
        o += &row(if *hi == 99 { format!("{lo}+") } else { format!("{lo}-{hi}") }, c[i]);
    }
    o += &row("all".into(), c.iter().fold((0, 0, 0.0), |x, y| (x.0 + y.0, x.1 + y.1, x.2 + y.2)));
    o += &format!("no_reads_at_a_site\tn {no_reads}\n");
    std::fs::write(&a[2], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[2])));
    print!("{o}");
}

/// `pack SAMPLES.txt DIR OUT.tsv.gz`: the S.txt files of one caller (bcftools query lines) as one
/// gzip file with lines "S<TAB>query line", as kept in validation/results/calls
fn pack(a: &[String]) {
    use std::io::Write;
    let mut o = flate2::write::GzEncoder::new(std::fs::File::create(&a[2]).unwrap_or_else(|e| die(&format!("{}: {e}", a[2]))), flate2::Compression::best());
    for s in read_text(&a[0]).lines().map(|l| l.trim()).filter(|l| !l.is_empty() && !l.starts_with('#')) {
        let t = std::fs::read_to_string(format!("{}/{s}.txt", a[1])).unwrap_or_else(|e| die(&format!("{}/{s}.txt: {e}", a[1])));
        for l in t.lines() {
            writeln!(o, "{s}\t{l}").unwrap();
        }
    }
    o.finish().unwrap();
}

/// `callers TRUTH.tsv SAMPLES.txt OUT.txt APOE NAME=CALLS...`: apoe-wgs and any number of general
/// variant callers (results as bcftools query lines POS REF ALT GT GQ AD) against the same truth.
/// A caller is counted as it calls (a missing genotype is no call) and, when it gives a genotype
/// quality at every site, also with both sites required at quality 20 and at quality 30 or more.
fn callers(a: &[String]) {
    let tr = truth(&a[0]);
    let samples: Vec<String> = read_text(&a[1]).lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty() && !l.starts_with('#')).collect();
    let aj = apoe_calls(&a[3]);
    let mut o = format!("# apoe-wgs-validate callers {}\n", a[..2].iter().chain(&a[3..]).map(|x| x.split('/').next_back().unwrap_or("")).collect::<Vec<_>>().join(" "));
    let mut wrong_list = vec![];
    let mut c = [0u64; 3];
    for s in &samples {
        let Some((_, _, t)) = tr.get(s) else { die(&format!("{s}: no truth")) };
        let Some(j) = aj.get(s) else { die(&format!("{s}: no apoe-wgs result")) };
        let call = j["apoe"]["call"].as_str().unwrap_or("");
        c[if call == "uncertain" { 2 } else if call == t { 0 } else { 1 }] += 1;
        if call != "uncertain" && call != t {
            wrong_list.push(format!("apoe-wgs\t{s}\ttruth {t}\tcall {call}"));
        }
    }
    o += &format!("apoe-wgs\tas_called\tn {}\tright {}\twrong {}\tno_call {}\n", samples.len(), c[0], c[1], c[2]);
    for spec in &a[4..] {
        let Some((name, path)) = spec.split_once('=') else { die(&format!("{spec}: NAME=CALLS expected")) };
        let bj = bcf_calls(path);
        // the genotype quality of the two sites; None when a site has none
        let gq = |t: &str| -> Option<f64> {
            let v: Vec<Option<f64>> = t.lines().map(|l| l.split('\t').nth(4).and_then(|x| x.parse().ok())).collect();
            if v.len() < 2 || v.iter().any(|x| x.is_none()) { None } else { v.into_iter().flatten().reduce(f64::min) }
        };
        let all_gq = samples.iter().all(|s| bj.get(s).is_some_and(|t| bcf(t).is_none() || gq(t).is_some()));
        for min in [0.0, 20.0, 30.0] {
            if min > 0.0 && !all_gq {
                continue;
            }
            let mut c = [0u64; 3];
            for s in &samples {
                let t = &tr[s].2;
                let d = bj.get(s).filter(|x| min == 0.0 || gq(x).is_some_and(|q| q >= min)).and_then(|x| bcf(x));
                match d {
                    None => c[2] += 1,
                    Some((d, _)) if d == *t => c[0] += 1,
                    Some((d, _)) => {
                        c[1] += 1;
                        wrong_list.push(format!("{name}\t{}\t{s}\ttruth {t}\tcall {d}", if min > 20.0 { "quality_30" } else if min > 0.0 { "quality_20" } else { "as_called" }));
                    }
                }
            }
            o += &format!("{name}\t{}\tn {}\tright {}\twrong {}\tno_call {}\n", if min > 20.0 { "quality_30" } else if min > 0.0 { "quality_20" } else { "as_called" }, samples.len(), c[0], c[1], c[2]);
        }
    }
    for w in &wrong_list {
        o += &format!("wrong\t{w}\n");
    }
    std::fs::write(&a[2], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[2])));
    print!("{o}");
}

/// `reps-callers TRUTH.tsv OUT.txt NAME=REPS.tsv[.gz]...`: general variant callers on the thinned
/// copies (validation/scripts/replicates_callers.sh; lines sample, fraction, seed, POS REF ALT GT
/// GQ AD, a line with POS 0 per copy). Per depth: as called, with a genotype quality of at least
/// 20 and of at least 30 at both sites, and with at least 10 reads at both sites.
fn reps_callers(a: &[String]) {
    let tr = truth(&a[0]);
    let label = |f: &str| match f { "45" => "15x", "30" => "10x", "15" => "5x", "10" => "3x", _ => die(&format!("unknown fraction {f}")) };
    let order = ["15x", "10x", "5x", "3x"];
    let rules = ["as_called", "quality_20", "quality_30", "min_depth_10"];
    let mut o = format!("# apoe-wgs-validate reps-callers {}\n", a[..1].iter().chain(&a[2..]).map(|x| x.split('/').next_back().unwrap_or("")).collect::<Vec<_>>().join(" "));
    let mut wrong: Vec<String> = vec![];
    for spec in &a[2..] {
        let Some((name, path)) = spec.split_once('=') else { die(&format!("{spec}: NAME=REPS expected")) };
        // copy -> per site (alternative alleles, quality, depth)
        let mut b: std::collections::BTreeMap<(String, String, u32), [Option<(usize, f64, u32)>; 2]> = Default::default();
        for l in read_text(path).lines().filter(|l| !l.is_empty()) {
            let f: Vec<&str> = l.split('\t').collect();
            let e = b.entry((f[0].to_string(), f[1].to_string(), f[2].parse().unwrap_or_else(|_| die(&format!("{l}: seed"))))).or_default();
            let k = match f[3] { "44908684" => 0, "44908822" => 1, _ => continue };
            if !f[6].contains('.') {
                let alt = f[6].split(['/', '|']).filter(|x| *x == "1").count();
                e[k] = Some((alt, f[7].parse().unwrap_or(-1.0), f[8].split(',').filter_map(|x| x.parse::<u32>().ok()).sum()));
            }
        }
        let mut c: std::collections::BTreeMap<(usize, usize), [u64; 3]> = Default::default();
        for ((s, fr, seed), g) in &b {
            let Some((_, _, t)) = tr.get(s) else { die(&format!("{s}: no truth")) };
            let d = order.iter().position(|x| *x == label(fr)).unwrap();
            for (r, rule) in rules.iter().enumerate() {
                let k = match g {
                    [Some((n1, q1, d1)), Some((n2, q2, d2))] if r == 0 || (r == 1 && q1.min(*q2) >= 20.0) || (r == 2 && q1.min(*q2) >= 30.0) || (r == 3 && *d1.min(d2) >= 10) => {
                        let call = dip(*n1, *n2);
                        if call != *t {
                            wrong.push(format!("{name}\t{}\t{s}\tseed {seed}\t{rule}\ttruth {t}\tcall {call}\trs429358 {d1} reads quality {q1}\trs7412 {d2} reads quality {q2}", order[d]));
                        }
                        (call != *t) as usize
                    }
                    _ => 2,
                };
                c.entry((d, r)).or_default()[k] += 1;
            }
        }
        for ((d, r), v) in &c {
            o += &format!("{}\t{name}\t{}\tn {}\tright {}\twrong {}\tno_call {}\n", order[*d], rules[*r], v.iter().sum::<u64>(), v[0], v[1], v[2]);
        }
    }
    wrong.sort();
    for w in &wrong {
        o += &format!("wrong\t{w}\n");
    }
    std::fs::write(&a[1], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[1])));
    print!("{o}");
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(|s| s.as_str()) {
        Some("outside") if a.len() == 3 => outside(&a[1], &a[2]),
        Some("eval") => eval(&a[1..]),
        Some("collect") if a.len() == 5 => collect(&a[1..]),
        Some("pack") if a.len() == 4 => pack(&a[1..]),
        Some("callers") if a.len() >= 6 => callers(&a[1..]),
        Some("reps-callers") if a.len() >= 4 => reps_callers(&a[1..]),
        Some("truth-vcf") if a.len() == 3 => truth_vcf(&a[1], &a[2]),
        Some("truth-pileup") if a.len() == 3 => truth_pileup(&a[1], &a[2]),
        Some("reps") if a.len() == 5 => reps(&a[1..]),
        Some("e4") if a.len() == 6 => e4(&a[1..]),
        Some("e4-reps") if a.len() == 5 => e4_reps(&a[1..]),
        Some("calibration") if a.len() == 4 => calibration(&a[1..]),
        Some("truth-rare") if a.len() == 3 => truth_rare(&a[1], &a[2]),
        Some("rare") if a.len() == 5 => rare(&a[1..]),
        Some("trios") if a.len() == 5 => trios(&a[1..]),
        Some("truth-promoter") if a.len() == 3 => truth_promoter(&a[1], &a[2]),
        Some("promoter") if a.len() == 6 => promoter(&a[1..]),
        Some("promoter-reps") if a.len() == 4 => promoter_reps(&a[1..]),
        Some("haplotypes") if a.len() >= 4 => haplotypes(&a[1], &a[2], &a[3], &a[4..]),
        Some("haplotypes-each") if a.len() == 5 => haplotypes_each(&a[1..]),
        Some("linkage") if a.len() >= 4 => linkage(&a[1], &a[2], &a[3], &a[4..]),
        Some("linkage-each") if a.len() == 5 => linkage_each(&a[1..]),
        Some("surroundings") if a.len() == 4 => surroundings(&a[1], &a[2], &a[3]),
        Some("paper") => paper::main(&a[1..].iter().map(|s| s.as_str()).collect::<Vec<_>>()),
        _ => die("usage: apoe-wgs-validate outside GENOME.fa OUT.txt.gz | eval TRUTH.tsv SAMPLES.txt APOE BCF OUT.txt [POINTS.tsv] | collect SAMPLES.txt APOE_DIR BCF_DIR OUT_PREFIX | pack SAMPLES.txt DIR OUT.tsv.gz | callers TRUTH.tsv SAMPLES.txt OUT.txt APOE NAME=CALLS... | reps-callers TRUTH.tsv OUT.txt NAME=REPS.tsv.gz... | truth-vcf PHASED.vcf.gz OUT.tsv | truth-pileup DIR OUT.tsv | reps TRUTH.tsv APOE_REPS.tsv.gz BCF_REPS.tsv.gz OUT.txt | e4 TRUTH.tsv SAMPLES.txt APOE BCF OUT.txt | e4-reps TRUTH.tsv APOE_REPS.tsv.gz BCF_REPS.tsv.gz OUT.txt | calibration TRUTH.tsv APOE_REPS.tsv.gz OUT.txt | truth-rare PHASED.vcf.gz OUT.tsv | rare TRUTH.tsv SAMPLES.txt APOE OUT.txt | trios TRIOS.tsv APOE BCF OUT.txt | haplotypes PANEL.vcf.gz PEDIGREE.txt OUT.tsv [SAMPLE...] | haplotypes-each PANEL.vcf.gz PEDIGREE.txt SAMPLES.txt OUT_DIR | linkage PANEL.vcf.gz PEDIGREE.txt OUT.tsv [SAMPLE...] | linkage-each PANEL.vcf.gz PEDIGREE.txt SAMPLES.txt OUT_DIR | surroundings PANEL.vcf.gz GENOME.fa OUT.tsv | paper"),
    }
}

/// `collect SAMPLES.txt APOE_DIR BCF_DIR OUT_PREFIX`: the per-sample results of one run as two
/// gzip files for the repository (OUT_PREFIX.apoe.jsonl.gz, OUT_PREFIX.bcftools.tsv.gz); the JSON
/// lines are the unchanged result files with `seconds` set to 0, so a rerun gives the same bytes
fn collect(a: &[String]) {
    let samples: Vec<String> = read_text(&a[0]).lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty() && !l.starts_with('#')).collect();
    let (aj, bj) = (apoe_calls(&a[1]), bcf_calls(&a[2]));
    let mut ao = flate2::write::GzEncoder::new(std::fs::File::create(format!("{}.apoe.jsonl.gz", a[3])).unwrap(), flate2::Compression::best());
    let mut bo = flate2::write::GzEncoder::new(std::fs::File::create(format!("{}.bcftools.tsv.gz", a[3])).unwrap(), flate2::Compression::best());
    for s in &samples {
        let mut j = aj.get(s).cloned().unwrap_or_else(|| die(&format!("{s}: no apoe-wgs result")));
        j["seconds"] = serde_json::json!(0);
        writeln!(ao, "{}", serde_json::to_string(&j).unwrap()).unwrap();
        for l in bj.get(s).map(|x| x.as_str()).unwrap_or("").lines() {
            writeln!(bo, "{s}\t{l}").unwrap();
        }
    }
    ao.finish().unwrap();
    bo.finish().unwrap();
}

/// one truth line: sample, bases of haplotype 1 and 2 at rs429358, at rs7412, diplotype
fn truth_line(s: &str, b: [[u8; 2]; 2]) -> String {
    let mut h = [apoewgs::db::allele(b[0][0], b[1][0]), apoewgs::db::allele(b[0][1], b[1][1])];
    h.sort();
    format!("{s}\t{}{}\t{}{}\t{}/{}\n", b[0][0] as char, b[0][1] as char, b[1][0] as char, b[1][1] as char, h[0], h[1])
}

/// `truth-vcf PHASED.vcf.gz OUT.tsv`: truth from a phased assembly VCF (HPRC release 2
/// Minigraph-Cactus GRCh38, region chr19:44.90-44.91 Mb): bases of both haplotypes at the two
/// sites; only top-level records (LV=0); a sample with a missing allele at a site is left out
fn truth_vcf(vcf: &str, out: &str) {
    let t = read_text(vcf);
    let mut names: Vec<String> = vec![];
    // per sample: base of haplotype 1/2 at each site, reference unless a record says otherwise
    let mut b: Vec<[[u8; 2]; 2]> = vec![];
    let mut missing: Vec<bool> = vec![];
    let mut seen = [false; 2];
    for l in t.lines() {
        if l.starts_with("##") {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') {
            names = f[9..].iter().map(|x| x.to_string()).collect();
            let r = [apoewgs::db::SITES[0].refb, apoewgs::db::SITES[1].refb];
            b = vec![[[r[0]; 2], [r[1]; 2]]; names.len()];
            missing = vec![false; names.len()];
            continue;
        }
        let Some(k) = apoewgs::db::SITES.iter().position(|s| f[1] == s.pos.to_string()) else { continue };
        // nested records of the assembly graph (LV=1 and deeper); a phased panel has no LV
        if f[7].split(';').any(|x| x.starts_with("LV=") && x != "LV=0") {
            continue;
        }
        seen[k] = true;
        let site = &apoewgs::db::SITES[k];
        if f[3] != (site.refb as char).to_string() {
            die(&format!("{vcf}: {} has REF {}", site.id, f[3]));
        }
        let alts: Vec<&str> = f[4].split(',').collect();
        for (i, g) in f[9..].iter().enumerate() {
            let al: Vec<&str> = g.split(':').next().unwrap().split(['|', '/']).collect();
            if al.len() != 2 {
                missing[i] = true;
                continue;
            }
            for (h, x) in al.iter().enumerate() {
                match *x {
                    "." => missing[i] = true,
                    "0" => {}
                    n => {
                        let a = alts[n.parse::<usize>().unwrap() - 1];
                        b[i][k][h] = if a.len() == 1 { a.as_bytes()[0] } else { b'N' };
                    }
                }
            }
        }
    }
    if seen != [true; 2] {
        die("truth-vcf: rs429358 or rs7412 has no record");
    }
    let mut o = String::new();
    let mut rows: Vec<(String, String)> = vec![];
    for (i, s) in names.iter().enumerate() {
        if !missing[i] && b[i].iter().flatten().all(|c| b"ACGT".contains(c)) {
            rows.push((s.clone(), truth_line(s, b[i])));
        }
    }
    rows.sort();
    for r in rows {
        o += &r.1;
    }
    std::fs::write(out, &o).unwrap_or_else(|e| die(&format!("{out}: {e}")));
    eprintln!("{} of {} samples complete", o.lines().count(), names.len());
}

/// `truth-rare PHASED.vcf.gz OUT.tsv`: per sample the rare variants of db::RARE it carries
/// ("sample<TAB>rs1,rs2" or "sample<TAB>none"), from the same assembly VCF as `truth-vcf`. A
/// sample with a missing allele at one of the positions is left out.
fn truth_rare(vcf: &str, out: &str) {
    let t = read_text(vcf);
    let mut names: Vec<String> = vec![];
    let mut carried: Vec<Vec<&'static str>> = vec![];
    let mut missing: Vec<bool> = vec![];
    for l in t.lines() {
        if l.starts_with("##") {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') {
            names = f[9..].iter().map(|x| x.to_string()).collect();
            carried = vec![vec![]; names.len()];
            missing = vec![false; names.len()];
            continue;
        }
        // a pangenome VCF (field LV): top-level records only; a phased panel VCF has no such field
        let Some((k, r)) = apoewgs::db::RARE.iter().enumerate().find(|(_, r)| f[1] == r.pos.to_string()) else { continue };
        let (rb, ab) = apoewgs::db::rare_alleles(k);
        if f[7].split(';').any(|x| x.starts_with("LV=")) && !f[7].split(';').any(|x| x == "LV=0") {
            continue;
        }
        let alts: Vec<&str> = f[4].split(',').collect();
        for (i, g) in f[9..].iter().enumerate() {
            for x in g.split(':').next().unwrap().split(['|', '/']) {
                match x {
                    "." => missing[i] = true,
                    "0" => {}
                    n => {
                        if alts[n.parse::<usize>().unwrap() - 1] == ab && f[3] == rb {
                            if !carried[i].contains(&r.id) {
                                carried[i].push(r.id);
                            }
                        } else {
                            missing[i] = true;
                        }
                    }
                }
            }
        }
    }
    let mut rows: Vec<String> = names.iter().enumerate().filter(|(i, _)| !missing[*i]).map(|(i, s)| format!("{s}\t{}\n", if carried[i].is_empty() { "none".to_string() } else { carried[i].join(",") })).collect();
    rows.sort();
    std::fs::write(out, rows.concat()).unwrap_or_else(|e| die(&format!("{out}: {e}")));
    eprintln!("{} of {} samples, {} carriers", rows.len(), names.len(), rows.iter().filter(|r| !r.ends_with("\tnone\n")).count());
}

/// the chromosomes of a phased panel: sample, alleles at the variants of db::PANEL as 0/1, APOE
/// allele (index e1..e4)
fn chromosomes(vcf: &str) -> Vec<(String, [(String, usize); 2])> {
    let mut names: Vec<String> = vec![];
    let sites = [44_908_684usize, 44_908_822];
    let mut site: [Vec<[bool; 2]>; 2] = Default::default();
    let mut panel: Vec<Vec<[bool; 2]>> = vec![vec![]; apoewgs::db::PANEL.len()];
    for l in read_text(vcf).lines().filter(|l| !l.starts_with("##")) {
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') {
            names = f[9..].iter().map(|x| x.to_string()).collect();
            continue;
        }
        let pos: usize = f[1].parse().unwrap_or_else(|_| die(&format!("{vcf}: position {}", f[1])));
        let is = |r: u8, a: u8| f[3] == (r as char).to_string() && f[4] == (a as char).to_string();
        let to = if let Some(k) = sites.iter().position(|p| *p == pos) {
            if is([b'T', b'C'][k], [b'C', b'T'][k]) { &mut site[k] } else { continue }
        } else if let Some(k) = apoewgs::db::PANEL.iter().position(|p| p.0 == pos && is(p.1, p.2)) {
            &mut panel[k]
        } else {
            continue;
        };
        *to = f[9..]
            .iter()
            .map(|g| match g.split(':').next().unwrap().as_bytes() {
                [a @ (b'0' | b'1'), b'|', b @ (b'0' | b'1')] => [*a == b'1', *b == b'1'],
                _ => die(&format!("{vcf}: {pos}: genotype {g} is not phased")),
            })
            .collect();
    }
    if let Some(k) = panel.iter().position(|v| v.len() != names.len()) {
        die(&format!("{vcf}: no record for {}", apoewgs::db::PANEL[k].0));
    }
    if site.iter().any(|v| v.len() != names.len()) {
        die(&format!("{vcf}: no record for rs429358 or rs7412"));
    }
    let one = |i: usize, h: usize| {
        let bits = panel.iter().map(|v| if v[i][h] { '1' } else { '0' }).collect();
        (bits, match (site[0][i][h], site[1][i][h]) { (true, true) => 0, (false, true) => 1, (false, false) => 2, (true, false) => 3 })
    };
    names.iter().enumerate().map(|(i, s)| (s.clone(), [one(i, 0), one(i, 1)])).collect()
}

/// parents and children of every sample (PEDIGREE.txt: sample, father, mother; 0 = unknown)
fn relatives(ped: &str) -> std::collections::HashMap<String, Vec<String>> {
    let mut m: std::collections::HashMap<String, Vec<String>> = Default::default();
    for l in read_text(ped).lines().skip(1) {
        let f: Vec<&str> = l.split_whitespace().collect();
        for p in f[1..3].iter().filter(|p| **p != "0") {
            m.entry(f[0].into()).or_default().push(p.to_string());
            m.entry(p.to_string()).or_default().push(f[0].into());
        }
    }
    m
}

fn family(rel: &std::collections::HashMap<String, Vec<String>>, out: &[String]) -> std::collections::HashSet<String> {
    let mut skip: std::collections::HashSet<String> = out.iter().cloned().collect();
    for _ in 0..2 {
        let more: Vec<String> = skip.iter().filter_map(|s| rel.get(s)).flatten().cloned().collect();
        skip.extend(more);
    }
    skip
}

/// the table of data/haplotypes.tsv without `out`, their parents, children, grandparents,
/// grandchildren, siblings and partners (two steps in the pedigree)
fn haplotype_table(all: &[(String, [(String, usize); 2])], rel: &std::collections::HashMap<String, Vec<String>>, out: &[String]) -> String {
    let skip = family(rel, out);
    let mut t: std::collections::BTreeMap<&str, [u32; 4]> = Default::default();
    for (bits, e) in all.iter().filter(|x| !skip.contains(&x.0)).flat_map(|x| &x.1) {
        t.entry(bits).or_default()[*e] += 1;
    }
    t.iter().map(|(b, n)| format!("{b}\t{}\t{}\t{}\t{}\n", n[0], n[1], n[2], n[3])).collect()
}

/// `haplotypes PANEL.vcf.gz PEDIGREE.txt OUT.tsv [SAMPLE...]`: the known chromosomes of the APOE
/// window (data/haplotypes.tsv), without the named samples and their relatives
fn haplotypes(vcf: &str, ped: &str, out: &str, without: &[String]) {
    let t = haplotype_table(&chromosomes(vcf), &relatives(ped), without);
    std::fs::write(out, &t).unwrap_or_else(|e| die(&format!("{out}: {e}")));
    eprintln!("{} kinds of chromosomes", t.lines().count());
}

/// `haplotypes-each PANEL.vcf.gz PEDIGREE.txt SAMPLES.txt OUT_DIR`: one table per line of
/// SAMPLES.txt without the sample and its relatives (OUT_DIR/S.tsv), or for a mixed sample "S OTHER"
/// without both (OUT_DIR/S+OTHER.tsv). The test genomes are in the panel, so each is measured
/// with its own table (APOE_HAPLOTYPE_TABLE).
fn haplotypes_each(a: &[String]) {
    let (all, rel) = (chromosomes(&a[0]), relatives(&a[1]));
    std::fs::create_dir_all(&a[3]).unwrap_or_else(|e| die(&format!("{}: {e}", a[3])));
    let mut n = 0;
    for l in read_text(&a[2]).lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
        let s: Vec<String> = l.split_whitespace().take(2).map(String::from).collect();
        if let Some(x) = s.iter().find(|x| !all.iter().any(|y| y.0 == **x)) {
            eprintln!("{x}: not in the panel");
        }
        let out = format!("{}/{}.tsv", a[3], s.join("+"));
        std::fs::write(&out, haplotype_table(&all, &rel, &s)).unwrap_or_else(|e| die(&format!("{out}: {e}")));
        n += 1;
    }
    eprintln!("{n} tables");
}

/// the chromosomes of a phased panel around the window: per sample the APOE alleles of its two
/// chromosomes (index e1..e4), and per variant of around.rs the other base on both
fn linkage_panel(vcf: &str) -> (Vec<(String, [usize; 2])>, Vec<Vec<[bool; 2]>>) {
    let mut names: Vec<String> = vec![];
    let sites = [(44_908_684usize, "T", "C"), (44_908_822, "C", "T")];
    let mut site: [Vec<[bool; 2]>; 2] = Default::default();
    let mut var: Vec<Vec<[bool; 2]>> = vec![vec![]; apoewgs::around::variants().len()];
    for l in read_text(vcf).lines().filter(|l| !l.starts_with("##")) {
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') {
            names = f[9..].iter().map(|x| x.to_string()).collect();
            continue;
        }
        let pos: usize = f[1].parse().unwrap_or_else(|_| die(&format!("{vcf}: position {}", f[1])));
        let to = if let Some(k) = sites.iter().position(|s| (s.0, s.1, s.2) == (pos, f[3], f[4])) {
            &mut site[k]
        } else if let Some(k) = apoewgs::around::variants().iter().position(|v| v.pos == pos && f[3].as_bytes() == [v.refb] && f[4].as_bytes() == [v.alt]) {
            &mut var[k]
        } else {
            continue;
        };
        *to = f[9..]
            .iter()
            .map(|g| match g.split(':').next().unwrap().as_bytes() {
                [a @ (b'0' | b'1'), b'|', b @ (b'0' | b'1')] => [*a == b'1', *b == b'1'],
                _ => die(&format!("{vcf}: {pos}: genotype {g} is not phased")),
            })
            .collect();
    }
    if site.iter().chain(&var).any(|v| v.len() != names.len()) {
        die(&format!("{vcf}: no record for rs429358, rs7412 or a variant of data/surroundings.tsv"));
    }
    let e = |i: usize, h: usize| match (site[0][i][h], site[1][i][h]) { (true, true) => 0, (false, true) => 1, (false, false) => 2, (true, false) => 3 };
    (names.into_iter().enumerate().map(|(i, s)| (s, [e(i, 0), e(i, 1)])).collect(), var)
}

/// data/linkage.tsv without `out` and their relatives (as `haplotype_table`)
fn linkage_table(panel: &(Vec<(String, [usize; 2])>, Vec<Vec<[bool; 2]>>), rel: &std::collections::HashMap<String, Vec<String>>, out: &[String]) -> String {
    let skip = family(rel, out);
    let used: Vec<usize> = (0..panel.0.len()).filter(|i| !skip.contains(&panel.0[*i].0)).collect();
    let count = |has: &dyn Fn(usize, usize) -> bool| {
        let mut n = [0u32; 4];
        for &i in &used {
            for h in 0..2 {
                n[panel.0[i].1[h]] += has(i, h) as u32;
            }
        }
        format!("{}\t{}\t{}\t{}\n", n[0], n[1], n[2], n[3])
    };
    let mut t = format!("all\t{}", count(&|_, _| true));
    for (v, x) in apoewgs::around::variants().iter().zip(&panel.1) {
        t += &format!("{}\t{}", v.pos, count(&|i, h| x[i][h]));
    }
    t
}

/// `linkage PANEL.vcf.gz PEDIGREE.txt OUT.tsv [SAMPLE...]`: which APOE alleles travel with the variants
/// around the window (data/linkage.tsv), without the named samples and their relatives
fn linkage(vcf: &str, ped: &str, out: &str, without: &[String]) {
    std::fs::write(out, linkage_table(&linkage_panel(vcf), &relatives(ped), without)).unwrap_or_else(|e| die(&format!("{out}: {e}")));
}

/// `linkage-each PANEL.vcf.gz PEDIGREE.txt SAMPLES.txt OUT_DIR`: as `haplotypes-each`, one table per line
/// (OUT_DIR/S.linkage.tsv, OUT_DIR/S+OTHER.linkage.tsv) for APOE_LINKAGE_TABLE
fn linkage_each(a: &[String]) {
    let (panel, rel) = (linkage_panel(&a[0]), relatives(&a[1]));
    std::fs::create_dir_all(&a[3]).unwrap_or_else(|e| die(&format!("{}: {e}", a[3])));
    for l in read_text(&a[2]).lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()) {
        let s: Vec<String> = l.split_whitespace().take(2).map(String::from).collect();
        let out = format!("{}/{}.linkage.tsv", a[3], s.join("+"));
        std::fs::write(&out, linkage_table(&panel, &rel, &s)).unwrap_or_else(|e| die(&format!("{out}: {e}")));
    }
}

/// `truth-promoter PHASED.vcf.gz OUT.tsv`: per sample the genotype at the three promoter variants
/// of db::PROMOTER as the number of alternative alleles ("sample<TAB>0<TAB>1<TAB>2"), from the
/// same assembly VCF as `truth-vcf`; "NA" where an allele is missing or another allele is there.
fn truth_promoter(vcf: &str, out: &str) {
    let t = read_text(vcf);
    let mut names: Vec<String> = vec![];
    let mut g: Vec<[Option<u8>; 3]> = vec![];
    let mut seen = [false; 3];
    for l in t.lines() {
        if l.starts_with("##") {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        if l.starts_with('#') {
            names = f[9..].iter().map(|x| x.to_string()).collect();
            g = vec![[None; 3]; names.len()];
            continue;
        }
        let Some((k, r)) = apoewgs::db::PROMOTER.iter().enumerate().find(|(_, r)| f[1] == r.pos.to_string()) else { continue };
        if f[7].split(';').any(|x| x.starts_with("LV=")) && !f[7].split(';').any(|x| x == "LV=0") {
            continue;
        }
        if f[3] != (r.refb as char).to_string() {
            continue;
        }
        seen[k] = true;
        let alts: Vec<&str> = f[4].split(',').collect();
        for (i, x) in f[9..].iter().enumerate() {
            let al: Vec<&str> = x.split(':').next().unwrap().split(['|', '/']).collect();
            let mut n = Some(0u8);
            if al.len() != 2 {
                n = None;
            }
            for a in al {
                n = match (n, a) {
                    (Some(c), "0") => Some(c),
                    (Some(c), d) if d != "." && alts[d.parse::<usize>().unwrap() - 1] == (r.alt as char).to_string() => Some(c + 1),
                    _ => None,
                };
            }
            g[i][k] = n;
        }
    }
    if seen != [true; 3] {
        die("truth-promoter: a promoter position has no record");
    }
    let mut rows: Vec<String> = names.iter().enumerate().map(|(i, s)| format!("{s}\t{}\n", g[i].iter().map(|x| x.map(|n| n.to_string()).unwrap_or_else(|| "NA".into())).collect::<Vec<_>>().join("\t"))).collect();
    rows.sort();
    std::fs::write(out, rows.concat()).unwrap_or_else(|e| die(&format!("{out}: {e}")));
    eprintln!("{} samples", rows.len());
}

fn promoter_truth(p: &str) -> std::collections::HashMap<String, [Option<u8>; 3]> {
    read_text(p).lines().map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[0].to_string(), [f[1].parse().ok(), f[2].parse().ok(), f[3].parse().ok()]) }).collect()
}

/// number of alternative alleles in a genotype text of apoe-wgs ("A/T") for promoter variant k
fn promoter_n(k: usize, gt: &str) -> Option<u8> {
    let r = &apoewgs::db::PROMOTER[k];
    let (x, y) = gt.split_once('/')?;
    let c = |b: &str| if b == (r.alt as char).to_string() { Some(1u8) } else if b == (r.refb as char).to_string() { Some(0) } else { None };
    Some(c(x)? + c(y)?)
}

/// `promoter TRUTH.tsv SAMPLES.txt APOE BCF OUT.txt`: the promoter genotypes of apoe-wgs and of
/// bcftools (query lines of the three positions) against the truth of `truth-promoter`. Per
/// variant and in total: right, wrong and uncertain (bcftools: no call). Samples without a truth
/// at a variant are left out there. BCF "-": apoe-wgs only.
fn promoter(a: &[String]) {
    let tr = promoter_truth(&a[0]);
    let samples: Vec<String> = read_text(&a[1]).lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty() && !l.starts_with('#')).collect();
    let with_bcf = a[3] != "-";
    let (aj, bj) = (apoe_calls(&a[2]), if with_bcf { bcf_calls(&a[3]) } else { Default::default() });
    // [tool][variant][right, wrong, uncertain]
    let mut c = [[[0u64; 3]; 3]; 2];
    let mut wrong = vec![];
    for s in &samples {
        let Some(t) = tr.get(s) else { die(&format!("{s}: no truth")) };
        let Some(j) = aj.get(s) else { die(&format!("{s}: no apoe-wgs result")) };
        if !j["promoter"].is_array() {
            die(&format!("{s}: result without promoter (written with APOE_PROMOTER=0 or by an older version)"));
        }
        for (k, r) in apoewgs::db::PROMOTER.iter().enumerate() {
            let Some(tn) = t[k] else { continue };
            let x = &j["promoter"][k];
            match promoter_n(k, x["genotype"].as_str().unwrap_or("")) {
                None => c[0][k][2] += 1,
                Some(n) if n == tn => c[0][k][0] += 1,
                Some(n) => {
                    c[0][k][1] += 1;
                    wrong.push(format!("apoe-wgs\t{s}\t{}\ttruth {tn}\tcalled {n}\tquality {}\t{} ref\t{} alt", r.id, x["gq"], x["ref_count"], x["alt_count"]));
                }
            }
            let b = bj.get(s).and_then(|x| x.lines().find_map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[0] == r.pos.to_string() && !f[3].contains('.')).then(|| (f[3].split(['/', '|']).filter(|x| *x == "1").count() as u8, f[5].to_string())) }));
            match b {
                None => c[1][k][2] += 1,
                Some((n, _)) if n == tn => c[1][k][0] += 1,
                Some((n, ad)) => {
                    c[1][k][1] += 1;
                    wrong.push(format!("bcftools\t{s}\t{}\ttruth {tn}\tcalled {n}\tAD {ad}", r.id));
                }
            }
        }
    }
    let mut o = format!("# apoe-wgs-validate promoter {}\n", a[..4].iter().map(|x| std::path::Path::new(x).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default()).collect::<Vec<_>>().join(" "));
    for (t, tool) in ["apoe-wgs", "bcftools"].iter().enumerate().take(if with_bcf { 2 } else { 1 }) {
        let all: Vec<u64> = (0..3).map(|i| (0..3).map(|k| c[t][k][i]).sum()).collect();
        o += &format!("{tool} all\tn {}\tright {}\twrong {}\tuncertain {}\n", all.iter().sum::<u64>(), all[0], all[1], all[2]);
        for (k, r) in apoewgs::db::PROMOTER.iter().enumerate() {
            o += &format!("{tool} {}\tn {}\tright {}\twrong {}\tuncertain {}\n", r.id, c[t][k].iter().sum::<u64>(), c[t][k][0], c[t][k][1], c[t][k][2]);
        }
    }
    for w in &wrong {
        o += &format!("wrong\t{w}\n");
    }
    std::fs::write(&a[4], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[4])));
    print!("{o}");
}

/// `promoter-reps TRUTH.tsv REPLICATES.apoe.tsv.gz OUT.txt`: the promoter genotypes of apoe-wgs on
/// the thinned copies (columns named by the rs numbers), per depth and in total over the three
/// variants: right, wrong, uncertain.
fn promoter_reps(a: &[String]) {
    let tr = promoter_truth(&a[0]);
    let t = read_text(&a[1]);
    let mut lines = t.lines();
    let head: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let cols: Vec<usize> = apoewgs::db::PROMOTER.iter().map(|r| head.iter().position(|h| *h == r.id).unwrap_or_else(|| die(&format!("{}: no column {}", a[1], r.id)))).collect();
    let mut c: std::collections::BTreeMap<u32, [[u64; 3]; 3]> = Default::default();
    let mut wrong = vec![];
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() <= *cols.iter().max().unwrap() {
            continue;
        }
        let Some(tg) = tr.get(f[0]) else { die(&format!("{}: no truth", f[0])) };
        let e = c.entry(f[1].parse().unwrap()).or_default();
        for k in 0..3 {
            let Some(tn) = tg[k] else { continue };
            match promoter_n(k, f[cols[k]]) {
                None => e[k][2] += 1,
                Some(n) if n == tn => e[k][0] += 1,
                Some(n) => {
                    e[k][1] += 1;
                    wrong.push(format!("{}\tfraction {}\tseed {}\t{}\ttruth {tn}\tcalled {n}", f[0], f[1], f[2], apoewgs::db::PROMOTER[k].id));
                }
            }
        }
    }
    let mut o = format!("# apoe-wgs-validate promoter-reps {}\n", a[..2].iter().map(|x| std::path::Path::new(x).file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default()).collect::<Vec<_>>().join(" "));
    for (fr, v) in c.iter().rev() {
        let d = match fr { 45 => "15x", 30 => "10x", 15 => "5x", 10 => "3x", _ => "?" };
        let all: Vec<u64> = (0..3).map(|i| (0..3).map(|k| v[k][i]).sum()).collect();
        o += &format!("{d} all\tn {}\tright {}\twrong {}\tuncertain {}\n", all.iter().sum::<u64>(), all[0], all[1], all[2]);
        for (k, r) in apoewgs::db::PROMOTER.iter().enumerate() {
            o += &format!("{d} {}\tn {}\tright {}\twrong {}\tuncertain {}\n", r.id, v[k].iter().sum::<u64>(), v[k][0], v[k][1], v[k][2]);
        }
    }
    for w in &wrong {
        o += &format!("wrong\t{w}\n");
    }
    std::fs::write(&a[2], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[2])));
    print!("{o}");
}

/// `rare TRUTH.tsv SAMPLES.txt APOE OUT.txt`: the rare variants of apoe-wgs against the truth
/// ("sample<TAB>rs numbers or none"). Per variant and in total: carriers found, uncertain or
/// missed ("not_found"), and non-carriers not found, uncertain or wrongly found.
fn rare(a: &[String]) {
    let tr: std::collections::HashMap<String, Vec<String>> = read_text(&a[0]).lines().filter_map(|l| l.split_once('\t')).map(|(s, v)| (s.to_string(), v.trim().split(',').filter(|x| *x != "none").map(|x| x.to_string()).collect())).collect();
    let samples: Vec<String> = read_text(&a[1]).lines().map(|l| l.trim().to_string()).filter(|l| !l.is_empty() && !l.starts_with('#')).collect();
    let calls = apoe_calls(&a[2]);
    let ids: Vec<&str> = apoewgs::db::RARE.iter().map(|r| r.id).collect();
    // [carrier: found, uncertain, missed], [non-carrier: not found, uncertain, wrongly found]
    let mut n = vec![[[0u64; 3]; 2]; ids.len()];
    let mut wrong = vec![];
    for s in &samples {
        let Some(t) = tr.get(s) else { die(&format!("{s}: no truth")) };
        let Some(j) = calls.get(s) else { die(&format!("{s}: no apoe-wgs result")) };
        let Some(rv) = j["rare_variants"].as_array() else { die(&format!("{s}: result without rare_variants")) };
        for (k, id) in ids.iter().enumerate() {
            let Some(x) = rv.iter().find(|x| x["id"] == *id) else { die(&format!("{s}: no {id}")) };
            let st = x["status"].as_str().unwrap_or("");
            let carrier = t.iter().any(|c| c == id);
            let col = match (carrier, st) {
                (true, "found") | (false, "not_found") => 0,
                (true, "not_found") | (false, "found") => 2,
                _ => 1,
            };
            n[k][if carrier { 0 } else { 1 }][col] += 1;
            if col == 2 {
                wrong.push(format!("wrong\t{s}\t{id}\t{}\t{st}\t{} reads\t{} ref\t{} alt\n", if carrier { "carrier" } else { "non-carrier" }, x["depth"], x["ref_count"], x["alt_count"]));
            }
        }
    }
    let base = |p: &str| std::path::Path::new(p).file_name().map(|x| x.to_string_lossy().into_owned()).unwrap_or_default();
    let mut o = format!("# apoe-wgs-validate rare {} {} {}\n", base(&a[0]), base(&a[1]), base(&a[2]));
    let line = |name: &str, c: &[[u64; 3]; 2]| format!("{name}\tcarriers {}\tfound {}\tuncertain {}\tmissed {}\tnon_carriers {}\tnot_found {}\tnc_uncertain {}\twrongly_found {}\n", c[0].iter().sum::<u64>(), c[0][0], c[0][1], c[0][2], c[1].iter().sum::<u64>(), c[1][0], c[1][1], c[1][2]);
    let mut all = [[0u64; 3]; 2];
    for (k, id) in ids.iter().enumerate() {
        o += &line(id, &n[k]);
        for i in 0..2 {
            for c in 0..3 {
                all[i][c] += n[k][i][c];
            }
        }
    }
    o = o.replacen('\n', &format!("\n{}", line("all", &all)), 1);
    wrong.sort();
    o += &wrong.concat();
    std::fs::write(&a[3], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[3])));
    print!("{o}");
}

/// `truth-pileup DIR OUT.tsv`: truth from assembly contigs aligned to GRCh38 (HGSVC3), one file
/// DIR/S.H.txt per sample and haplotype with the pileup at both sites ("S H base:depth:bases"
/// twice, from validation/scripts/hgsvc3_pileup.sh); a sample needs exactly one contig base per
/// site and haplotype
/// can a child with the two alleles `c` get one from `f` and the other from `m`?
fn inherits(c: &[String], f: &[String], m: &[String]) -> bool {
    (f.contains(&c[0]) && m.contains(&c[1])) || (f.contains(&c[1]) && m.contains(&c[0]))
}

/// `trios TRIOS.tsv APOE BCF OUT.txt`: inheritance in parent-child trios (lines child, father,
/// mother, ...), a truth that needs no other caller. A trio is complete for a tool when all three
/// diplotypes are certain; it is consistent when the child can have one haplotype from each parent.
/// The same per site with the genotypes. Rare variants: a variant found in a child must not be
/// `not_found` in both parents, and a parent homozygous for one must not have a child `not_found`.
/// Double heterozygous children show the phase: the parents allow only e2/e4 or only e1/e3 in
/// nearly all families. bcftools: its diplotype with double heterozygotes read as e2/e4.
fn trios(a: &[String]) {
    let tr: Vec<Vec<String>> = read_text(&a[0]).lines().filter(|l| !l.starts_with('#') && !l.starts_with("child\t") && !l.trim().is_empty()).map(|l| l.split('\t').map(|x| x.trim().to_string()).collect()).collect();
    let (calls, bcalls) = (apoe_calls(&a[1]), bcf_calls(&a[2]));
    let split = |d: &str| -> Option<Vec<String>> { if d.contains('/') { Some(d.split('/').map(|x| x.to_string()).collect()) } else { None } };
    let apoe = |s: &str| -> &serde_json::Value { calls.get(s).unwrap_or_else(|| die(&format!("{s}: no apoe-wgs result"))) };
    let base = |p: &str| std::path::Path::new(p).file_name().map(|x| x.to_string_lossy().into_owned()).unwrap_or_default();
    let mut o = format!("# apoe-wgs-validate trios {} {} {}\n", base(&a[0]), base(&a[1]), base(&a[2]));
    let mut bad = vec![];
    // samples
    let mut members: Vec<&String> = tr.iter().flat_map(|t| t[..3].iter()).collect();
    members.sort();
    members.dedup();
    let certain = members.iter().filter(|s| split(apoe(s)["apoe"]["call"].as_str().unwrap_or("")).is_some()).count();
    o += &format!("samples\tn {}\tcertain {}\tuncertain {}\n", members.len(), certain, members.len() - certain);
    // diplotypes, both tools: [complete, consistent, inconsistent, informative, informative consistent, double het children, of them consistent]
    for tool in ["apoe-wgs", "bcftools"] {
        let d = |s: &str| -> Option<Vec<String>> {
            if tool == "apoe-wgs" { split(apoe(s)["apoe"]["call"].as_str().unwrap_or("")) } else { bcalls.get(s).and_then(|t| bcf(t)).and_then(|x| split(&x.0)) }
        };
        let het2 = |s: &str| -> bool {
            if tool == "apoe-wgs" { apoe(s)["sites"].as_array().is_some_and(|v| v.iter().all(|x| { let g = x["genotype"].as_str().unwrap_or(""); g.len() == 3 && g.as_bytes()[0] != g.as_bytes()[2] })) } else { bcalls.get(s).and_then(|t| bcf(t)).is_some_and(|x| x.1.iter().all(|g| g.len() == 3 && g.as_bytes()[0] != g.as_bytes()[2])) }
        };
        let mut n = [0u64; 7];
        for t in &tr {
            let (Some(c), Some(f), Some(m)) = (d(&t[0]), d(&t[1]), d(&t[2])) else { continue };
            n[0] += 1;
            let ok = inherits(&c, &f, &m);
            n[if ok { 1 } else { 2 }] += 1;
            // informative: not every allele in the family is e3
            let inf = c.iter().chain(&f).chain(&m).any(|x| x != "e3");
            if inf { n[3] += 1; if ok { n[4] += 1; } }
            if het2(&t[0]) { n[5] += 1; if ok { n[6] += 1; } }
            if !ok {
                bad.push(format!("inconsistent\t{tool}\tdiplotype\t{}\tchild {}\tfather {} {}\tmother {} {}\n", t[0], c.join("/"), t[1], f.join("/"), t[2], m.join("/")));
            }
        }
        o += &format!("{tool}\ttrios {}\tcomplete {}\tconsistent {}\tinconsistent {}\tinformative {}\tinformative_consistent {}\tdouble_het_children {}\tdouble_het_consistent {}\n", tr.len(), n[0], n[1], n[2], n[3], n[4], n[5], n[6]);
    }
    // genotypes per site (apoe-wgs)
    for (k, site) in apoewgs::db::SITES.iter().enumerate() {
        let g = |s: &str| -> Option<Vec<String>> { split(apoe(s)["sites"][k]["genotype"].as_str().unwrap_or("")) };
        let mut n = [0u64; 3];
        for t in &tr {
            let (Some(c), Some(f), Some(m)) = (g(&t[0]), g(&t[1]), g(&t[2])) else { continue };
            n[0] += 1;
            if inherits(&c, &f, &m) { n[1] += 1 } else {
                n[2] += 1;
                bad.push(format!("inconsistent\tapoe-wgs\t{}\t{}\tchild {}\tfather {}\tmother {}\n", site.id, t[0], c.join("/"), f.join("/"), m.join("/")));
            }
        }
        o += &format!("{}\ttrios {}\tcomplete {}\tconsistent {}\tinconsistent {}\n", site.id, tr.len(), n[0], n[1], n[2]);
    }
    // rare variants
    for (k, r) in apoewgs::db::RARE.iter().enumerate() {
        let st = |s: &str| -> (String, String) { let x = &apoe(s)["rare_variants"][k]; (x["status"].as_str().unwrap_or("").to_string(), x["best"].as_str().unwrap_or("").to_string()) };
        let alt = apoewgs::db::rare_alleles(k).1;
        let hom = |b: &str| b.split_once('/').is_some_and(|(x, y)| x == alt && y == alt);
        // [carriers among all members, children found, of them with a parent found, with a parent uncertain only, violations]
        let mut n = [0u64; 5];
        n[0] = members.iter().filter(|s| st(s).0 == "found").count() as u64;
        for t in &tr {
            let (c, f, m) = (st(&t[0]), st(&t[1]), st(&t[2]));
            let mut viol = false;
            if c.0 == "found" {
                n[1] += 1;
                if f.0 == "found" || m.0 == "found" { n[2] += 1 } else if f.0 == "not_found" && m.0 == "not_found" { viol = true } else { n[3] += 1 }
            }
            if c.0 == "not_found" && ((f.0 == "found" && hom(&f.1)) || (m.0 == "found" && hom(&m.1))) { viol = true; }
            if viol {
                n[4] += 1;
                bad.push(format!("inconsistent\tapoe-wgs\t{}\t{}\tchild {} {}\tfather {} {}\tmother {} {}\n", r.id, t[0], c.0, c.1, f.0, f.1, m.0, m.1));
            }
        }
        o += &format!("{}\tcarriers {}\tchildren_found {}\twith_carrier_parent {}\tparent_uncertain {}\tinconsistent {}\n", r.id, n[0], n[1], n[2], n[3], n[4]);
    }
    // promoter variants (results of a version that reports them): genotypes as at the two sites
    if members.iter().all(|s| apoe(s)["promoter"].is_array()) {
        for (k, r) in apoewgs::db::PROMOTER.iter().enumerate() {
            let g = |s: &str| -> Option<Vec<String>> { split(apoe(s)["promoter"][k]["genotype"].as_str().unwrap_or("")) };
            let mut n = [0u64; 4];
            for t in &tr {
                let (Some(c), Some(f), Some(m)) = (g(&t[0]), g(&t[1]), g(&t[2])) else { continue };
                n[0] += 1;
                // informative: not all six alleles are the same
                if c.iter().chain(&f).chain(&m).any(|x| *x != c[0]) { n[3] += 1; }
                if inherits(&c, &f, &m) { n[1] += 1 } else {
                    n[2] += 1;
                    bad.push(format!("inconsistent\tapoe-wgs\t{}\t{}\tchild {}\tfather {}\tmother {}\n", r.id, t[0], c.join("/"), f.join("/"), m.join("/")));
                }
            }
            let certain = members.iter().filter(|s| g(s).is_some()).count();
            o += &format!("{}\ttrios {}\tcomplete {}\tconsistent {}\tinconsistent {}\tinformative {}\tcertain_genomes {}\n", r.id, tr.len(), n[0], n[1], n[2], n[3], certain);
        }
    }
    bad.sort();
    o += &bad.concat();
    std::fs::write(&a[3], &o).unwrap_or_else(|e| die(&format!("{}: {e}", a[3])));
    print!("{o}");
}

fn truth_pileup(dir: &str, out: &str) {
    let mut m: std::collections::BTreeMap<String, [[Option<u8>; 2]; 2]> = Default::default();
    for e in std::fs::read_dir(dir).unwrap_or_else(|e| die(&format!("{dir}: {e}"))) {
        let p = e.unwrap().path();
        if p.extension().and_then(|x| x.to_str()) != Some("txt") {
            continue;
        }
        let t = std::fs::read_to_string(&p).unwrap();
        let f: Vec<&str> = t.trim_end().split('\t').collect();
        if f.len() != 4 {
            continue;
        }
        let h: usize = f[1].parse::<usize>().unwrap() - 1;
        let e = m.entry(f[0].to_string()).or_default();
        for k in 0..2 {
            let c: Vec<&str> = f[2 + k].split(':').collect();
            if c.len() != 3 || c[1] != "1" {
                continue;
            }
            let x = c[2].as_bytes()[0].to_ascii_uppercase();
            e[k][h] = Some(if x == b'.' || x == b',' { c[0].as_bytes()[0] } else { x });
        }
    }
    let mut o = String::new();
    for (s, v) in &m {
        if v.iter().flatten().all(|x| x.is_some_and(|c| b"ACGT".contains(&c))) {
            o += &truth_line(s, [[v[0][0].unwrap(), v[0][1].unwrap()], [v[1][0].unwrap(), v[1][1].unwrap()]]);
        }
    }
    std::fs::write(out, &o).unwrap_or_else(|e| die(&format!("{out}: {e}")));
    eprintln!("{} of {} samples complete", o.lines().count(), m.len());
}
