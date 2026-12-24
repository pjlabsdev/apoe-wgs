//! paper: the software report as PDF, typeset with Typst inside the program, from the files under
//! validation/results, so that the text cannot drift from the data.
//!
//!     cargo build --release --features paper
//!     apoe-wgs-validate paper [--version V] [--date D] [--doi DOI] [--typ OUT.typ] [--html OUT.html] [--final] > docs/paper/apoe-wgs-report.pdf
//!
//! The text lives in report/main.typ; «key» marks a value computed here. The figures are SVG drawn
//! here; figure 1 is drawn from the same schema data as docs/ablauf.html (English labels).
//! The run time is taken from validation/results/timing.tsv; without it the text says so, and
//! `--final` refuses to build.
use serde_json::Value;
use std::collections::HashMap;

const INK: &str = "#141413";
const SUB: &str = "#56544C";
const LINE: &str = "#D8D5CC";
const GOLD: &str = "#a88600";
const GREY: &str = "#9A978E";
const FONT: &str = "'IBM Plex Mono', monospace";

const MAIN: &str = include_str!("report/main.typ");
const ABLAUF: &str = include_str!("../../../docs/ablauf.html");

const TITLE: &str = "apoe-wgs: APOE genotype and diplotype from whole-genome sequencing, certain or marked as uncertain";

const REFS: [(&str, &str); 20] = [
    ("farrer", "Farrer LA, Cupples LA, Haines JL, et al. Effects of age, sex, and ethnicity on the association between apolipoprotein E genotype and Alzheimer disease. A meta-analysis. JAMA. 1997;278(16):1349–1356."),
    ("mahley", "Mahley RW. Apolipoprotein E: from cardiovascular disease to neurodegenerative disorders. J Mol Med. 2016;94(7):739–746."),
    ("belloy", "Belloy ME, Andrews SJ, Le Guen Y, et al. APOE genotype and Alzheimer disease risk across age, sex, and population ancestry. JAMA Neurol. 2023;80(12):1284–1294."),
    ("bcftools", "Danecek P, Bonfield JK, Liddle J, et al. Twelve years of SAMtools and BCFtools. GigaScience. 2021;10(2):giab008."),
    ("hprc", "Liao WW, Asri M, Ebler J, et al. A draft human pangenome reference. Nature. 2023;617:312–324."),
    ("hgsvc", "Logsdon GA, Ebert P, Audano PA, et al. Complex genetic variation in nearly complete human genomes. Nature. 2025;644:430–441."),
    ("kgp", "Byrska-Bishop M, Evani US, Zhao X, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. Cell. 2022;185(18):3426–3440."),
    ("hgdp", "Bergström A, McCarthy SA, Hui R, et al. Insights into human genetic variation and population history from 929 diverse genomes. Science. 2020;367(6484):eaay5012."),
    ("koenig", "Koenig Z, Yohannes MT, Nkambule LL, et al. A harmonized public resource of deeply sequenced diverse human genomes. Genome Res. 2024;34(5):796–809."),
    ("leguen", "Le Guen Y, Belloy ME, Grenier-Boley B, et al. Association of rare APOE missense variants V236E and R251G with risk of Alzheimer disease. JAMA Neurol. 2022;79(7):652–663."),
    ("arboleda", "Arboleda-Velasquez JF, Lopera F, O'Hare M, et al. Resistance to autosomal dominant Alzheimer's disease in an APOE3 Christchurch homozygote: a case report. Nat Med. 2019;25(11):1680–1683."),
    ("gatk", "Poplin R, Ruano-Rubio V, DePristo MA, et al. Scaling accurate genetic variant discovery to tens of thousands of samples. bioRxiv. 2018. doi:10.1101/201178."),
    ("freebayes", "Garrison E, Marth G. Haplotype-based variant detection from short-read sequencing. arXiv. 2012;1207.3907."),
    ("maeda", "Maeda H, Nakamura H, Kobori S, et al. Identification of human apolipoprotein E variant gene: apolipoprotein E7 (Glu244,245 to Lys244,245). J Biochem. 1989;105(1):51–54."),
    ("marduel", "Marduel M, Ouguerram K, Serre V, et al. Description of a large family with autosomal dominant hypercholesterolemia associated with the APOE p.Leu167del mutation. Hum Mutat. 2013;34(1):83–87."),
    ("bullido", "Bullido MJ, Artiga MJ, Recuero M, et al. A polymorphism in the regulatory region of APOE associated with risk for Alzheimer's dementia. Nat Genet. 1998;18(1):69–71."),
    ("lambert", "Lambert JC, Pasquier F, Cottel D, et al. A new polymorphism in the APOE promoter associated with risk of developing Alzheimer's disease. Hum Mol Genet. 1998;7(3):533–540."),
    ("leqembi", "Eisai Inc. LEQEMBI (lecanemab-irmb) injection, prescribing information, section 5.1. U.S. Food and Drug Administration; 2025."),
    ("gotoh", "Gotoh O. An improved algorithm for matching biological sequences. J Mol Biol. 1982;162(3):705–708."),
    ("lpawgs", "Jungwirth P. lpa-wgs: KIV-2 copy number and Lp(a) variants of LPA from whole-genome sequencing. PJ Labs software report. 2026. doi:10.5281/zenodo.24794404."),
];

fn read(p: &str) -> String {
    std::fs::read_to_string(p).unwrap_or_else(|e| panic!("{p}: {e}"))
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

fn text(x: f64, y: f64, s: &str, size: f64, anchor: &str, fill: &str, weight: u32) -> String {
    format!(r#"<text x="{x:.1}" y="{y:.1}" text-anchor="{anchor}" fill="{fill}" style="font-family:{FONT};font-size:{size}px;font-weight:{weight};">{}</text>"#, esc(&s.replace('ε', "e")))
}

fn rect(x: f64, y: f64, w: f64, h: f64, fill: &str) -> String {
    format!(r#"<rect x="{x:.1}" y="{y:.1}" width="{:.1}" height="{h:.1}" fill="{fill}"/>"#, w.max(0.0))
}

fn line(x1: f64, y1: f64, x2: f64, y2: f64, stroke: &str, w: f64) -> String {
    format!(r#"<line x1="{x1:.1}" y1="{y1:.1}" x2="{x2:.1}" y2="{y2:.1}" stroke="{stroke}" stroke-width="{w}"/>"#)
}

fn svg(w: f64, h: f64, body: &[String]) -> String {
    format!(r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="100%" role="img">{}</svg>"#, body.concat())
}

/// one result file of `apoe-wgs-validate eval`: "tool<TAB>key value<TAB>..." lines
struct Res(HashMap<String, HashMap<String, u64>>);

impl Res {
    fn load(path: &str) -> Res {
        let mut m = HashMap::new();
        for l in read(path).lines() {
            let c: Vec<&str> = l.split('\t').collect();
            let key = match c[0] {
                "apoe-wgs" | "bcftools" => c[0].to_string(),
                "site" => format!("{} {}", c[1], c[2]),
                _ => continue,
            };
            let from = if c[0] == "site" { 3 } else { 1 };
            let kv = c[from..].iter().filter_map(|x| x.rsplit_once(' ')).map(|(k, v)| (k.to_string(), v.parse().unwrap())).collect();
            m.insert(key, kv);
        }
        Res(m)
    }
    fn g(&self, tool: &str, k: &str) -> u64 {
        *self.0.get(tool).and_then(|m| m.get(k)).unwrap_or_else(|| panic!("no {tool} {k}"))
    }
}

/// figure 1: the function figure, from the schema data of docs/ablauf.html, English labels
fn fig_schema() -> String {
    let a = ABLAUF.find("id=\"schema-data\">").unwrap() + "id=\"schema-data\">".len();
    let b = a + ABLAUF[a..].find("</script>").unwrap();
    let d: Value = serde_json::from_str(&ABLAUF[a..b]).unwrap();
    let mut o = vec![format!(r#"<defs><marker id="ar" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0 0L10 5L0 10z" fill="{INK}"/></marker></defs>"#)];
    for l in d["lanes"].as_array().unwrap() {
        let y = l["y"].as_f64().unwrap();
        o.push(text(20.0, y, l["label_en"].as_str().unwrap(), 15.0, "start", GOLD, 500));
        o.push(line(20.0, y + 8.0, 1240.0, y + 8.0, LINE, 1.0));
    }
    let mut boxes: HashMap<String, (f64, f64, f64, f64)> = HashMap::new();
    for bx in d["boxes"].as_array().unwrap() {
        let f = |k: &str| bx[k].as_f64().unwrap();
        let (x, y, w, h) = (f("x"), f("y"), f("w"), f("h"));
        boxes.insert(bx["id"].as_str().unwrap().into(), (x, y, w, h));
        let kind = bx["kind"].as_str().unwrap();
        let gold = kind == "data" || kind == "core";
        let dash = if kind == "out" { r#" stroke-dasharray="4 3""# } else { "" };
        o.push(format!(r#"<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="none" stroke="{}" stroke-width="{}"{dash}/>"#, if gold { GOLD } else { INK }, if gold { 2.0 } else { 1.2 }));
        o.push(text(x + 8.0, y + 22.0, bx["title_en"].as_str().unwrap(), 15.0, "start", INK, 500));
        for (i, l) in bx["lines_en"].as_array().unwrap().iter().enumerate() {
            o.push(text(x + 8.0, y + 40.0 + i as f64 * 19.0, l.as_str().unwrap(), 15.0, "start", SUB, 400));
        }
    }
    // the same routing as the drawing script and tests/ablauf.rs
    for ar in d["arrows"].as_array().unwrap() {
        let (ax, ay, aw, ah) = boxes[ar["from"].as_str().unwrap()];
        let (cx, cy, cw, ch) = boxes[ar["to"].as_str().unwrap()];
        let (x1, y1, x2, y2) = if ar["route"] == "h" {
            let y = (ay.max(cy) + (ay + ah).min(cy + ch)) / 2.0;
            if cx >= ax + aw { (ax + aw, y, cx, y) } else { (ax, y, cx + cw, y) }
        } else {
            let x = (ax.max(cx) + (ax + aw).min(cx + cw)) / 2.0;
            if cy >= ay + ah { (x, ay + ah, x, cy) } else { (x, ay, x, cy + ch) }
        };
        o.push(format!(r#"<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{INK}" stroke-width="1.2" marker-end="url(#ar)"/>"#));
    }
    let h = boxes.values().map(|b| b.1 + b.3).fold(0.0, f64::max) + 16.0;
    svg(1260.0, h, &o)
}

/// validation/results/replicates.txt (`apoe-wgs-validate reps`):
/// (depth, tool, threshold) -> [right, wrong, uncertain]
struct Reps(HashMap<(String, String, u32), [u64; 3]>);

impl Reps {
    fn load(path: &str) -> Reps {
        let mut m = HashMap::new();
        for l in read(path).lines() {
            let c: Vec<&str> = l.split('\t').collect();
            if c.len() < 7 || c[0] == "wrong" || !(c[1] == "apoe-wgs" || c[1] == "bcftools") {
                continue;
            }
            let v = |x: &str| -> u64 { x.rsplit_once(' ').unwrap().1.parse().unwrap() };
            m.insert((c[0].to_string(), c[1].to_string(), v(c[2]) as u32), [v(c[4]), v(c[5]), v(c[6])]);
        }
        Reps(m)
    }
    fn g(&self, depth: &str, tool: &str, thr: u32) -> [u64; 3] {
        *self.0.get(&(depth.to_string(), tool.to_string(), thr)).unwrap_or_else(|| panic!("no replicates for {depth} {tool} {thr}"))
    }
}

/// sum over the mixtures of an unseen set: 5, 10 and 20 % at four depths
fn mixes(res: &str, dir: &str, tool: &str, what: &str) -> u64 {
    ["05", "10", "20"].iter().flat_map(|p| ["", "_15x", "_10x", "_5x"].map(|d| Res::load(&format!("{res}/{dir}/mix_{p}{d}.txt")).g(tool, what))).sum()
}

/// 1234 -> "1 234" (thin space is not in the font: a no-break space, so a number stays on one line)
fn thousands(n: u64) -> String {
    let s = n.to_string();
    let mut o = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            o.push('\u{a0}');
        }
        o.push(c);
    }
    o
}

/// figure 2: diplotype calls on the thinned replicates by depth: right, uncertain and wrong as
/// stacked bars over the n replicates, one bar per tool or filter (name, colour, counts)
fn fig_calls(rows: &[(String, Vec<(String, &'static str, [u64; 3])>)], n: u64) -> String {
    let (top, x0, pw) = (30.0, 70.0, 420.0);
    let bars = rows[0].1.len() as f64;
    let rh = 20.0 * bars + 12.0;
    let yb = top + rh * rows.len() as f64;
    let h = yb + 66.0;
    let x = |v: f64| x0 + v / n as f64 * pw;
    let mut o = vec![];
    // x axis: line, ticks at round values, title with unit
    o.push(line(x0, yb, x0 + pw, yb, INK, 0.8));
    let mut t = 0u64;
    while t <= n {
        o.push(line(x(t as f64), yb, x(t as f64), yb + 4.0, INK, 0.8));
        o.push(text(x(t as f64), yb + 16.0, &thousands(t), 11.0, "middle", SUB, 400));
        t += 1000;
    }
    o.push(text(x0 + pw / 2.0, yb + 32.0, &format!("thinned copies (n = {} at every depth)", thousands(n)), 11.0, "middle", SUB, 400));
    for (i, (lab, tools)) in rows.iter().enumerate() {
        let y = top + rh * i as f64;
        o.push(text(x0 - 10.0, y + 10.0 * bars + 4.0, lab, 12.0, "end", INK, 500));
        for (k, (name, c, [r, wr, u])) in tools.iter().enumerate() {
            let yy = y + 2.0 + k as f64 * 20.0;
            o.push(rect(x0, yy, x(*r as f64) - x0, 14.0, c));
            // uncertain: white with outline, wrong: black (at least 1.5 units wide to stay visible)
            if *u > 0 {
                o.push(format!(r##"<rect x="{:.1}" y="{yy:.1}" width="{:.1}" height="14" fill="#FFFFFF" stroke="{c}" stroke-width="1"/>"##, x(*r as f64), x((r + u) as f64) - x(*r as f64)));
            }
            if *wr > 0 {
                o.push(rect(x((r + u) as f64), yy, (x((r + u + wr) as f64) - x((r + u) as f64)).max(1.5), 14.0, INK));
            }
            o.push(text(x0 + pw + 8.0, yy + 11.5, &format!("{name}: {} right, {} uncertain, {} wrong", thousands(*r), thousands(*u), thousands(*wr)), 11.0, "start", SUB, 400));
        }
    }
    let ly = h - 8.0;
    o.push(rect(x0, ly - 9.0, 10.0, 9.0, GOLD));
    o.push(text(x0 + 14.0, ly, "apoe-wgs right", 11.0, "start", INK, 400));
    o.push(rect(x0 + 150.0, ly - 9.0, 10.0, 9.0, GREY));
    o.push(text(x0 + 164.0, ly, "bcftools right", 11.0, "start", INK, 400));
    o.push(format!(r##"<rect x="{:.1}" y="{:.1}" width="10" height="9" fill="#FFFFFF" stroke="{SUB}" stroke-width="1"/>"##, x0 + 300.0, ly - 9.0));
    o.push(text(x0 + 314.0, ly, "uncertain", 11.0, "start", INK, 400));
    o.push(rect(x0 + 410.0, ly - 9.0, 10.0, 9.0, INK));
    o.push(text(x0 + 424.0, ly, "wrong", 11.0, "start", INK, 400));
    svg(x0 + pw + 400.0, h, &o)
}

/// one line of validation/results/calibration.txt: (range, n, wrong, observed, low, high, stated, expected wrong)
type Cal = (String, u64, u64, f64, f64, f64, f64, f64);

fn calibration(path: &str) -> Vec<Cal> {
    read(path)
        .lines()
        .filter_map(|l| l.strip_prefix("quality "))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let g = |i: usize, k: &str| f[i].strip_prefix(k).unwrap_or_else(|| panic!("calibration: no {k}")).trim().to_string();
            let x = |i: usize, k: &str| g(i, k).parse::<f64>().unwrap();
            (f[0].to_string(), g(1, "n").parse().unwrap(), g(2, "wrong").parse().unwrap(), x(3, "observed"), x(4, "low"), x(5, "high"), x(6, "stated"), x(7, "expected_wrong"))
        })
        .collect()
}

/// figure 4: stated quality against the observed share of wrong diplotypes, per quality range
/// (logarithmic axis; a range without a wrong diplotype shows only the upper end of its interval)
fn fig_calib(rows: &[Cal]) -> String {
    let (top, x0, pw, ph) = (20.0, 96.0, 470.0, 230.0);
    let yb = top + ph;
    let (lo, hi) = (-6.0f64, 0.0f64);
    let y = |p: f64| yb - (p.max(1e-6).log10() - lo) / (hi - lo) * ph;
    let cw = pw / rows.len() as f64;
    let mut o = vec![];
    o.push(line(x0, top, x0, yb, INK, 0.8));
    o.push(line(x0, yb, x0 + pw, yb, INK, 0.8));
    for (e, lab) in [(-6.0, "0.0001"), (-5.0, "0.001"), (-4.0, "0.01"), (-3.0, "0.1"), (-2.0, "1"), (-1.0, "10"), (0.0, "100")] {
        let yy = y(10f64.powf(e));
        o.push(line(x0, yy, x0 + pw, yy, LINE, 0.5));
        o.push(line(x0 - 4.0, yy, x0, yy, INK, 0.8));
        o.push(text(x0 - 8.0, yy + 4.0, lab, 11.0, "end", SUB, 400));
    }
    o.push(format!(r#"<text transform="translate({:.1},{:.1}) rotate(-90)" text-anchor="middle" fill="{SUB}" style="font-family:{FONT};font-size:11px;font-weight:400;">wrong diplotypes (%, logarithmic)</text>"#, x0 - 66.0, top + ph / 2.0));
    for (i, (lab, n, w, obs, l, h, st, _)) in rows.iter().enumerate() {
        let cx = x0 + cw * (i as f64 + 0.5);
        o.push(line(cx, yb, cx, yb + 4.0, INK, 0.8));
        o.push(text(cx, yb + 16.0, lab, 11.0, "middle", INK, 500));
        o.push(text(cx, yb + 30.0, &format!("n = {}", thousands(*n)), 10.5, "middle", SUB, 400));
        o.push(text(cx, yb + 44.0, &format!("{} wrong", thousands(*w)), 10.5, "middle", SUB, 400));
        // stated: black bar across the column
        o.push(line(cx - 22.0, y(*st), cx + 22.0, y(*st), INK, 2.0));
        // observed: interval and point; without a wrong diplotype the interval starts at the axis
        let bottom = if *w == 0 { yb } else { y(*l) };
        o.push(line(cx, y(*h), cx, bottom, GOLD, 1.4));
        o.push(line(cx - 5.0, y(*h), cx + 5.0, y(*h), GOLD, 1.4));
        if *w > 0 {
            o.push(line(cx - 5.0, y(*l), cx + 5.0, y(*l), GOLD, 1.4));
            o.push(format!(r#"<circle cx="{cx:.1}" cy="{:.1}" r="4" fill="{GOLD}"/>"#, y(*obs)));
        }
    }
    o.push(text(x0 + pw / 2.0, yb + 62.0, "quality of the most likely diplotype (Phred)", 11.0, "middle", SUB, 400));
    // every label at least 10.5 units: 6.5 pt at the printed width (78 % of the text width)
    let ly = yb + 84.0;
    o.push(format!(r#"<circle cx="{:.1}" cy="{:.1}" r="4" fill="{GOLD}"/>"#, x0 + 4.0, ly - 4.0));
    o.push(text(x0 + 14.0, ly, "observed, with 95 % interval (line only: no wrong diplotype)", 11.0, "start", INK, 400));
    o.push(line(x0 - 8.0, ly + 14.0, x0 + 10.0, ly + 14.0, INK, 2.0));
    o.push(text(x0 + 14.0, ly + 18.0, "stated by the quality", 11.0, "start", INK, 400));
    svg(x0 + pw + 34.0, ly + 28.0, &o)
}

/// quartiles by linear interpolation, whiskers (Tukey): [low whisker, q1, median, q3, high whisker]
fn tukey(v: &[f64]) -> [f64; 5] {
    let q = |p: f64| {
        let r = p * (v.len() - 1) as f64;
        let (i, f) = (r.floor() as usize, r - r.floor());
        if i + 1 < v.len() { v[i] + f * (v[i + 1] - v[i]) } else { v[i] }
    };
    let (q1, md, q3) = (q(0.25), q(0.5), q(0.75));
    let iqr = q3 - q1;
    let lo = v.iter().cloned().find(|x| *x >= q1 - 1.5 * iqr).unwrap();
    let hi = v.iter().rev().cloned().find(|x| *x <= q3 + 1.5 * iqr).unwrap();
    [lo, q1, md, q3, hi]
}

/// figure 3: reads at each site per genome by sequencing depth (box plots after Tukey)
fn fig_depth(rows: &[(String, [Vec<f64>; 2])]) -> String {
    let (w, top, rh, x0, pw) = (760.0, 24.0, 44.0, 70.0, 600.0);
    let yb = top + rh * rows.len() as f64;
    let h = yb + 60.0;
    let hi = rows.iter().flat_map(|r| r.1.iter().flatten()).cloned().fold(0.0, f64::max);
    let max = ((hi / 20.0).ceil() * 20.0).max(20.0);
    let x = |v: f64| x0 + v / max * pw;
    let mut o = vec![];
    o.push(line(x0, yb, x0 + pw, yb, INK, 0.8));
    let mut t = 0.0;
    while t <= max + 1e-9 {
        o.push(line(x(t), top - 4.0, x(t), yb, LINE, 0.5));
        o.push(line(x(t), yb, x(t), yb + 4.0, INK, 0.8));
        o.push(text(x(t), yb + 16.0, &format!("{t:.0}"), 11.0, "middle", SUB, 400));
        t += 20.0;
    }
    o.push(text(x0 + pw / 2.0, yb + 32.0, "reads at the site (fragments with a base of quality 13 or more)", 11.0, "middle", SUB, 400));
    for (i, (lab, sites)) in rows.iter().enumerate() {
        let y = top + rh * i as f64;
        o.push(text(x0 - 10.0, y + 16.0, lab, 11.0, "end", INK, 500));
        o.push(text(x0 - 10.0, y + 30.0, &format!("n = {}", sites[0].len()), 10.0, "end", SUB, 400));
        for (k, s) in sites.iter().enumerate() {
            let mut v = s.clone();
            v.sort_by(|a, b| a.total_cmp(b));
            let [lo, q1, md, q3, hi] = tukey(&v);
            let cy = y + 10.0 + k as f64 * 18.0;
            // rs429358 filled, rs7412 open: both are apoe-wgs, so both gold (grey stands for the comparison tool)
            let (c, fo) = if k == 0 { (GOLD, 0.35) } else { (GOLD, 0.0) };
            o.push(line(x(lo), cy, x(q1), cy, c, 1.2));
            o.push(line(x(q3), cy, x(hi), cy, c, 1.2));
            o.push(line(x(lo), cy - 4.0, x(lo), cy + 4.0, c, 1.2));
            o.push(line(x(hi), cy - 4.0, x(hi), cy + 4.0, c, 1.2));
            o.push(format!(r#"<rect x="{:.1}" y="{:.1}" width="{:.1}" height="12" fill="{c}" fill-opacity="{fo}" stroke="{c}" stroke-width="1.2"/>"#, x(q1), cy - 6.0, (x(q3) - x(q1)).max(1.0)));
            o.push(line(x(md), cy - 6.0, x(md), cy + 6.0, INK, 1.8));
            for p in v.iter().filter(|p| **p < lo || **p > hi) {
                o.push(format!(r#"<circle cx="{:.1}" cy="{cy:.1}" r="1.8" fill="{c}" fill-opacity="0.8"/>"#, x(*p)));
            }
        }
    }
    let ly = h - 6.0;
    o.push(format!(r#"<rect x="{:.1}" y="{:.1}" width="10" height="9" fill="{GOLD}" fill-opacity="0.35" stroke="{GOLD}" stroke-width="1.2"/>"#, x0, ly - 9.0));
    o.push(text(x0 + 14.0, ly, "rs429358", 10.5, "start", INK, 400));
    o.push(format!(r##"<rect x="{:.1}" y="{:.1}" width="10" height="9" fill="#FFFFFF" stroke="{GOLD}" stroke-width="1.2"/>"##, x0 + 110.0, ly - 9.0));
    o.push(text(x0 + 124.0, ly, "rs7412", 10.5, "start", INK, 400));
    o.push(text(x0 + 210.0, ly, "box 25-75 %, line median, whiskers within 1.5 x box, dots beyond", 10.5, "start", SUB, 400));
    svg(w + 20.0, h, &o)
}

fn cell(s: &str) -> String {
    format!("[{}]", s.replace('[', "\\[").replace(']', "\\]"))
}

/// table 1: diplotypes per set, both tools
fn table(sets: &[(&str, &str, &Res)]) -> String {
    let mut c: Vec<String> = ["Set", "Genomes", "apoe-wgs right", "wrong", "uncertain", "bcftools right", "wrong"].iter().map(|s| format!("[*{s}*]")).collect();
    for (name, _, r) in sets {
        c.push(cell(name));
        for (t, k) in [("apoe-wgs", "n"), ("apoe-wgs", "right"), ("apoe-wgs", "wrong"), ("apoe-wgs", "uncertain"), ("bcftools", "right"), ("bcftools", "wrong")] {
            c.push(cell(&r.g(t, k).to_string()));
        }
    }
    format!("table(columns: 7, align: (left, right, right, right, right, right, right), {})", c.join(", "))
}

const DEPTHS: [&str; 4] = ["15x", "10x", "5x", "3x"];

/// table 2: thinned replicates, per depth: apoe-wgs at the needed quality, bcftools as called and
/// with at least 8 and 10 reads at both sites
fn rep_table(reps: &Reps, minq: u32) -> String {
    let mut c: Vec<String> = ["Depth", "Tool, filter", "Certain", "Wrong", "Uncertain"].iter().map(|s| format!("[*{s}*]")).collect();
    for d in DEPTHS {
        for (i, (name, tool, thr)) in [{ let _ = minq; ("apoe-wgs".to_string(), "apoe-wgs", minq) }, ("bcftools".to_string(), "bcftools", 1), ("bcftools, 8 reads".to_string(), "bcftools", 8), ("bcftools, 10 reads".to_string(), "bcftools", 10)].iter().enumerate() {
            let [r, w, u] = reps.g(d, tool, *thr);
            let dl = d.replace('x', "×");
            c.push(cell(if i == 0 { &dl } else { "" }));
            c.push(cell(name));
            c.push(cell(&thousands(r + w)));
            c.push(cell(&thousands(w)));
            c.push(cell(&thousands(u)));
        }
    }
    format!("table(columns: 5, align: (left, left, right, right, right), {})", c.join(", "))
}

/// the number of e4 alleles on the thinned copies (validation/results/e4/replicates.txt):
/// (depth, row name) -> [right, wrong, uncertain]
fn e4_reps(path: &str) -> HashMap<(String, String), [u64; 3]> {
    let mut m = HashMap::new();
    for l in read(path).lines().filter(|l| !l.starts_with('#') && !l.starts_with("wrong")) {
        let c: Vec<&str> = l.split('\t').collect();
        let v: Vec<u64> = c[3..6].iter().map(|x| x.rsplit(' ').next().unwrap().parse().unwrap()).collect();
        m.insert((c[0].to_string(), c[1].to_string()), [v[0], v[1], v[2]]);
    }
    m
}

fn e4_table(e: &HashMap<(String, String), [u64; 3]>) -> String {
    let mut c: Vec<String> = ["Depth", "Diplotype", "e4 count", "Wrong", "bcftools"].iter().map(|s| format!("[*{s}*]")).collect();
    for d in DEPTHS {
        let g = |n: &str| e[&(d.to_string(), n.to_string())];
        let (dp, ec, bc) = (g("apoe-wgs diplotype"), g("apoe-wgs e4_count"), g("bcftools e4_count"));
        c.push(cell(&d.replace('x', "×")));
        c.push(cell(&thousands(dp[0] + dp[1])));
        c.push(cell(&thousands(ec[0] + ec[1])));
        c.push(cell(&thousands(ec[1])));
        c.push(cell(&thousands(bc[1])));
    }
    format!("table(columns: 5, align: (left, right, right, right, right), {})", c.join(", "))
}

/// other callers on the thinned copies (validation/results/replicates_callers.txt):
/// (depth, tool, rule) -> [right, wrong, no call]
fn other_callers(path: &str) -> HashMap<(String, String, String), [u64; 3]> {
    let mut m = HashMap::new();
    for l in read(path).lines().filter(|l| !l.starts_with('#') && !l.starts_with("wrong")) {
        let c: Vec<&str> = l.split('\t').collect();
        let v: Vec<u64> = c[4..7].iter().map(|x| x.rsplit(' ').next().unwrap().parse().unwrap()).collect();
        m.insert((c[0].to_string(), c[1].to_string(), c[2].to_string()), [v[0], v[1], v[2]]);
    }
    m
}

/// table 4: apoe-wgs, FreeBayes and GATK HaplotypeCaller on the thinned copies
fn callers_table(reps: &Reps, oc: &HashMap<(String, String, String), [u64; 3]>, minq: u32) -> String {
    let mut c: Vec<String> = ["Depth", "Caller, filter", "Copies", "Right", "Wrong", "No call"].iter().map(|s| format!("[*{s}*]")).collect();
    for d in DEPTHS {
        let mut rows: Vec<(String, [u64; 3])> = vec![("apoe-wgs".to_string(), reps.g(d, "apoe-wgs", minq))];
        for (name, tool) in [("FreeBayes", "freebayes"), ("GATK", "gatk")] {
            for (label, rule) in [("", "as_called"), (", GQ 20", "quality_20"), (", GQ 30", "quality_30")] {
                rows.push((format!("{name}{label}"), *oc.get(&(d.to_string(), tool.to_string(), rule.to_string())).unwrap_or_else(|| panic!("replicates_callers: {d} {tool} {rule}"))));
            }
        }
        for (i, (name, [r, w, u])) in rows.iter().enumerate() {
            let dl = d.replace('x', "×");
            c.push(cell(if i == 0 { &dl } else { "" }));
            c.push(cell(name));
            c.push(cell(&thousands(r + w + u)));
            c.push(cell(&thousands(*r)));
            c.push(cell(&thousands(*w)));
            c.push(cell(&thousands(*u)));
        }
    }
    format!("table(columns: 6, align: (left, left, right, right, right, right), {})", c.join(", "))
}

/// table 3: simulated double heterozygotes by depth and phase
fn sim_table(sim: &[(String, Res, Res)]) -> String {
    let mut c: Vec<String> = ["Depth", "Phase", "Genomes", "Right", "Wrong", "Uncertain", "bcftools right"].iter().map(|s| format!("[*{s}*]")).collect();
    for (d, a, b) in sim {
        for (i, (ph, r)) in [("e2/e4", a), ("e1/e3", b)].iter().enumerate() {
            c.push(cell(if i == 0 { d } else { "" }));
            c.push(cell(ph));
            for (t, k) in [("apoe-wgs", "n"), ("apoe-wgs", "right"), ("apoe-wgs", "wrong"), ("apoe-wgs", "uncertain"), ("bcftools", "right")] {
                c.push(cell(&r.g(t, k).to_string()));
            }
        }
    }
    format!("table(columns: 7, align: (left, left, right, right, right, right, right), {})", c.join(", "))
}

/// [@a, @b] -> [1, 2] in order of first citation; the numbered list replaces «refs»
fn cite(page: &str) -> String {
    let mut order: Vec<String> = vec![];
    let mut out = String::new();
    let mut rest = page;
    while let Some(i) = rest.find("[@") {
        let j = rest[i..].find(']').expect("unclosed citation") + i;
        out.push_str(&rest[..i]);
        let nums: Vec<String> = rest[i + 1..j]
            .split(',')
            .map(|k| {
                let k = k.trim().trim_start_matches('@').to_string();
                assert!(REFS.iter().any(|r| r.0 == k), "unknown reference {k}");
                if !order.contains(&k) {
                    order.push(k.clone());
                }
                (order.iter().position(|x| *x == k).unwrap() + 1).to_string()
            })
            .collect();
        out.push_str(&format!("[{}]", nums.join(", ")));
        rest = &rest[j + 1..];
    }
    out.push_str(rest);
    for r in REFS {
        assert!(order.iter().any(|k| k == r.0), "reference {} is never cited", r.0);
    }
    let list: Vec<String> = order.iter().map(|k| format!("+ {}", REFS.iter().find(|r| r.0 == k).unwrap().1.replace('*', "\\*"))).collect();
    out.replace("«refs»", &format!("#set text(size: 7.4pt)\n#set enum(numbering: \"1.\")\n{}", list.join("\n")))
}

fn fill(tpl: &str, v: &HashMap<String, String>) -> String {
    let mut out = String::new();
    let mut rest = tpl;
    while let Some(i) = rest.find('«') {
        out.push_str(&rest[..i]);
        let j = rest[i..].find('»').expect("unclosed «") + i;
        let k = &rest[i + '«'.len_utf8()..j];
        if k == "refs" {
            out.push_str("«refs»");
        } else {
            out.push_str(v.get(k).unwrap_or_else(|| panic!("no value for «{k}»")));
        }
        rest = &rest[j + '»'.len_utf8()..];
    }
    out.push_str(rest);
    out
}

/// per-sample points of `apoe-wgs-validate eval`: reads at rs429358 and rs7412
fn site_depths(paths: &[String]) -> [Vec<f64>; 2] {
    let mut v = [vec![], vec![]];
    for p in paths {
        for l in read(p).lines().skip(1) {
            let c: Vec<&str> = l.split('\t').collect();
            v[0].push(c[5].parse().unwrap());
            v[1].push(c[6].parse().unwrap());
        }
    }
    v
}

/// version for the head of the report; changes that are not in a release yet are named
fn own_version() -> String {
    let c = read(&format!("{}/CHANGELOG.md", env!("CARGO_MANIFEST_DIR"))).replace("\r\n", "\n");
    let open = c.split("\n## Unreleased\n").nth(1).map(|t| t.split("\n## ").next().unwrap().trim().len() > 0).unwrap_or(false);
    format!("{}{}", env!("CARGO_PKG_VERSION"), if open { " with the unreleased changes" } else { "" })
}

pub fn main(a: &[&str]) {
    let (mut version, mut date, mut doi, mut typ, mut html, mut fin) = (own_version(), "December 2026".to_string(), String::new(), None, None, false);
    let mut i = 0;
    while i < a.len() {
        if a[i] == "--final" {
            fin = true;
            i += 1;
            continue;
        }
        let v = a.get(i + 1).map(|s| s.to_string()).unwrap_or_else(|| panic!("{} needs a value", a[i]));
        match a[i] {
            "--version" => version = v,
            "--date" => date = v,
            "--doi" => doi = v,
            "--typ" => typ = Some(v),
            "--html" => html = Some(v),
            o => panic!("unknown option {o}"),
        }
        i += 2;
    }
    assert!(!fin || !doi.is_empty(), "--final needs --doi");
    let res = std::env::var("APOE_RESULTS").unwrap_or_else(|_| format!("{}/validation/results", env!("CARGO_MANIFEST_DIR")));
    let load = |f: &str| Res::load(&format!("{res}/{f}.txt"));
    let (dev, chk, uns, d15, d10, d5) = (load("dev"), load("check"), load("unseen-frozen-1"), load("depth15"), load("depth10"), load("depth5"));
    let mut v: HashMap<String, String> = HashMap::new();
    let mut put = |k: &str, s: String| {
        v.insert(k.into(), s);
    };
    put("title", TITLE.into());
    put("version", version.clone());
    put("date", date);
    put("doi", if doi.is_empty() { apoewgs::report::DOI.to_string() } else { doi.clone() });
    for (p, r) in [("dev", &dev), ("chk", &chk), ("uns", &uns), ("x15", &d15), ("x10", &d10), ("x5", &d5)] {
        for k in ["n", "right", "wrong", "uncertain", "uncertain_best_right", "double_het", "double_het_right", "phase_from_reads"] {
            put(&format!("{p}_{k}"), r.g("apoe-wgs", k).to_string());
        }
        for k in ["right", "wrong"] {
            put(&format!("{p}_b_{k}"), r.g("bcftools", k).to_string());
        }
    }
    let _ = (&d15, &d10, &d5);
    let certain: u64 = [&dev, &chk, &uns].iter().map(|r| r.g("apoe-wgs", "right") + r.g("apoe-wgs", "wrong")).sum();
    let wrong: u64 = [&dev, &chk, &uns].iter().map(|r| r.g("apoe-wgs", "wrong") + r.g("apoe-wgs", "uncertain")).sum();
    assert_eq!(wrong, 0, "the text says that all diplotypes at 30x were right and certain");
    put("certain", certain.to_string());
    let bwrong: u64 = [&d15, &d10, &d5].iter().map(|r| r.g("bcftools", "wrong")).sum();
    put("b_wrong_low", bwrong.to_string());
    put("hprc_n", (dev.g("apoe-wgs", "n") + chk.g("apoe-wgs", "n")).to_string());
    put("dh_30", (dev.g("apoe-wgs", "double_het") + chk.g("apoe-wgs", "double_het")).to_string());
    put("dh_30_reads", (dev.g("apoe-wgs", "phase_from_reads") + chk.g("apoe-wgs", "phase_from_reads")).to_string());
    // run time: validation/results/timing.tsv (tool, input, wall_s, cpu_s, max_rss_mb, note)
    let tp = format!("{res}/timing.tsv");
    let timing = if std::path::Path::new(&tp).exists() {
        let rows: Vec<Vec<String>> = read(&tp).lines().skip(1).map(|l| l.split('\t').map(|s| s.to_string()).collect()).collect();
        let mut s = String::from("On a MacBook Air (Apple M5, 16 GB, no other computing job running, medians of repeated runs; `validation/results/timing.tsv`), ");
        let parts: Vec<String> = rows.iter().map(|r| format!("{} on {} took {} s wall time ({} s CPU, {} MB)", r[0], r[1], r[2], r[3], r[4])).collect();
        s += &parts.join("; ");
        s += ".";
        s
    } else {
        assert!(!fin, "--final needs validation/results/timing.tsv");
        "The run time on a whole 30× genome is measured on the reference computer before the release; it is not part of this draft.".to_string()
    };
    put("timing_par", timing);
    // thinned replicates (validation/results/replicates.txt) at the quality the program needs
    let minq = apoewgs::call::min_gq();
    let reps = Reps::load(&format!("{res}/replicates.txt"));
    put("minq", minq.to_string());
    put("minq_pct", format!("{}", 100.0 * 10f64.powf(-(minq as f64) / 10.0)));
    let pct = |a: u64, b: u64| if b == 0 { "0".to_string() } else { format!("{:.2}", 100.0 * a as f64 / b as f64) };
    let (mut all_c, mut all_w) = (0, 0);
    for d in DEPTHS {
        let x = d.replace('x', "");
        for (pre, tool, thr) in [("r", "apoe-wgs", minq), ("rb", "bcftools", 1), ("rb10", "bcftools", 10), ("rb8", "bcftools", 8)] {
            let [r, w, u] = reps.g(d, tool, thr);
            put(&format!("{pre}{x}_right"), thousands(r));
            put(&format!("{pre}{x}_wrong"), thousands(w));
            put(&format!("{pre}{x}_unc"), thousands(u));
            put(&format!("{pre}{x}_certain"), thousands(r + w));
            put(&format!("{pre}{x}_n"), thousands(r + w + u));
            put(&format!("{pre}{x}_wrong_pct"), pct(w, r + w));
            put(&format!("{pre}{x}_certain_pct"), format!("{:.1}", 100.0 * (r + w) as f64 / (r + w + u) as f64));
            if pre == "r" {
                all_c += r + w;
                all_w += w;
            }
        }
    }
    put("rep_certain", thousands(all_c));
    put("rep_wrong", thousands(all_w));
    assert_eq!(all_w, 0, "the text says that no certain call among the thinned copies is wrong");
    assert_eq!(reps.g("15x", "apoe-wgs", minq)[2], 15, "the text says that 14 of the uncertain copies at 15x are of NA21144");
    {
        // the linked variant of the methods text, from the constants of the program
        let (l, t) = (apoewgs::db::LINKED, apoewgs::db::LINKED_T);
        put("link_dist", thousands((l - 44_908_822) as u64));
        for (k, n, c) in [("e2", 494u64, t[1]), ("e3", 4942, t[2])] {
            put(&format!("link_{k}_n"), thousands(n));
            put(&format!("link_{k}_t"), format!("{:.0}", c * n as f64));
        }
        put("link_e4_n", "968".into());
    }
    {
        // the number of e4 alleles (table 5)
        let e = e4_reps(&format!("{res}/e4/replicates.txt"));
        put("e4_table", e4_table(&e));
        let mut wrong = 0;
        for d in DEPTHS {
            let x = d.replace('x', "");
            let g = |n: &str| e[&(d.to_string(), n.to_string())];
            let (dp, ec, bc) = (g("apoe-wgs diplotype"), g("apoe-wgs e4_count"), g("bcftools e4_count"));
            assert_eq!(dp, reps.g(d, "apoe-wgs", minq), "e4/replicates.txt and replicates.txt are from different runs");
            let n = ec.iter().sum::<u64>();
            put(&format!("e4_{x}_certain"), thousands(ec[0] + ec[1]));
            put(&format!("e4_{x}_certain_pct"), format!("{:.1}", 100.0 * (ec[0] + ec[1]) as f64 / n as f64));
            put(&format!("e4_{x}_dip_pct"), format!("{:.1}", 100.0 * (dp[0] + dp[1]) as f64 / n as f64));
            put(&format!("e4_{x}_bcf_wrong"), thousands(bc[1]));
            wrong += ec[1];
        }
        assert_eq!(wrong, 0, "the text says that no certain e4 count among the thinned copies is wrong");
    }
    put("rep_n", thousands(DEPTHS.len() as u64 * reps.g("15x", "apoe-wgs", minq).iter().sum::<u64>()));
    put("rep_table", rep_table(&reps, minq));
    {
        // other callers: the thinned copies (table 4) and the sets of 222 genomes (callers/DEPTH.txt)
        let oc = other_callers(&format!("{res}/replicates_callers.txt"));
        put("callers_table", callers_table(&reps, &oc, minq));
        let gq20: Vec<[u64; 3]> = DEPTHS.iter().map(|d| oc[&(d.to_string(), "gatk".to_string(), "quality_20".to_string())]).collect();
        put("gatk_q20_wrong", gq20.iter().map(|v| v[1]).sum::<u64>().to_string());
        put("gatk_n", thousands(gq20.iter().map(|v| v.iter().sum::<u64>()).sum()));
        for ((d, tool, rule), [r, w, u]) in &oc {
            let k = format!("oc_{}_{tool}_{}", d.replace('x', ""), rule.replace("quality_", "q").replace("as_called", "all").replace("min_depth_10", "d10"));
            put(&format!("{k}_n"), thousands(r + w + u));
            put(&format!("{k}_right"), thousands(*r));
            put(&format!("{k}_wrong"), thousands(*w));
            put(&format!("{k}_right_pct"), format!("{:.1}", 100.0 * *r as f64 / (r + w + u) as f64));
        }
        for d in ["30x", "15x", "10x", "5x", "unseen"] {
            let t = read(&format!("{res}/callers/{d}.txt"));
            for l in t.lines().filter(|l| !l.starts_with('#') && !l.starts_with("wrong")) {
                let c: Vec<&str> = l.split('\t').collect();
                let v: Vec<u64> = c[2..6].iter().map(|x| x.rsplit(' ').next().unwrap().parse().unwrap()).collect();
                // the text: all callers right at 30x and on the unseen set, apoe-wgs never wrong
                assert!(!(d == "30x" || d == "unseen") || v[1] == v[0], "callers {d}: {l}");
                assert!(c[0] != "apoe-wgs" || v[2] == 0, "callers {d}: {l}");
                let k = format!("os_{}_{}_{}", d.replace('x', ""), c[0].replace('-', ""), c[1].replace("quality_", "q").replace("as_called", "all"));
                put(&format!("{k}_right"), v[1].to_string());
                put(&format!("{k}_wrong"), v[2].to_string());
                put(&format!("{k}_none"), v[3].to_string());
            }
        }
    }
    // calibration (validation/results/calibration.txt): stated quality against observed wrong diplotypes
    let cal = calibration(&format!("{res}/calibration.txt"));
    {
        let all = cal.iter().find(|c| c.0 == "all").expect("calibration: no line all");
        put("cal_n", thousands(all.1));
        put("cal_wrong", all.2.to_string());
        put("cal_expected", format!("{:.0}", all.7));
        for c in cal.iter().filter(|c| c.0 != "all") {
            let k = c.0.replace(['-', '+'], "_");
            put(&format!("cal{k}_n"), thousands(c.1));
            put(&format!("cal{k}_wrong"), c.2.to_string());
            put(&format!("cal{k}_expected"), format!("{:.1}", c.7));
            // the text says: the observed numbers fit the stated ones
            assert!(c.4 <= c.6, "calibration {}: observed above stated", c.0);
        }
        assert_eq!(reps.g("15x", "apoe-wgs", minq).iter().sum::<u64>() * DEPTHS.len() as u64, all.1 + read(&format!("{res}/calibration.txt")).lines().find_map(|l| l.strip_prefix("no_reads_at_a_site\tn ")).unwrap().trim().parse::<u64>().unwrap());
    }
    // simulated double heterozygotes (validation/results/sim/DEPTH_PHASE.txt)
    let mut sim: Vec<(String, Res, Res)> = vec![];
    for d in ["30x", "15x", "10x", "5x"] {
        let (a, b) = (Res::load(&format!("{res}/sim/{d}_e2e4.txt")), Res::load(&format!("{res}/sim/{d}_e1e3.txt")));
        for (ph, r) in [("e2e4", &a), ("e1e3", &b)] {
            for k in ["n", "right", "wrong", "uncertain", "uncertain_best_right"] {
                put(&format!("s{}_{ph}_{k}", d.replace('x', "")), r.g("apoe-wgs", k).to_string());
            }
            put(&format!("s{}_{ph}_b_right", d.replace('x', "")), r.g("bcftools", "right").to_string());
        }
        sim.push((d.replace('x', "×"), a, b));
    }
    let sim_wrong: u64 = sim.iter().map(|(_, a, b)| a.g("apoe-wgs", "wrong") + b.g("apoe-wgs", "wrong")).sum();
    assert!(sim_wrong == 1 && sim[3].1.g("apoe-wgs", "wrong") == 1 && sim[2].1.g("apoe-wgs", "right") == 123 && sim[3].1.g("apoe-wgs", "right") == 75, "the text names one wrong simulated call, e2/e4 at 5x, and the right calls of e2/e4");
    put("sim_wrong", sim_wrong.to_string());
    put("sim_n", sim[0].1.g("apoe-wgs", "n").to_string());
    put("sim_table", sim_table(&sim));
    // mixed samples (validation/results/mix/PCT.txt, frozen-2_PCT.txt = the version before the allele balance test)
    for pc in ["02", "05", "10", "20"] {
        let (new, old) = (Res::load(&format!("{res}/mix/{pc}.txt")), Res::load(&format!("{res}/mix/frozen-2_{pc}.txt")));
        put(&format!("mx{pc}_wrong"), new.g("apoe-wgs", "wrong").to_string());
        put(&format!("mx{pc}_right"), new.g("apoe-wgs", "right").to_string());
        put(&format!("mx{pc}_b"), new.g("bcftools", "wrong").to_string());
        put(&format!("mx{pc}_old"), old.g("apoe-wgs", "wrong").to_string());
        // balance_PCT.txt: with the allele balance test, before the mixture test over the window
        let bal = Res::load(&format!("{res}/mix/balance_{pc}.txt"));
        put(&format!("mx{pc}_bal"), bal.g("apoe-wgs", "wrong").to_string());
        put(&format!("mx{pc}_bal_right"), bal.g("apoe-wgs", "right").to_string());
        assert_eq!(bal.g("apoe-wgs", "right"), old.g("apoe-wgs", "right"), "the text says the same number of right calls");
        assert!(pc != "02" || bal.g("apoe-wgs", "wrong") == 0);
        assert_eq!(new.g("apoe-wgs", "wrong"), 0, "the text says no certain wrong call at any fraction");
        put(&format!("tmc{pc}_right"), {
            let r = Res::load(&format!("{res}/trio_mix/{pc}.txt"));
            assert_eq!(r.g("apoe-wgs", "wrong"), 0, "the text says none wrong in the mixed trio children");
            r.g("apoe-wgs", "right").to_string()
        });
    }
    {
        // the mixes at lower depth, and the fourth unseen set (validation/results/unseen2)
        let (mut n, mut w, mut v1) = (0, 0, 0);
        for pc in ["02", "05", "10", "20"] {
            for d in ["15x", "10x", "5x"] {
                let r = Res::load(&format!("{res}/mix/{pc}_{d}.txt"));
                assert!(pc == "20" || r.g("apoe-wgs", "wrong") == 0, "the text says none wrong below 20 % foreign DNA");
                v1 += Res::load(&format!("{res}/version-1.0.0/mix_{pc}_{d}.txt")).g("apoe-wgs", "wrong");
                if pc == "20" {
                    n += r.g("apoe-wgs", "n");
                    w += r.g("apoe-wgs", "wrong");
                }
            }
        }
        put("mxl_n", n.to_string());
        put("mxl_wrong", w.to_string());
        put("mxl_v1", v1.to_string());
        put("u1_n", read(&format!("{res}/../samples/panel_unseen_1.txt")).lines().count().to_string());
        for d in ["30x", "15x", "10x", "5x"] {
            let r = Res::load(&format!("{res}/unseen2/{d}.txt"));
            assert_eq!(r.g("apoe-wgs", "wrong"), 0, "the text says none wrong on the unseen genomes");
            put(&format!("u2v_{}", d.replace('x', "")), Res::load(&format!("{res}/version-1.0.0/unseen2_{d}.txt")).g("apoe-wgs", "right").to_string());
            put("u2_n", r.g("apoe-wgs", "n").to_string());
            put(&format!("u2_{}_right", d.replace('x', "")), r.g("apoe-wgs", "right").to_string());
            put(&format!("u2_{}_b", d.replace('x', "")), r.g("bcftools", "wrong").to_string());
            let t = read(&format!("{res}/unseen2/promoter_{d}.txt"));
            let l: HashMap<&str, u64> = t.lines().find(|l| l.starts_with("apoe-wgs all\t")).unwrap().split('\t').skip(1).filter_map(|x| x.split_once(' ')).map(|(k, n)| (k, n.parse().unwrap())).collect();
            assert_eq!(l["wrong"], 0, "the text says no promoter genotype of the unseen genomes is wrong");
            put(&format!("u2p{}_right", d.replace('x', "")), thousands(l["right"]));
            put("u2p_n", thousands(l["n"]));
        }
        let (mut n20, mut b20, mut w20, mut c20, mut v20) = (0, 0, 0, 0, 0);
        for pc in ["05", "10", "20"] {
            for d in ["", "_15x", "_10x", "_5x"] {
                let (r, c) = (Res::load(&format!("{res}/unseen2/mix_{pc}{d}.txt")), Res::load(&format!("{res}/unseen2_current/mix_{pc}{d}.txt")));
                put("u2m_pairs", r.g("apoe-wgs", "n").to_string());
                if pc != "20" {
                    assert!(r.g("apoe-wgs", "wrong") + c.g("apoe-wgs", "wrong") == 0, "the text says none wrong with 5 and 10 %");
                    continue;
                }
                n20 += r.g("apoe-wgs", "n");
                b20 += r.g("bcftools", "wrong");
                w20 += r.g("apoe-wgs", "wrong");
                c20 += c.g("apoe-wgs", "wrong");
                v20 += Res::load(&format!("{res}/version-1.0.0/unseen2_mix_{pc}{d}.txt")).g("apoe-wgs", "wrong");
            }
        }
        put("u2m_20_n", thousands(n20));
        put("u2m_20_b", b20.to_string());
        put("u2m_wrong", w20.to_string());
        put("u2m_v1", v20.to_string());
        put("u2c_wrong", c20.to_string());
        put("u2c_right", thousands(mixes(&res, "unseen2_current", "apoe-wgs", "right")));
        put("u2f_right", thousands(mixes(&res, "unseen2", "apoe-wgs", "right")));
    }
    {
        // the fifth unseen set, HGDP (validation/results/hgdp; the version before: hgdp_before)
        for d in ["30x", "15x", "10x", "5x"] {
            let (r, b) = (Res::load(&format!("{res}/hgdp/{d}.txt")), Res::load(&format!("{res}/hgdp_before/{d}.txt")));
            assert_eq!(r.g("apoe-wgs", "wrong"), 0, "the text says none wrong on the unseen HGDP genomes");
            let k = d.replace('x', "");
            put("hg_n", r.g("apoe-wgs", "n").to_string());
            put(&format!("hg{k}_right"), r.g("apoe-wgs", "right").to_string());
            put(&format!("hg{k}_before"), b.g("apoe-wgs", "right").to_string());
            put(&format!("hg{k}_b"), r.g("bcftools", "wrong").to_string());
            let c = Res::load(&format!("{res}/hgdp_current/{d}.txt"));
            assert_eq!(c.g("apoe-wgs", "wrong"), 0, "the text says none wrong with the current version");
            put(&format!("hgc{k}_right"), c.g("apoe-wgs", "right").to_string());
        }
        put("hgcm_right", thousands(mixes(&res, "hgdp_current", "apoe-wgs", "right")));
        put("hgcm_wrong", mixes(&res, "hgdp_current", "apoe-wgs", "wrong").to_string());
        put("hgm_pairs", Res::load(&format!("{res}/hgdp/mix_20.txt")).g("apoe-wgs", "n").to_string());
        for (k, dir, tool, what) in [("n", "hgdp", "apoe-wgs", "n"), ("right", "hgdp", "apoe-wgs", "right"), ("wrong", "hgdp", "apoe-wgs", "wrong"), ("b", "hgdp", "bcftools", "wrong"), ("before_right", "hgdp_before", "apoe-wgs", "right"), ("before_wrong", "hgdp_before", "apoe-wgs", "wrong")] {
            put(&format!("hgm_{k}"), thousands(mixes(&res, dir, tool, what)));
        }
    }
    {
        let t = read(&format!("{res}/trios.txt"));
        let l = t.lines().find(|l| l.starts_with("samples\t")).unwrap();
        assert!(l.contains("uncertain 2") && !t.contains("\ninconsistent\t"), "the text says two trio genomes are uncertain");
    }
    // third unseen set: mixed trio children (validation/results/trio_mix/frozen-3_PCT.txt)
    {
        let (mut n, mut bw) = (0, 0);
        for pc in ["02", "05", "10", "20"] {
            let r = Res::load(&format!("{res}/trio_mix/frozen-3_{pc}.txt"));
            assert_eq!(r.g("apoe-wgs", "wrong"), 0, "the text says no certain wrong call in the unseen mixes");
            put(&format!("tm{pc}_right"), r.g("apoe-wgs", "right").to_string());
            n += r.g("apoe-wgs", "n");
            bw += r.g("bcftools", "wrong");
        }
        put("tm_n", thousands(n));
        put("tm_b", bw.to_string());
    }
    put("panel_n", (apoewgs::db::PANEL.len() - apoewgs::db::PANEL_SKIP.len()).to_string());
    // trios (validation/results/trios-frozen-2.txt)
    {
        let t = read(&format!("{res}/trios-frozen-2.txt"));
        let f = |row: &str, k: &str| -> u64 { let l = t.lines().find(|l| l.starts_with(&format!("{row}\t"))).unwrap_or_else(|| panic!("trios: no {row}")); l.split('\t').find_map(|x| x.strip_prefix(&format!("{k} "))).unwrap_or_else(|| panic!("trios: no {k}")).trim().parse().unwrap() };
        put("tr_n", f("apoe-wgs", "trios").to_string());
        put("tr_samples", thousands(f("samples", "n")));
        put("tr_certain", thousands(f("samples", "certain")));
        put("tr_consistent", f("apoe-wgs", "consistent").to_string());
        put("tr_inf", f("apoe-wgs", "informative").to_string());
        put("tr_dh", f("apoe-wgs", "double_het_children").to_string());
        put("tr_bconsistent", f("bcftools", "consistent").to_string());
        assert!(f("apoe-wgs", "inconsistent") == 0 && f("samples", "uncertain") == 0 && f("apoe-wgs", "double_het_children") == f("apoe-wgs", "double_het_consistent"), "the text says all trios are consistent");
        // the frozen measurement was made with the five variants of that version
        let ids: Vec<&str> = apoewgs::db::RARE[..apoewgs::db::RARE_BEFORE_E7].iter().map(|r| r.id).collect();
        assert!(ids.iter().all(|i| f(i, "inconsistent") == 0) && f("rs199768005", "carriers") + f("rs267606661", "carriers") == 0 && ids.iter().all(|i| f(i, "children_found") == f(i, "with_carrier_parent")));
        put("tr_carriers", ids.iter().map(|i| f(i, "carriers")).sum::<u64>().to_string());
        put("tr_kids", ids.iter().map(|i| f(i, "children_found")).sum::<u64>().to_string());
    }
    // rare variants: real carriers (validation/results/rare_DEPTH.txt) and simulated ones (sim_rare/DEPTH.txt), line "all"
    let (mut missed, mut wrongly, mut missed_sim10) = (0u64, 0u64, 0u64);
    for d in ["30x", "15x", "10x", "5x"] {
        for (pre, f) in [("rr", format!("{res}/rare_{d}.txt")), ("rs", format!("{res}/sim_rare/{d}.txt"))] {
            let t = read(&f);
            let l = t.lines().find(|l| l.starts_with("all\t")).unwrap_or_else(|| panic!("{f}: no line all"));
            for x in l.split('\t').skip(1) {
                let (k, n) = x.rsplit_once(' ').unwrap();
                put(&format!("{pre}{}_{k}", d.replace('x', "")), thousands(n.parse().unwrap()));
                if k == "missed" { missed += n.parse::<u64>().unwrap(); }
                if k == "missed" && pre == "rs" && d == "10x" { missed_sim10 = n.parse().unwrap(); }
                if k == "wrongly_found" { wrongly += n.parse::<u64>().unwrap(); }
            }
        }
    }
    {
        // the deletion among the simulated carriers (line of its rs number in sim_rare/DEPTH.txt)
        let id = apoewgs::db::RARE[apoewgs::db::RARE_DEL].id;
        for d in ["30x", "15x", "10x", "5x"] {
            let t = read(&format!("{res}/sim_rare/{d}.txt"));
            let l = t.lines().find(|l| l.starts_with(&format!("{id}\t"))).unwrap_or_else(|| panic!("sim_rare/{d}: no line {id}"));
            let f = |k: &str| -> u64 { l.split('\t').find_map(|x| x.strip_prefix(&format!("{k} "))).unwrap().parse().unwrap() };
            assert!(f("missed") == 0 && f("wrongly_found") == 0, "the text says no simulated carrier of the deletion was missed");
            put(&format!("rd{}_found", d.replace('x', "")), f("found").to_string());
            put(&format!("rd{}_carriers", d.replace('x', "")), f("carriers").to_string());
        }
    }
    {
        // promoter variants (validation/results/promoter/*.txt): every statement of the text is asserted
        let line = |t: &str, pre: &str| -> std::collections::HashMap<String, u64> { t.lines().find(|l| l.starts_with(pre)).unwrap_or_else(|| panic!("promoter: no line {pre}")).split('\t').skip(1).filter_map(|x| x.split_once(' ')).map(|(k, n)| (k.to_string(), n.parse().unwrap())).collect() };
        for d in ["30x", "15x", "10x", "5x"] {
            let t = read(&format!("{res}/promoter/{d}.txt"));
            let (a, b) = (line(&t, "apoe-wgs all\t"), line(&t, "bcftools all\t"));
            assert_eq!(a["wrong"], 0, "the text says no certain promoter genotype was wrong ({d})");
            let k = d.replace('x', "");
            put(&format!("pm{k}_right"), a["right"].to_string());
            put(&format!("pm{k}_unc"), a["uncertain"].to_string());
            put(&format!("pb{k}_wrong"), b["wrong"].to_string());
            put("pm_n", a["n"].to_string());
            if d == "30x" { assert!(b["wrong"] == 0 && b["right"] == b["n"], "the text says bcftools was right in all promoter genotypes at 30x"); }
        }
        let t = read(&format!("{res}/promoter/replicates.txt"));
        let mut wrong = 0;
        for d in ["15x", "10x", "5x", "3x"] {
            let a = line(&t, &format!("{d} all\t"));
            wrong += a["wrong"];
            put(&format!("pr{}_pct", d.replace('x', "")), format!("{:.0}", 100.0 * a["right"] as f64 / a["n"] as f64));
            put("pr_n", thousands(a["n"]));
        }
        put("pr_wrong", wrong.to_string());
        let (mut mixw, mut kidw) = (0, 0);
        for m in ["02", "05", "10", "20"] {
            let a = line(&read(&format!("{res}/promoter/mix_{m}.txt")), "apoe-wgs all\t");
            mixw += a["wrong"];
            put(&format!("pmix{m}_right"), a["right"].to_string());
            put(&format!("pmixb{m}_wrong"), line(&read(&format!("{res}/promoter/mix_{m}.txt")), "bcftools all\t")["wrong"].to_string());
            // mixed trio children against the 1000 Genomes panel: the limits were not set on them
            let a = line(&read(&format!("{res}/promoter/trio_mix_{m}.txt")), "apoe-wgs all\t");
            kidw += a["wrong"];
            put(&format!("ptm{m}_right"), thousands(a["right"]));
            put("ptm_n", thousands(a["n"]));
        }
        put("pmix_wrong", mixw.to_string());
        put("ptm_wrong", kidw.to_string());
        {
            let a = line(&read(&format!("{res}/promoter/trios.txt")), "apoe-wgs all\t");
            assert_eq!(a["wrong"], 0, "the text says no certain promoter genotype was wrong (trio members)");
            put("ptp_right", thousands(a["right"]));
            put("ptp_n", thousands(a["n"]));
        }
        let t = read(&format!("{res}/trios.txt"));
        let (mut complete, mut informative) = (0u64, 0u64);
        for x in apoewgs::db::PROMOTER {
            let a = line(&t, &format!("{}\t", x.id));
            assert!(a["inconsistent"] == 0 && a["complete"] == a["consistent"], "the text says the promoter genotypes of all complete trios follow inheritance");
            complete += a["complete"];
            informative += a["informative"];
        }
        put("ptr_complete", thousands(complete));
        put("ptr_informative", informative.to_string());
    }
    assert!(missed == 1 && wrongly == 0 && missed_sim10 == 1, "the text names one missed simulated carrier at 10x and no wrong finding");
    {
        // carriers of the 1000 Genomes panel (validation/results/rare_panel.txt)
        let t = read(&format!("{res}/rare_panel.txt"));
        let f = |id: &str, k: &str| -> u64 { t.lines().find(|l| l.starts_with(&format!("{id}\t"))).and_then(|l| l.split('\t').find_map(|x| x.strip_prefix(&format!("{k} ")))).unwrap_or_else(|| panic!("rare_panel: {id} {k}")).parse().unwrap() };
        assert!(f("all", "carriers") == f("all", "found") && f("all", "wrongly_found") == 0 && f("all", "non_carriers") == f("all", "not_found") && f("rs267606661", "carriers") == 0, "the text says all panel carriers were found and no other");
        put("rp_carriers", f("all", "carriers").to_string());
        put("rp_found", f("all", "found").to_string());
        put("rp_not_found", thousands(f("all", "not_found")));
        put("rp_genomes", thousands((f("all", "carriers") + f("all", "non_carriers")) / apoewgs::db::RARE.len() as u64));
        // e7: every carrier carries both changes; genomes that carry a variant = carried variants less one per e7 carrier
        assert_eq!(f("rs140808909", "carriers"), f("rs190853081", "carriers"));
        put("rp_e7", f("rs140808909", "carriers").to_string());
        put("rp_genomes_car", (f("all", "carriers") - f("rs140808909", "carriers")).to_string());
        for (k, id) in [("l28p", "rs769452"), ("r136s", "rs121918393"), ("r145c", "rs769455"), ("v236e", "rs199768005")] {
            put(&format!("rp_{k}"), f(id, "carriers").to_string());
        }
    }
    let rows = [("Development (30×)", "dev", &dev), ("Check (30×)", "check", &chk), ("Unseen (30×)", "unseen", &uns)];
    put("table", table(&rows.iter().map(|(a, b, c)| (*a, *b, *c)).collect::<Vec<_>>()));
    let src = cite(&fill(MAIN, &v));
    if let Some(p) = typ {
        std::fs::write(&p, &src).expect("write .typ");
    }
    let rep_rows: Vec<(String, Vec<(String, &'static str, [u64; 3])>)> = DEPTHS
        .iter()
        .map(|d| {
            (d.replace('x', "×"), vec![
                ("apoe-wgs".to_string(), GOLD, reps.g(d, "apoe-wgs", minq)),
                ("bcftools".to_string(), GREY, reps.g(d, "bcftools", 1)),
                ("bcftools, 10 reads".to_string(), GREY, reps.g(d, "bcftools", 10)),
            ])
        })
        .collect();
    let n = reps.g("15x", "apoe-wgs", minq).iter().sum::<u64>();
    let calls = rep_rows;
    let pts = |a: &str, b: &str| vec![format!("{res}/{a}"), format!("{res}/{b}")];
    let depths = vec![
        ("30×".to_string(), site_depths(&pts("dev_points.tsv", "check_points.tsv"))),
        ("15×".into(), site_depths(&pts("depth/15x_dev_points.tsv", "depth/15x_check_points.tsv"))),
        ("10×".into(), site_depths(&pts("depth/10x_dev_points.tsv", "depth/10x_check_points.tsv"))),
        ("5×".into(), site_depths(&pts("depth/5x_dev_points.tsv", "depth/5x_check_points.tsv"))),
    ];
    let figs = vec![
        ("fig1.svg".to_string(), fig_schema().into_bytes()),
        ("fig2.svg".to_string(), fig_calls(&calls, n).into_bytes()),
        ("fig3.svg".to_string(), fig_depth(&depths).into_bytes()),
        ("fig4.svg".to_string(), fig_calib(&cal.iter().filter(|c| c.0 != "all").cloned().collect::<Vec<_>>()).into_bytes()),
    ];
    let (pdf, pages) = pdf_bytes(&src, &figs);
    if let Some(p) = html {
        std::fs::write(&p, html_page(TITLE, &version, &pages)).expect("write .html");
    }
    use std::io::Write;
    std::io::stdout().write_all(&pdf).unwrap();
}

#[cfg(feature = "paper")]
fn pdf_bytes(src: &str, figs: &[(String, Vec<u8>)]) -> (Vec<u8>, Vec<String>) {
    crate::typ::pdf(src, figs, (2026, 12, 11))
}

/// the HTML version: the same pages as the PDF, one SVG per page, so that both show the same text
fn html_page(title: &str, version: &str, pages: &[String]) -> String {
    let mut h = format!(
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n<title>{title}</title>\n<meta name=\"description\" content=\"apoe-wgs software report, version {version}. Peter Jungwirth, PJ Labs.\">\n<style>body{{margin:0;background:#e8e6dc;font-family:'IBM Plex Mono',monospace}}header{{max-width:860px;margin:0 auto;padding:16px;font-size:13px;color:#141413}}header a{{color:#8a6d00}}.page{{max-width:860px;margin:0 auto 24px;background:#fff;box-shadow:0 1px 4px rgba(0,0,0,.2)}}.page svg{{display:block;width:100%;height:auto}}@media print{{header{{display:none}}.page{{box-shadow:none;margin:0;break-after:page}}}}</style>\n</head>\n<body>\n<header>{title} · version {version} · <a href=\"apoe-wgs-report.pdf\">PDF</a></header>\n"
    );
    for p in pages {
        let p = p.find("<svg").map_or(p.as_str(), |i| &p[i..]);
        h.push_str("<div class=\"page\">");
        h.push_str(p);
        h.push_str("</div>\n");
    }
    h.push_str("</body>\n</html>\n");
    h
}

#[cfg(not(feature = "paper"))]
fn pdf_bytes(_: &str, _: &[(String, Vec<u8>)]) -> (Vec<u8>, Vec<String>) {
    eprintln!("the report needs the Typst feature: cargo build --release --features paper");
    std::process::exit(2)
}
