use apoewgs::{align, bamin, call, db, details, errors, html, mcp, reads, report, runlog};
use serde_json::json;

mod update;

const TOOL: update::Tool = update::Tool { name: "apoe-wgs", package: "apoe-wgs", repo: "pjlabsdev/apoe-wgs", no_update: "APOE_WGS_NO_UPDATE", lang: "APOE_WGS_LANG", version: env!("CARGO_PKG_VERSION") };

fn usage() -> ! {
    eprintln!(
        "apoe-wgs {}
  apoe-wgs R1.fq.gz R2.fq.gz OUTPREFIX [threads]
  apoe-wgs READS.fq.gz|- OUTPREFIX   (one FASTQ: single-end, interleaved or standard input; 4 threads)
  apoe-wgs INPUT.bam|INPUT.cram OUTPREFIX [threads] [REF.fa (CRAM, optional)]
options: --trace rs429358,rs7412,phase,reads   (details of these subjects in the run log)
  apoe-wgs html PREFIX.json     (result page PREFIX.html again)
  apoe-wgs report PREFIX.json [--text de|en]   (report part genome.report.v1)
  apoe-wgs diag PREFIX     diagnostic package of a run (log and version, no reads)
  apoe-wgs mcp             MCP server over stdio
  apoe-wgs update [--check]  newer release from GitHub into the folder of this program
  apoe-wgs --version",
        env!("CARGO_PKG_VERSION")
    );
    errors::fail("AW-E001", "too few arguments or an unknown command")
}

fn need(p: &str, what: &str) {
    match std::fs::metadata(p) {
        Err(e) => errors::fail("AW-E010", &format!("{what} not found: {p} ({e})")),
        Ok(m) if m.is_file() && m.len() == 0 => errors::fail("AW-E011", &format!("{what} is empty: {p}")),
        Ok(m) if m.is_dir() => errors::fail("AW-E012", &format!("{what} is a folder, not a file: {p}")),
        Ok(_) => {}
    }
}

fn is_aligned(p: &str) -> bool {
    let l = p.to_ascii_lowercase();
    l.ends_with(".bam") || l.ends_with(".cram")
}

fn main() {
    errors::install_panic_hook();
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(|s| s.as_str()) {
        Some("--version") | Some("-V") => {
            println!("apoe-wgs {} ({})", env!("CARGO_PKG_VERSION"), option_env!("APOE_WGS_COMMIT").unwrap_or("unknown"));
            return;
        }
        Some("mcp") => return mcp::run(),
        Some("report") => return report::run(&args[1..]),
        Some("html") => return html::run(&args[1..]),
        Some("diag") => return runlog::diag(&args[1..]),
        // newer release from GitHub into the folder of this program (--check: only look)
        Some("update") => return update::run(&TOOL, &args[1..]),
        // the read pairs apoe-wgs takes from a BAM/CRAM, as interleaved FASTQ on stdout; used to
        // check that a CRAM decodes to the same reads with and without reference FASTA
        Some("extract") if args.len() >= 2 => {
            let mut col = apoewgs::reads::Collector::dump(std::sync::Arc::new(apoewgs::db::Db::load()), Box::new(std::io::BufWriter::new(std::io::stdout())));
            let (n, pairs, single) = apoewgs::bamin::stream(&args[1], args.get(2).map(|s| s.as_str()), 4, &mut col);
            drop(col);
            eprintln!("{n} records, {pairs} pairs, {single} unpaired");
            return;
        }
        Some("build-refpack") => {
            if args.len() < 3 {
                errors::fail("AW-E001", "usage: apoe-wgs build-refpack OUT.bin.gz GENOME.fa... (GRCh38 and GRCh37 FASTA files with .fai)");
            }
            if let Err(e) = apoewgs::refpack::build(&args[1], &args[2..]) {
                eprintln!("build-refpack: {e}");
                std::process::exit(1);
            }
            return;
        }
        _ => {}
    }
    let mut trace: Vec<String> = std::env::var("APOE_TRACE").map(|v| v.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect()).unwrap_or_default();
    if let Some(i) = args.iter().position(|a| a == "--trace") {
        let Some(v) = args.get(i + 1).cloned() else { usage() };
        trace.extend(v.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()));
        args.drain(i..i + 2);
    }
    if args.len() < 2 || args.iter().any(|a| a.starts_with("--")) {
        usage();
    }
    let t0 = std::time::Instant::now();
    let aligned = is_aligned(&args[0]);
    let out = if aligned || args.len() == 2 { args[1].clone() } else { args[2].clone() };
    // the run log starts before anything else, so that every error of the run is in it
    // in a terminal: offer a newer release before the run (APOE_WGS_NO_UPDATE=1 switches it off)
    update::on_start(&TOOL);
    if let Err(e) = runlog::start(&out) {
        errors::fail("AW-E020", &format!("{out}.log.jsonl: {e}"));
    }
    runlog::set_trace(trace.clone());
    let all: Vec<String> = std::iter::once("apoe-wgs".to_string()).chain(std::env::args().skip(1)).collect();
    let (mode, inputs): (&str, Vec<&str>) = if aligned {
        ("bam/cram", std::iter::once(args[0].as_str()).chain(args.get(3).map(|s| s.as_str())).collect())
    } else if args.len() == 2 {
        ("fastq single", vec![args[0].as_str()])
    } else {
        ("fastq pair", vec![args[0].as_str(), args[1].as_str()])
    };
    for (i, p) in inputs.iter().enumerate() {
        if *p != "-" {
            need(p, if aligned && i == 1 { "reference FASTA" } else { "input file" });
        }
    }
    // counting threads (BAM/CRAM: decoding threads); the result is the same for every number
    let threads: usize = match (aligned, args.len()) {
        (true, _) => args.get(2).and_then(|t| t.parse().ok()).unwrap_or(4),
        (false, 2) => 4,
        (false, _) => args.get(3).and_then(|t| t.parse().ok()).unwrap_or(4),
    }
    .max(1);
    apoewgs::haps::THREADS.store(threads, std::sync::atomic::Ordering::Relaxed);
    let tp = runlog::secs();
    let db = std::sync::Arc::new(db::Db::load());
    let panel_s = runlog::secs() - tp;
    runlog::header(
        mode,
        &all,
        json!({"threads": threads, "trace": trace, "min_score": align::min_score(), "flank": align::flank(), "min_bq": call::min_bq(), "min_gq": call::min_gq(), "dedup": call::dedup_on(), "prior": call::prior_on(), "genome_filter": db::genome_filter_on(), "anchor_stride": align::STRIDE}),
        inputs.iter().map(|p| if *p == "-" { json!({"name": "standard input"}) } else { runlog::file_info(p) }).collect(),
        json!({"window": "GRCh38 chr19:44904001-44911000 = GRCh37 19:45407258-45414257 (built in)", "built_seconds": (panel_s * 1000.0).round() / 1000.0, "anchor_31mers": db.anchors.len(), "repeated_in_window": db.repeated, "genome_filter_31mers_removed": db.filtered}),
    );
    runlog::begin("panel").end(json!({"anchor_31mers": db.anchors.len(), "repeated_in_window": db.repeated, "removed_by_genome_filter": db.filtered}));
    let step = runlog::begin("reads");
    let (mut col, input_desc) = if aligned {
        let p = &args[0];
        let reference = args.get(3).map(|s| s.as_str());
        let mut col = reads::Collector::new(db.clone());
        let (recs, pairs, single) = bamin::stream(p, reference, threads, &mut col);
        eprintln!("[input] {p}: {recs} records, {pairs} pairs, {single} mates without partner");
        runlog::note("reads", &format!("{recs} records, {pairs} pairs, {single} mates without partner (used as single reads)"));
        (col.finish(), p.clone())
    } else if args.len() == 2 {
        let c = reads::read_single(db.clone(), &args[0], threads).unwrap_or_else(|(code, e)| errors::fail(code, &e));
        (c, args[0].clone())
    } else {
        let c = reads::read_fastq(db.clone(), &args[0], &args[1], threads).unwrap_or_else(|(code, e)| errors::fail(code, &e));
        (c, format!("{} {}", args[0], args[1]))
    };
    let st = col.stats;
    step.end(json!({"fragments": st.fragments, "reads": st.reads, "anchored": st.anchored, "aligned": st.aligned, "too_long": st.too_long, "fragments_on_window": col.frags.len()}));
    if st.too_long > 0 {
        runlog::warn("reads", &format!("{} reads longer than {} bases on the window were not aligned (apoe-wgs is for short reads)", st.too_long, align::MAX_LEN));
    }
    // fragments are numbered in their sorted order; read names are raw data and stay out of the log
    for (i, f) in col.frags.iter().enumerate().filter(|_| runlog::traced("reads")) {
        runlog::trace("reads", &format!("fragment {}", i + 1), json!({"paired": f.paired, "mates": f.mates.iter().map(|m| m.as_ref().map(|a| json!({"start": a.start as usize + db::OFFSET, "end": a.end as usize + db::OFFSET - 1, "reverse": a.reverse, "score": a.score, "edits": a.edits, "sites": a.sites.iter().map(|o| o.map(|o| format!("{}{}", o.base as char, o.qual))).collect::<Vec<_>>()}))).collect::<Vec<_>>()}));
    }
    let step = runlog::begin("genotypes");
    // the variants around the window: FASTQ input has them already, a BAM or CRAM is read a second
    // time in the wider region, and only when they are needed
    let found = std::cell::RefCell::new(std::mem::take(&mut col.around));
    let look = || -> Option<Vec<apoewgs::around::Frag>> {
        if !apoewgs::around::on() {
            return None;
        }
        if !aligned {
            return Some(found.take());
        }
        let step = runlog::begin("surroundings");
        let mut c = reads::Collector::with_around(db.clone(), false);
        let (records, pairs, single) = bamin::stream(&args[0], args.get(3).map(|s| s.as_str()), threads, &mut c);
        let v = c.finish().around;
        step.end(json!({"records": records, "pairs": pairs, "unpaired": single, "fragments_on_variants": v.len()}));
        Some(v)
    };
    let r = call::call(&col.frags, &look);
    for s in &r.sites {
        runlog::decision("genotypes", s.id, &s.genotype, &format!("GQ {} (needed {}), {} reads: {} {}, {} {}, {} other", s.gq, call::min_gq(), s.depth, s.ref_count, s.ref_base, s.alt_count, s.alt_base, s.other_count), json!(s));
        runlog::trace(s.id, "call", json!(s));
    }
    runlog::trace("phase", "fragments over both sites", json!(r.phase));
    step.end(json!({"fragments": r.frags.fragments, "duplicates": r.frags.duplicates, "kept": r.frags.kept, "rs429358": r.sites[0].genotype, "rs7412": r.sites[1].genotype, "diplotype": r.diplotype.call}));
    if r.sites.iter().all(|s| s.depth == 0) {
        errors::fail("AW-E018", "no read covers rs429358 or rs7412");
    }
    let sample = std::path::Path::new(&out).file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let mut tsv = String::from("sample\tapoe\tapoe_best\tapoe_quality\tphase_by\tphase_quality\tphase_tt\tphase_tc\tphase_cc\tphase_ct");
    for s in &r.sites {
        tsv += &format!("\t{0}\t{0}_best\t{0}_gq\t{0}_depth\t{0}_ref\t{0}_alt\t{0}_other", s.id);
    }
    let d = &r.diplotype;
    let ph = &r.phase;
    let na = |x: Option<String>| x.unwrap_or_else(|| "NA".into());
    tsv += &format!("\n{sample}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", d.call, d.best, d.quality, na(ph.decided_by.map(|s| s.to_string())), na(ph.quality.map(|q| q.to_string())), ph.tt, ph.tc, ph.cc, ph.ct);
    for s in &r.sites {
        tsv += &format!("\t{}\t{}\t{}\t{}\t{}\t{}\t{}", s.genotype, s.best, s.gq, s.depth, s.ref_count, s.alt_count, s.other_count);
    }
    // found variants as "name:genotype", variants that could not be judged as "name:?"
    let rare_col = {
        let v: Vec<String> = r.rare.iter().filter(|x| x.status != "not_found").map(|x| format!("{}:{}", x.id, if x.status == "found" { x.best.as_str() } else { "?" })).collect();
        if v.is_empty() { "none".to_string() } else { v.join(",") }
    };
    if db::rare_on() {
        tsv = tsv.replacen('\n', "\trare_variants\n", 1);
        tsv += &format!("\t{rare_col}");
        for x in &r.rare {
            runlog::decision("genotypes", x.id, x.status, &format!("{} {}: {} reads: {} {}, {} {}, {} other; best {} GQ {}", x.name, x.change, x.depth, x.ref_count, x.ref_base, x.alt_count, x.alt_base, x.other_count, x.best, x.gq), json!(x));
        }
    }
    if let Some(m) = &r.mixture {
        tsv = tsv.replacen('\n', "\tmixture_quality\tmixture_fraction\n", 1);
        tsv += &format!("\t{}\t{}", m.quality, m.fraction.map(|g| format!("{g}")).unwrap_or_else(|| "NA".into()));
        runlog::decision("mixture", "window", if m.quality >= call::min_gq() { "mixed" } else { "one_genome" }, &format!("{} known variants with at least {} fragments of each allele; quality {} that the counts do not come from one diploid genome; fraction of the rarer allele {}", m.tested, call::MIX_MIN_READS, m.quality, m.fraction.map(|g| format!("{g}")).unwrap_or_else(|| "NA".into())), json!(m));
    }
    if let Some(e) = &r.e4 {
        tsv = tsv.replacen('\n', "\te4_count\te4_best\te4_quality\n", 1);
        tsv += &format!("\t{}\t{}\t{}", e.count.map(|c| c.to_string()).unwrap_or_else(|| "uncertain".into()), e.best, e.quality);
        runlog::decision("e4_count", "APOE", &e.count.map(|c| c.to_string()).unwrap_or_else(|| "uncertain".into()), e.note_key, json!({"best": e.best, "quality": e.quality, "probabilities": e.probabilities, "min_gq": call::min_gq()}));
    }
    if !r.promoter.is_empty() {
        tsv = tsv.replacen('\n', &format!("{}\n", r.promoter.iter().map(|x| format!("\t{}", x.id)).collect::<String>()), 1);
        for x in &r.promoter {
            tsv += &format!("\t{}", x.genotype);
            runlog::decision("genotypes", x.id, &x.genotype, &format!("promoter {}: GQ {} (needed {}), {}, {} reads: {} {}, {} {}, {} other; best {}", x.name, x.gq, call::min_gq(), if x.by_haplotypes { "from all variants of the window".to_string() } else { format!("reads alone {} (needed {})", x.reads_quality, call::PROMOTER_MIN_READS_Q) }, x.depth, x.ref_count, x.ref_base, x.alt_count, x.alt_base, x.other_count, x.best), json!(x));
        }
    }
    tsv += "\n";
    let mut j = json!({
        "schema": "genome.apoe.v1",
        "tool": "apoe-wgs", "version": env!("CARGO_PKG_VERSION"),
        "sample": sample, "input": input_desc, "assembly": bamin::assembly(),
        "fragments_seen": st.fragments, "reads_seen": st.reads,
        "apoe": d, "sites": r.sites, "phase": ph, "fragments": r.frags,
        "seconds": t0.elapsed().as_secs_f64(),
    });
    if db::rare_on() {
        // before "seconds" would be nicer to read; serde_json keeps keys sorted, so the place does not matter
        j["rare_variants"] = json!(r.rare);
    }
    if let Some(m) = &r.mixture {
        j["mixture"] = json!(m);
    }
    if let Some(l) = &r.linked {
        j["linked"] = json!(l);
        runlog::decision("linked", "chr19:44909976", if l.objection < 0.0 { "objection" } else { "none" }, &format!("{} fragments with G, {} with T at the variant linked to rs7412; factor 10^{} on every diplotype without e2", l.ref_count, l.alt_count, l.objection), json!(l));
    }
    if let Some(e) = &r.e4 {
        j["e4"] = json!(e);
    }
    if let Some(h) = &r.haplotypes {
        j["haplotypes"] = json!(h);
    }
    if let Some(e) = &r.around {
        j["surroundings"] = json!(e);
        runlog::decision("surroundings", "chr19:44880001-44940000", if e.lr > 0.0 { "foreign_dna" } else { "one_person" }, &format!("{} common variants around the window on {} fragments; best share of foreign DNA {} with a likelihood ratio of 10^{} against one person", e.variants, e.fragments, e.fraction, e.lr), json!(e));
    }
    if !r.promoter.is_empty() {
        j["promoter"] = json!(r.promoter);
    }
    let step = runlog::begin("write");
    let w = |p: String, s: String| std::fs::write(&p, s).unwrap_or_else(|e| errors::fail("AW-E020", &format!("{p}: {e}")));
    w(format!("{out}.tsv"), tsv);
    w(format!("{out}.json"), serde_json::to_string_pretty(&j).unwrap() + "\n");
    // the measurements behind the result, for the figures and the tab "Details" of the page
    w(format!("{out}.details.json"), serde_json::to_string_pretty(&details::build(&r, &st, db.window.len())).unwrap() + "\n");
    // the report part for the overall report of Genome (genome.report.v1) and the page, from PREFIX.json
    if let Err(e) = html::write(&out) {
        errors::fail("AW-E020", &format!("cannot write the result page: {e}"));
    }
    step.end(json!({"files": 5}));
    runlog::finish(true, vec![format!("{sample}.tsv"), format!("{sample}.json"), format!("{sample}.details.json"), format!("{sample}.report.json"), format!("{sample}.html"), format!("{sample}.log.jsonl"), format!("{sample}.log.txt")]);
    eprintln!("[done] APOE {} (quality {}; rs429358 {} GQ {}, rs7412 {} GQ {}) in {:.1} s", d.call, d.quality, r.sites[0].genotype, r.sites[0].gq, r.sites[1].genotype, r.sites[1].gq, t0.elapsed().as_secs_f64());
}
