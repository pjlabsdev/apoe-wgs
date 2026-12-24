//! `PREFIX.report.json`: the report part of a run (schema `genome.report.v1`). It holds the
//! presentation of the result, derived only from `PREFIX.json` (and, when it is there, the header of
//! the run log): head, key findings, result tables and a chart as data, run quality, method,
//! validation, limits and references. Texts are message keys with arguments; the messages in German
//! and English (Fluent syntax) travel in the part, so either language can be set without a new run.
//! The overall report of Genome assembles such parts and computes nothing itself.
use serde_json::{Map, Value, json};

pub const SCHEMA: &str = "genome.report.v1";
pub const REPO: &str = "https://github.com/pjlabsdev/apoe-wgs";
/// concept DOI on Zenodo (all versions)
pub const DOI: &str = "10.5281/zenodo.25129892";

/// validation of this version on assembly truth; a test compares the numbers with
/// validation/results/<id>.txt (written by apoe-wgs-validate)
pub struct Val {
    pub id: &'static str,
    pub samples: u64,
    pub right: u64,
    pub wrong: u64,
    pub uncertain: u64,
    pub bcf_right: u64,
    pub bcf_wrong: u64,
}
pub const VALIDATION: [Val; 6] = [
    Val { id: "dev", samples: 111, right: 111, wrong: 0, uncertain: 0, bcf_right: 111, bcf_wrong: 0 },
    Val { id: "check", samples: 111, right: 111, wrong: 0, uncertain: 0, bcf_right: 111, bcf_wrong: 0 },
    Val { id: "unseen", samples: 58, right: 58, wrong: 0, uncertain: 0, bcf_right: 58, bcf_wrong: 0 },
    Val { id: "depth15", samples: 222, right: 221, wrong: 0, uncertain: 1, bcf_right: 221, bcf_wrong: 1 },
    Val { id: "depth10", samples: 222, right: 218, wrong: 0, uncertain: 4, bcf_right: 219, bcf_wrong: 3 },
    Val { id: "depth5", samples: 222, right: 196, wrong: 0, uncertain: 26, bcf_right: 213, bcf_wrong: 9 },
];

/// rare variants at 30x: real carriers in the HPRC genomes (validation/results/rare_30x.txt) and
/// simulated carriers (validation/results/sim_rare/30x.txt); (carriers, found), then the sites of
/// non-carriers in both together and how many of them were reported as found. A test compares.
pub const RARE_REAL: (u64, u64) = (6, 6);
pub const RARE_SIM: (u64, u64) = (1144, 1144);
pub const RARE_NON_CARRIER: (u64, u64) = (8466, 0);

/// lowest depth at the sites (fragments with a usable base) the validation covers: the 10x set of
/// validation/results/depth10.txt
pub const MIN_DEPTH: u64 = 8;

/// (key, German, English); `{ $name }` is an argument
const MSG: &[(&str, &str, &str)] = &[
    ("title", "APOE aus dem Genom: rs429358, rs7412 und ε-Genotyp", "APOE from the genome: rs429358, rs7412 and ε genotype"),
    ("ruo", "Nur für Forschung (RUO). Kein Medizinprodukt. Der APOE-Genotyp ist ein Risikokontext, keine Diagnose und keine sichere Vorhersage; vor jeder medizinischen Entscheidung ist eine ärztliche Beratung und ein Labortest nötig.", "Research use only (RUO). Not a medical device. The APOE genotype is a risk context, not a diagnosis and not a certain prediction; any medical decision needs medical counselling and a laboratory test."),
    ("sec-findings", "Kernaussagen", "Key findings"),
    ("sec-results", "Ergebnisse", "Results"),
    ("sec-quality", "Qualität des Laufs", "Run quality"),
    ("sec-meaning", "Bedeutung", "Meaning"),
    ("sec-method", "Methode", "Method"),
    ("sec-validation", "Validierungsstand", "Validation"),
    ("sec-limits", "Grenzen", "Limits"),
    ("sec-references", "Literatur", "References"),
    ("dip", "APOE-Genotyp: { $dip } (Qualität { $q })", "APOE genotype: { $dip } (quality { $q })"),
    ("dip-u", "APOE-Genotyp nicht sicher bestimmbar; am wahrscheinlichsten { $dip } (Qualität { $q }, nötig { $need })", "APOE genotype not determinable with certainty; most likely { $dip } (quality { $q }, needed { $need })"),
    ("e4", "Anzahl ε4-Allele: { $n } (Qualität { $q })", "Number of ε4 alleles: { $n } (quality { $q })"),
    ("e4-u", "Anzahl ε4-Allele nicht sicher bestimmbar; am wahrscheinlichsten { $n } (Qualität { $q }, nötig { $need })", "Number of ε4 alleles not determinable with certainty; most likely { $n } (quality { $q }, needed { $need })"),
    ("site", "{ $id } ({ $change }): { $gt } aus { $n } Reads ({ $ref } × { $rb }, { $alt } × { $ab }), Qualität { $gq }", "{ $id } ({ $change }): { $gt } from { $n } reads ({ $ref } × { $rb }, { $alt } × { $ab }), quality { $gq }"),
    ("phase-reads", "Beide Stellen heterozygot: { $n } Fragmente decken beide Stellen ab und zeigen die Kombination { $dip } statt { $other } (Phasenqualität { $q })", "Both sites heterozygous: { $n } fragments cover both sites and show the combination { $dip } instead of { $other } (phase quality { $q })"),
    ("phase-both", "Beide Stellen heterozygot: { $n } Fragmente decken beide Stellen ab und zeigen die Kombination { $dip } statt { $other }; zusammen mit der Häufigkeit in der Bevölkerung reicht das für eine sichere Aussage (Phasenqualität { $q })", "Both sites heterozygous: { $n } fragments cover both sites and show the combination { $dip } instead of { $other }; together with the population frequency this is enough for a certain call (phase quality { $q })"),
    ("phase-pop", "Beide Stellen heterozygot: zu wenige Fragmente über beiden Stellen ({ $n }); { $dip } folgt aus der Häufigkeit in der Bevölkerung, { $other } ist möglich, aber selten (ε1 etwa 1 von 3000 Haplotypen); die Bevölkerung allein reicht nicht für eine sichere Aussage", "Both sites heterozygous: too few fragments over both sites ({ $n }); { $dip } follows from the population frequency, { $other } is possible but rare (ε1 about 1 in 3000 haplotypes); the population alone is not enough for a certain call"),
    ("phase-none", "Mindestens eine Stelle homozygot: die Phase ist eindeutig", "At least one site homozygous: the phase is unambiguous"),
    ("mean-e4", "ε4 ist der stärkste bekannte genetische Risikofaktor für Alzheimer mit spätem Beginn; das Risiko steigt mit der Zahl der ε4-Kopien. Es ist ein Risikokontext in der Bevölkerung, keine Diagnose: viele Träger erkranken nie.", "ε4 is the strongest known genetic risk factor for late-onset Alzheimer's disease; the risk rises with the number of ε4 copies. It is a population risk context, not a diagnosis: many carriers never develop the disease."),
    ("mean-e2", "ε2 geht in Studien meist mit niedrigerem Alzheimer-Risiko einher; ε2/ε2 ist die genetische Grundlage der familiären Dysbetalipoproteinämie (Typ-III-Hyperlipoproteinämie), die aber nur bei einem kleinen Teil der Träger auftritt.", "ε2 mostly goes with a lower Alzheimer's risk in studies; ε2/ε2 is the genetic basis of familial dysbetalipoproteinaemia (type III hyperlipoproteinaemia), which occurs in only a small part of carriers."),
    ("mean-e3", "ε3/ε3 ist der häufigste Genotyp (etwa 60 % in Europa) und gilt als Bezug für die Risikoangaben.", "ε3/ε3 is the most common genotype (about 60 % in Europe) and is the reference for risk statements."),
    ("mean-e1", "ε1 ist sehr selten; seine Bedeutung ist kaum untersucht.", "ε1 is very rare; its meaning is hardly studied."),
    ("mean-bound", "Aus APOE allein folgen keine Diät-, Nahrungsergänzungs- oder Therapieentscheidungen.", "No diet, supplement or treatment decisions follow from APOE alone."),
    ("col-site", "Stelle", "Site"),
    ("col-pos", "Position GRCh38", "Position GRCh38"),
    ("col-change", "Änderung", "Change"),
    ("col-gt", "Genotyp", "Genotype"),
    ("col-depth", "Reads", "Reads"),
    ("col-ref", "Reads Referenz", "Reads reference"),
    ("col-alt", "Reads Variante", "Reads variant"),
    ("col-gq", "Qualität", "Quality"),
    ("col-hap", "Haplotyp (rs429358-rs7412)", "Haplotype (rs429358-rs7412)"),
    ("col-allele", "Allel", "Allele"),
    ("col-frags", "Fragmente", "Fragments"),
    ("table-sites", "Genotypen an den beiden Stellen", "Genotypes at the two sites"),
    ("table-phase", "Fragmente über beiden Stellen", "Fragments over both sites"),
    ("chart-reads", "Reads je Allel", "Reads per allele"),
    ("qc-depth", "Reads an beiden Stellen (kleinere Zahl)", "Reads at both sites (smaller number)"),
    ("qc-depth-req", "mindestens 8 (etwa 10x); darunter bleiben Aussagen richtig, sind aber öfter unsicher", "at least 8 (about 10x); below, calls stay right but more often uncertain"),
    ("qc-gq", "Beide Genotypen sicher", "Both genotypes certain"),
    ("qc-gq-req", "Qualität mindestens { $q }", "quality at least { $q }"),
    ("qc-other", "Reads mit dritter Base", "Reads with a third base"),
    ("qc-other-req", "höchstens 10 % der Reads; mehr deutet auf Fehler oder eine seltene Variante", "at most 10 % of the reads; more points to errors or a rare variant"),
    ("qc-mix", "Nur ein Genom (bekannte Varianten im Fenster)", "One genome only (known variants of the window)"),
    ("qc-mix-req", "Qualität der Mischungsprüfung unter { $q }; darüber zeigen die Allelverhältnisse Reads eines zweiten Genoms", "quality of the mixture test below { $q }; above, the allele counts show reads of a second genome"),
    ("qc-window", "Aussage aus dem ganzen Fenster (Chromosomen des 1000-Genomes-Panels)", "Statement from the whole window (chromosomes of the 1000 Genomes panel)"),
    ("qc-window-req", "Qualität mindestens { $q }; berechnet bei wenigen Reads oder einer Spur eines zweiten Genoms; geschätzter Anteil fremder DNA { $f } %", "quality at least { $q }; computed with few reads or a trace of a second genome; estimated share of foreign DNA { $f } %"),
    ("qc-dup", "Duplikate entfernt", "Duplicates removed"),
    ("qc-info", "zur Information", "for information"),
    ("method-text", "apoe-wgs sucht in allen Reads nach 31-meren, die im APOE-Fenster von GRCh38 (7 kb, chr19:44 904 001-44 911 000) und sonst nirgends im Genom vorkommen, und richtet jeden gefundenen Read mit einer lokalen Ausrichtung (affine Lücken, Werte wie bwa-mem) auf das Fenster aus; rs429358 und rs7412 sind dabei maskiert, damit keine Base bevorzugt wird. Duplikate (gleiche äußere Enden) zählen einmal, überlappende Mates an einer Stelle einmal. Aus den Basen mit Qualität ab 13 folgt eine gemeinsame Wahrscheinlichkeit für die zehn möglichen ε-Genotypen (Vorwissen: Häufigkeit der ε-Allele in der Bevölkerung) und daraus die Qualität (Phred). Sind beide Stellen heterozygot, entscheiden Fragmente, die beide Stellen abdecken (138 bp Abstand), zwischen ε2/ε4 und ε1/ε3; fehlen sie, entscheidet die Häufigkeit in der Bevölkerung, und das Ergebnis wird so gekennzeichnet.", "apoe-wgs looks in all reads for 31-mers that occur in the APOE window of GRCh38 (7 kb, chr19:44,904,001-44,911,000) and nowhere else in the genome, and aligns every read found to the window with a local alignment (affine gaps, scores as bwa-mem); rs429358 and rs7412 are masked, so that no base is preferred. Duplicates (same outer ends) count once, overlapping mates at a site once. The bases with quality 13 or more give one joint probability for the ten possible ε genotypes (prior: frequency of the ε alleles in the population) and from it the quality (Phred). When both sites are heterozygous, fragments that cover both sites (138 bp apart) decide between ε2/ε4 and ε1/ε3; without them the population frequency decides, and the result is marked so."),
    ("method-text-rare", "apoe-wgs sucht in allen Reads nach 31-meren, die im APOE-Fenster von GRCh38 (7 kb, chr19:44 904 001-44 911 000) und sonst nirgends im Genom vorkommen, und richtet jeden gefundenen Read mit einer lokalen Ausrichtung (affine Lücken, Werte wie bwa-mem) auf das Fenster aus; rs429358 und rs7412 sind dabei maskiert, damit keine Base bevorzugt wird. Duplikate (gleiche äußere Enden) zählen einmal, überlappende Mates an einer Stelle einmal. Aus den Basen mit Qualität ab 13 folgt eine gemeinsame Wahrscheinlichkeit für die zehn möglichen ε-Genotypen (Vorwissen: Häufigkeit der ε-Allele in der Bevölkerung) und daraus die Qualität (Phred). Sind beide Stellen heterozygot, entscheiden Fragmente, die beide Stellen abdecken (138 bp Abstand), zwischen ε2/ε4 und ε1/ε3; fehlen sie, entscheidet die Häufigkeit in der Bevölkerung, und das Ergebnis wird so gekennzeichnet. Die seltenen Varianten werden an denselben Reads gelesen, jede für sich: gefunden heißt, mindestens 2 Fragmente tragen die Variante und ein Genotyp ohne sie ist mit der Qualitätsgrenze ausgeschlossen; nicht gefunden heißt, die Reads schließen einen Träger mit derselben Grenze aus.", "apoe-wgs looks in all reads for 31-mers that occur in the APOE window of GRCh38 (7 kb, chr19:44,904,001-44,911,000) and nowhere else in the genome, and aligns every read found to the window with a local alignment (affine gaps, scores as bwa-mem); rs429358 and rs7412 are masked, so that no base is preferred. Duplicates (same outer ends) count once, overlapping mates at a site once. The bases with quality 13 or more give one joint probability for the ten possible ε genotypes (prior: frequency of the ε alleles in the population) and from it the quality (Phred). When both sites are heterozygous, fragments that cover both sites (138 bp apart) decide between ε2/ε4 and ε1/ε3; without them the population frequency decides, and the result is marked so. The rare variants are read from the same reads, each on its own: found means that at least 2 fragments carry the variant and a genotype without it is excluded at the quality threshold; not found means that the reads exclude a carrier at the same threshold."),
    ("method-with-window", "{ $text } { $window }", "{ $text } { $window }"),
    ("method-window", "Bei wenigen Reads oder einer Spur eines zweiten Genoms rechnet apoe-wgs zusätzlich mit allen Reads auf 52 bekannten Varianten des Fensters: Jedes Paar der Chromosomen aus dem phasierten 1000-Genomes-Panel (3202 Genome) ist ein Kandidat, dazu ein Anteil fremder DNA von 0 bis 40 % aus einer zweiten Person. Wie wahrscheinlich dieser Anteil ist, zeigen 113 häufige Varianten in den 60 kb rund um APOE. Sicher ist ein Ergebnis nur, wenn diese Rechnung es mit der Qualitätsgrenze trägt.", "With few reads or a trace of a second genome apoe-wgs also uses all reads on 52 known variants of the window: every pair of the chromosomes of the phased 1000 Genomes panel (3,202 genomes) is a candidate, together with a share of foreign DNA from 0 to 40 % from a second person. How likely that share is, 113 common variants in the 60 kb around APOE show. A result is certain only when this calculation carries it at the quality threshold."),
    ("method-paper", "Forschungsbericht und Software: { $link }", "Research report and software: { $link }"),
    ("val-dev", "{ $samples } Genome mit assemblierten Haplotypen (HPRC, 1000-Genomes-30x, Entwicklung): APOE-Genotyp { $right } richtig, { $wrong } falsch, { $uncertain } unsicher; bcftools { $bcf_right } richtig, { $bcf_wrong } falsch", "{ $samples } genomes with assembled haplotypes (HPRC, 1000 Genomes 30x, development): APOE genotype { $right } right, { $wrong } wrong, { $uncertain } uncertain; bcftools { $bcf_right } right, { $bcf_wrong } wrong"),
    ("val-check", "{ $samples } weitere Genome (HPRC, Prüfsatz): APOE-Genotyp { $right } richtig, { $wrong } falsch, { $uncertain } unsicher; bcftools { $bcf_right } richtig, { $bcf_wrong } falsch", "{ $samples } further genomes (HPRC, check set): APOE genotype { $right } right, { $wrong } wrong, { $uncertain } uncertain; bcftools { $bcf_right } right, { $bcf_wrong } wrong"),
    ("val-unseen", "{ $samples } ungesehene Genome (HGSVC3-Assemblies, 1000-Genomes-30x), einmal mit eingefrorener Version gemessen: { $right } richtig, { $wrong } falsch, { $uncertain } unsicher; bcftools { $bcf_right } richtig, { $bcf_wrong } falsch", "{ $samples } unseen genomes (HGSVC3 assemblies, 1000 Genomes 30x), measured once with a frozen version: { $right } right, { $wrong } wrong, { $uncertain } uncertain; bcftools { $bcf_right } right, { $bcf_wrong } wrong"),
    ("val-rare", "Seltene Varianten bei 30x: { $real_found } von { $real } echten Trägern (HPRC) und { $sim_found } von { $sim } simulierten Trägern gefunden; an { $nc } Stellen von Nicht-Trägern { $nc_wrong } fälschlich gefunden", "Rare variants at 30x: { $real_found } of { $real } real carriers (HPRC) and { $sim_found } of { $sim } simulated carriers found; { $nc_wrong } wrongly found at { $nc } sites of non-carriers"),
    ("val-depth15", "Die { $samples } HPRC-Genome auf 15x ausgedünnt: { $right } richtig, { $wrong } falsch, { $uncertain } unsicher; bcftools { $bcf_right } richtig, { $bcf_wrong } falsch", "The { $samples } HPRC genomes thinned to 15x: { $right } right, { $wrong } wrong, { $uncertain } uncertain; bcftools { $bcf_right } right, { $bcf_wrong } wrong"),
    ("val-depth5", "Auf 5x ausgedünnt: { $right } richtig, { $wrong } falsch, { $uncertain } unsicher (zu wenige Reads für eine sichere Aussage); bcftools { $bcf_right } richtig, { $bcf_wrong } falsch", "Thinned to 5x: { $right } right, { $wrong } wrong, { $uncertain } uncertain (too few reads for a certain call); bcftools { $bcf_right } right, { $bcf_wrong } wrong"),
    ("val-depth10", "Auf 10x ausgedünnt: { $right } richtig, { $wrong } falsch, { $uncertain } unsicher; bcftools { $bcf_right } richtig, { $bcf_wrong } falsch", "Thinned to 10x: { $right } right, { $wrong } wrong, { $uncertain } uncertain; bcftools { $bcf_right } right, { $bcf_wrong } wrong"),
    ("limit-two-sites", "apoe-wgs liest nur rs429358 und rs7412. Seltene weitere Varianten in APOE (z. B. Christchurch R136S, APOE3-Jacksonville) werden nicht bestimmt.", "apoe-wgs reads only rs429358 and rs7412. Rare further variants in APOE (e.g. Christchurch R136S, APOE3-Jacksonville) are not determined."),
    ("limit-seven-sites", "apoe-wgs liest rs429358, rs7412 und { $n } seltene Varianten ({ $list }). Andere seltene Varianten in APOE, Deletionen und Kopienzahländerungen werden nicht bestimmt.", "apoe-wgs reads rs429358, rs7412 and { $n } rare variants ({ $list }). Other rare variants in APOE, deletions and copy number changes are not determined."),
    ("limit-sites-del", "apoe-wgs liest rs429358, rs7412 und { $n } seltene Varianten ({ $list }). Andere seltene Varianten in APOE, andere Deletionen und Kopienzahländerungen werden nicht bestimmt.", "apoe-wgs reads rs429358, rs7412 and { $n } rare variants ({ $list }). Other rare variants in APOE, other deletions and copy number changes are not determined."),
    ("mean-del", "Leu149del (Leu167del) ist eine Deletion von drei Basen, durch die eine Aminosäure fehlt. Sie ist in Studien als Ursache einer autosomal-dominanten Hypercholesterinämie beschrieben. Ein Fund aus diesem Forschungswerkzeug ist kein Befund; er gehört in einem Labor bestätigt.", "Leu149del (Leu167del) is a deletion of three bases that removes one amino acid. Studies describe it as a cause of autosomal dominant hypercholesterolaemia. A finding from this research tool is not a diagnosis; it should be confirmed by a laboratory."),
    ("mean-e7", "Glu244Lys und Glu245Lys liegen zusammen auf einem Chromosom und bilden das Allel ε7, das vor allem in Ostasien vorkommt und in Studien mit erhöhten Blutfetten beschrieben ist. Dass beide auf demselben Chromosom liegen, bestimmt apoe-wgs nicht.", "Glu244Lys and Glu245Lys lie together on one chromosome and form the allele ε7, which is found mostly in East Asia and is described with raised blood lipids in studies. apoe-wgs does not determine that both lie on the same chromosome."),
    ("table-promoter", "Promotor-Varianten von APOE", "Promoter variants of APOE"),
    ("mean-promoter", "Die drei Promotor-Varianten (-491, -427, -219) liegen vor dem Gen und beeinflussen in Studien, wie stark APOE abgelesen wird. Ob sie das Alzheimer-Risiko unabhängig von ε4 verändern, ist umstritten; apoe-wgs nennt nur den Genotyp.", "The three promoter variants (-491, -427, -219) lie in front of the gene and in studies influence how strongly APOE is transcribed. Whether they change the risk of Alzheimer disease independently of ε4 is debated; apoe-wgs states the genotype only."),
    ("table-rare", "Seltene Varianten in APOE", "Rare variants in APOE"),
    ("col-variant", "Variante", "Variant"),
    ("col-rsid", "rs-Nummer", "rs number"),
    ("col-status", "Ergebnis", "Result"),
    ("rare-found", "gefunden", "found"),
    ("rare-not_found", "nicht gefunden", "not found"),
    ("rare-uncertain", "unsicher (zu wenige Reads)", "uncertain (too few reads)"),
    ("rare-not_covered", "keine Reads", "no reads"),
    ("rare-none", "Seltene Varianten: keine der { $n } geprüften gefunden.", "Rare variants: none of the { $n } checked was found."),
    ("rare-some", "Seltene Variante gefunden: { $list }.", "Rare variant found: { $list }."),
    ("rare-open", "Seltene Varianten: { $m } von { $n } nicht beurteilbar (zu wenige Reads): { $list }.", "Rare variants: { $m } of { $n } could not be judged (too few reads): { $list }."),
    ("mean-rare", "Eine gefundene seltene Variante kann die Wirkung des ε-Allels verändern, auf dem sie liegt (für Arg136Ser, Val236Glu und Arg251Gly ist in Studien ein geringeres Alzheimer-Risiko beschrieben). Die üblichen Risikoangaben zum ε-Genotyp gelten dann nicht ohne Weiteres; auf welchem Chromosom die Variante liegt, bestimmt apoe-wgs nicht.", "A rare variant that was found can change the effect of the ε allele it lies on (for Arg136Ser, Val236Glu and Arg251Gly studies describe a lower risk of Alzheimer disease). The usual risk statements for the ε genotype then do not simply apply; apoe-wgs does not determine on which chromosome the variant lies."),
    ("limit-gc", "Exon 4 von APOE ist sehr GC-reich (etwa 75 %); kurze Reads decken es oft schwächer ab als den Rest des Genoms.", "Exon 4 of APOE is very GC-rich (about 75 %); short reads often cover it less than the rest of the genome."),
    ("limit-short", "Für kurze Reads gebaut (bis 1000 Basen); Long Reads werden nicht ausgerichtet.", "Built for short reads (up to 1000 bases); long reads are not aligned."),
    ("limit-low-depth", "Die Zahl der Reads an einer Stelle liegt unter dem geprüften Bereich; das Ergebnis ist unsicherer als angegeben.", "The number of reads at a site lies below the validated range; the result is less certain than stated."),
    ("limit-uncertain", "Der Genotyp dieser Probe ist unsicher; Grund: { $why }.", "The genotype of this sample is uncertain; reason: { $why }."),
    ("why-low_genotype_quality", "zu wenige oder widersprüchliche Reads an einer Stelle", "too few or conflicting reads at a site"),
    ("why-low_phase_quality", "die Phase der beiden heterozygoten Stellen ist nicht sicher", "the phase of the two heterozygous sites is not certain"),
    ("why-allele_imbalance", "die beiden Allele einer heterozygoten Stelle sind zu ungleich verteilt für ein einzelnes Genom (möglich: Fremd-DNA in der Probe)", "the two alleles of a heterozygous site are too unequal for a single genome (possibly foreign DNA in the sample)"),
    ("why-mixture", "bekannte Varianten im APOE-Fenster passen nicht zu zwei gleich häufigen Chromosomen einer Person, und ohne diese Annahme ist der Genotyp nicht sicher (möglich: Fremd-DNA in der Probe oder ein Chromosom, das in einem Teil der Zellen verloren oder verdoppelt ist)", "known variants of the APOE window do not fit two equally frequent chromosomes of one person, and without this assumption the genotype is not certain (possible: foreign DNA in the sample, or a chromosome lost or doubled in part of the cells)"),
    ("why-no_reads", "keine Reads an einer Stelle", "no reads at a site"),
    ("limit-population", "Die Phase dieser Probe folgt aus der Häufigkeit in der Bevölkerung, nicht aus den Reads.", "The phase of this sample follows from the population frequency, not from the reads."),
];

fn tx(key: &str, args: Value) -> Value {
    if args.as_object().map_or(true, |m| m.is_empty()) { json!({"key": key}) } else { json!({"key": key, "args": args}) }
}

/// all messages of one language in Fluent syntax
pub fn ftl(de: bool) -> String {
    MSG.iter().map(|(k, d, e)| format!("{k} = {}\n", if de { d } else { e })).collect()
}

/// a message with its arguments, from the Fluent text of the part (one line per message)
pub fn resolve(ftl: &str, t: &Value) -> String {
    let key = t["key"].as_str().unwrap_or("");
    let Some(mut s) = ftl.lines().find_map(|l| l.strip_prefix(key).and_then(|r| r.strip_prefix(" = ")).map(|x| x.to_string())) else {
        return format!("[{key}]");
    };
    if let Some(args) = t["args"].as_object() {
        for (k, v) in args {
            let v = if v.is_object() { resolve(ftl, v) } else { v.as_str().map(|x| x.to_string()).unwrap_or_else(|| v.to_string()) };
            s = s.replace(&format!("{{ ${k} }}"), &v);
        }
    }
    s
}

fn s(v: &Value) -> String {
    v.as_str().unwrap_or("").to_string()
}

fn u(v: &Value) -> u64 {
    v.as_u64().unwrap_or(0)
}

/// "e3/e4" as written for people: "ε3/ε4"
pub fn eps(d: &str) -> String {
    d.replace('e', "ε")
}

pub fn crc(bytes: &[u8]) -> String {
    let mut c = flate2::Crc::new();
    c.update(bytes);
    format!("{:08x}", c.sum())
}

/// the header of the run log next to the result, when there is one, and its last time stamp
pub fn log_info(prefix: &str) -> (Option<Value>, Option<f64>) {
    let Ok(t) = std::fs::read_to_string(format!("{prefix}.log.jsonl")) else { return (None, None) };
    let ev: Vec<Value> = t.lines().filter_map(|l| serde_json::from_str(l).ok()).collect();
    let head = ev.iter().find(|e| e["kind"] == "header").cloned();
    let end = ev.iter().filter_map(|e| e["t"].as_f64()).fold(None, |a: Option<f64>, x| Some(a.map_or(x, |a| a.max(x))));
    (head, end)
}

/// read PREFIX.json and check that it is an apoe-wgs result
pub fn load(prefix: &str) -> Result<(Vec<u8>, Value), String> {
    let raw = std::fs::read(format!("{prefix}.json")).map_err(|e| format!("{prefix}.json: {e}"))?;
    let rep: Value = serde_json::from_slice(&raw).map_err(|e| format!("{prefix}.json: {e}"))?;
    if rep["schema"] != "genome.apoe.v1" {
        return Err(format!("{prefix}.json is not an apoe-wgs result"));
    }
    Ok((raw, rep))
}

/// the report part from the result `PREFIX.json` (read from `prefix`)
pub fn build(prefix: &str) -> Result<Value, String> {
    let (raw, rep) = load(prefix)?;
    let empty = vec![];
    let sites = rep["sites"].as_array().unwrap_or(&empty);
    let ap = &rep["apoe"];
    let ph = &rep["phase"];
    let sample = std::path::Path::new(prefix).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let file = format!("{sample}.json");
    let (head_log, runtime) = log_info(prefix);
    let head = json!({
        "title": tx("title", json!({})),
        "tool": "apoe-wgs",
        "version": rep["version"],
        "commit": head_log.as_ref().map(|h| h["commit"].clone()).unwrap_or(json!(option_env!("APOE_WGS_COMMIT"))),
        "sample": sample,
        "inputs": head_log.as_ref().map(|h| h["inputs"].clone()).unwrap_or(json!([])),
        "assembly": rep["assembly"],
        "data": [{"name": "GRCh38 APOE window chr19:44904001-44911000 (= GRCh37 19:45407258-45414257)", "version": "built in"}],
        "runtime_s": runtime.map(|t| (t * 10.0).round() / 10.0),
        "result": {"file": file, "schema": rep["schema"], "crc32": crc(&raw)},
        "notice": tx("ruo", json!({})),
    });
    let called = s(&ap["call"]) != "uncertain";
    let best = s(&ap["best"]);
    let q = u(&ap["quality"]);
    let mut findings = vec![json!({"id": "apoe",
        "text": if called { tx("dip", json!({"dip": eps(&best), "q": q})) } else { tx("dip-u", json!({"dip": eps(&best), "q": q, "need": crate::call::min_gq()})) },
        "certainty": {"level": if called { "certain" } else { "none" }}, "source": {"file": file, "path": "apoe"}})];
    // the number of e4 alleles (absent in a result written with APOE_E4COUNT=0)
    if let Some(e) = rep.get("e4").filter(|e| e.is_object()) {
        let sure = e["count"].is_u64();
        findings.push(json!({"id": "e4", "text": if sure { tx("e4", json!({"n": u(&e["best"]), "q": u(&e["quality"])})) } else { tx("e4-u", json!({"n": u(&e["best"]), "q": u(&e["quality"]), "need": crate::call::min_gq()})) },
            "certainty": {"level": if sure { "certain" } else { "none" }}, "source": {"file": file, "path": "e4"}}));
    }
    for (i, x) in sites.iter().enumerate() {
        let gt = s(&x["genotype"]);
        findings.push(json!({"id": s(&x["id"]), "text": tx("site", json!({"id": s(&x["id"]), "change": crate::db::SITES[i].change, "gt": if gt == "uncertain" { format!("{} ?", s(&x["best"])) } else { gt.clone() },
            "n": u(&x["depth"]), "ref": u(&x["ref_count"]), "rb": s(&x["ref_base"]), "alt": u(&x["alt_count"]), "ab": s(&x["alt_base"]), "gq": u(&x["gq"])})),
            "certainty": {"level": if gt == "uncertain" { "none" } else { "certain" }}, "source": {"file": file, "path": format!("sites[{i}]")}}));
    }
    // rare variants (absent in a result written with APOE_RARE=0)
    let rare = rep["rare_variants"].as_array().unwrap_or(&empty);
    let rare_found: Vec<&Value> = rare.iter().filter(|x| x["status"] == "found").collect();
    let rare_open: Vec<&Value> = rare.iter().filter(|x| x["status"] == "uncertain" || x["status"] == "not_covered").collect();
    let names = |v: &[&Value], gt: bool| v.iter().map(|x| if gt { format!("{} ({}, {})", s(&x["name"]), s(&x["id"]), s(&x["best"])) } else { s(&x["name"]) }).collect::<Vec<_>>().join(", ");
    if !rare.is_empty() {
        if rare_found.is_empty() && rare_open.is_empty() {
            findings.push(json!({"id": "rare", "text": tx("rare-none", json!({"n": rare.len()})), "certainty": {"level": "certain"}, "source": {"file": file, "path": "rare_variants"}}));
        }
        if !rare_found.is_empty() {
            findings.push(json!({"id": "rare", "text": tx("rare-some", json!({"list": names(&rare_found, true)})), "certainty": {"level": "certain"}, "source": {"file": file, "path": "rare_variants"}}));
        }
        if !rare_open.is_empty() {
            findings.push(json!({"id": "rare_open", "text": tx("rare-open", json!({"m": rare_open.len(), "n": rare.len(), "list": names(&rare_open, false)})), "certainty": {"level": "none"}, "source": {"file": file, "path": "rare_variants"}}));
        }
    }
    let span = u(&ph["tt"]) + u(&ph["tc"]) + u(&ph["cc"]) + u(&ph["ct"]);
    let other = ap["alternative"].as_str().map(eps).unwrap_or_default();
    let phase_text = match ph["decided_by"].as_str() {
        Some("reads") => tx("phase-reads", json!({"n": span, "dip": eps(&best), "other": other, "q": u(&ph["quality"])})),
        Some("reads_and_population") => tx("phase-both", json!({"n": span, "dip": eps(&best), "other": other, "q": u(&ph["quality"])})),
        Some(_) => tx("phase-pop", json!({"n": span, "dip": eps(&best), "other": other})),
        None => tx("phase-none", json!({})),
    };
    findings.push(json!({"id": "phase", "text": phase_text, "certainty": {"level": match ph["decided_by"].as_str() { Some("reads") | Some("reads_and_population") | None => "certain", _ => "partial" }}, "source": {"file": file, "path": "phase"}}));

    let col = |ks: &[&str]| ks.iter().map(|k| tx(k, json!({}))).collect::<Vec<_>>();
    let srows: Vec<Value> = sites
        .iter()
        .enumerate()
        .map(|(i, x)| json!([x["id"], x["pos_grch38"], crate::db::SITES[i].change, if s(&x["genotype"]) == "uncertain" { format!("{} ?", s(&x["best"])) } else { s(&x["genotype"]) }, x["depth"], x["ref_count"], x["alt_count"], x["gq"]]))
        .collect();
    let prows = vec![json!(["T-T", "ε2", ph["tt"]]), json!(["T-C", "ε3", ph["tc"]]), json!(["C-C", "ε4", ph["cc"]]), json!(["C-T", "ε1", ph["ct"]])];
    // the deletion in the table: "ref" and "del" instead of the VCF-like alleles GCTC and G, and its
    // name without the second numbering (the column "change" shows p.Leu167del), so the table keeps its width
    let gt_shown = |x: &Value| -> String {
        let b = s(&x["best"]);
        if s(&x["id"]) != crate::db::RARE[crate::db::RARE_DEL].id {
            return b;
        }
        let (r, a) = crate::db::rare_alleles(crate::db::RARE_DEL);
        b.split('/').map(|al| if al == r { "ref" } else if al == a { "del" } else { al }).collect::<Vec<_>>().join("/")
    };
    let rrows: Vec<Value> = rare.iter().map(|x| json!([s(&x["name"]).split(" (Leu167del)").next().unwrap_or(""), x["id"], x["change"], tx(&format!("rare-{}", s(&x["status"])), json!({})), gt_shown(x), x["depth"], x["ref_count"], x["alt_count"], x["gq"]])).collect();
    let mut results = json!([
        {"id": "sites", "kind": "table", "title": tx("table-sites", json!({})), "columns": col(&["col-site", "col-pos", "col-change", "col-gt", "col-depth", "col-ref", "col-alt", "col-gq"]), "rows": srows},
        {"id": "phase", "kind": "table", "title": tx("table-phase", json!({})), "columns": col(&["col-hap", "col-allele", "col-frags"]), "rows": prows},
        {"id": "reads", "kind": "chart", "title": tx("chart-reads", json!({})), "chart": {"type": "stacked_bar",
            "x": {"label": tx("col-depth", json!({})), "values": sites.iter().map(|x| json!([x["ref_count"], x["alt_count"], x["other_count"]])).collect::<Vec<_>>()},
            "y": {"label": tx("col-site", json!({})), "values": sites.iter().map(|x| x["id"].clone()).collect::<Vec<_>>()}}},
    ]);

    if !rare.is_empty() {
        let t = json!({"id": "rare", "kind": "table", "title": tx("table-rare", json!({})), "columns": col(&["col-variant", "col-rsid", "col-change", "col-status", "col-gt", "col-depth", "col-ref", "col-alt", "col-gq"]), "rows": rrows});
        results.as_array_mut().unwrap().insert(1, t);
    }
    // promoter variants (absent in a result written with APOE_PROMOTER=0 or APOE_MIXTURE=0)
    let promoter = rep["promoter"].as_array().unwrap_or(&empty);
    if !promoter.is_empty() {
        let rows: Vec<Value> = promoter.iter().map(|x| json!([x["name"], x["id"], x["pos_grch38"], if s(&x["genotype"]) == "uncertain" { format!("{} ?", s(&x["best"])) } else { s(&x["genotype"]) }, x["depth"], x["ref_count"], x["alt_count"], x["gq"]])).collect();
        let t = json!({"id": "promoter", "kind": "table", "title": tx("table-promoter", json!({})), "columns": col(&["col-variant", "col-rsid", "col-pos", "col-gt", "col-depth", "col-ref", "col-alt", "col-gq"]), "rows": rows});
        let at = if rare.is_empty() { 1 } else { 2 };
        results.as_array_mut().unwrap().insert(at, t);
    }
    let mind = sites.iter().map(|x| u(&x["depth"])).min().unwrap_or(0);
    let gq_ok = sites.iter().all(|x| s(&x["genotype"]) != "uncertain");
    let oth = sites.iter().map(|x| u(&x["other_count"])).sum::<u64>();
    let all = sites.iter().map(|x| u(&x["depth"])).sum::<u64>().max(1);
    let mut quality = vec![
        json!({"id": "depth", "label": tx("qc-depth", json!({})), "value": mind, "ok": mind >= MIN_DEPTH, "requirement": tx("qc-depth-req", json!({}))}),
        json!({"id": "genotypes", "label": tx("qc-gq", json!({})), "value": gq_ok, "ok": gq_ok, "requirement": tx("qc-gq-req", json!({"q": crate::call::min_gq()}))}),
        json!({"id": "third_base", "label": tx("qc-other", json!({})), "value": oth, "ok": oth * 10 <= all, "requirement": tx("qc-other-req", json!({}))}),
        json!({"id": "duplicates", "label": tx("qc-dup", json!({})), "value": rep["fragments"]["duplicates"], "ok": Value::Null, "requirement": tx("qc-info", json!({}))}),
    ];
    if rep["mixture"].is_object() {
        // absent in a result written with APOE_MIXTURE=0
        quality.insert(3, json!({"id": "mixture", "label": tx("qc-mix", json!({})), "value": rep["mixture"]["quality"], "ok": u(&rep["mixture"]["quality"]) < crate::call::min_gq() as u64, "requirement": tx("qc-mix-req", json!({"q": crate::call::min_gq()}))}));
    }
    if rep["haplotypes"].is_object() {
        // only when the whole window was needed
        let h = &rep["haplotypes"];
        let share = (h["foreign_fraction"].as_f64().unwrap_or(0.0) * 100.0).round() as u64;
        quality.insert(4.min(quality.len()), json!({"id": "window", "label": tx("qc-window", json!({})), "value": h["quality"], "ok": s(&h["decision"]) != "uncertain", "requirement": tx("qc-window-req", json!({"q": crate::call::min_gq(), "f": share}))}));
    }
    let all_ok = quality.iter().all(|q| q["ok"].as_bool() != Some(false));
    let mut validation: Vec<Value> = VALIDATION
        .iter()
        .map(|v| json!({"id": v.id, "text": tx(&format!("val-{}", v.id), json!({"samples": v.samples, "right": v.right, "wrong": v.wrong, "uncertain": v.uncertain, "bcf_right": v.bcf_right, "bcf_wrong": v.bcf_wrong})), "source": format!("validation/results/{}.txt", v.id)}))
        .collect();
    if !rare.is_empty() {
        validation.push(json!({"id": "rare", "text": tx("val-rare", json!({"real": RARE_REAL.0, "real_found": RARE_REAL.1, "sim": RARE_SIM.0, "sim_found": RARE_SIM.1, "nc": RARE_NON_CARRIER.0, "nc_wrong": RARE_NON_CARRIER.1})), "source": "validation/results/rare_30x.txt, validation/results/sim_rare/30x.txt"}));
    }
    let has_del = rare.iter().any(|x| s(&x["id"]) == crate::db::RARE[crate::db::RARE_DEL].id);
    let mut limits: Vec<Value> = [if rare.is_empty() { "limit-two-sites" } else if has_del { "limit-sites-del" } else { "limit-seven-sites" }, "limit-gc", "limit-short"].iter().map(|k| json!({"text": if *k == "limit-seven-sites" || *k == "limit-sites-del" { tx(k, json!({"n": rare.len(), "list": rare.iter().map(|x| s(&x["name"])).collect::<Vec<_>>().join(", ")})) } else { tx(k, json!({})) }, "sample": false})).collect();
    if mind < MIN_DEPTH {
        limits.push(json!({"text": tx("limit-low-depth", json!({})), "sample": true}));
    }
    if !called {
        limits.push(json!({"text": tx("limit-uncertain", json!({"why": tx(&format!("why-{}", s(&ap["note_key"])), json!({}))})), "sample": true}));
    }
    if ph["decided_by"] == "population" {
        limits.push(json!({"text": tx("limit-population", json!({})), "sample": true}));
    }
    // meaning: the context statements for the alleles of the most likely genotype
    let mut meaning = vec![];
    for (a, k) in [("e4", "mean-e4"), ("e2", "mean-e2"), ("e1", "mean-e1")] {
        if best.contains(a) {
            meaning.push(tx(k, json!({})));
        }
    }
    if !rare_found.is_empty() {
        meaning.push(tx("mean-rare", json!({})));
        if rare_found.iter().any(|x| s(&x["name"]).contains("ε7")) {
            meaning.push(tx("mean-e7", json!({})));
        }
        if rare_found.iter().any(|x| s(&x["id"]) == crate::db::RARE[crate::db::RARE_DEL].id) {
            meaning.push(tx("mean-del", json!({})));
        }
    }
    if best == "e3/e3" {
        meaning.push(tx("mean-e3", json!({})));
    }
    if !promoter.is_empty() {
        meaning.push(tx("mean-promoter", json!({})));
    }
    meaning.push(tx("mean-bound", json!({})));
    let tool_ref = if DOI.is_empty() {
        json!({"id": "apoe-wgs", "apa": format!("Jungwirth, P. (2026). apoe-wgs: APOE genotype from whole-genome sequencing (Version {}) [Computer software].", s(&rep["version"])), "url": REPO})
    } else {
        json!({"id": "apoe-wgs", "apa": format!("Jungwirth, P. (2026). apoe-wgs: APOE genotype from whole-genome sequencing (Version {}) [Computer software]. Zenodo.", s(&rep["version"])), "doi": DOI})
    };
    let mut refs = vec![
        tool_ref,
        json!({"id": "farrer1997", "apa": "Farrer, L. A., Cupples, L. A., Haines, J. L., et al. (1997). Effects of age, sex, and ethnicity on the association between apolipoprotein E genotype and Alzheimer disease: a meta-analysis. JAMA, 278(16), 1349–1356.", "doi": "10.1001/jama.1997.03550160069041"}),
        json!({"id": "belloy2023", "apa": "Belloy, M. E., Andrews, S. J., Le Guen, Y., et al. (2023). APOE genotype and Alzheimer disease risk across age, sex, and population ancestry. JAMA Neurology, 80(12), 1284–1294.", "doi": "10.1001/jamaneurol.2023.3599"}),
        json!({"id": "mahley2016", "apa": "Mahley, R. W. (2016). Apolipoprotein E: from cardiovascular disease to neurodegenerative disorders. Journal of Molecular Medicine, 94(7), 739–746.", "doi": "10.1007/s00109-016-1427-y"}),
        json!({"id": "bcftools", "apa": "Danecek, P., Bonfield, J. K., Liddle, J., et al. (2021). Twelve years of SAMtools and BCFtools. GigaScience, 10(2), giab008.", "doi": "10.1093/gigascience/giab008"}),
        json!({"id": "hprc", "apa": "Liao, W.-W., Asri, M., Ebler, J., et al. (2023). A draft human pangenome reference. Nature, 617, 312–324.", "doi": "10.1038/s41586-023-05896-x"}),
        json!({"id": "kg30x", "apa": "Byrska-Bishop, M., Evani, U. S., Zhao, X., et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. Cell, 185(18), 3426–3440.", "doi": "10.1016/j.cell.2022.08.004"}),
    ];
    if !rare.is_empty() {
        refs.push(json!({"id": "leguen2022", "apa": "Le Guen, Y., Belloy, M. E., Grenier-Boley, B., et al. (2022). Association of rare APOE missense variants V236E and R251G with risk of Alzheimer disease. JAMA Neurology, 79(7), 652–663.", "doi": "10.1001/jamaneurol.2022.1166"}));
        refs.push(json!({"id": "arboleda2019", "apa": "Arboleda-Velasquez, J. F., Lopera, F., O'Hare, M., et al. (2019). Resistance to autosomal dominant Alzheimer's disease in an APOE3 Christchurch homozygote: a case report. Nature Medicine, 25, 1680–1683.", "doi": "10.1038/s41591-019-0611-3"}));
    }
    let link = if DOI.is_empty() { REPO.to_string() } else { format!("https://doi.org/{DOI}") };
    let mut part = Map::new();
    part.insert("schema".into(), json!(SCHEMA));
    part.insert("head".into(), head);
    part.insert("findings".into(), json!(findings));
    part.insert("results".into(), results);
    part.insert("quality".into(), json!({"ok": all_ok, "items": quality}));
    part.insert("meaning".into(), json!(meaning));
    let mut method = tx(if rare.is_empty() { "method-text" } else { "method-text-rare" }, json!({}));
    if rep["haplotypes"].is_object() {
        method = tx("method-with-window", json!({"text": method, "window": tx("method-window", json!({}))}));
    }
    part.insert("method".into(), json!({"text": method, "paper": {"text": tx("method-paper", json!({"link": link})), "doi": DOI, "url": REPO}}));
    part.insert("validation".into(), json!(validation));
    part.insert("limits".into(), json!(limits));
    part.insert("references".into(), json!(refs));
    part.insert("messages".into(), json!({"de": ftl(true), "en": ftl(false)}));
    let body = serde_json::to_string(&Value::Object(part.clone())).unwrap();
    part.insert("checksum".into(), json!({"algorithm": "crc32", "scope": "the part as compact JSON without this field", "value": crc(body.as_bytes())}));
    Ok(Value::Object(part))
}

/// write `PREFIX.report.json`
pub fn write(prefix: &str) -> Result<String, String> {
    let part = build(prefix)?;
    let out = format!("{prefix}.report.json");
    std::fs::write(&out, serde_json::to_string_pretty(&part).unwrap() + "\n").map_err(|e| format!("{out}: {e}"))?;
    Ok(out)
}

fn cell(v: &Value, r: &dyn Fn(&Value) -> String) -> String {
    if v.is_object() {
        r(v)
    } else if v.is_null() {
        "-".into()
    } else {
        v.as_str().map(|s| s.to_string()).unwrap_or_else(|| v.to_string())
    }
}

/// the part as plain text in one language (what a report shows, without layout)
pub fn text(part: &Value, de: bool) -> String {
    let m = s(&part["messages"][if de { "de" } else { "en" }]);
    let r = |t: &Value| resolve(&m, t);
    let h = &part["head"];
    let mut o = format!("{} · {} · apoe-wgs {} ({})\n{}\n", r(&h["title"]), s(&h["sample"]), s(&h["version"]), s(&h["commit"]), r(&h["notice"]));
    let empty = vec![];
    let list = |v: &Value| v.as_array().unwrap_or(&empty).clone();
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-findings"}))));
    for f in list(&part["findings"]) {
        o.push_str(&format!("- {}\n", r(&f["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-results"}))));
    for x in list(&part["results"]) {
        match x["kind"].as_str() {
            Some("table") => {
                o.push_str(&format!("{}\n  {}\n", r(&x["title"]), list(&x["columns"]).iter().map(|c| r(c)).collect::<Vec<_>>().join(" | ")));
                for row in list(&x["rows"]) {
                    o.push_str(&format!("  {}\n", list(&row).iter().map(|v| cell(v, &r)).collect::<Vec<_>>().join(" | ")));
                }
            }
            Some("chart") => o.push_str(&format!("{}: {}\n", r(&x["title"]), list(&x["chart"]["x"]["values"]).iter().map(|v| v.to_string()).collect::<Vec<_>>().join(" / "))),
            _ => {}
        }
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-quality"}))));
    for q in list(&part["quality"]["items"]) {
        let mark = match q["ok"].as_bool() { Some(true) => "ok", Some(false) => "!!", None => "  " };
        o.push_str(&format!("{mark} {}: {} ({})\n", r(&q["label"]), cell(&q["value"], &r), r(&q["requirement"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-meaning"}))));
    for x in list(&part["meaning"]) {
        o.push_str(&format!("- {}\n", r(&x)));
    }
    o.push_str(&format!("\n{}\n{}\n{}\n", r(&json!({"key": "sec-method"})), r(&part["method"]["text"]), r(&part["method"]["paper"]["text"])));
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-validation"}))));
    for v in list(&part["validation"]) {
        o.push_str(&format!("- {}\n", r(&v["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-limits"}))));
    for l in list(&part["limits"]) {
        o.push_str(&format!("- {}\n", r(&l["text"])));
    }
    o.push_str(&format!("\n{}\n", r(&json!({"key": "sec-references"}))));
    for x in list(&part["references"]) {
        let link = x["doi"].as_str().map(|d| format!("https://doi.org/{d}")).unwrap_or_else(|| s(&x["url"]));
        o.push_str(&format!("- {} {link}\n", s(&x["apa"])));
    }
    o
}

/// `apoe-wgs report PREFIX.json [--text de|en]`
pub fn run(a: &[String]) {
    let Some(j) = a.first() else { crate::errors::fail("AW-E001", "usage: apoe-wgs report PREFIX.json [--text de|en]") };
    let prefix = j.strip_suffix(".json").unwrap_or(j);
    if !std::path::Path::new(&format!("{prefix}.json")).is_file() {
        crate::errors::fail("AW-E021", &format!("{prefix}.json not found"));
    }
    let out = write(prefix).unwrap_or_else(|e| if e.contains("not an apoe-wgs") || e.contains(".json:") { crate::errors::fail("AW-E021", &e) } else { crate::errors::fail("AW-E020", &e) });
    match a.iter().position(|x| x == "--text") {
        Some(i) => {
            let part: Value = serde_json::from_str(&std::fs::read_to_string(&out).unwrap()).unwrap();
            print!("{}", text(&part, a.get(i + 1).map_or(false, |l| l == "de")));
        }
        None => eprintln!("[report] wrote {out}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn vars(s: &str) -> Vec<String> {
        let mut v: Vec<String> = s.match_indices("{ $").map(|(i, _)| s[i + 3..].split(' ').next().unwrap().to_string()).collect();
        v.sort();
        v
    }

    /// both languages have every message with the same arguments
    #[test]
    fn messages_complete() {
        let mut seen = std::collections::HashSet::new();
        for (k, d, e) in MSG {
            assert!(seen.insert(*k), "{k} twice");
            assert_eq!(vars(d), vars(e), "{k}: arguments differ between German and English");
            assert!(!d.is_empty() && !e.is_empty());
        }
    }

    fn field<'a>(line: &'a str, name: &str) -> &'a str {
        line.split('\t').find_map(|x| x.strip_prefix(name)).unwrap_or_else(|| panic!("{name} missing in {line}")).trim()
    }

    /// the validation numbers are those of validation/results/<id>.txt
    #[test]
    fn validation_numbers() {
        let root = env!("CARGO_MANIFEST_DIR");
        for v in &VALIDATION {
            let t = std::fs::read_to_string(format!("{root}/validation/results/{}.txt", v.id)).unwrap();
            let line = |p: &str| t.lines().find(|l| l.starts_with(p)).unwrap_or_else(|| panic!("{p} missing in {}", v.id));
            let n = |x: &str| x.parse::<u64>().unwrap();
            let a = line("apoe-wgs\t");
            assert_eq!((n(field(a, "n ")), n(field(a, "right ")), n(field(a, "wrong ")), n(field(a, "uncertain "))), (v.samples, v.right, v.wrong, v.uncertain), "{}", v.id);
            let b = line("bcftools\t");
            assert_eq!((n(field(b, "right ")), n(field(b, "wrong "))), (v.bcf_right, v.bcf_wrong), "{}", v.id);
        }
    }

    /// the rare-variant numbers of the page and the README table are those of validation/results
    #[test]
    fn rare_numbers() {
        let root = env!("CARGO_MANIFEST_DIR");
        let n = |x: &str| x.parse::<u64>().unwrap();
        let all = |f: &str| std::fs::read_to_string(format!("{root}/validation/results/{f}.txt")).unwrap().lines().find(|l| l.starts_with("all\t")).unwrap().to_string();
        let (a, b) = (all("rare_30x"), all("sim_rare/30x"));
        assert_eq!((n(field(&a, "carriers ")), n(field(&a, "found "))), RARE_REAL);
        assert_eq!((n(field(&b, "carriers ")), n(field(&b, "found "))), RARE_SIM);
        assert_eq!((n(field(&a, "non_carriers ")) + n(field(&b, "non_carriers ")), n(field(&a, "wrongly_found ")) + n(field(&b, "wrongly_found "))), RARE_NON_CARRIER);
        let r = std::fs::read_to_string(format!("{root}/README.md")).unwrap().replace("\r\n", "\n");
        for d in ["30x", "15x", "10x", "5x"] {
            for (set, f) in [("HPRC", format!("rare_{d}")), ("simulated", format!("sim_rare/{d}"))] {
                let l = all(&f);
                let want = format!("| {set} | {d} | {} | {} | {} | {} | {} | {} |", field(&l, "carriers "), field(&l, "found "), field(&l, "uncertain "), field(&l, "missed "), field(&l, "non_carriers "), field(&l, "wrongly_found "));
                assert!(r.contains(&want), "README lacks {want:?}");
            }
        }
        let l = all("rare_panel");
        let want = format!("| 1000 Genomes panel | 30x | {} | {} | {} | {} | {} | {} |", field(&l, "carriers "), field(&l, "found "), field(&l, "uncertain "), field(&l, "missed "), field(&l, "non_carriers "), field(&l, "wrongly_found "));
        assert!(r.contains(&want) && r.contains("found all 61 at 30x"), "README lacks {want:?}");
    }

    /// the trio table of the README is validation/results/trios-frozen-2.txt
    #[test]
    fn readme_trios() {
        let root = env!("CARGO_MANIFEST_DIR");
        let t = std::fs::read_to_string(format!("{root}/validation/results/trios-frozen-2.txt")).unwrap();
        let r = std::fs::read_to_string(format!("{root}/README.md")).unwrap().replace("\r\n", "\n");
        for tool in ["apoe-wgs", "bcftools"] {
            let l = t.lines().find(|l| l.starts_with(&format!("{tool}\t"))).unwrap();
            let want = format!("| {tool} | {} | {} | {} | {} | {} | {} |", field(l, "trios "), field(l, "complete "), field(l, "consistent "), field(l, "inconsistent "), field(l, "informative "), field(l, "double_het_children "));
            assert!(r.contains(&want), "README lacks {want:?}");
        }
        let s = t.lines().find(|l| l.starts_with("samples\t")).unwrap();
        assert_eq!((field(s, "n "), field(s, "certain ")), ("1277", "1277"));
        let carriers: u64 = t.lines().filter(|l| l.starts_with("rs") && l.contains("carriers ")).map(|l| field(l, "carriers ").parse::<u64>().unwrap()).sum();
        let kids: (u64, u64) = t.lines().filter(|l| l.starts_with("rs") && l.contains("carriers ")).fold((0, 0), |a, l| (a.0 + field(l, "children_found ").parse::<u64>().unwrap(), a.1 + field(l, "with_carrier_parent ").parse::<u64>().unwrap()));
        assert!(carriers == 21 && kids == (6, 6) && r.contains("21 carriers of rare variants") && r.contains("all 6 carrier children"));
    }

    /// README states the validation numbers of validation/results
    #[test]
    fn readme_numbers() {
        let r = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/README.md")).unwrap().replace("\r\n", "\n");
        for v in &VALIDATION {
            let want = format!("| {} | {} | {} | {} | {} | {} | {} |", v.id, v.samples, v.right, v.wrong, v.uncertain, v.bcf_right, v.bcf_wrong);
            assert!(r.contains(&want), "README lacks {want:?}");
        }
    }

    /// a part from a small result: every key resolves in both languages, the checksum holds
    #[test]
    fn part_from_result() {
        let dir = std::env::temp_dir().join(format!("apoe-wgs-report-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("S1");
        let p = p.to_str().unwrap();
        let site = |id: &str, pos: u64, r: &str, a: &str, gt: &str, d: u64, rc: u64, ac: u64, gq: u64| json!({"id": id, "pos_grch38": pos, "ref_base": r, "alt_base": a, "genotype": gt, "best": if gt == "uncertain" { "T/C" } else { gt }, "pl": [0, 30, 90], "gq": gq, "depth": d, "ref_count": rc, "alt_count": ac, "other_count": 0, "mate_conflicts": 0, "low_quality": 1, "mean_qual": 32.0});
        let rep = json!({"schema": "genome.apoe.v1", "tool": "apoe-wgs", "version": "9.9.9", "sample": "S1", "input": "x", "assembly": "GRCh38",
            "apoe": {"call": "e2/e4", "best": "e2/e4", "quality": 45, "alternative": "e1/e3", "note_key": "phase_from_reads"},
            "sites": [site("rs429358", 44908684, "T", "C", "T/C", 40, 21, 19, 99), site("rs7412", 44908822, "C", "T", "C/T", 38, 20, 18, 99)],
            "phase": {"tt": 4, "tc": 0, "cc": 3, "ct": 0, "other": 0, "read_lod": 5.1, "quality": 66, "decided_by": "reads"},
            "fragments": {"fragments": 100, "duplicates": 3, "kept": 97}, "seconds": 1.0});
        std::fs::write(format!("{p}.json"), rep.to_string()).unwrap();
        let part = build(p).unwrap();
        let mut body = part.clone();
        let sum = body.as_object_mut().unwrap().remove("checksum").unwrap();
        assert_eq!(sum["value"], crc(serde_json::to_string(&body).unwrap().as_bytes()));
        for de in [true, false] {
            let t = text(&part, de);
            assert!(!t.contains("{ $") && !t.contains("[why") && !t.contains("[mean") && !t.contains("[phase"), "unresolved text:\n{t}");
        }
        let en = text(&part, false);
        assert!(en.contains("APOE genotype: ε2/ε4 (quality 45)"), "{en}");
        assert!(en.contains("rs429358 (Cys112Arg (c.388T>C)): T/C from 40 reads (21 × T, 19 × C), quality 99"), "{en}");
        assert!(en.contains("7 fragments cover both sites and show the combination ε2/ε4 instead of ε1/ε3 (phase quality 66)"), "{en}");
        assert!(en.contains("ε4 is the strongest known genetic risk factor"), "{en}");
        assert_eq!(part["quality"]["ok"], true);
        let de = text(&part, true);
        assert!(de.contains("APOE-Genotyp: ε2/ε4 (Qualität 45)"), "{de}");
        std::fs::remove_dir_all(&dir).ok();
    }
}
