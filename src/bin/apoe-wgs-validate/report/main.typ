// apoe-wgs software report. Marked values come from validation/results (apoe-wgs-validate paper).
#set document(title: "«title»", author: "Peter Jungwirth")
#set page(
  paper: "a4",
  margin: (top: 18mm, bottom: 20mm, left: 15mm, right: 15mm),
  columns: 2,
  footer: context align(center, text(size: 7.5pt, fill: rgb("#56544C"))[#counter(page).display() / #counter(page).final().first()]),
)
#set columns(gutter: 6mm)
#set text(font: "IBM Plex Mono", size: 7.8pt, lang: "en", fill: rgb("#141413"))
#set par(justify: true, leading: 0.62em, spacing: 0.95em)
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em, text(size: 11pt, weight: 500, it.body))
#show heading.where(level: 2): it => block(above: 1.1em, below: 0.55em, text(size: 9.2pt, weight: 500, fill: rgb("#a88600"), it.body))
#show strong: set text(weight: 500)
#show figure.caption: it => align(left, text(size: 7.6pt, it))
#set figure(gap: 0.7em)
#set table(stroke: (x, y) => if y == 0 { (bottom: 0.6pt + rgb("#141413")) } else { (bottom: 0.3pt + rgb("#D8D5CC")) }, inset: (x: 4pt, y: 3pt))
#show table: set text(size: 7.4pt)

#place(top + left, scope: "parent", float: true, clearance: 1.2em)[
#grid(columns: (1fr, auto), align: (left + horizon, right + horizon),
  text(size: 11pt, weight: 500)[PJ Labs],
  text(size: 7.6pt, fill: rgb("#56544C"))[Software report · preprint \ Version «version» · «date»])
#line(length: 100%, stroke: 1.2pt + rgb("#a88600"))

#v(0.6em)
#text(size: 15pt, weight: 500)[«title»]
#v(0.3em)
*Peter Jungwirth, MSc* · PJ Labs, Austria · ORCID 0009-0001-3351-1179 \
#text(size: 7.6pt, fill: rgb("#56544C"))[Software: https://github.com/pjlabsdev/apoe-wgs · DOI: «doi» · Licence: MIT]

#v(0.6em)
#block(fill: rgb("#F6F6F4"), inset: 9pt, radius: 2pt, width: 100%)[
*Summary.* The _APOE_ alleles e2, e3 and e4 are set by two single-nucleotide variants, rs429358 and rs7412, 138 bases apart in exon 4. They are among the strongest common genetic risk factors for Alzheimer disease [@farrer, @belloy] and also matter for lipid metabolism [@mahley]. The region is GC-rich and both sites lie in CpG dinucleotides, so short reads cover them unevenly, and the diplotype e2/e4 cannot be told from e1/e3 without phase. _apoe-wgs_ is a single Rust program that reads paired FASTQ, BAM or CRAM on GRCh38 or GRCh37, aligns the reads of a 7-kb window itself, calls both sites with a quality, phases them from read pairs and reports the _APOE_ diplotype, or marks it as uncertain when the reads do not decide it. It was measured against haplotype-resolved assemblies. On «hprc_n» HPRC genomes at 30× all diplotypes were right and certain, as on «uns_n» unseen HGSVC3 genomes measured once with a frozen version. After thinning the reads to 15×, 10× and 5×, «x15_right», «x10_right» and «x5_right» of «x15_n» were right and the rest uncertain; none of «certain» certain calls was wrong, while bcftools made «b_wrong_low» wrong calls at the lower depths.

*Availability.* Source code, the validation program and all result tables are available under the MIT licence at https://github.com/pjlabsdev/apoe-wgs.
]

#block(stroke: (left: 2pt + rgb("#a88600")), inset: (left: 8pt, y: 4pt))[
*Highlights*
- One program without external tools at run time: FASTQ, BAM or CRAM on GRCh38 or GRCh37 in, no reference genome needed; genotypes of rs429358 and rs7412 and the _APOE_ diplotype out.
- «certain» certain diplotype calls over 30×, 15×, 10× and 5× data, all right; bcftools made «b_wrong_low» wrong calls on the same thinned reads.
- When the reads do not decide, the result is marked as uncertain and the most likely diplotype is named, instead of a guess.
- e2/e4 and e1/e3 are told apart by phase from read pairs, not by the population alone.
- Research use only.
]

#block(fill: rgb("#FBF4D9"), inset: 7pt, radius: 2pt, width: 100%)[*Research use only.* apoe-wgs is not a medical device and has not been clinically validated. An _APOE_ genotype is not a diagnosis; e4 raises the risk of Alzheimer disease but does not determine it.]
]

#figure(placement: top, scope: "parent", image("fig1.svg", width: 100%), caption: [*How apoe-wgs works.* The 7-kb window of _APOE_ is built into the program for GRCh38 and GRCh37. For every sample, reads are collected from the window, the unplaced reads or the FASTQ files, aligned to the window, counted at both sites, called with a prior, phased from read pairs and combined into the _APOE_ diplotype. Every step and every decision is written to the run log. The same picture as an interactive page: `docs/ablauf.html`.]) <fig1>

= Introduction
Apolipoprotein E carries lipids between cells; its three common isoforms e2, e3 and e4 differ at amino acids 112 and 158, encoded by rs429358 (T>C) and rs7412 (C>T) [@mahley]. e4 is the strongest common genetic risk factor for late-onset Alzheimer disease, with an effect that depends on the number of copies, age, sex and ancestry, and e2 lowers the risk [@farrer, @belloy]. The rare e1 carries the alternative alleles of both sites on one chromosome.

The diplotype follows from the two genotypes, except when both sites are heterozygous: then e2/e4 (alternative alleles on different chromosomes) and e1/e3 (on the same chromosome) give the same genotypes. Unphased callers leave this open or choose e2/e4 because e1 is rare. The sites are only 138 bases apart, so a read or a read pair often covers both and shows the phase.

Exon 4 of _APOE_ is very GC-rich. Short-read depth drops there, and the sites are covered by fewer reads than the genome average; at low depth a heterozygous site can show reads of one allele only. A tool that must be right therefore has to know when the reads are not enough. The haplotype-resolved assemblies of the Human Pangenome Reference Consortium (HPRC) [@hprc] and of the Human Genome Structural Variation Consortium (HGSVC3) [@hgsvc] give an independent truth for samples that also have 30× short reads of the 1000 Genomes Project [@kgp]. bcftools [@bcftools], a standard caller, was measured on the same reads.

_apoe-wgs_ follows the design of the other PJ Labs region tools such as lpa-wgs [@lpawgs]: one Rust program, a truth from assemblies, a check set that decides every change, and an unseen set measured once with a frozen version.

= Results
== Design
apoe-wgs is one Rust program without run-time dependencies (@fig1). It reads paired FASTQ files, one FASTQ, or a coordinate-sorted BAM or CRAM on GRCh38 or GRCh37; from alignments it takes the reads of the _APOE_ window and the unplaced reads. The window sequence of both assemblies is built in, so a CRAM can be read without the reference FASTA. It reports the genotype of both sites with a quality, the phase and its source, and the _APOE_ diplotype with a quality, or "uncertain" with the most likely diplotype. It writes TSV, JSON, a report part for a combined genome report, a result page in German and English, and a run log of every step and decision.

== Diplotypes at 30×
On «dev_n» development and «chk_n» check genomes of the HPRC, apoe-wgs called «dev_right» and «chk_right» diplotypes right, with no wrong and no uncertain call (@tab1, @fig2). bcftools called «dev_b_right» and «chk_b_right» right. «dh_30» genomes were heterozygous at both sites; apoe-wgs phased «dh_30_reads» of them from reads, and all were right.

The unseen set are «uns_n» HGSVC3 genomes that are not among the HPRC genomes. apoe-wgs was frozen (tag `unseen-frozen-1`) and run on them once: «uns_right» of «uns_n» diplotypes were right, «uns_wrong» wrong and «uns_uncertain» uncertain; bcftools called «uns_b_right» right.

#figure(placement: top, scope: "parent", kind: table, caption: [_APOE_ diplotypes against the assemblies. Right and wrong: certain calls that agree or disagree with the truth; uncertain: calls that apoe-wgs marked as uncertain. The thinned sets are the «hprc_n» HPRC genomes after keeping a fixed part of the read pairs. Source: `validation/results/*.txt`.], «table») <tab1>

== Lower sequencing depth
A fixed pseudo-random part of the read pairs of the «x15_n» HPRC genomes was kept for about 15×, 10× and 5× (@fig2, @fig3). apoe-wgs called «x15_right», «x10_right» and «x5_right» diplotypes right and none wrong; «x15_uncertain», «x10_uncertain» and «x5_uncertain» were marked as uncertain, and for «x5_uncertain_best_right» of the «x5_uncertain» at 5× the most likely diplotype was the true one. bcftools called every sample, with «x15_b_wrong», «x10_b_wrong» and «x5_b_wrong» wrong diplotypes. The uncertain calls are genomes in which a site was covered by a few reads only (@fig3); in several of them all reads at a heterozygous site showed the same allele, so a forced call would have been wrong.

#figure(placement: top, scope: "parent", image("fig2.svg", width: 100%), caption: [*Calls by depth.* _APOE_ diplotypes of the «hprc_n» HPRC genomes (development and check) at 30× and after thinning to 15×, 10× and 5×, for apoe-wgs (gold) and bcftools (grey) on the same reads. Filled: right; white: uncertain; black: wrong. Numbers right of the bars: genomes per part. Truth: HPRC assemblies. Source: `validation/results/dev.txt`, `check.txt`, `depth*.txt`.]) <fig2>

#figure(placement: top, scope: "parent", image("fig3.svg", width: 100%), caption: [*Reads at the two sites.* Reads that apoe-wgs counted at rs429358 (filled boxes) and rs7412 (open boxes) per genome, «hprc_n» HPRC genomes per depth. Box: 25 % to 75 %, line: median, whiskers: to the furthest genome within 1.5 times the interquartile range, dots: genomes beyond. Source: `validation/results/*_points.tsv`.]) <fig3>

== Other inputs
The same read pairs as FASTQ and as BAM gave byte-identical results, as did 1, 2 and 8 threads, a CRAM read with and without the reference FASTA, and the same reads on GRCh37 and GRCh38 (four genomes). FASTQ against BAM, BAM against CRAM and GRCh37 against GRCh38 run as tests on every platform.

== Run time
«timing_par»

= Discussion
At 30× the two sites are covered well enough for a simple pileup, and apoe-wgs and bcftools agree with the truth almost everywhere. The difference shows at lower depth. bcftools calls every sample; at 5× some heterozygous sites have only a few reads, and some of them show one allele only, so it calls a homozygous genotype and a wrong diplotype. apoe-wgs gives each genotype and diplotype a quality from a binomial model with a Hardy-Weinberg prior and marks calls below quality 20 as uncertain. On these data this rule left no certain call wrong.

The population alone does not make e2/e4 certain: with the allele frequencies used, e2/e4 is about 42 times as likely as e1/e3 before the reads are seen, a quality of 16. apoe-wgs therefore needs reads or read pairs that span both sites to call this diplotype certain, and otherwise names e2/e4 as the most likely diplotype of an uncertain call.

Being right and certain for every genome is only possible when the reads carry the information. Below about 15× this is not the case for every genome, because the GC-rich exon 4 is covered by fewer reads than the rest of the genome; the remaining uncertain calls are a limit of the data, not of the caller.

= Limitations of the study
The truth comes from assemblies of HPRC and HGSVC3 samples, mostly from the 1000 Genomes populations; other populations, PCR-amplified libraries and other platforms were not measured. Only «dh_30» of the «hprc_n» HPRC genomes and none of the unseen genomes were heterozygous at both sites, so the phase was tested on few genomes. No e1 carrier was among the samples. The thinned sets are thinned copies of the same genomes, not independent samples. apoe-wgs reports the genotype, not a risk; it calls only rs429358 and rs7412, not rare _APOE_ variants.

= Methods
== Window and alignment
The program carries the GRCh38 window chr19:44 904 001-44 911 000; the same 7 kb are base-identical in GRCh37 at an offset of 503 257. Reads come from this window and from the unplaced reads of an alignment, or from all reads of a FASTQ. A read is kept when canonical 31-mers taken every 4 bases hit the window at 31-mers that occur once in the window and nowhere else in GRCh38 with its ALT, decoy and HLA contigs. Kept reads are aligned to the window by local alignment with affine gaps [@gotoh] (match 1, mismatch −4, gap open −6, extension −1, minimum score 30), with both sites masked so that the alignment does not favour the reference allele, and with one base on each side of a site required to match.

== Genotypes, phase and diplotype
At each site, bases with quality at least 13 are counted once per fragment, with duplicate fragments removed by their outer ends. The genotype likelihoods follow a binomial model with the base error; a Hardy-Weinberg prior uses alternative allele frequencies of 0.15 (rs429358) and 0.08 (rs7412). The genotype quality is the Phred-scaled probability of the other genotypes, capped at 99. When both sites are heterozygous, fragments that cover both sites give the likelihood of each phase with an error of 0.05 per fragment, combined with the haplotype frequencies of e1-e4. The diplotype quality is the Phred-scaled probability of all other diplotypes; below 20 the call is uncertain.

== Truth and evaluation
The truth of the HPRC genomes is the HPRC release 2 Minigraph-Cactus VCF on GRCh38; that of the HGSVC3 genomes is the base of each assembled haplotype at both sites, from its contigs aligned to GRCh38. Both are rebuilt by `apoe-wgs-validate truth-vcf` and `truth-pileup`. The «hprc_n» HPRC genomes with a 30× genome of the 1000 Genomes Project [@kgp] were split into «dev_n» development and «chk_n» check genomes; every change was decided on both. apoe-wgs and bcftools 1.19 (`mpileup -a AD,DP` and `call -m` at the two sites, with the GRCh38 FASTA) ran on the same reads. All numbers in this report are produced by `apoe-wgs-validate` from the files under `validation/results`.

= Resource availability
*Lead contact:* Peter Jungwirth, PJ Labs (info\@pjlabs.dev).

*Materials availability:* This study did not generate new materials.

*Data and code availability:* The source code of apoe-wgs and apoe-wgs-validate, the sample lists, the truth and all result tables are available at https://github.com/pjlabsdev/apoe-wgs under the MIT licence (DOI «doi»). The HPRC and HGSVC3 assemblies and the 1000 Genomes alignments are public.

= Acknowledgements
The author thanks the Human Pangenome Reference Consortium, the Human Genome Structural Variation Consortium and the 1000 Genomes Project for making their data available, and the authors of bcftools for their program.

= Declaration of interests
The author declares no competing interests.

= References
«refs»
