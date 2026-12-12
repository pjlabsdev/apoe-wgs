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
*Summary.* The _APOE_ alleles e2, e3 and e4 are set by two single-nucleotide variants, rs429358 and rs7412, 138 bases apart in exon 4. They are among the strongest common genetic risk factors for Alzheimer disease [@farrer, @belloy] and also matter for lipid metabolism [@mahley]. The region is GC-rich and both sites lie in CpG dinucleotides, so short reads cover them unevenly, and the diplotype e2/e4 cannot be told from e1/e3 without phase. _apoe-wgs_ is a single Rust program that reads paired FASTQ, BAM or CRAM on GRCh38 or GRCh37, aligns the reads of a 7-kb window itself, calls both sites with a quality, phases them from read pairs and reports the _APOE_ diplotype, or marks it as uncertain when the reads do not decide it. It was measured against haplotype-resolved assemblies. On «hprc_n» HPRC genomes at 30× all diplotypes were right and certain, as on «uns_n» unseen HGSVC3 genomes measured once with a frozen version. In «rep_n» thinned copies of the HPRC genomes (15×, 10×, 5× and 3×), «rep_certain» calls were certain and «rep_wrong» of them wrong; at 15× «r15_certain_pct» % of the calls were certain and «r15_wrong» wrong. bcftools, which calls every sample with reads, was wrong in «rb5_wrong» of «rb5_n» copies at 5×.

*Availability.* Source code, the validation program and all result tables are available under the MIT licence at https://github.com/pjlabsdev/apoe-wgs.
]

#block(stroke: (left: 2pt + rgb("#a88600")), inset: (left: 8pt, y: 4pt))[
*Highlights*
- One program without external tools at run time: FASTQ, BAM or CRAM on GRCh38 or GRCh37 in, no reference genome needed; genotypes of rs429358 and rs7412, the _APOE_ diplotype and rare variants (among them Christchurch, Jacksonville and the allele e7) out.
- All «certain» diplotypes at 30× right and certain. In «rep_n» thinned copies at 15× to 3×, «rep_wrong» of «rep_certain» certain calls were wrong; a certain call needs quality «minq», an error of at most «minq_pct» %.
- When the reads do not decide, the result is marked as uncertain and the most likely diplotype is named, instead of a guess.
- e2/e4 and e1/e3 are told apart by read pairs over both sites; in «sim_n» simulated genomes of each kind at 30×, «s30_e2e4_right» and «s30_e1e3_right» were right and none wrong.
- Research use only.
]

#block(fill: rgb("#FBF4D9"), inset: 7pt, radius: 2pt, width: 100%)[*Research use only.* apoe-wgs is not a medical device and has not been clinically validated. An _APOE_ genotype is not a diagnosis; e4 raises the risk of Alzheimer disease but does not determine it.]
]

#figure(placement: top, scope: "parent", image("fig1.svg", width: 100%), caption: [*How apoe-wgs works.* The 7-kb window of _APOE_ is built into the program for GRCh38 and GRCh37. For every sample, reads are collected from the window of an alignment or from the FASTQ files, aligned to the window, counted at both sites, and combined with the haplotype frequencies into the probability of each _APOE_ diplotype. Every step and every decision is written to the run log. The same picture as an interactive page: `docs/ablauf.html`.]) <fig1>

= Introduction
Apolipoprotein E carries lipids between cells; its three common isoforms e2, e3 and e4 differ at amino acids 112 and 158, encoded by rs429358 (T>C) and rs7412 (C>T) [@mahley]. e4 is the strongest common genetic risk factor for late-onset Alzheimer disease, with an effect that depends on the number of copies, age, sex and ancestry, and e2 lowers the risk [@farrer, @belloy]. The rare e1 carries the alternative alleles of both sites on one chromosome.

The diplotype follows from the two genotypes, except when both sites are heterozygous: then e2/e4 (alternative alleles on different chromosomes) and e1/e3 (on the same chromosome) give the same genotypes. Unphased callers leave this open or choose e2/e4 because e1 is rare. The sites are only 138 bases apart, so a read or a read pair often covers both and shows the phase.

Exon 4 of _APOE_ is very GC-rich. Short-read depth drops there, and the sites are covered by fewer reads than the genome average; at low depth a heterozygous site can show reads of one allele only. A tool that must be right therefore has to know when the reads are not enough. The haplotype-resolved assemblies of the Human Pangenome Reference Consortium (HPRC) [@hprc] and of the Human Genome Structural Variation Consortium (HGSVC3) [@hgsvc] give an independent truth for samples that also have 30× short reads of the 1000 Genomes Project [@kgp]. bcftools [@bcftools], a standard caller, was measured on the same reads.

_apoe-wgs_ follows the design of the other PJ Labs region tools such as lpa-wgs [@lpawgs]: one Rust program, a truth from assemblies, a check set that decides every change, and an unseen set measured once with a frozen version.

= Results
== Design
apoe-wgs is one Rust program without run-time dependencies (@fig1). It reads paired FASTQ files, one FASTQ, or a coordinate-sorted BAM or CRAM on GRCh38 or GRCh37; from alignments it takes the reads of the _APOE_ window through the index. The window sequence of both assemblies is built in, so a CRAM can be read without the reference FASTA. It reports the genotype of both sites with a quality, the phase and its source, and the _APOE_ diplotype with a quality, or "uncertain" with the most likely diplotype. It writes TSV, JSON, a report part for a combined genome report, a result page in German and English, and a run log of every step and decision.

== Diplotypes at 30×
On «dev_n» development and «chk_n» check genomes of the HPRC, apoe-wgs called «dev_right» and «chk_right» diplotypes right, with no wrong and no uncertain call (@tab1). bcftools called «dev_b_right» and «chk_b_right» right. «dh_30» genomes were heterozygous at both sites; apoe-wgs phased «dh_30_reads» of them from reads, and all were right.

The unseen set are «uns_n» HGSVC3 genomes that are not among the HPRC genomes. apoe-wgs was frozen (tag `unseen-frozen-1`) and run on them once: «uns_right» of «uns_n» diplotypes were right, «uns_wrong» wrong and «uns_uncertain» uncertain; bcftools called «uns_b_right» right.

#figure(placement: top, scope: "parent", kind: table, caption: [_APOE_ diplotypes at 30× against the assemblies. Right and wrong: certain calls that agree or disagree with the truth; uncertain: calls that apoe-wgs marked as uncertain. Source: `validation/results/dev.txt`, `check.txt`, `unseen-frozen-1.txt`.], «table») <tab1>

== Trios
A second unseen set uses inheritance as the truth: «tr_n» parent-child trios of the 1000 Genomes 30× data [@kgp] with «tr_samples» genomes, none of which is in any other set. The version was frozen again (tag `unseen-frozen-2`) and the set was run once. All «tr_certain» diplotypes were certain, and in «tr_consistent» of «tr_n» trios the child has one haplotype from each parent; «tr_inf» of these trios are informative (not every allele is e3). «tr_dh» children are heterozygous at both sites; apoe-wgs phased all of them from the reads as e2/e4, which is what their parents require. bcftools was consistent in «tr_bconsistent» trios. The set holds «tr_carriers» carriers of rare variants (Leu28Pro, Christchurch and Arg145Cys); all «tr_kids» carrier children have a carrier parent (`validation/results/trios-frozen-2.txt`). Inheritance cannot show every error: a wrong call that still fits the parents stays unseen.

== Lower sequencing depth
To find calls that are certain but wrong, the reads of each of the «hprc_n» HPRC genomes were thinned 20 times with different seeds to about 15×, 10×, 5× and 3×, «rep_n» copies in all (@tab2, @fig2, @fig3). A call of apoe-wgs is certain when its quality is at least «minq». At 15×, «r15_certain» of «r15_n» calls were certain («r15_certain_pct» %) and «r15_wrong» wrong; at 10×, «r10_certain» («r10_certain_pct» %) and «r10_wrong» wrong; at 5×, «r5_certain» («r5_certain_pct» %) and «r5_wrong» wrong; at 3×, «r3_certain» («r3_certain_pct» %) and «r3_wrong» wrong. Without the variant linked to rs7412 (Methods), one copy at 5× was certain and wrong: an e2/e4 genome whose rs7412 showed the same allele in all 11 reads, while reads at the linked variant showed the allele that travels with e2.

bcftools called every copy with reads at both sites (all but «rb5_unc» at 5× and «rb3_unc» at 3×) and was wrong in «rb15_wrong», «rb10_wrong», «rb5_wrong» and «rb3_wrong» of them («rb5_wrong_pct» % at 5×). A simple depth filter makes it safer at the price of calls: with at least 10 reads at both sites, «rb105_certain» calls were left at 5×, «rb105_wrong» of them wrong.

#figure(placement: top, kind: table, caption: [Thinned copies of the «hprc_n» HPRC genomes, 20 per genome and depth. Certain: calls with quality at least «minq» (apoe-wgs), all calls (bcftools) or calls with at least 8 or 10 reads at both sites (bcftools with a depth filter). Wrong: certain calls that disagree with the truth. Source: `validation/results/replicates.txt`.], «rep_table») <tab2>

#figure(placement: top, scope: "parent", image("fig2.svg", width: 100%), caption: [*Calls by depth.* _APOE_ diplotypes of «r15_n» thinned copies per depth (20 copies of each of the «hprc_n» HPRC genomes), for apoe-wgs (gold), bcftools as called and bcftools with at least 10 reads at both sites (grey). Filled: right; white: uncertain or filtered; black: wrong. Numbers right of the bars: copies per part. Truth: HPRC assemblies. Source: `validation/results/replicates.txt`.]) <fig2>

== Stated quality and observed errors
A quality is useful only when it is true. Every thinned copy with reads at both sites («cal_n» copies) was therefore counted with its most likely diplotype, also when the program reports it as uncertain, and with the quality the program gave it (@fig4). In no quality range were more diplotypes wrong than the qualities state: «cal0_9_wrong» of «cal0_9_n» below quality 10 («cal0_9_expected» stated), «cal10_19_wrong» of «cal10_19_n» from 10 to 19 («cal10_19_expected»), «cal20_29_wrong» of «cal20_29_n» from 20 to 29 («cal20_29_expected»), «cal30_39_wrong» of «cal30_39_n» from 30 to 39 («cal30_39_expected») and «cal40_49_wrong» of «cal40_49_n» and «cal50__wrong» of «cal50__n» above. Over all copies the qualities state «cal_expected» wrong diplotypes and «cal_wrong» were wrong; the quality is slightly careful and needs no correction.

== Both sites heterozygous
Only «dh_30» HPRC genomes are heterozygous at both sites and none carries e1, so this case was also simulated: in the reads of «sim_n» e3/e3 genomes the bases at the two sites were changed on one or both chromosomes of each read pair's origin, which gives an e2/e4 and an e1/e3 genome with the real depth and base qualities (@tab3). At 30× apoe-wgs called «s30_e2e4_right» of «sim_n» e2/e4 and «s30_e1e3_right» of «sim_n» e1/e3 genomes right and none wrong; the rest were uncertain. At 15× it called «s15_e2e4_right» and «s15_e1e3_right» right and none wrong. Over all depths, «sim_wrong» simulated genome got a certain wrong call: an e1/e3 genome at 10× whose reads at rs7412 all showed the reference allele; no e2/e4 genome was called wrong. e1/e3 needs more reads than e2/e4 because e1 is rare: one fragment over both sites is enough for e2/e4, several are needed for e1/e3. bcftools does not phase; the diplotype taken from its genotypes was e2/e4 for all «sim_n» e1/e3 genomes at 30×.

#figure(placement: top, scope: "parent", image("fig3.svg", width: 100%), caption: [*Reads at the two sites.* Reads that apoe-wgs counted at rs429358 (filled boxes) and rs7412 (open boxes) per genome, «hprc_n» HPRC genomes at 30× and one thinned copy per genome at 15×, 10× and 5×. Box: 25 % to 75 %, line: median, whiskers: to the furthest genome within 1.5 times the interquartile range, dots: genomes beyond. Source: `validation/results/*_points.tsv`.]) <fig3>

#figure(placement: top, scope: "parent", image("fig4.svg", width: 78%), caption: [*Stated quality and observed errors.* Share of wrong most likely diplotypes among «cal_n» thinned copies of the «hprc_n» HPRC genomes (15×, 10×, 5× and 3×, 20 copies per genome and depth, copies with reads at both sites), by the quality that apoe-wgs gave the diplotype. Gold point: observed share with its 95 % interval (Wilson); a gold line without a point: no wrong diplotype, the line ends at the upper limit of the interval. Black bar: share that the qualities state (mean of 10 to the power of −Q/10; for quality 50 and more it is drawn at the lower end of the axis). Truth: HPRC assemblies. Source: `validation/results/calibration.txt`.]) <fig4>

#figure(placement: top, scope: "parent", kind: table, caption: [Simulated genomes that are heterozygous at both sites, made from «sim_n» e3/e3 genomes of the HPRC; the lower depths are one thinned copy each. bcftools does not phase; its double heterozygotes are read as e2/e4. Source: `validation/results/sim/*.txt`.], «sim_table») <tab3>

== Mixed samples
The model assumes one diploid genome. To see what reads of a second person do, 2, 5, 10 and 20 % of the read pairs of each of the «hprc_n» HPRC genomes were replaced by read pairs of another genome. Without a safeguard, a homozygous site with a few foreign reads is called heterozygous with a high quality: the frozen version made «mx05_old», «mx10_old» and «mx20_old» certain wrong calls at 5, 10 and 20 %. apoe-wgs therefore tests the allele balance of every heterozygous genotype and reports uncertain when the split is too unequal for one genome. With this test it made «mx05_bal», «mx10_bal» and «mx20_bal» certain wrong calls and none at 2 %, with the same number of right calls as before. The remaining wrong calls were homozygous genomes with so many reads of the other allele that the site alone looks heterozygous. A second genome shows at every position where the two people differ, so apoe-wgs also counts both alleles at «panel_n» known variants of the window and tests them together; in a mixed sample a heterozygous genotype is uncertain when the fraction of the second genome explains its allele counts about as well as an even split. With both tests apoe-wgs made no certain wrong call at any fraction (bcftools «mx05_b», «mx10_b» and «mx20_b» at 5, 10 and 20 %), and «mx10_right» and «mx20_right» of «hprc_n» calls were right and certain at 10 and 20 % («mx10_bal_right» and «mx20_bal_right» before the mixture test). Because the rule of the mixture test was set on these samples, the version was then frozen (tag `unseen-frozen-3`) and measured once on new ones: each of the «tr_n» trio children with 2, 5, 10 and 20 % read pairs of the father of another trio, with the diplotype of the unmixed child as the truth. apoe-wgs made no certain wrong call in these «tm_n» samples and called «tm02_right», «tm05_right», «tm10_right» and «tm20_right» of «tr_n» right and certain; bcftools made «tm_b» wrong calls (`validation/results/trio_mix/*.txt`). The tests changed no call on the 30× sets and no certain call among the thinned copies; among the «tr_samples» trio genomes the allele balance test made one call uncertain, a genome whose alleles are split 6 to 34 at both sites, and the mixture test none (`validation/results/mix/*.txt`, `validation/results/trios.txt`).

== Rare variants
Rare missense variants change what an _APOE_ allele does: Arg136Ser (Christchurch) [@arboleda], Val236Glu (Jacksonville) and Arg251Gly [@leguen], Arg145Cys, Leu28Pro, and the allele e7, which is e3 with Glu244Lys and Glu245Lys on one chromosome [@maeda]. apoe-wgs reads them from the same fragments and reports each as found, not found or uncertain; the two changes of e7 are reported one by one, so a carrier of e7 counts twice below. The HPRC truth holds «rr30_carriers» carried variants among the «hprc_n» genomes (one genome with Leu28Pro, three with Arg145Cys, one with e7); at 30× all «rr30_found» were found, and all «rr30_not_found» sites of non-carriers were reported as not found. Because no genome carries the other three, each variant was also written into half of the fragments of the «sim_n» e3/e3 genomes (for e7 both changes into the same fragments); with the real carriers among them this gives «rs30_carriers» carried variants and «rs30_non_carriers» sites of non-carriers. At 30× all «rs30_found» carriers were found. At 15×, 10× and 5×, «rs15_found», «rs10_found» and «rs5_found» were found and the others were uncertain, except one carrier at 10× that was reported as not found: all 12 reads at the site came from the chromosome without the variant. No variant was wrongly found at any depth, in the real or the simulated genomes (`validation/results/rare_*.txt`, `validation/results/sim_rare/*.txt`). A larger set of real carriers comes from the phased panel of the 1000 Genomes 30× data [@kgp], which was called from the same reads by another program: it names «rp_genomes_car» carriers among the «rp_genomes» panel genomes that were run here («rp_l28p» of Leu28Pro, «rp_r136s» of Arg136Ser, «rp_r145c» of Arg145Cys, «rp_v236e» of Val236Glu, «rp_e7» of e7 with both changes, none of Arg251Gly). apoe-wgs found all «rp_found» carried variants at 30× and reported all «rp_not_found» other sites as not found (`validation/results/rare_panel.txt`).

== Other variant callers
No other program reports the _APOE_ diplotype with a quality from whole-genome reads. apoe-wgs was therefore also compared with two more general variant callers at the two sites, GATK HaplotypeCaller [@gatk] and FreeBayes [@freebayes], with their default settings on the same reads (Methods). At 30× both called all «hprc_n» HPRC genomes and all «uns_n» unseen genomes right, as bcftools and apoe-wgs did. On the one thinned copy per genome they made «os_10_gatk_all_wrong» and «os_10_freebayes_all_wrong» wrong calls at 10× and «os_5_gatk_all_wrong» and «os_5_freebayes_all_wrong» at 5× (`validation/results/callers`).

On the thinned copies (@tab4; FreeBayes on all copies, GATK on two of the twenty copies per genome and depth) FreeBayes as called was wrong in «oc_5_freebayes_all_wrong» of «oc_5_freebayes_all_n» copies at 5× and in «oc_3_freebayes_all_wrong» at 3×. Its genotype quality removed few of them («oc_5_freebayes_q30_wrong» and «oc_3_freebayes_q30_wrong» wrong calls were left at quality 30), because it stays high at a site without a read of the other allele. GATK as called was wrong in «oc_5_gatk_all_wrong» of «oc_5_gatk_all_n» copies at 5× and in «oc_3_gatk_all_wrong» at 3×. Its genotype quality is a working filter: with at least 20 at both sites GATK made «gatk_q20_wrong» wrong calls in «gatk_n» copies and called «oc_10_gatk_q20_right_pct» % of the copies at 10× and «oc_5_gatk_q20_right_pct» % at 5×, and with at least 30, «oc_10_gatk_q30_right_pct» % and «oc_5_gatk_q30_right_pct» %; apoe-wgs at quality «minq» called «r10_certain_pct» % and «r5_certain_pct» %. Neither caller phases the two sites or notices a mixed sample.

#figure(placement: top, kind: table, caption: [apoe-wgs, FreeBayes and GATK HaplotypeCaller on the thinned copies of the «hprc_n» HPRC genomes. apoe-wgs: calls with quality at least «minq». FreeBayes ran on all 20 copies per genome and depth, GATK on 2. GQ 20 and GQ 30: only copies with a genotype quality of at least 20 or 30 at both sites; the others count as no call. Source: `validation/results/replicates.txt`, `replicates_callers.txt`.], «callers_table») <tab4>

== Number of e4 alleles
Some uses need the number of e4 alleles only: the prescribing information of lecanemab asks for the e4 status before treatment, because amyloid-related imaging abnormalities are most frequent with two e4 alleles and least frequent with none [@leqembi], and the risk of Alzheimer's disease is mostly given by e4 count [@belloy]. apoe-wgs states this number on its own, with its own quality from the same model (Methods). An open rs7412 leaves e3 or e2 open as the other allele, but not the number of e4, so the count was certain more often than the diplotype (@tab5): in «e4_10_certain_pct» % against «e4_10_dip_pct» % of the copies at 10×, «e4_5_certain_pct» % against «e4_5_dip_pct» % at 5× and «e4_3_certain_pct» % against «e4_3_dip_pct» % at 3×. No certain count was wrong. The number of C alleles in the bcftools genotype at rs429358 was wrong in «e4_10_bcf_wrong», «e4_5_bcf_wrong» and «e4_3_bcf_wrong» copies at these depths.

#figure(placement: top, kind: table, caption: [Number of e4 alleles on the thinned copies of the «hprc_n» HPRC genomes («r15_n» per depth). Diplotype and e4 count: copies in which apoe-wgs states them as certain (quality at least «minq»). Wrong: certain e4 counts that disagree with the truth. bcftools: copies in which the number of C alleles in its genotype at rs429358 is not the number of e4 alleles. Source: `validation/results/e4/replicates.txt`.], «e4_table») <tab5>

== Other inputs
The same read pairs as FASTQ and as BAM gave byte-identical results, as did 1, 2 and 8 threads, a CRAM read with and without the reference FASTA, and the same reads on GRCh37 and GRCh38 (four genomes). FASTQ against BAM, BAM against CRAM and GRCh37 against GRCh38 run as tests on every platform.

== Run time
«timing_par»

= Discussion
At 30× the two sites are covered well enough for a simple pileup, and apoe-wgs and bcftools agree with the truth almost everywhere. The difference shows at lower depth and when both sites are heterozygous. bcftools calls every sample; at 5× some heterozygous sites have only a few reads, and some of them show one allele only, so it calls a homozygous genotype and a wrong diplotype. apoe-wgs computes the probability of each of the ten diplotypes from all reads and the haplotype frequencies and calls a diplotype only when the others together are less likely than «minq_pct» %.

A quality is a probability, not a guarantee: a heterozygous site that shows one allele in ten reads is rare, but among «rep_n» thinned copies it happens. One such copy was a certain wrong call until the variant linked to rs7412 was read as an objection; with it, no certain call among these copies is wrong. Another genome can still give one, at the rate that the quality states; this rate can be lowered further with `APOE_MIN_GQ` at the price of more uncertain calls. Being right and certain for every genome is only possible when the reads carry the information; below about 15× this is not the case for every genome, because the GC-rich exon 4 is covered by fewer reads than the rest of the genome.

The population alone does not make e2/e4 certain: with the haplotype frequencies used, e2/e4 is about 52 times as likely as e1/e3 before the reads are seen, a quality of 17. apoe-wgs therefore needs at least one fragment over both sites to call e2/e4 certain and several to call e1/e3, and otherwise names the most likely diplotype of an uncertain call.

= Limitations of the study
The truth comes from assemblies of HPRC and HGSVC3 samples, mostly from the 1000 Genomes populations; other populations, PCR-amplified libraries and other platforms were not measured. Only «dh_30» of the «hprc_n» HPRC genomes and none of the unseen genomes were heterozygous at both sites, and no e1 carrier was among the samples; the phase was therefore tested mostly on simulated genomes, in which only the two bases were changed. The thinned copies come from the same «hprc_n» genomes and are not independent samples. The first unseen set was measured with the frozen first version; the later model was developed on the HPRC genomes and gives the same calls on the unseen set, which is no longer unseen for it. apoe-wgs reports the genotype, not a risk; besides rs429358 and rs7412 it reads the rare variants named here and no others, and it does not say on which chromosome a rare variant lies. Real carriers were available for Leu28Pro, Arg145Cys, Arg136Ser, Val236Glu and e7 (the last three only in the panel that was called from the same reads, and e7 in one assembly); Arg251Gly was tested on simulated carriers only, in which one base was changed.

= Methods
== Window and alignment
The program carries the GRCh38 window chr19:44 904 001-44 911 000; the same 7 kb are base-identical in GRCh37 at an offset of 503 257. Reads come from this window of an alignment through its index, or from all reads of a FASTQ. A read is kept when canonical 31-mers taken every 4 bases hit the window at 31-mers that occur once in the window and nowhere else in GRCh38 with its ALT, decoy and HLA contigs. Kept reads are aligned to the window by local alignment with affine gaps [@gotoh] (match 1, mismatch −4, gap open −6, extension −1, minimum score 30), with both sites masked so that the alignment does not favour the reference allele, and with one base on each side of a site required to match.

== Diplotype, genotypes and phase
At each site, bases with quality at least 13 are counted once per fragment, with duplicate fragments removed by their outer ends. A fragment comes from one of the two chromosomes with probability one half each. For a chromosome with haplotype e1 to e4, the probability of the fragment is the product over the sites it covers of the base error or its complement; for fragments that cover both sites, 5 % of the weight is given to a fragment that does not follow one haplotype (chimeric or misplaced). The product over all fragments, times the Hardy-Weinberg frequency of the diplotype from the haplotype frequencies 0.0003 (e1), 0.0797 (e2), 0.7703 (e3) and 0.1497 (e4), gives the probability of each of the ten diplotypes. The diplotype quality is the Phred-scaled probability of all other diplotypes, capped at 99; below «minq» the call is uncertain and the most likely diplotype is named. The genotype of a site and its quality are the sums over the diplotypes with that genotype, and the phase quality compares e2/e4 with e1/e3.

== Allele balance
For a heterozygous best genotype with _a_ and _b_ fragments of the two alleles, the two-sided binomial probability of a split at least as unequal under equal allele probabilities is computed; when its Phred value reaches «minq», the genotype and the diplotype are uncertain, and a rare variant is not reported as found. For the mixed samples, `samtools view -s` kept the complementary fractions of the read pairs of two genomes, which were then merged (`validation/scripts/mix_set.sh`); every genome has a fixed random partner.

== Mixture test
The known variants are the biallelic single-base variants of the 1000 Genomes phased panel [@kgp] in the window with an allele frequency of at least 0.1 %, without the two sites and the rare variants; two positions next to a repeat were left out because their alleles were unequal in two or more of the «dev_n» development genomes. Fragments are counted as at the two sites. For every position with at least 3 fragments of each allele, twice the log likelihood ratio of the observed split against an even split is summed, and the sum is compared with a chi-square distribution with one degree of freedom per position; from a Phred value of «minq» the sample counts as mixed. The fraction of the second genome is the share of the rarer allele, pooled over the tested positions where it is below 35 %. A heterozygous best genotype is uncertain when the binomial likelihood of its allele counts under this fraction is at least a tenth of that under an even split. The rule was set on the mixed samples of this report, which are therefore development data for it.

== Rare variants
The positions are Leu28Pro rs769452 (chr19:44 907 853 T>C), Arg136Ser rs121918393 (44 908 756 C>A), Arg145Cys rs769455 (44 908 783 C>T), Val236Glu rs199768005 (44 909 057 T>A), Arg251Gly rs267606661 (44 909 101 C>G) and, for e7, Glu244Lys rs140808909 (44 909 080 G>A) and Glu245Lys rs190853081 (44 909 083 G>A) on GRCh38; a test translates the coding sequence of NM_000041.4 from the window and checks the seven codon changes. These positions are not masked in the alignment. Each variant is called on its own from the fragments counted as at the two main sites, with a prior allele frequency of 0.1 %. It is found when at least two fragments carry it and the genotype without it is excluded at quality «minq»; it is not found when the reads alone exclude a carrier at quality «minq»; otherwise it is uncertain. For the simulated carriers the variant base was written into the read pairs assigned to one of the two chromosomes (`validation/scripts/simulate_rare.py`); `apoe-wgs-validate truth-rare` and `rare` build the truth and count.

== Number of e4 alleles
The probabilities of the ten diplotypes are summed over the diplotypes with no, one and two e4 alleles. The count is certain when the most likely number has quality at least «minq», reads cover rs429358, and a heterozygous genotype there passes the allele balance and the mixture test. A heterozygous genotype at rs7412 that fails them makes the count uncertain only when rs429358 shows C, because rs7412 then decides between e4 and e1 on that chromosome. The diplotype call is not changed by it.

== Linked variant
A missed e2 is a heterozygous rs7412 of which the few reads show one allele only. The window holds one variant that is closely linked to rs7412: chr19:44 909 976 G>T, «link_dist» bases away. In the 1000 Genomes phased panel [@kgp], T is carried by «link_e2_t» of «link_e2_n» e2 haplotypes, by «link_e3_t» of «link_e3_n» e3 and by none of «link_e4_n» e4 haplotypes. From the fragments with G and with T there, the likelihood of the linked genotype is computed for every diplotype (base error 1 %, the haplotype frequencies of T above). A diplotype without e2 is then multiplied by its linked likelihood divided by that of the better of e2/e3 and e2/e2, when this ratio is below one; diplotypes with e2 are not changed. The linked variant can therefore make a call without e2 uncertain, but it never makes any call more certain: counted in both directions it gave more certain calls at 5× and 3×, and one certain wrong call more (`validation/results/experiments/linked_both_directions.txt`). The simulated genomes do not carry the linked allele, so the simulation does not show its effect.

== Thinned copies and simulated genomes
For the thinned copies, `samtools view -s` kept 45 %, 30 %, 15 % and 10 % of the read pairs of the 30× window alignments with seeds 1 to 20 (`validation/scripts/replicates.sh`); `apoe-wgs-validate reps` counts the calls per depth and quality, and `apoe-wgs-validate calibration` compares the stated quality of the most likely diplotype with the share of wrong ones per quality range. For the simulated genomes, every read pair of an e3/e3 genome was assigned to one of two chromosomes by a hash of its name, and the bases at the sites were changed accordingly (`validation/scripts/simulate_phase.py`): rs429358 on one and rs7412 on the other chromosome for e2/e4, both on the same chromosome for e1/e3.

== Truth and evaluation
The truth of the HPRC genomes is the HPRC release 2 Minigraph-Cactus VCF on GRCh38; that of the HGSVC3 genomes is the base of each assembled haplotype at both sites, from its contigs aligned to GRCh38. Both are rebuilt by `apoe-wgs-validate truth-vcf` and `truth-pileup`. The «hprc_n» HPRC genomes with a 30× genome of the 1000 Genomes Project [@kgp] were split into «dev_n» development and «chk_n» check genomes; every change was decided on both. apoe-wgs and bcftools 1.19 (`mpileup -a AD,DP` and `call -m` at the two sites, with the GRCh38 FASTA) ran on the same reads. GATK HaplotypeCaller 4.6.2.0 (`-ERC BP_RESOLUTION` on the two sites with 300 bases padding; genotype and GQ of the gVCF record) and FreeBayes 1.3.10 (`--report-monomorphic --genotype-qualities`, 340 bases around the sites) ran with the same reference and default settings otherwise (`validation/scripts/other_callers.sh`, `replicates_callers.sh`); `apoe-wgs-validate callers` and `reps-callers` count them, with a double heterozygote read as e2/e4. The depth filters for bcftools use the sum of its allele depths at each site. All numbers in this report are produced by `apoe-wgs-validate` from the files under `validation/results`.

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
