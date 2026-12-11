apoe-wgs: APOE genotype (rs429358, rs7412) and the APOE diplotype (e2/e2 to e4/e4) from
whole-genome sequencing. Research use only, not a diagnosis.

Start
  macOS    double-click apoe-wgs-start.command
           (first time: System Settings > Privacy & Security > "Open Anyway")
  Linux    ./apoe-wgs-start.command in a terminal
  Windows  double-click apoe-wgs-start.bat

Drag a BAM, CRAM or FASTQ (R1) into the window. Nothing has to be set up first: the APOE window of
GRCh38 and GRCh37 is built into the program, also for CRAM. The results go to
Downloads/apoe-wgs-<sample>:
  <sample>.html          result page, German and English
  <sample>.tsv, .json    diplotype with quality, phase, genotype, quality and reads of each site
  <sample>.report.json   report part for Genome
  <sample>.log.txt       run log
"uncertain" means too few or conflicting reads for a certain call; the most likely answer is
given next to it.

By hand:
  apoe-wgs SAMPLE.bam OUT/SAMPLE 8
  apoe-wgs SAMPLE.cram OUT/SAMPLE 8
  apoe-wgs R1.fq.gz R2.fq.gz OUT/SAMPLE

Manual: https://github.com/pjlabsdev/apoe-wgs/tree/main/docs/manual
