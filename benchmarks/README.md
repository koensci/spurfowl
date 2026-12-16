# Reproducible Benchmark Scripts

This directory contains the evaluation scripts used to score `spurfowl` on public WES reference datasets. Large FASTQs, reference genomes, truth VCFs, and `.sidx` indexes are excluded from git; download instructions and exact commands are listed below.

## Reference Genome & Annotation
- **Reference FASTA:** GRCh38 primary / no-alt assembly (`GRCh38_no_alt.fa`, e.g. NCBI `GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz`).
- **Gene Annotation:** GENCODE v50 basic annotation (`gencode.v50.basic.annotation.gtf.gz`, https://www.gencodegenes.org/human/release_50.html).

## Public Datasets & Truth Sets

| Role | Dataset | SRA Accession(s) | Truth Set |
|---|---|---|---|
| Development / Calibration | GIAB HG002 Germline WES (IDT) | `SRR14724472` | NIST GIAB `HG002_GRCh38_1_22_v4.2.1` |
| Development / Calibration | SEQC2 HCC1395 / HCC1395BL Paired WES | `SRR7890876` (T), `SRR7890880` (N) | SEQC2 v1.2.1 High-Confidence (`high-confidence_sSNV/sINDEL_in_HC_regions_v1.2.1.vcf.gz`) |
| Unseen Validation | GIAB HG001 / NA12878 Germline WES (TruSeq) | `SRR14724463` | NIST GIAB `HG001_GRCh38_1_22_v4.2.1` |
| Positive MSI Control (used to check MSI calibration) | Parental HCT116 CRC WES | `SRR5192948` | Published MSI-High + hallmark driver profile |
| Unseen Validation | COLO829 / COLO829BL Melanoma Paired WES | `SRR29788256` (T), `SRR29788255` (N) | NYGC GRCh38 v6 somatic truth (`COLO-829-NovaSeq--COLO-829BL-NovaSeq.snv.indel.final.v6.annotated.vcf` + HiSeqX counterpart) |

## Evaluation Commands

```bash
# 1. GIAB HG002 / HG001 germline evaluation (trimmed exact-allele)
python3 benchmarks/eval_giab.py \
  --truth HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  --query HG002_spurfowl.variants.vcf.gz \
  --capture-bed idt_capture_novogene.grch38.bed \
  --hc-bed HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
  --mode germline --label "HG002"

# Optional HG001 captured-CDS subset (intersecting unpadded GENCODE CDS with targets covered >=10x in HG001 .cnv.tsv.gz):
#   1) Build gencode_v50_covered.bed from targets with Mean_Depth >= 10 in HG001.cnv.tsv.gz
#   2) Intersect gencode_v50_cds_unpadded.bed with gencode_v50_covered.bed -> hg001_cds_covered.bed (32.29 Mb ∩ HG001 HC)
#   3) Pass --capture-bed hg001_cds_covered.bed to eval_giab.py / eval_hap_equiv.py

# Optional allele-level local haplotype-equivalence approximation (requires indexed FASTA):
python3 benchmarks/eval_hap_equiv.py \
  --fasta GRCh38_no_alt.fa \
  --truth HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
  --query HG002_spurfowl.variants.vcf.gz \
  --capture-bed idt_capture_novogene.grch38.bed \
  --hc-bed HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed

# 2. SEQC2 HCC1395 / HCC1395BL paired somatic evaluation
#    Use --cnv-tsv to score across all index targets (40.36 Mb ∩ SEQC2 HC, matching the README table),
#    or --target-bed gencode_v50_cds_unpadded.bed for strict unpadded CDS (32.78 Mb ∩ SEQC2 HC).
python3 benchmarks/eval_seqc2.py \
  --truth-snv high-confidence_sSNV_in_HC_regions_v1.2.1.vcf.gz \
  --truth-indel high-confidence_sINDEL_in_HC_regions_v1.2.1.vcf.gz \
  --hc-bed High-Confidence_Regions_v1.2.bed \
  --cnv-tsv HCC1395_somatic.somatic.cnv.tsv.gz \
  --query-tsv HCC1395_somatic.somatic.variants.tsv.gz

# 3. COLO829 / COLO829BL paired somatic evaluation (reports both NYGC HighConfidence and all-PASS)
python3 benchmarks/eval_colo829.py \
  --novaseq-vcf COLO-829-NovaSeq--COLO-829BL-NovaSeq.snv.indel.final.v6.annotated.vcf \
  --hiseqx-vcf COLO-829--COLO-829BL.snv.indel.final.v6.annotated.vcf \
  --target-bed gencode_v50_cds_unpadded.bed \
  --query-tsv COLO829_spurfowl.somatic.variants.tsv.gz
```
