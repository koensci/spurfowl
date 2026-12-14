# Spurfowl (`spurfowl`)

<img src="docs/figures/spurfowl_logo.png" align="right" width="165" alt="Spurfowl logo" />

**Single-pass, zero-BAM genomic profiling directly from whole-exome sequencing (WES) and targeted DNA panel FASTQs.**

**`spurfowl`** is part of a pure-Rust genomics suite alongside [**`langur`**](https://github.com/koensci/langur) (RNA splicing/APA/expression) and [**`loris`**](https://github.com/koensci/loris) (RNA-seq genomic profiling). It is built in safe pure Rust (`#![deny(unsafe_code)]`, with `#[allow(unsafe_code)]` scoped strictly to read-only `memmap2::Mmap::map` calls) with strict bitwise determinism (`-t 1 == -t 4 == -t 8`) and `< 1.7 GB` peak memory footprint on 50–100× human WES.

<br clear="right" />

---

## Installation

### From crates.io
Requires Rust >= 1.87, `cmake`, and a C compiler (for `zlib-ng` decompression):
```bash
cargo install spurfowl
```

### From Source
```bash
git clone https://github.com/koensci/spurfowl.git
cd spurfowl
cargo build --release
./target/release/spurfowl --help
```

---

## Architecture (DNA-First, Zero Splice Graph)

1. **Zero-Copy `.sidx` v2 Padded Target + Whole-Genome Competitive Decoy Index (`mmap`)**
   - Merges capture BED intervals (or GENCODE CDS/exons) padded by `±200 bp` (configurable) into contiguous linear targets, while preserving exact unpadded exon boundaries (`TargetCoreBitmap` + `CoreIntervals`) for capture QC, callable-base TMB, and multi-gene focal CNV.
   - Extracts non-target homologous pseudogene/paralog regions (*PMS2CL*, *PTENP1*, *KRASP1*, *CHEK2*, MHC) via Alu/LINE-safe minimizer clustering (`decoy_max_target_occ = 24`, `decoy_min_hits = 3`), scoring paired reads competitively across targets + decoys for calibrated **MAPQ** (`AS1` vs. `AS2`).
   - Const-specialized 8-wide SWAR rolling minimizers (`k=19, w=8`), L1-friendly open-addressing seed tables, `R1 ∩ R2` paired target intersection, and 2-tier SIMD-friendly `i16` stack-banded Gotoh DP (`const HAS_N: bool` + self-padded Kogge-Stone `KS_PAD = 32`).
2. **Automatic Wave-0 3'-Adapter, 2-Color Poly-G & PE Dovetail Trimming (Enabled by Default)**
   - Deterministically probes the first `24,576` read pairs on Wave 0 (zero extra disk I/O, 100% invariant across `-t 1 == -t 4 == -t 8 == -t 16`) to detect universal kits (Illumina TruSeq, Nextera, Small RNA, BGI/MGI DNBSEQ), auto-learn custom 12-bp library adapters from PE dovetails, and precompile active-kit searchers once.
   - Trims exact 1–120+ bp paired-end read-through dovetail overhangs (including 5–7 bp TruSeq stubs in short-insert WES/cfDNA/FFPE libraries), 2-color NovaSeq/NextSeq poly-G tails, and confirmed 5–8 bp 3'-adapter stubs zero-copy before alignment, pileup, and active-region assembly (opt-out via `--no-adapter-trim`), plus a post-alignment concordant dovetail overhang guard.
3. **Thread-Invariant Streaming PCR / Optical Duplicate Collapsing & UMI Consensus**
   - 256-way sharded exact 64-bit `StreamingDeduper` keyed on `(chrom, 5'_r1, 5'_r2, orientation, umi_hash)` with per-chunk best-BQ representative selection and UMI-family consensus quality boosting, guaranteeing strict bitwise determinism across `-t 1 == -t 4 == -t 8 == -t 16`.
4. **Active-Region Local Haplotype Realignment (Indels 1–60+ bp, MNVs, ITDs)**
   - Buffers compact 2-bit/4-bit reads (with lossless `N`-base sentinel) only inside triggered active tiles with per-target and global arena ceilings.
   - Runs zero-clone 2-bit `k=31/21` local de Bruijn graph assembly + shifted-homopolymer CIGAR hints + support-ranked soft-clip ITD/large-deletion synthesis, followed by **fragment-level** linear-probability-space GATK Pair-HMM scoring (`ReadLikelihoods.marginalize`), affine-gap global Needleman-Wunsch atomic variant decomposition, and per-variant overlapping local REF counting.
5. **DNA-Specific Variant & Artifact Statistical Models**
   - Zero RNA-editing penalty (`A>G` / `T>C` treated neutrally).
   - Explicit models for FFPE (`C>T`/`G>A`) & 8-oxoG (`G>T`/`C>A`) `F1R2`/`F2R1` orientation bias and Fisher strand bias against per-target 50-bp local REF tile baselines, overdispersion-dampened diploid `GT`/`GQ`/`PL`, calibrated somatic `TLOD`/`NLOD`, left-aligned 1-read matched-normal indel/ITD veto, and zero-FASTA GENCODE ORF / `c.` & `p.` HGVS / canonical splice-site / 50-nt EJC NMD annotation.
6. **Single-Pass Biomarker, CNV & QC Suite + `.sprof` v2 Checkpoints**
   - **Allele-Specific CNV, cnLOH, Purity & Ploidy:** GC + target-length + outlier-clipped PoN PCA denoising, iterative purity-aware 7-state Beta-Binomial Viterbi HMM, matched-normal confirmed het-SNP injection, sex-chromosome/chrM handling, and focal gene-level amplification/HomDel detection.
   - **TMB** (exact unpadded core callable-base denominator), **MSI** (motif/tract-length stutter baseline + paired TV-distance/chi-square), **Cross-Sample Contamination** (truncation-conditioned VerifyBamID 3-component mixture MLE), **DNA Sex QC** (GRCh38 `chrX`/`chrY` non-PAR), **DepMap/CCLE Cell-Line Authentication & 2-Line Mixture Deconvolution** (log-space Beta-Binomial + HWE-null & discordant-hom gating), **Cohort Sample-Swap Kinship**, and **Distinct-kmer Unmapped Microbial/Viral/Mouse-PDX Screening**.
   - **`.sprof` v2 Checkpoints:** Compact gzipped + CRC32-verified sample profiles with `.sidx`/`.sann`/singleton provenance for instant reuse in `spurfowl somatic` and `spurfowl cohort-qc`.

---

## CLI Surface

```bash
# 1. Build zero-copy .sidx v2 index (capture BED or GENCODE GTF + competitive decoys)
spurfowl index --fasta GRCh38.fa --bed capture_targets.bed --pad 200 -o wes.sidx

# 2. Build zero-copy .sann v1 companion annotation, PoN, fingerprint, and microbial DB
spurfowl build-db -x wes.sidx --fasta GRCh38.fa \
  --gnomad gnomad.vcf.gz --clinvar clinvar.vcf.gz --hotspots hotspots.tsv \
  --pon pon.vcf.gz --fp-snps fp_snps.tsv --cell-lines-meta Model.csv \
  --cell-lines-gt depmap_gt.tsv --microbial-manifest microbial.tsv -o wes.sann

# 3. Inspect and verify .sann v1 REF compatibility against .sidx
spurfowl inspect-db -d wes.sann -x wes.sidx

# 4. Single-sample profiling (germline or tumor-only somatic) + optional .sprof checkpoint
spurfowl profile -t 8 -x wes.sidx -d wes.sann --gtf gencode.v50.basic.annotation.gtf \
  --mode germline -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --keep-singletons --emit-profile sample.sprof -o results/SAMPLE

# Direct zero-temp-disk streaming from sracha or samtools fastq via stdin:
sracha fastq -t 8 SRR_ACCESSION -Z | \
  spurfowl profile -t 8 -x wes.sidx -d wes.sann -1 - --interleaved -o results/SRR_ACCESSION

# 5. Paired Tumor-Normal somatic profiling (from raw FASTQs OR .sprof checkpoints)
spurfowl somatic -t 8 -x wes.sidx -d wes.sann --gtf gencode.v50.basic.annotation.gtf \
  --tumor-r1 T_R1.fq.gz --tumor-r2 T_R2.fq.gz \
  --normal-r1 N_R1.fq.gz --normal-r2 N_R2.fq.gz -o results/PAIR

# Instant re-analysis from .sprof checkpoints (alias: `spurfowl compare`):
spurfowl compare -t 8 -x wes.sidx -d wes.sann --gtf gencode.v50.basic.annotation.gtf \
  --tumor-profile tumor.sprof --normal-profile normal.sprof -o results/PAIR

# 6. Multi-sample cohort QC, pairwise sample-swap kinship, and CNV PoN builder
spurfowl cohort-qc -t 8 -x wes.sidx -d wes.sann -s cohort_manifest.tsv -o results/cohort
```

### Output Files

- `spurfowl profile`: `.variants.vcf.gz`, `.variants.tsv.gz`, `.cnv.tsv.gz`, `.cnv.segments.tsv`, `.cnv.focal.tsv`, `.msi.tsv`, `.tmb.tsv`, `.qc.tsv`, plus `.fingerprint.tsv` & `.microbial.tsv` (when `.sann` tracks are present) and optional `--emit-profile <path.sprof>`.
- `spurfowl somatic` / `spurfowl compare`: `.somatic.vcf.gz`, `.somatic.variants.tsv.gz`, `.somatic.cnv.tsv.gz`, `.somatic.cnv.segments.tsv`, `.somatic.cnv.focal.tsv`, `.somatic.loh.tsv`, `.somatic.msi.tsv`, `.somatic.tmb.tsv`, `.somatic.qc.tsv`.
- `spurfowl cohort-qc`: `cohort_summary.tsv`, `cohort_pairwise_kinship.tsv`, `cohort_cnv_pon.tsv`.

---

## Release Benchmark (`wes_bench`, Apple Silicon macOS)

Measured via `/usr/bin/time -l` on a 12 Mb 6-chromosome synthetic WES panel (1,200 exons + 24 98%-identical homologous pseudogene decoys, 279,160 2×150 paired-end reads = 83.7 Mb sequence, 15% PCR duplicates, 78 planted truth variants + 10 FFPE C>T artifacts):

| Metric | Baseline (v4) | Current (v5) |
|---|---|---|
| `.sidx` build (`12 Mb / 1,200 exons + 24 decoys`) | 0.17 s, 8.47 MB `.sidx`, 46.1 MB footprint | **0.15 s**, 8.48 MB `.sidx`, **38.6 MB** peak footprint |
| `spurfowl profile -t 1` | 4.74 s (58.9k pairs/s, 17.7 Mb/s), 44.0 MB | **1.29 s** (**3.67× faster**, 216.8k pairs/s, 65.0 Mb/s), 63.0 MB |
| `spurfowl profile -t 4` | 1.93 s (144.9k pairs/s, 43.5 Mb/s), 66.1 MB | **0.71 s** (**2.72× faster**, 390.6k pairs/s, 117.2 Mb/s), 71.1 MB |
| `spurfowl profile -t 8` | 1.46 s (191.1k pairs/s, 57.3 Mb/s), 74.6 MB | **0.62 s** (**2.35× faster**, 453.1k pairs/s, 135.9 Mb/s), **72.5 MB** |
| Bitwise determinism (`-t 1` vs `-t 8` `.variants.vcf.gz`) | 100% bit-for-bit identical | **100% bit-for-bit identical** |
| SNV recall (`50/50`, incl. A>G / T>C) | 100.0% | **100.0%** |
| MNV recall (`10/10`, 2-bp) | 100.0% | **100.0%** |
| Indel recall (`15/15`: 3 bp, 12 bp ins, 15 bp & 52 bp del) | 100.0% | **100.0%** |
| ITD recall (`3/3`, 36 bp tandem duplication) | 100.0% | **100.0%** |
| FFPE `C>T` F1R2 artifact rejection (`10/10`) | 100.0% | **100.0%** |
| Paralog decoy false positives (`0/24` loci) | 0 FP | **0 FP** |
| Overall variant calling (`TP=78, FP=0, FN=0`) | Precision = 1.0000, Recall = 1.0000, F1 = 1.0000 | **Precision = 1.0000, Recall = 1.0000, F1 = 1.0000** |

---

## Real Human WES Validation (GIAB HG002 & SEQC2 HCC1395/HCC1395BL)

Measured via `/usr/bin/time -l` on Apple Silicon macOS (`-t 8`, zero BAMs, zero external `.sann` DB):

### 1. Real GRCh38 `.sidx` Indexing (`spurfowl index -t 8`)
| Index | Targets | Core / Padded bp | Competitive Decoys | Build Time | `.sidx` Size |
|---|---:|---:|---:|---:|---:|
| IDT Exome (`idt_capture_novogene.grch38.bed`, ±200 bp) | 161,067 | 38.86 Mb / 111.27 Mb | 213,399 (223.0 Mb) | **10.44 s** | **921 MB** |
| GENCODE v50 CDS/Exons (`gencode.v50.basic.annotation.gtf`, ±200 bp) | 172,276 | 37.06 Mb / 114.59 Mb | 221,896 (268.8 Mb) | **12.21 s** | **1.02 GB** |

### 2. GIAB HG002 Germline WES (`SRR14724472`, 18.65M 2×151 PE = 37.3M reads, 55.1× mean depth)
Evaluated against NIST `HG002_GRCh38_1_22_v4.2.1` inside `idt_capture_novogene.grch38.bed ∩ benchmark_noinconsistent.bed` (`36,050,672 bp`, 25,432 truth SNVs + 1,129 truth indels):

| Version | Evaluation | SNV Prec | SNV Rec | **SNV F1** | Indel Prec | Indel Rec | **Indel F1** | **All F1** | GT Conc. | Wall Time (`-t 8`) | Peak Footprint |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v1 (baseline) | Exact normalized | 93.38% | 97.05% | 95.18% | 78.19% | 78.74% | 78.46% | 94.18% | 98.30% | 197.7 s | 1.58 GB |
| v2 (+MAPQ/AB/MNV) | Exact normalized | 99.00% | 97.61% | 98.30% | 85.81% | 76.09% | 80.66% | 97.58% | 98.18% | 197.1 s | 1.67 GB |
| v3 (+GATK indel marginalize, k=31/21, HP+1) | Exact normalized | 99.00% | 97.60% | 98.29% | 92.43% | 90.88% | 91.65% | 98.01% | 98.50% | 264.1 s | 1.65 GB |
| v3 (+GATK indel marginalize) | Haplotype-equiv (`hap.py`-style) | 99.00% | 97.60% | 98.29% | 92.97% | 91.41% | 92.18% | 98.03% | 98.50% | 264.1 s | 1.65 GB |
| v4 (+Wave-0 adapter/poly-G/dovetail trim) | Exact normalized | 99.00% | 97.61% | 98.30% | 93.25% | 90.61% | 91.91% | 98.03% | 98.48% | 264–349 s* | 1.70 GB |
| **v5 (pipelined align + coalescent GT + MSI/ploidy)** | **Exact normalized** | **98.98%** | **97.61%** | **98.29%** | **93.38%** | **89.90%** | **91.61%** | **98.01%** | **99.37%** | **189.8 s** *(align 134.0 s, 1.97×)* | **1.63 GiB** |
| **v5 (pipelined align + coalescent GT + MSI/ploidy)** | **Haplotype-equiv (`hap.py`-style)** | **98.98%** | **97.61%** | **98.29%** | **93.93%** | **90.43%** | **92.15%** | **98.03%** | **99.37%** | **189.8 s** *(io 0.02 s)* | **1.63 GiB** |

*\*Pre-compiled `AdapterProfile` finder optimization eliminated uncompiled `memmem` overhead; v5 adds TargetDecoyBitmap, SCORE_ONLY decoy DP, double-buffered parallel `.fastq.gz` streaming (`io=0.02s`), GATK coalescent diploid GT prior (`HOM→HET` cut 59%: `393 → 161`, `HET→HOM = 1`), and calibrated single-sample MSI & ploidy.*

- **Capture & QC (v5):** `Mapped = 92.14%`, `On-target = 63.75%`, `Off-target decoy = 7.14%`, `Duplicates = 8.70%`, `Adapter-trimmed = 3.69%`, `PolyG-trimmed = 0.51%`, `Mean/Median DP = 55.1× / 49.0×`, `≥10× = 98.00%`, `≥20× = 92.42%`, `Fold80 = 1.84`, `Insert median = 253 bp`, `Ti/Tv = 2.261`, **`MSI = 1.77% (MSS)`** *(fixed from `11.31% MSI_High` while retaining `33.16% MSI_High` detection on HCT116)*, **`Est_Ploidy = 2.00`** *(fixed from `3.20`)*, `Est_Purity = 1.00`, `Inferred sex = XY_Male (chrX=0.483, chrY=0.380)`.

### 3. SEQC2 HCC1395 / HCC1395BL Paired Tumor-Normal WES (`SRR7890876` + `SRR7890880`, 68.4M 2×150 PE = 136.8M reads / 20.5 Gb)
Run end-to-end with `spurfowl -t 8 somatic` on `grch38_gencode_v50.sidx` (zero `.sann` DB, zero BAMs), scored against SEQC2 v1.2.1 High-Confidence truth across `GENCODE_v50 ∩ SEQC2_HC` (`40.36 Mb`; only `24.10 Mb` of GENCODE v50 exons had ≥20× depth in this Agilent V6 WES library, with short `168 bp` median insert size producing `34.2%` TruSeq adapter read-through):

| Version | SNV Prec | SNV Rec (all 40.4 Mb) | **SNV F1** | SNV FP | **Indel TP / FP** | Swap-QC | Sex QC (T / N) | Purity / Ploidy | Wall Time (`-t 8`) | Peak Footprint |
|---|---:|---:|---:|---:|---:|---|---|---|---:|---:|
| v2 (pre-tuning) | 76.14% | 68.37% (69.1% w/ MNVs) | 72.04% | 126 | 7 / 334 | `SAMPLE_SWAP_MISMATCH` | `XO_or_LOY` / `XO_or_LOY` | 1.00 / 2.80 | 741.4 s | 1.62 GB |
| v3 (+MAPQ/swap/sex/HP) | 92.40% | 64.12% (65.8% w/ MNVs) | 75.70% | 31 | 8 / 197 | `Same_Donor_Tumor_LOH` | `XX_Female` / `XX_Female` | 1.00 / 2.80 | 845.7 s | 1.62 GB |
| v4 (+Wave-0 adapter/dovetail trim) | 92.84% | 63.95% (66.3% w/ MNVs) | 75.73% | 29 | 11 / 57 *(−71% FPs, +38% TPs)* | `Same_Donor_Tumor_LOH` | `XX_Female` / `XX_Female` | 1.00 / 2.80 | 806.7 s *(−39 s faster)* | 1.64 GB |
| **v5 (+Normal Pair-HMM probe & STR LOD)** | **93.55%** | **64.12% (66.5% w/ MNVs)** | **76.08%** | **26** | **10 / 5** *(−91.2% FPs, Prec 66.7%, F1 51.3%)* | **`Same_Donor_Tumor_LOH`** | **`XX_Female` / `XX_Female`** | **1.00 / 2.80** | **644.1 s** *(align 510.7 s, io 0.04 s)* | **1.49 GiB (1.60 GB)** |

- **Hallmarked biology recovered (zero external DB):**
  - **Matched-Normal Pair-HMM Haplotype Verification + Repeat-Stutter LOD:** Re-scores Normal reads directly against Tumor-assembled indel haplotypes (`TumorHaplotypeProbe`) alongside multi-base homopolymer/GC/STR stutter LLR, cutting paired somatic indel FPs **−91.2%** (`57 → 5`, precision `16.2% → 66.7%`, F1 `23.9% → 51.3%`) while improving SNV precision to `93.55%` (`FP = 26`, 12 of which sit in `IGHV3` B-cell somatic hypermutation loci of HCC1395BL).
  - **Automatic Wave-0 Adapter Detection:** Auto-locked `AGATCGGAAGAG` on R1 & R2 (`32.5%` dovetail / `34.2%` adapter read-through on HCC1395; `32.7%` / `34.2%` on HCC1395BL).
  - **Purity, Ploidy & MSI:** `Est_Purity = 1.00`, `Est_Ploidy = 2.80` (matches HCC1395's published 100%-pure near-triploid ~2.85 karyotype), **`MSI = 0.81% (MSS)`** *(fixed from `4.10% MSI_Low` via paired LOH-collapse guard)*.
  - **Focal CNVs:** `CDKN2A` `Focal_HomDel` (`log2R = -7.39`, `est_CN = 0.01`), `PTEN` `Focal_HomDel` (`log2R = -1.68`, `est_CN = 0.63`).
  - **Acquired LOH:** 100% acquired LOH detected across chr1p segments (`mean tumor folded BAF = 0.996–1.000`).
  - **Driver annotation (with GENCODE v50 GTF):** `BRCA2` `chr13:32339132 G>T` (`Nonsense_PTC`, `c.4777G>T`, `p.E1593*`, `VAF = 0.422`), `TMB_Nonsyn = 16.43/Mb`.

### 4. Unseen Real-World WES Validation (Zero Vendor BED, Zero External `.sann` DB)
Evaluated out-of-the-box on `grch38_gencode_v50.sidx` across three completely unseen public WES datasets covering a different germline individual/kit, an MSI-High colorectal cancer positive control, and a deep paired melanoma tumor-normal pair:

| Dataset (SRA) | Mode / Depth | Key Findings & Validation Metrics | Wall Time (`-t 8`) |
|---|---|---|---:|
| **GIAB HG001 / NA12878** (`SRR14724463`, 37.3M PE, NovaSeq TruSeq Exome) | Germline, `80.8×` | Unpadded GENCODE v50 CDS ∩ HG001 v4.2.1 HC (`33.56 Mb`, zero TruSeq BED): **GT Conc = 99.48%**, **SNV Prec = 94.92%** (**98.83%** at `MQ≥48`), **SNV Rec = 88.43%** (~12% of GENCODE CDS uncaptured by TruSeq), **`MSI = 0.84% (MSS)`**, **`Inferred_Sex = XX_Female`**, auto-trimmed `22.0%` TruSeq adapters & `1.3%` poly-G | **438.2 s** (`io=0.02 s`) |
| **Parental HCT116 CRC** (`SRR5192948`, 39.2M PE, HiSeq 2500) | Tumor-Only, `82.0×` | **`MSI = 33.16% (MSI_High)`** (18.7× separation vs. HG002's `1.77% MSS`), **`Inferred_Sex = XO_or_LOY`** (matches `45,X,-Y`), hallmark drivers recovered: *KRAS* `p.G13D`, *PIK3CA* `p.H1047R`, *CTNNB1* `p.S45del`, *MLH1* `p.S252*`, *MSH3* `p.K383fs`, *TGFBR2* `p.K128fs`, *ACVR2A* `p.K437fs`, *BAX* `p.E41fs` | **168.3 s** (`io=0.02 s`) |
| **COLO829 / COLO829BL Melanoma** (`SRR29788256` + `SRR29788255`, 176.6M PE, NovaSeq 6000) | Paired Somatic, `174× / 182×` | vs. NYGC GRCh38 HC (`NovaSeq ∩ HiSeqX`, `37.06 Mb` CDS): **SNV Prec = 89.18%, Rec = 91.32%, F1 = 90.24%** (`305/334` TPs, `37` FPs, `8/8` UV dinucleotide MNVs recovered), **Indel FPs = 0** *(0/7 truth indels passed at 175× due to the 192 MB active-region arena ceiling filling early)*; drivers **BRAF** `p.V600E` (`207/321` vs `2/209` TiN) & **SF3B1** `p.P718L`; UV **`78.4% C>T/G>A`**, `TMB = 5.49/Mb` nonsyn, **`Est_Purity = 1.00`, `Est_Ploidy = 3.10`**, **`MSI = 0.93% (MSS)`**, `Swap_QC = Same_Donor_Subline`, `Normal = XY_Male / Tumor = XX_Female` | **2,413.5 s** (`io=0.04 s`) |

```bash
# Reproducible CLI invocations:
spurfowl index -t 8 --fasta GRCh38_no_alt.fa --bed idt_capture_novogene.grch38.bed --pad 200 -o grch38_idt.sidx
spurfowl profile -t 8 -x grch38_idt.sidx --gtf gencode.v50.basic.annotation.gtf --mode germline \
  -1 SRR14724472_1.fastq.gz -2 SRR14724472_2.fastq.gz -o HG002_spurfowl

spurfowl somatic -t 8 -x grch38_gencode_v50.sidx --gtf gencode.v50.basic.annotation.gtf \
  --tumor-name HCC1395 --tumor-r1 SRR7890876_1.fastq.gz --tumor-r2 SRR7890876_2.fastq.gz \
  --normal-name HCC1395BL --normal-r1 SRR7890880_1.fastq.gz --normal-r2 SRR7890880_2.fastq.gz \
  -o HCC1395_somatic
```

---

## Verification

```bash
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
cargo build --release --bin spurfowl --example wes_bench
target/release/examples/wes_bench target/release/spurfowl
```

---

## License

MIT License — see [LICENSE](https://github.com/koensci/spurfowl/blob/main/LICENSE).
