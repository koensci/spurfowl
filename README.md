# Spurfowl

<img src="docs/figures/spurfowl_logo.png" align="right" width="165" alt="Spurfowl logo" />

**Single-pass, zero-BAM genomic profiling directly from whole-exome sequencing (WES) and targeted DNA panel FASTQs.**

**`spurfowl`** (`v0.3.1`) is part of a pure-Rust genomics suite alongside [**`langur`**](https://github.com/koensci/langur) (RNA splicing/APA/expression), [**`loris`**](https://github.com/koensci/loris) (RNA-seq genomic profiling), and [**`drongo`**](https://github.com/koensci/drongo) (chromatin & 3D-genome profiling), powered by shared `genomics-rs` (`0.1.2`) crates and the unified `.gann v1` companion database format. It enforces `#![forbid(unsafe_code)]` across the entire workspace (zero direct `memmap2`, `statrs`-free), runs built-in zero-setup DepMap + *Mycoplasma*/viral/17-vector QC by default (opt out via `--no-qc`), emits tabix-ready SAMv1 BGZF `.vcf.gz`/`.variants.tsv.gz`/`.fp_sites.tsv.gz` outputs, guarantees strict bitwise determinism (`-t 1 == -t 4 == -t 8 == -t 12`), and runs in `~1.1–1.8 GiB` peak memory footprint on 35–85× human WES (`2.85 GiB` on 175× paired WES).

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

1. **Zero-Copy `.sidx` v3 Cache-Compact Padded Target + Whole-Genome Competitive Decoy Index (`mmap`)**
   - Merges capture BED intervals (or GENCODE CDS/exons) padded by `±200 bp` (configurable) into contiguous linear targets, while preserving exact unpadded exon boundaries (`TargetCoreBitmap` + `CoreIntervals`), per-tile decoy homology (`TargetDecoyBitmap`), and sparse reference `N`-base runs (`TargetAmbigRuns`) for capture QC, callable-base TMB, and multi-gene focal CNV.
   - Extracts non-target homologous pseudogene/paralog regions (*PMS2CL*, *PTENP1*, *KRASP1*, *CHEK2*, MHC) via Alu/LINE-safe minimizer clustering (`decoy_max_target_occ = 8`, `decoy_min_hits = 5`), scoring paired reads competitively across targets + decoys for calibrated **MAPQ** (`AS1` vs. `AS2`).
   - Cache-compact Structure-of-Arrays bucket tables (`u32` offsets + `u32` keys + 8-byte inline/multi `MinSlot`) paired with an L2/SLC-resident 1-word 3-probe blocked Bloom filter, const-specialized 8-wide SWAR rolling minimizers (`k=19, w=8`), 3-phase batched probing, F1R2/F2R1 anchored mate fast-path, `R1 ∩ R2` paired target intersection, short-mate single-end rescue, 2-tier auto-vectorized NEON/SSE `i16` stack-banded Gotoh DP (`const HAS_N: bool` + Kogge-Stone `KS_PAD = 32`), and a 3-stage Reader → Parallel Align → Dedicated Merge streaming pipeline.
2. **Automatic Wave-0 3'-Adapter, 2-Color Poly-G & PE Dovetail Trimming (Enabled by Default)**
   - Deterministically probes the first `24,576` read pairs on Wave 0 (zero extra disk I/O, invariant across `-t`) to detect universal kits (Illumina TruSeq, Nextera, Small RNA, BGI/MGI DNBSEQ), auto-learn custom 12-bp library adapters from PE dovetails, and precompile active-kit searchers once.
   - Trims exact 1–120+ bp paired-end read-through dovetail overhangs (including 5–7 bp TruSeq stubs in short-insert WES/cfDNA/FFPE libraries), 2-color NovaSeq/NextSeq poly-G tails, and confirmed 5–8 bp 3'-adapter stubs zero-copy before alignment, pileup, and active-region assembly (opt-out via `--no-adapter-trim`), plus a post-alignment concordant dovetail overhang guard.
3. **Thread-Invariant Streaming PCR / Optical Duplicate Collapsing**
   - 256-way sharded exact 64-bit `StreamingDeduper` keyed on `(chrom, 5'_r1, 5'_r2, orientation, umi_hash)` with per-chunk best-BQ representative selection and intra-chunk (local/optical) UMI-family consensus boosting, guaranteeing strict bitwise determinism across thread counts (`-t 1 == -t 4 == -t 8`).
4. **Active-Region Local Haplotype Realignment (Indels 1–60+ bp, MNVs, ITDs)**
   - Buffers compact 2-bit/4-bit reads (with lossless `N`-base sentinel) only inside triggered active tiles with interior-event gating (`>= 8 bp` from read ends, `MAPQ >= 15`, `mean_Q >= 20` on soft-clip tails), configurable global (`--max-arena-mb`, default 192 MiB) and per-target arena ceilings, deterministic core/splice-flank priority + rate-based cold-tile eviction, and `.qc.tsv` eviction/drop telemetry.
   - Runs zero-clone 2-bit `k=31/21` local de Bruijn graph assembly + shifted-homopolymer CIGAR hints + support-ranked soft-clip ITD/large-deletion synthesis, followed by **fragment-level** SIMD-vectorizable `f32` (with exact `f64` overflow/underflow fallback) forward linear-probability-space GATK Pair-HMM scoring (`ReadLikelihoods.marginalize`), affine-gap global Needleman-Wunsch atomic variant decomposition, and per-variant overlapping local REF counting.
5. **DNA-Specific Variant & Artifact Statistical Models**
   - Zero RNA-editing penalty (`A>G` / `T>C` treated neutrally).
   - Explicit models for FFPE (`C>T`/`G>A`) & 8-oxoG (`G>T`/`C>A`) `F1R2`/`F2R1` orientation bias and Fisher strand bias against per-target 50-bp local REF tile baselines, overdispersion-dampened diploid `GT`/`GQ`/`PL`, calibrated somatic `TLOD`/`NLOD`, left-aligned 1-read matched-normal indel/ITD veto, and zero-FASTA GENCODE `MANE_Select`-prioritized ORF / 3'-shifted `c.` & `p.` HGVS / canonical splice-site / 50-nt EJC NMD annotation.
6. **Single-Pass Biomarker, CNV & QC Suite + `.sprof` v2 Checkpoints**
   - **Allele-Specific CNV, cnLOH, Purity & Ploidy:** GC + target-length + outlier-clipped PoN PCA denoising, iterative purity-aware 7-state Beta-Binomial Viterbi HMM, matched-normal confirmed het-SNP injection, sex-chromosome/chrM handling, and purity/ploidy-aware focal gene-level amplification/HomDel detection.
   - **TMB** (somatic modes only; exact unpadded core callable-base denominator; `NA` in germline mode), **MSI** (motif/tract-length stutter baseline + exact `chi2_sf` / paired TV-distance), **Cross-Sample Contamination** (truncation-conditioned VerifyBamID 3-component mixture MLE), **DNA Sex QC** (GRCh38 `chrX`/`chrY` non-PAR), **Zero-Setup Built-In Forensic QC (Enabled by Default)** — lazy-loaded embedded GRCh38 DepMap/CCLE cell-line authentication (`180` FP SNPs × `1,042` cell lines) + 2-line mixture deconvolution + 8 lab *Mycoplasma*/*Acholeplasma* species + 6 oncogenic/lab viruses + 17 PerturbAtlas engineering/selection vector cassettes with zero `-d` DB required (pass `-d <db.gann>` for full gnomAD/ClinVar/PoN/PDX-mouse annotation, or `--no-qc` to disable), and **3-Way Cross-Assay Cohort Sample-Swap Kinship** across `loris`, `spurfowl`, and `drongo` `.fp_sites.tsv.gz` / `.qc.tsv` outputs.
   - **`.sprof` v2 Checkpoints:** Compact gzipped + CRC32-verified sample profiles with `.sidx`/`.gann`/singleton provenance for reuse in `spurfowl compare` and `spurfowl cohort-qc`.

---

## CLI Surface

```bash
# 1. Build and inspect zero-copy .sidx v3 index (capture BED or GENCODE GTF + competitive decoys)
spurfowl index --fasta GRCh38.fa --bed capture_targets.bed --pad 200 -o wes.sidx
spurfowl inspect-index -x wes.sidx --verify-crc

# 2. Build zero-copy canonical .gann v1 companion annotation, PoN, fingerprint, and microbial DB
spurfowl build-db -x wes.sidx --fasta GRCh38.fa \
  --gnomad gnomad.vcf.gz --clinvar clinvar.vcf.gz --hotspots hotspots.tsv \
  --pon pon.vcf.gz --fp-snps fp_snps.tsv --cell-lines-meta Model.csv \
  --cell-lines-gt depmap_gt.tsv --microbial-manifest microbial.tsv -o wes.gann

# 3. Inspect and verify .gann v1 (or legacy .lann/.sann) REF compatibility against .sidx
spurfowl inspect-db -d wes.gann -x wes.sidx --verify-crc

# 4. Single-sample profiling (germline or tumor-only somatic) + optional .sprof checkpoint
spurfowl profile -t 8 -x wes.sidx -d wes.gann --gtf gencode.v50.basic.annotation.gtf \
  --mode germline -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz \
  --keep-singletons --emit-profile sample.sprof -o results/SAMPLE

# Direct zero-temp-disk streaming from sracha or samtools fastq via stdin:
sracha fastq -t 8 SRR_ACCESSION -Z | \
  spurfowl profile -t 8 -x wes.sidx -d wes.gann -1 - --interleaved -o results/SRR_ACCESSION

# 5. Paired Tumor-Normal somatic profiling (from raw FASTQs OR .sprof checkpoints)
spurfowl compare -t 8 -x wes.sidx -d wes.gann --gtf gencode.v50.basic.annotation.gtf \
  --tumor-r1 T_R1.fq.gz --tumor-r2 T_R2.fq.gz \
  --normal-r1 N_R1.fq.gz --normal-r2 N_R2.fq.gz -o results/PAIR

# Instant re-analysis from .sprof checkpoints:
spurfowl compare -t 8 -x wes.sidx -d wes.gann --gtf gencode.v50.basic.annotation.gtf \
  --tumor-profile tumor.sprof --normal-profile normal.sprof -o results/PAIR

# 6. Unified 3-way cross-assay cohort QC & pairwise sample-swap kinship (loris + spurfowl + drongo)
spurfowl cohort-qc -i results/loris_dir results/spurfowl_dir results/drongo_dir -o results/cohort

# Or on-the-fly WES batch profiling + CNV PoN builder:
spurfowl cohort-qc -t 8 -x wes.sidx -d wes.gann -s cohort_manifest.tsv -o results/cohort
```

### Output Files

- `spurfowl profile`: `.variants.vcf.gz` (SAMv1 BGZF), `.variants.tsv.gz` (SAMv1 BGZF), `.fp_sites.tsv.gz` (SAMv1 BGZF, bare-chrom cross-assay kinship table), `.fingerprint.tsv` & `.microbial.tsv` (emitted by default via the embedded DepMap + *Mycoplasma*/viral/vector QC panel or `-d <.gann>`; opt out via `--no-qc`), `.cnv.tsv.gz`, `.cnv.segments.tsv`, `.cnv.focal.tsv`, `.msi.tsv`, `.tmb.tsv`, unified `.qc.tsv` (10 canonical leading columns: `Sample`, `Total_Fragments`, `Mapped_Pct`, `Duplicate_Pct`, `Inferred_Sex`, `Contam_Alpha`, `Contam_Status`, `FP_Status`, `FP_TopMatch`, `Mycoplasma_Status`, followed by WES metrics), and optional `--emit-profile <path.sprof>`.
- `spurfowl compare`: `.somatic.vcf.gz`, `.somatic.variants.tsv.gz`, `.somatic.cnv.tsv.gz`, `.somatic.cnv.segments.tsv`, `.somatic.cnv.focal.tsv`, `.somatic.loh.tsv`, `.somatic.msi.tsv`, `.somatic.tmb.tsv`, `.somatic.qc.tsv`.
- `spurfowl cohort-qc`: `<out>.cohort_qc.tsv`, `<out>.cohort_kinship.tsv`, `<out>.cohort_swaps.tsv`, plus `<out>.cohort_cnv_pon.tsv` (in `-x` + `-s` batch mode).

---

## Synthetic Smoke & Determinism Benchmark (`wes_bench`, Apple Silicon macOS)

End-to-end synthetic regression/determinism smoke test on a 12 Mb 6-chromosome panel (1,200 exons + 24 98%-identical homologous pseudogene decoys, 279,160 error-free Q40 2×150 paired-end reads = 83.7 Mb sequence, 15% PCR duplicates, 78 planted variants + 10 FFPE C>T artifacts; note this verifies pipeline wiring, throughput scaling, and `-t 1 == -t 8` bitwise determinism rather than real-world accuracy):

| Metric | Internal Baseline (v4) | `v0.1.0` | `v0.2.0` | **`v0.3.0`** |
|---|---|---|---|---|
| `.sidx` build (`12 Mb / 1,200 exons + 24 decoys`) | 0.17 s, 8.47 MB, 46.1 MB | 0.05 s, 8.48 MB, 38.8 MB | 0.15 s, 6.03 MB `.sidx` v3, 37.2 MB | **0.05 s**, **6.03 MB** `.sidx` v3, **37.3 MB** footprint |
| `spurfowl profile -t 1` | 4.74 s (58.9k pairs/s, 17.7 Mb/s) | 1.33 s (209.7k pairs/s, 62.9 Mb/s) | 0.70 s (400.7k pairs/s, 120.2 Mb/s), 72.2 MB | **0.69 s** (**402.7k pairs/s**, 120.8 Mb/s), 77.5 MB |
| `spurfowl profile -t 4` | 1.93 s (144.9k pairs/s, 43.5 Mb/s) | 0.78 s (357.5k pairs/s, 107.3 Mb/s) | 0.22 s (1.270M pairs/s, 380.9 Mb/s), 98.7 MB | **0.21 s** (**1.318M pairs/s**, 395.4 Mb/s), 102.4 MB |
| `spurfowl profile -t 8` | 1.46 s (191.1k pairs/s, 57.3 Mb/s) | 0.68 s (409.0k pairs/s, 122.7 Mb/s) | 0.15 s (1.863M pairs/s, 558.9 Mb/s), 106.6 MB | **0.14 s** (**1.976M pairs/s**, **592.7 Mb/s**), 115.6 MB |
| Bitwise determinism (`-t 1` vs `-t 8` `.variants.vcf.gz`) | 100% bit-for-bit identical | 100% bit-for-bit identical | 100% bit-for-bit identical | **100% bit-for-bit identical** |
| Planted variants (`50` SNVs, `10` MNVs, `15` indels 3–52 bp, `3` 36-bp ITDs) | 78/78 TP, 0 FP | 78/78 TP, 0 FP | 78/78 TP, 0 FP (`F1 = 1.0000`) | **78/78 TP, 0 FP** (`F1 = 1.0000`) |
| FFPE `C>T` F1R2 artifact rejection (`10/10`) & paralog decoys (`0/24` FP) | 100% / 0 FP | 100% / 0 FP | 100% / 0 FP | **100% / 0 FP** |

---

## Real Human WES Benchmarks (`v0.2.0` Verification Runs)

Measured on Apple Silicon macOS (M4 Max, `-t 8`, zero BAMs, zero external `.sann` DB, `/usr/bin/time -l` wall time and peak memory footprint; evaluation scripts in [`benchmarks/`](benchmarks/README.md)). Note that **GIAB HG002** and **SEQC2 HCC1395/HCC1395BL** were used as **development/calibration datasets** across internal milestones `v1–v5` (and HCT116 was used to check single-sample MSI threshold calibration); head-to-head comparisons against `BWA-MEM2 + GATK/DeepVariant/Mutect2` are planned next.

### 1. Real GRCh38 `.sidx` v3 Indexing (`spurfowl index -t 8`)
| Index | Targets | Core / Padded bp | Competitive Decoys | MSI Loci | Build Time | `.sidx` v3 Size *(vs. v2)* |
|---|---:|---:|---:|---:|---:|---:|
| IDT Exome (`idt_capture_novogene.grch38.bed`, ±200 bp) | 161,067 | 38.86 Mb / 111.27 Mb | 213,399 (223.0 Mb) | 28,363 | **10.6 s** *(was 22.6 s)* | **727 MiB** *(−21.1% vs. 921 MiB)* |
| GENCODE v50 CDS/Exons (`gencode.v50.basic.annotation.gtf.gz`, ±200 bp) | 172,276 | 37.06 Mb / 114.59 Mb | 221,896 (268.8 Mb) | 31,020 | **12.2 s** *(was 22.9 s)* | **813 MiB** *(−20.6% vs. 1.00 GiB)* |

### 2. Development Set A: GIAB HG002 Germline WES (`SRR14724472`, 18.65M 2×151 PE, 55.1× mean depth)
Evaluated with [`benchmarks/eval_giab.py`](benchmarks/eval_giab.py) and [`benchmarks/eval_hap_equiv.py`](benchmarks/eval_hap_equiv.py) against NIST `HG002_GRCh38_1_22_v4.2.1` inside `idt_capture_novogene.grch38.bed ∩ benchmark_noinconsistent.bed` (`36,050,672 bp`, 25,432 truth SNVs + 1,129 truth indels):

| Milestone | Evaluation | SNV Prec | SNV Rec | **SNV F1** | Indel Prec | Indel Rec | **Indel F1** | **All F1** | GT Conc. | Wall Time (`-t 8`) | Peak Footprint |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v1 (baseline) | Trimmed exact-allele | 93.38% | 97.05% | 95.18% | 78.19% | 78.74% | 78.46% | 94.18% | 98.30% | 197.7 s | 1.58 GB |
| v2 (+MAPQ/AB/MNV) | Trimmed exact-allele | 99.00% | 97.61% | 98.30% | 85.81% | 76.09% | 80.66% | 97.58% | 98.18% | 197.1 s | 1.67 GB |
| v3 (+GATK indel marginalize, k=31/21, HP+1) | Trimmed exact-allele | 99.00% | 97.60% | 98.29% | 92.43% | 90.88% | 91.65% | 98.01% | 98.50% | 264.1 s | 1.65 GB |
| v4 (+Wave-0 adapter/poly-G/dovetail trim) | Trimmed exact-allele | 99.00% | 97.61% | 98.30% | 93.25% | 90.61% | 91.91% | 98.03% | 98.48% | 264–349 s | 1.70 GB |
| v5 (`v0.1.0`, pipelined align + coalescent GT) | Trimmed exact-allele | 98.98% | 97.61% | 98.29% | 93.38% | 89.90% | 91.61% | 98.01% | 99.37% | 189.8 s | 1.63 GiB |
| `v0.1.1` (pre-opt: forward M+I Pair-HMM + `TargetAmbigRuns`) | Trimmed exact-allele | 98.98% | 97.63% | 98.30% | 96.14% | 90.35% | 93.15% | 98.08% | 99.39% | 211.2 s | 1.21 GiB |
| `v0.2.0` (NEON Gotoh + NEON pileup + f32 Pair-HMM + `.sidx` v3) | Trimmed exact-allele | 99.00% | 97.62% | 98.30% | 95.77% | 90.35% | 92.98% | 98.08% | 99.39% | 48.8 s *(36.8 s @ `-t 12`)* | 1.08 GiB *(1.83 GiB RSS)* |
| `v0.2.0` | Local hap-equiv approx (`eval_hap_equiv.py`)\* | 99.00% | 97.63% | 98.30% | 96.34% | 90.88% | 93.53% | 98.10% | 99.39% | 48.8 s *(36.8 s @ `-t 12`)* | 1.08 GiB *(1.09 GiB @ `-t 12`)* |
| **`v0.3.0` (`genomics-rs 0.1.1`, `#![forbid(unsafe_code)]`, `statrs`-free, SAMv1 BGZF)** | **Trimmed exact-allele** | **99.00%** | **97.62%** | **98.30%** | **95.77%** | **90.35%** | **92.98%** | **98.08%** | **99.39%** | **45.74 s** *(**33.89 s** @ `-t 12`, **550k PE/s**, bit-identical)* | **1.08 GiB** *(1.12 GiB @ `-t 12`)* |

*\*`eval_hap_equiv.py` is a lightweight allele-level local haplotype-equivalence approximation (not full diploid `rtg vcfeval` / `hap.py`).*

- **Capture & QC (`v0.2.0`):** `Mapped = 92.15%`, `On-target = 63.75%`, `Off-target decoy = 7.13%`, `Duplicates = 8.70%`, `Adapter-trimmed = 3.69%`, `PolyG-trimmed = 0.51%`, `Mean/Median DP = 55.1× / 49.0×`, `≥10× = 98.00%`, `≥20× = 92.42%`, `Fold80 = 1.84`, `Insert median = 253 bp`, `Ti/Tv = 2.261`, `TMB = NA` (germline), `MSI = 1.73% (MSS)`, `0` focal CNVs, `Est_Ploidy = 2.00`, `Est_Purity = 1.00`, `Inferred sex = XY_Male (chrX=0.483, chrY=0.380)`, `Arena_Evicted = 42,551`, `Arena_Dropped = 0`.

### 3. Development Set B: SEQC2 HCC1395 / HCC1395BL Paired WES (`SRR7890876` + `SRR7890880`, 68.4M 2×150 PE)
Run end-to-end with `spurfowl -t 8 somatic` on `grch38_gencode_v50.sidx` (zero `.sann` DB, zero BAMs), scored with [`benchmarks/eval_seqc2.py`](benchmarks/eval_seqc2.py) against SEQC2 v1.2.1 High-Confidence truth across `GENCODE_v50 ∩ SEQC2_HC` (`40.36 Mb`; `24.05 Mb` had ≥20× depth in this Agilent V6 WES library, with short `168 bp` median insert size producing `34.2%` TruSeq adapter read-through):

| Milestone | SNV Prec | SNV Rec (all 40.4 Mb) | **SNV F1** | SNV FP | **Indel TP / FP** | Swap-QC | Sex QC (T / N) | Purity / Ploidy | Wall Time (`-t 8`) | Peak Footprint |
|---|---:|---:|---:|---:|---:|---|---|---|---:|---:|
| v2 (pre-tuning) | 76.14% | 68.37% (69.1% w/ MNVs) | 72.04% | 126 | 7 / 334 | `SAMPLE_SWAP_MISMATCH` | `XO_or_LOY` / `XO_or_LOY` | 1.00 / 2.80 | 741.4 s | 1.62 GB |
| v3 (+MAPQ/swap/sex/HP) | 92.40% | 64.12% (65.8% w/ MNVs) | 75.70% | 31 | 8 / 197 | `Same_Donor_Tumor_LOH` | `XX_Female` / `XX_Female` | 1.00 / 2.80 | 845.7 s | 1.62 GB |
| v4 (+Wave-0 adapter/dovetail trim) | 92.84% | 63.95% (66.3% w/ MNVs) | 75.73% | 29 | 11 / 57 *(−71% FPs, +38% TPs)* | `Same_Donor_Tumor_LOH` | `XX_Female` / `XX_Female` | 1.00 / 2.80 | 806.7 s | 1.64 GB |
| v5 (`v0.1.0`, +Normal Pair-HMM probe & STR LOD) | 93.55% | 64.12% (66.5% w/ MNVs) | 76.08% | 26 | 10 / 5 *(Prec 66.7%, F1 51.3%)* | `Same_Donor_Tumor_LOH` | `XX_Female` / `XX_Female` | 1.00 / 2.80 | 644.1 s | 1.49 GiB |
| `v0.1.1` (pre-opt: forward M+I Pair-HMM + bounded normal tiling) | 93.80% | 64.29% (66.67% w/ MNVs) | 76.29% | 25 | 10 / 5 *(40.4 Mb)* · 8 / 1 *(32.8 Mb CDS)* | `Same_Donor_Tumor_LOH` | `XX_Female` / `XO_or_LOY`† | 1.00 / 2.80 | 690.8 s | 1.25 GiB |
| **`v0.2.0` (NEON Gotoh + NEON pileup + f32 Pair-HMM + `.sidx` v3)** | **93.77%** | **63.95% (66.33% w/ MNVs)** | **76.04%** | **25** | **10 / 5** *(40.4 Mb padded)* · **8 / 1** *(32.8 Mb CDS, **88.89%** P)* | **`Same_Donor_Tumor_LOH`** | **`XX_Female` / `XO_or_LOY`**† | **1.00 / 2.80** | **184.7 s** *(**3.74×** faster, 3.08 min)* | **1.47 GiB** *(2.99 GiB RSS)* |

*†Matched-normal QC uses `Germline` calling (`MAPQ >= 38` + paralog MAPQ skew filtering), eliminating low-MAPQ chrX paralog false-het calls and correctly detecting `HCC1395BL`'s published SEQC2 cytogenetic monosomy X (`45,X`) karyotype.*

- **Key biological signals recovered (zero external DB):**
  - **Matched-Normal Pair-HMM Haplotype Verification + Repeat-Stutter LOD:** Re-scores Normal reads directly against Tumor-assembled core/splice-flank indel haplotypes (`Normal_Probe_Verified = true`) alongside multi-base homopolymer/GC/STR stutter LLR, reaching **`88.89%` coding somatic indel precision** (`8/21` TP, `1` FP, `F1 = 53.33%`) and **`94.27%` coding SNV precision** (`329/493` TP, `20` FP, `F1 = 78.15%`, `69.37%` recall incl. MNVs) on unpadded CDS (`32.78 Mb`), and **`93.77%` SNV precision** (`FP = 25`, 11 in `IGHV3` loci) / **`10/24` TP, `5` FP** (`66.67%` P, `51.28%` F1) across all padded index targets (`40.36 Mb`), with **`Tumor_Arena_Dropped = 0`** and **`Normal_Arena_Dropped = 0`**.
  - **Automatic Wave-0 Adapter Detection:** Auto-locked `AGATCGGAAGAG` on R1 & R2 (`32.5%` dovetail / `34.2%` adapter read-through on HCC1395; `32.7%` / `34.2%` on HCC1395BL).
  - **Purity, Ploidy & MSI:** `Est_Purity = 1.00`, `Est_Ploidy = 2.80` (matches HCC1395's published near-triploid ~2.85 karyotype), `MSI = 0.86% (MSS)`.
  - **Focal CNVs:** `CDKN2A` `Focal_HomDel` (`est_CN = 0.02`, 6 targets).
  - **Acquired LOH:** 100% acquired LOH detected across chr1p segments (`mean tumor folded BAF = 0.996–1.000`).
  - **Driver annotation (with GENCODE v50 GTF):** `BRCA2` `chr13:32339132 G>T` (`Nonsense_PTC`, `c.4777G>T`, `p.E1593*`, `VAF = 0.422`), `TMB_Nonsyn = 16.38/Mb`.

### 4. Additional Public WES Datasets (`v0.2.0`, Zero Vendor BED, Zero `.sann` DB)
Run out-of-the-box on `grch38_gencode_v50.sidx` (`.sidx` v3) across three additional public WES datasets (scored with [`benchmarks/`](benchmarks/README.md)):

| Dataset (SRA) | Mode / Depth | Key Findings & Validation Metrics | Wall Time (`-t 8`, *vs. pre-opt*) / Peak Footprint |
|---|---|---|---:|
| **GIAB HG001 / NA12878** (`SRR14724463`, 37.3M PE, NovaSeq TruSeq Exome) | Germline, `80.8×` | Unpadded GENCODE v50 CDS ∩ HG001 v4.2.1 HC (`33.56 Mb`, zero TruSeq BED): **GT Conc = 99.54%**, **SNV F1 = 91.50%** (`94.77%` P / `88.45%` R; ~12% of GENCODE CDS uncaptured by TruSeq), **Indel F1 = 76.35%** exact / **77.26%** hap-equiv (`91.56%` P / `66.83%` R); restricted to captured CDS exons (`32.29 Mb`): **SNV F1 = 94.81%** (`95.49%` P / `94.15%` R), **Indel F1 = 84.59%** (`92.33%` P / `78.05%` R), **GT Conc = 99.56%**; `0` focal CNVs, `TMB = NA`, `MSI = 1.82% (MSS)`, `Inferred_Sex = XX_Female`, `Arena_Evicted = 49,621`, `Arena_Dropped = 0`, auto-trimmed `22.0%` TruSeq adapters & `1.3%` poly-G | **118.3 s** *(**4.34×** vs. 513.5 s, **315k PE/s**)* / **1.31 GiB** |
| **Parental HCT116 CRC** (`SRR5192948`, 39.2M PE, HiSeq 2500; MSI calibration check) | Tumor-Only, `82.0×` | **`MSI = 33.30% (MSI_High)`** (19.2× separation vs. HG002's `1.73% MSS`), **`Inferred_Sex = XO_or_LOY`** (matches `45,X,-Y`), `TMB = NA` (no gnomAD `.sann` DB), `0` focal CNVs (no matched normal/PoN), `Arena_Evicted = 46,484`, `Arena_Dropped = 0`, all 8/8 hallmark drivers recovered with MANE Select HGVS: *KRAS* `p.G13D`, *PIK3CA* `p.H1047R`, *CTNNB1* `p.S45del`, *MLH1* `p.S252*`, *MSH3* `p.K383fs*32`, *TGFBR2* `p.K128fs*35`, *ACVR2A* `p.K437fs*5`, *BAX* `p.E41fs*19` | **54.0 s** *(**4.24×** vs. 229.3 s, **726k PE/s**)* / **1.81 GiB** |
| **COLO829 / COLO829BL Melanoma** (`SRR29788256` + `SRR29788255`, 176.7M PE, NovaSeq 6000 inline-UMI WES) | Paired Somatic, `174× / 182×` | vs. NYGC GRCh38 v6 `INFO/HighConfidence` (`NovaSeq ∩ HiSeqX`, `37.06 Mb` CDS): **SNV (MNV-expanded) Prec = 89.09%, Rec = 90.42%, F1 = 89.75%** (`302/334` TPs, `37` FPs; vs. all-PASS NYGC incl. non-HC single-caller sites: `90.27% P / 70.51% R / 79.17% F1`); **UV dinucleotide MNVs: `7/8` (`87.5%`) exact phased MNVs** (`CC>TT`/`GG>AA`/`GA>AT`, `0` FP); **HC Indels: `5/7` TP, `2` FP (`71.43%` P / `71.43%` R / `71.43%` F1)** including clonal **`CDKN2A` `p.A68fs*51`** (`chr9:21971154 CCG>C`, `112/112`, `VAF = 1.00`), **`GRIK4` `p.Y444fs*46`** (`199/201`, `VAF = 0.990`), `IL1R2 p.R64fs*4`, `FHL2 p.C272fs*20`, `GOLGA5 p.K405del`; canonical **`BRAF` `p.V600E`** (`207/321`, `VAF = 0.6449`, MANE Select) & **`SF3B1` `p.P718L`** (`VAF = 0.6335`); `TMB = 5.54/Mb` nonsyn, `Est_Purity = 1.00`, `Est_Ploidy = 3.10`, `MSI = 0.92% (MSS)`, `Swap_QC = Same_Donor_Subline` (`0.7690`), `Normal = XY_Male / Tumor = XX_Female (somatic LOY + chrX gain)`, `Normal_Probe_Verified = true`; default `192 MiB` arena on `175×/182×` WES: `Tumor_Arena_Dropped = 99,462`, `Normal_Arena_Dropped = 384,738` | **709.4 s** *(**3.84×** vs. 2,721.6 s, **11.8 min**)* / **2.85 GiB** |

```bash
# Reproducible CLI invocations:
spurfowl index -t 8 --fasta GRCh38_no_alt.fa --bed idt_capture_novogene.grch38.bed --pad 200 -o grch38_idt.sidx
spurfowl profile -t 8 -x grch38_idt.sidx --gtf gencode.v50.basic.annotation.gtf --mode germline \
  -1 SRR14724472_1.fastq.gz -2 SRR14724472_2.fastq.gz -o HG002_spurfowl

spurfowl compare -t 8 -x grch38_gencode_v50.sidx --gtf gencode.v50.basic.annotation.gtf \
  --tumor-name HCC1395 --tumor-r1 SRR7890876_1.fastq.gz --tumor-r2 SRR7890876_2.fastq.gz \
  --normal-name HCC1395BL --normal-r1 SRR7890880_1.fastq.gz --normal-r2 SRR7890880_2.fastq.gz \
  -o HCC1395_somatic
```

---

## Limitations & Scope

- **Ultra-deep active-region arena:** The active-region read buffer defaults to `192 MiB` (`--max-arena-mb`) with deterministic cold-tile eviction; check `Arena_Dropped_Reads` (`.qc.tsv`) or `Tumor_Arena_Dropped` / `Normal_Arena_Dropped` (`.somatic.qc.tsv`) on `>150×` whole exomes and increase `--max-arena-mb` if non-zero.
- **Checkpoint `compare` vs. raw-FASTQ `somatic`:** Running `spurfowl compare --normal-profile` reuses compact `.sprof` checkpoints without raw normal reads, so matched-normal Pair-HMM tumor-haplotype re-scoring (`Normal_Probe_Verified = false`) is skipped; use raw normal FASTQs when maximum somatic indel specificity is required.
- **Single-pass UMI consensus scope:** Duplicate collapsing is exact across the full FASTQ, while best-BQ representative selection and UMI consensus operate within each 4,096-pair streaming chunk (optical/adjacent duplicates) to stay within `< 2 GB` RAM without BAM sorting.
- **Focal CNV & tumor-only TMB baselines:** Calling focal amplifications (`Focal_Amp`) or homozygous deletions (`Focal_HomDel`) requires either a matched normal (`>= 10×` mean gene depth) or a matching `--cnv-pon` baseline to avoid calling capture-efficiency spikes/dropouts as CNVs. Likewise, tumor-only `TMB` requires `-d <db.sann>` populated with gnomAD allele frequencies to subtract germline variants; without one, `spurfowl` reports `NA`.
- **External tool baselines:** Head-to-head benchmarking against `BWA-MEM2 + GATK HaplotypeCaller/DeepVariant/Mutect2` using `hap.py` / `rtg vcfeval` and `som.py` is planned for the upcoming release.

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
