//! Phase 4 Release Stress Benchmark for `spurfowl`:
//! - 12 Mb 6-chromosome genome, 1,200 target exons (~1.2 Mb core / ~1.7 Mb padded) + 24 98%-identical
//!   homologous pseudogene decoys (PMS2CL/PTENP1/KRASP1 style).
//! - ~279,160 paired-end 2×150 reads (~558k reads, 83.7 Mb sequence) with planted truth SNVs, MNVs,
//!   3–52 bp indels, 36 bp ITDs, FFPE C>T orientation artifacts, 15% PCR duplicates, and paralog reads.
//! - Measures release wall-clock time, throughput (pairs/s, Mb/s), multi-thread scaling (`-t 1/-t 4/-t 8`),
//!   peak RSS (`/usr/bin/time -l`), bitwise determinism (`-t 1 == -t 8`), and variant calling F1!

use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::Path;
use std::process::Command;
use std::time::Instant;
use spurfowl_core::sim::{
    apply_deletion, apply_insertion, apply_itd, apply_mnv, apply_snv, write_pe_fragment, Rng64,
};

fn alt_base_for(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        _ => b'C',
    }
}

fn read_gz_string(p: &Path) -> String {
    let f = File::open(p).unwrap();
    let mut gz = MultiGzDecoder::new(f);
    let mut s = String::new();
    gz.read_to_string(&mut s).unwrap();
    s
}

fn parse_rss_mb(stderr: &str) -> (f64, f64) {
    let mut max_rss_bytes = 0u64;
    let mut peak_foot_bytes = 0u64;
    for line in stderr.lines() {
        let l = line.trim();
        if l.ends_with("maximum resident set size") {
            if let Some(tok) = l.split_whitespace().next() {
                max_rss_bytes = tok.parse().unwrap_or(0);
            }
        } else if l.ends_with("peak memory footprint") {
            if let Some(tok) = l.split_whitespace().next() {
                peak_foot_bytes = tok.parse().unwrap_or(0);
            }
        }
    }
    (
        max_rss_bytes as f64 / (1024.0 * 1024.0),
        peak_foot_bytes as f64 / (1024.0 * 1024.0),
    )
}

fn run_timed_cmd(bin: &str, args: &[&str]) -> std::process::Output {
    if cfg!(target_os = "macos") && Path::new("/usr/bin/time").exists() {
        let mut cmd = Command::new("/usr/bin/time");
        cmd.arg("-l").arg(bin).args(args);
        cmd.output().unwrap()
    } else {
        Command::new(bin).args(args).output().unwrap()
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let spurfowl_bin = args
        .get(1)
        .map(String::as_str)
        .unwrap_or("target/release/spurfowl");
    let work_dir = std::env::temp_dir().join("spurfowl_phase4_bench");
    let _ = std::fs::remove_dir_all(&work_dir);
    std::fs::create_dir_all(&work_dir).unwrap();

    let t_gen = Instant::now();
    let mut rng = Rng64::new(2026_1214);
    let n_chroms = 6usize;
    let chrom_len = 2_000_000usize;
    let targets_per_chrom = 200usize; // 1,200 exons total
    let target_len = 1_000usize;

    let mut chroms: Vec<(String, Vec<u8>)> = Vec::with_capacity(n_chroms);
    let mut target_coords: Vec<(usize, usize, usize)> = Vec::new(); // (cid, start0, end0)

    for c in 0..n_chroms {
        let mut seq = rng.random_dna(chrom_len);
        for t in 0..targets_per_chrom {
            let s0 = 10_000 + t * 8_000;
            target_coords.push((c, s0, s0 + target_len));
        }
        // Plant 4 homologous 98%-identical pseudogene paralog decoys in non-target region [1_700_000..]
        // copying the first 4 targets of each chromosome with 2% divergence (including paralog SNPs!)
        for d in 0..4usize {
            let src_s = 10_000 + d * 8_000;
            let dst_s = 1_700_000 + d * 5_000;
            let mut copy = seq[src_s..src_s + target_len].to_vec();
            for p in (25..target_len).step_by(50) {
                copy[p] = alt_base_for(copy[p]); // 2% paralog divergence
            }
            seq[dst_s..dst_s + target_len].copy_from_slice(&copy);
        }
        chroms.push((format!("chr{}", c + 1), seq));
    }

    let fa_path = work_dir.join("bench_12mb.fa");
    let bed_path = work_dir.join("bench_1200exons.bed");
    {
        let mut fw = BufWriter::new(File::create(&fa_path).unwrap());
        for (name, seq) in &chroms {
            writeln!(fw, ">{name}").unwrap();
            fw.write_all(seq).unwrap();
            writeln!(fw).unwrap();
        }
        fw.flush().unwrap();

        let mut bw = BufWriter::new(File::create(&bed_path).unwrap());
        for (ti, &(cid, s0, e0)) in target_coords.iter().enumerate() {
            writeln!(bw, "{}\t{}\t{}\tGENE_{}", chroms[cid].0, s0, e0, ti).unwrap();
        }
        bw.flush().unwrap();
    }

    // Build `.sidx` v2 with competitive decoys via release binary
    let sidx_path = work_dir.join("bench.sidx");
    let t_idx = Instant::now();
    let idx_out = run_timed_cmd(
        spurfowl_bin,
        &[
            "index",
            "--fasta",
            fa_path.to_str().unwrap(),
            "--bed",
            bed_path.to_str().unwrap(),
            "-o",
            sidx_path.to_str().unwrap(),
        ],
    );
    assert!(
        idx_out.status.success(),
        "index failed: {}",
        String::from_utf8_lossy(&idx_out.stderr)
    );
    let idx_sec = t_idx.elapsed().as_secs_f64();
    let idx_mb = std::fs::metadata(&sidx_path).unwrap().len() as f64 / (1024.0 * 1024.0);
    let (idx_rss, idx_foot) = parse_rss_mb(&String::from_utf8_lossy(&idx_out.stderr));
    println!(
        "[INDEX] 12 Mb genome / 1,200 exons + 24 paralog decoys -> {:.2} MB .sidx in {:.2}s (RSS={:.1} MB, footprint={:.1} MB)",
        idx_mb, idx_sec, idx_rss, idx_foot
    );

    // Plant ground-truth variants in distinct clean targets (skipping paralog targets 0..4 on each chrom)
    let mut truth_snvs: Vec<(String, u32)> = Vec::new();
    let mut truth_mnvs: Vec<(String, u32)> = Vec::new();
    let mut truth_indels: Vec<(String, u32, &'static str)> = Vec::new();
    let mut truth_itds: Vec<(String, u32)> = Vec::new();
    let mut ffpe_artifacts: Vec<(String, u32)> = Vec::new();

    let r1_path = work_dir.join("bench_r1.fq");
    let r2_path = work_dir.join("bench_r2.fq");
    let mut w1 = BufWriter::with_capacity(1024 * 1024, File::create(&r1_path).unwrap());
    let mut w2 = BufWriter::with_capacity(1024 * 1024, File::create(&r2_path).unwrap());

    let mut total_pairs = 0usize;
    let read_len = 150usize;
    let frag_len = 240usize;

    // Emit baseline + variant reads across all 1,200 targets (~220 pairs/target => ~264k on-target + ~36k dup/paralog = 300k pairs!)
    let mut clean_idx = 0usize;
    for &(cid, s0, _) in &target_coords {
        let local_t = (s0 - 10_000) / 8_000;
        let cname = &chroms[cid].0;
        let cseq = &chroms[cid].1;

        // Paralog targets (local_t < 4): emit clean target REF reads + paralog-decoy reads (carrying 2% paralog SNPs!)
        if local_t < 4 {
            let dst_s = 1_700_000 + local_t * 5_000;
            for i in 0..160usize {
                let off = (i * 5) % (target_len - frag_len);
                write_pe_fragment(&mut w1, &mut w2, &format!("PT_{cid}_{local_t}_{i}"), &cseq[s0 + off..s0 + off + frag_len], read_len, i % 2 == 0, b'I');
                total_pairs += 1;
            }
            for i in 0..120usize {
                let off = (i * 6) % (target_len - frag_len);
                write_pe_fragment(&mut w1, &mut w2, &format!("DEC_{cid}_{local_t}_{i}"), &cseq[dst_s + off..dst_s + off + frag_len], read_len, i % 2 == 0, b'I');
                total_pairs += 1;
            }
            continue;
        }

        // Plant truth variants on clean targets 0..88:
        let mut alt_seq: Option<Vec<u8>> = None;
        let mut is_ffpe = false;
        let mut is_hom = false;
        let var_off = 480usize; // center of 1000-bp exon
        let gpos = (s0 + var_off + 1) as u32;

        if clean_idx < 50 {
            // 50 SNVs (25 het, 25 hom; half A>G/T>C!)
            let rb = cseq[s0 + var_off];
            let ab = alt_base_for(rb);
            alt_seq = Some(apply_snv(&cseq[s0..s0 + target_len], var_off, ab));
            is_hom = clean_idx >= 25;
            truth_snvs.push((cname.clone(), gpos));
        } else if clean_idx < 60 {
            // 10 2-bp MNVs
            let b0 = alt_base_for(cseq[s0 + var_off]);
            let b1 = alt_base_for(cseq[s0 + var_off + 1]);
            alt_seq = Some(apply_mnv(&cseq[s0..s0 + target_len], var_off, &[b0, b1]));
            truth_mnvs.push((cname.clone(), gpos));
        } else if clean_idx < 65 {
            // 5 small 3-bp deletions
            alt_seq = Some(apply_deletion(&cseq[s0..s0 + target_len], var_off, 3));
            truth_indels.push((cname.clone(), gpos, "DEL3"));
        } else if clean_idx < 70 {
            // 5 EGFR-style 15-bp deletions
            alt_seq = Some(apply_deletion(&cseq[s0..s0 + target_len], var_off, 15));
            truth_indels.push((cname.clone(), gpos, "DEL15"));
        } else if clean_idx < 73 {
            // 3 ERBB2-style 12-bp insertions
            alt_seq = Some(apply_insertion(&cseq[s0..s0 + target_len], var_off, b"ACGTCCGTAAGC"));
            truth_indels.push((cname.clone(), gpos, "INS12"));
        } else if clean_idx < 75 {
            // 2 CALR-style 52-bp deletions
            alt_seq = Some(apply_deletion(&cseq[s0..s0 + target_len], var_off, 52));
            truth_indels.push((cname.clone(), gpos, "DEL52"));
        } else if clean_idx < 78 {
            // 3 FLT3-style 36-bp ITDs
            alt_seq = Some(apply_itd(&cseq[s0..s0 + target_len], var_off - 36, var_off));
            truth_itds.push((cname.clone(), gpos));
        } else if clean_idx < 88 {
            // 10 FFPE C>T orientation-biased artifacts (find a 'C' near var_off, emit 100% F1R2 at ~15% VAF)
            if let Some(rel_c) = cseq[s0 + var_off..s0 + var_off + 40].iter().position(|&b| b == b'C') {
                let p0 = var_off + rel_c;
                alt_seq = Some(apply_snv(&cseq[s0..s0 + target_len], p0, b'T'));
                is_ffpe = true;
                ffpe_artifacts.push((cname.clone(), (s0 + p0 + 1) as u32));
            }
        }
        clean_idx += 1;

        let ref_slice = &cseq[s0..s0 + target_len];
        if let Some(ref aseq) = alt_seq {
            if is_ffpe {
                // 140 balanced REF pairs + 26 F1R2-only C>T artifact pairs (~15% VAF)
                for i in 0..140usize {
                    let off = 200 + (i * 4) % 360;
                    write_pe_fragment(&mut w1, &mut w2, &format!("FR_{cid}_{local_t}_{i}"), &ref_slice[off..off + frag_len], read_len, i % 2 == 0, b'I');
                    total_pairs += 1;
                }
                for i in 0..26usize {
                    let off = 320 + (i * 7) % 160;
                    write_pe_fragment(&mut w1, &mut w2, &format!("FA_{cid}_{local_t}_{i}"), &aseq[off..off + frag_len], read_len, true, b'I');
                    total_pairs += 1;
                }
            } else if is_hom {
                for i in 0..180usize {
                    let off = 200 + (i * 3) % (aseq.len() - frag_len - 200);
                    write_pe_fragment(&mut w1, &mut w2, &format!("HA_{cid}_{local_t}_{i}"), &aseq[off..off + frag_len], read_len, i % 2 == 0, b'I');
                    total_pairs += 1;
                }
            } else {
                // 50/50 het (100 REF + 100 ALT pairs spanning var_off)
                for i in 0..100usize {
                    let off = 260 + (i * 3) % 240;
                    write_pe_fragment(&mut w1, &mut w2, &format!("HR_{cid}_{local_t}_{i}"), &ref_slice[off..off + frag_len], read_len, i % 2 == 0, b'I');
                    total_pairs += 1;
                }
                for i in 0..100usize {
                    let max_off = aseq.len().saturating_sub(frag_len + 260).max(1);
                    let off = 260 + (i * 3 + 1) % max_off.min(240);
                    write_pe_fragment(&mut w1, &mut w2, &format!("HA_{cid}_{local_t}_{i}"), &aseq[off..off + frag_len], read_len, i % 2 == 0, b'I');
                    total_pairs += 1;
                }
            }
        } else {
            // Clean background exon: 200 unique pairs + 35 exact PCR duplicates (~15% dup rate)
            for i in 0..200usize {
                let off = (i * 3) % (target_len - frag_len);
                let frag = &ref_slice[off..off + frag_len];
                write_pe_fragment(&mut w1, &mut w2, &format!("BG_{cid}_{local_t}_{i}"), frag, read_len, i % 2 == 0, b'I');
                total_pairs += 1;
                if i < 35 {
                    write_pe_fragment(&mut w1, &mut w2, &format!("DUP_{cid}_{local_t}_{i}"), frag, read_len, i % 2 == 0, b'H');
                    total_pairs += 1;
                }
            }
        }
    }
    w1.flush().unwrap();
    w2.flush().unwrap();
    drop((w1, w2));
    println!(
        "[DATA] Synthesized {} paired-end 2x150 reads ({:.1} Mb seq) in {:.2}s",
        total_pairs,
        (total_pairs * 300) as f64 / 1e6,
        t_gen.elapsed().as_secs_f64()
    );

    // Benchmark release `spurfowl profile` at -t 1, -t 4, -t 8!
    let mut vcf_t1 = String::new();
    let mut vcf_t8 = String::new();
    let mut t1_sec = 0.0f64;

    for &threads in &[1usize, 4, 8] {
        let out_pref = work_dir.join(format!("prof_t{threads}/SAMPLE"));
        let t0 = Instant::now();
        let t_str = threads.to_string();
        let out = run_timed_cmd(
            spurfowl_bin,
            &[
                "-t",
                &t_str,
                "profile",
                "-x",
                sidx_path.to_str().unwrap(),
                "--mode",
                "somatic",
                "-1",
                r1_path.to_str().unwrap(),
                "-2",
                r2_path.to_str().unwrap(),
                "-o",
                out_pref.to_str().unwrap(),
            ],
        );
        let sec = t0.elapsed().as_secs_f64();
        let stderr_s = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "profile -t {threads} failed: {stderr_s}");
        if threads == 1 {
            t1_sec = sec;
        }
        let (rss_mb, foot_mb) = parse_rss_mb(&stderr_s);
        let pairs_s = total_pairs as f64 / sec;
        let mb_s = (total_pairs * 300) as f64 / (1e6 * sec);
        println!(
            "[BENCH -t {threads}] wall={:.2}s ({:.2}x speedup) | {:.0} pairs/s ({:.1} Mb/s) | maxRSS={:.1} MB | footprint={:.1} MB",
            sec,
            t1_sec / sec,
            pairs_s,
            mb_s,
            rss_mb,
            foot_mb
        );
        let vcf_p = work_dir.join(format!("prof_t{threads}/SAMPLE.variants.vcf.gz"));
        if threads == 1 {
            vcf_t1 = read_gz_string(&vcf_p);
        } else if threads == 8 {
            vcf_t8 = read_gz_string(&vcf_p);
        }
    }

    assert_eq!(vcf_t1, vcf_t8, "CRITICAL: -t 1 and -t 8 VCFs differed!");
    println!("[DETERMINISM] -t 1 == -t 8 .variants.vcf.gz BIT-FOR-BIT IDENTICAL!");

    // Score accuracy against planted ground truth!
    let mut pass_calls: Vec<(String, u32, String, String, String)> = Vec::new();
    let mut all_calls: Vec<(String, u32, String, String)> = Vec::new();
    for line in vcf_t8.lines() {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        let chrom = c[0].to_owned();
        let pos: u32 = c[1].parse().unwrap();
        let ref_a = c[3].to_owned();
        let alt_a = c[4].to_owned();
        let flt = c[6].to_owned();
        all_calls.push((chrom.clone(), pos, flt.clone(), c[7].to_owned()));
        if flt == "PASS" {
            pass_calls.push((chrom, pos, ref_a, alt_a, c[7].to_owned()));
        }
    }

    let snv_tp = truth_snvs
        .iter()
        .filter(|(ch, p)| pass_calls.iter().any(|x| x.0 == *ch && x.1 == *p && x.2.len() == 1 && x.3.len() == 1))
        .count();
    let mnv_tp = truth_mnvs
        .iter()
        .filter(|(ch, p)| pass_calls.iter().any(|x| x.0 == *ch && x.1 == *p && x.2.len() == 2 && x.3.len() == 2))
        .count();
    let indel_tp = truth_indels
        .iter()
        .filter(|(ch, p, _)| pass_calls.iter().any(|x| x.0 == *ch && x.1.abs_diff(*p) <= 10 && x.2.len() != x.3.len()))
        .count();
    let itd_tp = truth_itds
        .iter()
        .filter(|(ch, p)| pass_calls.iter().any(|x| x.0 == *ch && x.1.abs_diff(*p) <= 40 && x.3.len() > x.2.len() + 18))
        .count();
    let ffpe_rejected = ffpe_artifacts
        .iter()
        .filter(|(ch, p)| {
            !pass_calls.iter().any(|x| x.0 == *ch && x.1 == *p)
                && all_calls
                    .iter()
                    .any(|x| x.0 == *ch && x.1 == *p && x.2.contains("ORIENTATION_BIAS_FFPE"))
        })
        .count();
    let total_tp = snv_tp + mnv_tp + indel_tp + itd_tp;
    let total_truth = truth_snvs.len() + truth_mnvs.len() + truth_indels.len() + truth_itds.len();
    let fp = pass_calls.len().saturating_sub(total_tp);
    let prec = if !pass_calls.is_empty() { total_tp as f64 / pass_calls.len() as f64 } else { 0.0 };
    let rec = total_tp as f64 / total_truth as f64;
    let f1 = if prec + rec > 0.0 { 2.0 * prec * rec / (prec + rec) } else { 0.0 };

    println!(
        "[ACCURACY] SNV={}/{} | MNV={}/{} | Indel(3-52bp)={}/{} | ITD(36bp)={}/{} | FFPE_Rejected={}/{} | Total_PASS={} (FP={}) | Prec={:.4} Rec={:.4} F1={:.4}",
        snv_tp, truth_snvs.len(),
        mnv_tp, truth_mnvs.len(),
        indel_tp, truth_indels.len(),
        itd_tp, truth_itds.len(),
        ffpe_rejected, ffpe_artifacts.len(),
        pass_calls.len(), fp,
        prec, rec, f1
    );
    if fp > 0 {
        for x in &pass_calls {
            let is_tp = truth_snvs.iter().any(|(ch, p)| x.0 == *ch && x.1 == *p && x.2.len() == 1 && x.3.len() == 1)
                || truth_mnvs.iter().any(|(ch, p)| x.0 == *ch && x.1 == *p && x.2.len() == 2 && x.3.len() == 2)
                || truth_indels.iter().any(|(ch, p, _)| x.0 == *ch && x.1.abs_diff(*p) <= 10 && x.2.len() != x.3.len())
                || truth_itds.iter().any(|(ch, p)| x.0 == *ch && x.1.abs_diff(*p) <= 40 && x.3.len() > x.2.len() + 18);
            if !is_tp {
                println!("  [FP] {}:{} {}>{} {}", x.0, x.1, x.2, x.3, x.4);
            }
        }
    }

    let qc_s = std::fs::read_to_string(work_dir.join("prof_t8/SAMPLE.qc.tsv")).unwrap();
    println!("[QC]\n{qc_s}");

    let _ = std::fs::remove_dir_all(&work_dir);
}
