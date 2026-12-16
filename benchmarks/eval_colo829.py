#!/usr/bin/env python3
"""Paired somatic benchmark evaluator for COLO829 / COLO829BL against NYGC GRCh38 v6 truth VCFs.

Reports both NYGC `INFO/HighConfidence` (`NovaSeq ∩ HiSeqX`) AND unfiltered all-PASS NYGC truth
metrics side-by-side for full transparency.
"""

import argparse
from collections import Counter

from eval_giab import (
    bed_total_bp,
    build_index,
    classify_var,
    in_bed,
    load_bed,
    open_text,
    prf,
    trim_allele,
)


def load_nygc_vcf(path: str, bed_idx, only_hc: bool):
    out = {}
    with open_text(path) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 8 or p[6] != "PASS":
                continue
            chrom = p[0]
            if chrom not in bed_idx:
                continue
            info_flags = set(p[7].split(";"))
            if only_hc and "HighConfidence" not in info_flags:
                continue
            pos, ref, alt = trim_allele(int(p[1]), p[3], p[4].split(",")[0])
            if in_bed(bed_idx, chrom, pos - 1, pos - 1 + max(len(ref), 1)):
                out[(chrom, pos, ref, alt)] = classify_var(ref, alt)
    return out


def load_spurfowl_tsv(path: str, bed_idx):
    pass_som, all_calls = {}, {}
    with open_text(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < len(hdr):
                continue
            d = dict(zip(hdr, p))
            chrom = d["Chrom"]
            if chrom not in bed_idx:
                continue
            pos, ref, alt = trim_allele(int(d["Pos"]), d["Ref"], d["Alt"])
            if not in_bed(bed_idx, chrom, pos - 1, pos - 1 + max(len(ref), 1)):
                continue
            k = (chrom, pos, ref, alt)
            d["kind"] = classify_var(ref, alt)
            all_calls[k] = d
            if d.get("Somatic_Class") == "Somatic" and d.get("Filter") == "PASS":
                pass_som[k] = d
    return pass_som, all_calls


def score(label, truth, q_pass, q_all):
    q_snv = {k for k, d in q_pass.items() if d["kind"] == "SNV"}
    q_mnv = {k for k, d in q_pass.items() if d["kind"] == "MNV"}
    q_ind = {k for k, d in q_pass.items() if d["kind"] == "INDEL"}

    t_snv = {k for k, kind in truth.items() if kind == "SNV"}
    t_mnv = {k for k, kind in truth.items() if kind == "MNV"}
    t_ind = {k for k, kind in truth.items() if kind == "INDEL"}

    t_snv_exp = set(t_snv)
    mnv_as_snvs, mnv_exact = 0, 0
    for c, pos, r, a in t_mnv:
        parts = [(c, pos + i, r[i], a[i]) for i in range(len(r)) if r[i] != a[i]]
        for pt in parts:
            t_snv_exp.add(pt)
        if (c, pos, r, a) in q_mnv:
            mnv_exact += 1
        elif all(pt in q_snv for pt in parts):
            mnv_as_snvs += 1

    q_snv_exp = set(q_snv)
    for c, pos, r, a in q_mnv:
        for i in range(len(r)):
            if r[i] != a[i]:
                q_snv_exp.add((c, pos + i, r[i], a[i]))

    tp_s = len(q_snv_exp & t_snv_exp)
    fp_s = len(q_snv_exp - t_snv_exp)
    fn_s = len(t_snv_exp - q_snv_exp)
    ps, rs, f1s = prf(tp_s, fp_s, fn_s)

    tp_i = len(q_ind & t_ind)
    fp_i = len(q_ind - t_ind)
    fn_i = len(t_ind - q_ind)
    pi, ri, f1i = prf(tp_i, fp_i, fn_i)

    ind_fn_status = Counter(
        (q_all[k]["Somatic_Class"], q_all[k]["Filter"]) if k in q_all else ("ABSENT", "ABSENT")
        for k in (t_ind - q_ind)
    )
    print(f"--- {label} ---")
    print(
        f"  SNV (MNV-expanded): Truth={len(t_snv_exp)} Query={len(q_snv_exp)} "
        f"TP={tp_s} FP={fp_s} FN={fn_s} Prec={ps*100:.2f}% Rec={rs*100:.2f}% F1={f1s*100:.2f}%"
    )
    print(
        f"  UV MNVs ({len(t_mnv)}): exact_MNV={mnv_exact}, recovered_as_SNV_pairs={mnv_as_snvs}"
    )
    print(
        f"  INDEL: Truth={len(t_ind)} Query={len(q_ind)} "
        f"TP={tp_i} FP={fp_i} FN={fn_i} Prec={pi*100:.2f}% Rec={ri*100:.2f}% F1={f1i*100:.2f}% "
        f"FN_status={dict(ind_fn_status)}"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--novaseq-vcf", required=True)
    ap.add_argument("--hiseqx-vcf", help="Optional HiSeqX NYGC v6 VCF for NovaSeq ∩ HiSeqX HC intersection")
    ap.add_argument("--target-bed", required=True)
    ap.add_argument("--query-tsv", required=True)
    args = ap.parse_args()

    cap = load_bed(args.target_bed, pad=0)
    bed_idx = build_index(cap)
    print(f"=== COLO829 / COLO829BL Benchmark (target_bp={bed_total_bp(cap):,}) ===")

    nov_all = load_nygc_vcf(args.novaseq_vcf, bed_idx, only_hc=False)
    nov_hc = load_nygc_vcf(args.novaseq_vcf, bed_idx, only_hc=True)
    q_pass, q_all = load_spurfowl_tsv(args.query_tsv, bed_idx)

    if args.hiseqx_vcf:
        his_hc = load_nygc_vcf(args.hiseqx_vcf, bed_idx, only_hc=True)
        both_hc = {k: v for k, v in nov_hc.items() if k in his_hc}
        score("NYGC v6 HighConfidence (NovaSeq ∩ HiSeqX)", both_hc, q_pass, q_all)
    else:
        score("NYGC v6 HighConfidence (NovaSeq)", nov_hc, q_pass, q_all)
    score("NYGC v6 All PASS (incl. single-caller non-HC)", nov_all, q_pass, q_all)


if __name__ == "__main__":
    main()
