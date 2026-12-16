#!/usr/bin/env python3
"""Exact-allele SEQC2 HCC1395/HCC1395BL paired somatic SNV & Indel benchmark evaluator."""

import argparse
from collections import Counter, defaultdict

from eval_giab import (
    bed_total_bp,
    build_index,
    classify_var,
    in_bed,
    intersect_beds,
    load_bed,
    open_text,
    prf,
    trim_allele,
)


def load_targets_from_cnv_tsv(path: str):
    by_chrom = defaultdict(list)
    with open_text(path) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        idx_c = hdr.index("Chrom")
        idx_s = hdr.index("Core_Start") if "Core_Start" in hdr else hdr.index("Start")
        idx_e = hdr.index("Core_End") if "Core_End" in hdr else hdr.index("End")
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) <= idx_e:
                continue
            chrom = p[idx_c]
            s = max(0, int(p[idx_s]) - 1)
            e = int(p[idx_e])
            if e > s:
                by_chrom[chrom].append((s, e))
    merged = {}
    for chrom, ivs in by_chrom.items():
        ivs.sort()
        out = []
        for s, e in ivs:
            if out and s <= out[-1][1]:
                out[-1] = (out[-1][0], max(out[-1][1], e))
            else:
                out.append((s, e))
        merged[chrom] = out
    return merged


def load_seqc2_truth(path: str, bed_idx):
    out = {}
    with open_text(path) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            chrom = p[0]
            if chrom not in bed_idx:
                continue
            flt = p[6]
            if not (flt in ("PASS", ".") or flt.startswith("PASS;")):
                continue
            pos = int(p[1])
            ref = p[3].upper()
            for alt in p[4].upper().split(","):
                if alt in ("*", "."):
                    continue
                npos, nref, nalt = trim_allele(pos, ref, alt)
                pos0 = npos - 1
                end0 = pos0 + max(len(nref), 1)
                if not in_bed(bed_idx, chrom, pos0, end0):
                    continue
                out[(chrom, npos, nref, nalt)] = {"kind": classify_var(nref, nalt)}
    return out


def load_spurfowl_somatic_tsv(path: str, bed_idx):
    pass_som = {}
    all_calls = {}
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
            pos = int(d["Pos"])
            ref = d["Ref"].upper()
            alt = d["Alt"].upper()
            npos, nref, nalt = trim_allele(pos, ref, alt)
            pos0 = npos - 1
            end0 = pos0 + max(len(nref), 1)
            if not in_bed(bed_idx, chrom, pos0, end0):
                continue
            key = (chrom, npos, nref, nalt)
            d["kind"] = classify_var(nref, nalt)
            all_calls[key] = d
            if d.get("Somatic_Class") == "Somatic" and d.get("Filter") == "PASS":
                pass_som[key] = d
    return pass_som, all_calls


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth-snv", required=True)
    ap.add_argument("--truth-indel", required=True)
    ap.add_argument("--hc-bed", required=True)
    ap.add_argument("--target-bed", help="Capture/CDS BED (preferred over --cnv-tsv)")
    ap.add_argument("--cnv-tsv", help="Fallback: extract target intervals from spurfowl .cnv.tsv.gz")
    ap.add_argument("--query-tsv", required=True)
    args = ap.parse_args()

    if args.target_bed:
        cap = load_bed(args.target_bed, pad=0)
    elif args.cnv_tsv:
        cap = load_targets_from_cnv_tsv(args.cnv_tsv)
    else:
        raise SystemExit("Provide --target-bed or --cnv-tsv")

    hc = load_bed(args.hc_bed, pad=0)
    eval_bed = intersect_beds(cap, hc)
    bed_idx = build_index(eval_bed)

    print("=== SEQC2 HCC1395 / HCC1395BL Paired WES ===")
    print(
        f"Target bp: {bed_total_bp(cap):,} | SEQC2 HC bp: {bed_total_bp(hc):,} | "
        f"Eval intersection bp: {bed_total_bp(eval_bed):,}"
    )

    t_snv = load_seqc2_truth(args.truth_snv, bed_idx)
    t_ind = load_seqc2_truth(args.truth_indel, bed_idx)
    q_pass, q_all = load_spurfowl_somatic_tsv(args.query_tsv, bed_idx)

    q_pass_expanded = set(q_pass.keys())
    mnv_count = 0
    for (c, pos, ref, alt) in list(q_pass.keys()):
        if len(ref) == len(alt) and len(ref) > 1:
            mnv_count += 1
            for i in range(len(ref)):
                if ref[i] != alt[i]:
                    q_pass_expanded.add((c, pos + i, ref[i], alt[i]))

    for kind, tset in [("SNV", set(t_snv.keys())), ("INDEL", set(t_ind.keys()))]:
        qset = {k for k, m in q_pass.items() if m["kind"] == kind}
        tp = len(tset & qset)
        fp = len(qset - tset)
        fn = len(tset - qset)
        prec, rec, f1 = prf(tp, fp, fn)
        print(
            f"  {kind:5s}: Truth={len(tset):5d}  Query={len(qset):5d}  "
            f"TP={tp:5d}  FP={fp:4d}  FN={fn:4d}  "
            f"Prec={prec*100:6.2f}%  Rec={rec*100:6.2f}%  F1={f1*100:6.2f}%"
        )
        if kind == "SNV":
            tp_exp = len(tset & q_pass_expanded)
            print(f"         (With {mnv_count} somatic MNVs decomposed to SNVs: TP={tp_exp}/{len(tset)} = {tp_exp/max(len(tset),1)*100:.2f}% recall)")

    for label, tset in [("SNV", set(t_snv.keys())), ("INDEL", set(t_ind.keys()))]:
        fn_reasons = Counter()
        for k in tset - set(q_pass.keys()):
            if k in q_all:
                fn_reasons[(q_all[k].get("Somatic_Class"), q_all[k].get("Filter"))] += 1
            else:
                fn_reasons[("ABSENT", "ABSENT")] += 1
        print(f"  {label} FN breakdown: {fn_reasons.most_common(8)}")


if __name__ == "__main__":
    main()
