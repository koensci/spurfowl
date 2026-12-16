#!/usr/bin/env python3
"""Exact-allele (trimmed) + diagnostic VCF evaluator for GIAB HG002/HG001 WES benchmarks.

Note: Performs allele prefix/suffix trimming without reference left-alignment. For
clinical/publication germline benchmarking, validate additionally with `hap.py` / `rtg vcfeval`.
"""

import argparse
import bisect
import gzip
from collections import Counter, defaultdict


def open_text(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def load_bed(path: str, pad: int = 0):
    by_chrom = defaultdict(list)
    with open_text(path) as f:
        for line in f:
            if not line or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            chrom = parts[0]
            s = max(0, int(parts[1]) - pad)
            e = int(parts[2]) + pad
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


def intersect_beds(a, b):
    res = {}
    for chrom in set(a.keys()) & set(b.keys()):
        ia, ib = a[chrom], b[chrom]
        i = j = 0
        out = []
        while i < len(ia) and j < len(ib):
            s = max(ia[i][0], ib[j][0])
            e = min(ia[i][1], ib[j][1])
            if e > s:
                out.append((s, e))
            if ia[i][1] < ib[j][1]:
                i += 1
            else:
                j += 1
        if out:
            res[chrom] = out
    return res


def bed_total_bp(bed):
    return sum(e - s for ivs in bed.values() for s, e in ivs)


def build_index(bed):
    idx = {}
    for chrom, ivs in bed.items():
        starts = [s for s, _ in ivs]
        ends = [e for _, e in ivs]
        idx[chrom] = (starts, ends)
    return idx


def in_bed(idx, chrom: str, pos0: int, end0: int) -> bool:
    entry = idx.get(chrom)
    if not entry:
        return False
    starts, ends = entry
    k = bisect.bisect_right(starts, pos0) - 1
    if k >= 0 and ends[k] > pos0:
        return True
    if k + 1 < len(starts) and starts[k + 1] < end0:
        return True
    return False


def trim_allele(pos: int, ref: str, alt: str):
    ref = ref.upper()
    alt = alt.upper()
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        pos += 1
    return pos, ref, alt


def classify_var(ref: str, alt: str) -> str:
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    if len(ref) == len(alt):
        return "MNV"
    return "INDEL"


def parse_gt_zygosity(gt: str, allele_idx: int) -> str:
    sep = "|" if "|" in gt else "/"
    parts = gt.split(sep)
    hits = sum(1 for p in parts if p.isdigit() and int(p) == allele_idx)
    if hits >= 2:
        return "HOM"
    if hits == 1:
        return "HET"
    return "NONE"


def load_vcf(path: str, bed_idx, mode: str = "germline", pass_only: bool = True):
    variants = {}
    all_variants = {}
    with open_text(path) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom = parts[0]
            if chrom not in bed_idx:
                continue
            pos = int(parts[1])
            ref = parts[3].upper()
            alts = parts[4].upper().split(",")
            qual = parts[5]
            flt = parts[6]
            info_str = parts[7]
            fmt = parts[8].split(":") if len(parts) > 8 else []
            sample = parts[9].split(":") if len(parts) > 9 else []
            fmt_map = dict(zip(fmt, sample)) if fmt and sample else {}
            gt = fmt_map.get("GT", "")

            info_map = {}
            for item in info_str.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    info_map[k] = v
                else:
                    info_map[item] = "1"

            is_pass = flt in ("PASS", ".")
            for idx_a, alt in enumerate(alts, start=1):
                if alt in ("*", ".", "<NON_REF>"):
                    continue
                if mode == "germline" and gt:
                    zyg = parse_gt_zygosity(gt, idx_a)
                    if zyg == "NONE":
                        continue
                else:
                    zyg = "SOMATIC"
                npos, nref, nalt = trim_allele(pos, ref, alt)
                pos0 = npos - 1
                end0 = pos0 + max(len(nref), 1)
                if not in_bed(bed_idx, chrom, pos0, end0):
                    continue
                key = (chrom, npos, nref, nalt)
                meta = {
                    "chrom": chrom,
                    "pos": npos,
                    "ref": nref,
                    "alt": nalt,
                    "kind": classify_var(nref, nalt),
                    "zyg": zyg,
                    "filter": flt,
                    "pass": is_pass,
                    "qual": qual,
                    "info": info_map,
                    "fmt": fmt_map,
                }
                all_variants[key] = meta
                if is_pass or not pass_only:
                    variants[key] = meta
    return variants, all_variants


def prf(tp: int, fp: int, fn: int):
    prec = tp / (tp + fp) if (tp + fp) else 0.0
    rec = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
    return prec, rec, f1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", required=True)
    ap.add_argument("--query", required=True)
    ap.add_argument("--capture-bed", required=True)
    ap.add_argument("--hc-bed", required=True)
    ap.add_argument("--pad", type=int, default=0)
    ap.add_argument("--mode", choices=["germline", "somatic"], default="germline")
    ap.add_argument("--label", default="Benchmark")
    args = ap.parse_args()

    cap = load_bed(args.capture_bed, pad=args.pad)
    hc = load_bed(args.hc_bed, pad=0)
    eval_bed = intersect_beds(cap, hc)
    bed_idx = build_index(eval_bed)

    print(f"=== {args.label} (pad={args.pad}) ===")
    print(
        f"Capture bp: {bed_total_bp(cap):,} | HC bp: {bed_total_bp(hc):,} | "
        f"Eval intersection bp: {bed_total_bp(eval_bed):,}"
    )

    truth_pass, _ = load_vcf(args.truth, bed_idx, mode=args.mode, pass_only=True)
    query_pass, query_all = load_vcf(args.query, bed_idx, mode=args.mode, pass_only=True)

    for kind in ("ALL", "SNV", "INDEL", "MNV"):
        t_keys = {k for k, m in truth_pass.items() if kind == "ALL" or m["kind"] == kind}
        q_keys = {k for k, m in query_pass.items() if kind == "ALL" or m["kind"] == kind}
        tp = len(t_keys & q_keys)
        fp = len(q_keys - t_keys)
        fn = len(t_keys - q_keys)
        prec, rec, f1 = prf(tp, fp, fn)
        print(
            f"  {kind:5s}: Truth={len(t_keys):6d}  Query={len(q_keys):6d}  "
            f"TP={tp:6d}  FP={fp:5d}  FN={fn:5d}  "
            f"Prec={prec*100:6.2f}%  Rec={rec*100:6.2f}%  F1={f1*100:6.2f}%"
        )

    if args.mode == "germline":
        shared = set(truth_pass.keys()) & set(query_pass.keys())
        gt_match = sum(1 for k in shared if truth_pass[k]["zyg"] == query_pass[k]["zyg"])
        print(
            f"  GT concordance (TPs): {gt_match}/{len(shared)} "
            f"({(gt_match/len(shared)*100) if shared else 0.0:.2f}%)"
        )
        gt_conf = Counter((truth_pass[k]["zyg"], query_pass[k]["zyg"]) for k in shared)
        print(f"  GT confusion (truth->query): {dict(gt_conf)}")

    fn_keys = set(truth_pass.keys()) - set(query_pass.keys())
    fn_filtered = Counter()
    fn_missing = Counter()
    for k in fn_keys:
        tm = truth_pass[k]
        if k in query_all:
            fn_filtered[(tm["kind"], query_all[k]["filter"])] += 1
        else:
            fn_missing[tm["kind"]] += 1
    print(f"  FN summary: total={len(fn_keys)} absent={dict(fn_missing)} filtered_top5={fn_filtered.most_common(5)}")


if __name__ == "__main__":
    main()
