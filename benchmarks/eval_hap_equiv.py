#!/usr/bin/env python3
"""Lightweight local haplotype-equivalence VCF evaluator (allele-level approximation).

Compares unmatched variants in 35-bp clusters by reconstructing candidate local haplotypes
against an indexed reference FASTA. Note: this is a fast allele-level approximation (it does
not enforce full diploid genotype/phase matching like `rtg vcfeval` or Illumina `hap.py`).
"""

import argparse
from collections import defaultdict

from eval_giab import (
    bed_total_bp,
    build_index,
    intersect_beds,
    load_bed,
    load_vcf,
)


class IndexedFasta:
    def __init__(self, fa_path: str):
        self.fa_path = fa_path
        self.fai = {}
        with open(fa_path + ".fai", "r") as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                self.fai[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))
        self.fh = open(fa_path, "rb")

    def fetch(self, chrom: str, start_1based: int, end_1based: int) -> str:
        length, offset, line_blen, line_len = self.fai[chrom]
        s0 = max(0, start_1based - 1)
        e0 = min(length, end_1based)
        if e0 <= s0:
            return ""
        n_bases = e0 - s0
        first_line = s0 // line_blen
        col = s0 % line_blen
        seek_pos = offset + first_line * line_len + col
        end_line = (e0 - 1) // line_blen
        end_col = (e0 - 1) % line_blen
        end_pos = offset + end_line * line_len + end_col + 1
        self.fh.seek(seek_pos)
        raw = self.fh.read(end_pos - seek_pos)
        return raw.replace(b"\n", b"").replace(b"\r", b"").decode("ascii").upper()[:n_bases]

    def close(self):
        self.fh.close()


def apply_variants(ref_seq: str, win_start_1based: int, var_list):
    out = []
    cur = win_start_1based
    for pos, ref, alt in sorted(var_list, key=lambda x: (x[0], x[1], x[2])):
        if pos < cur:
            return None
        rel_s = pos - win_start_1based
        rel_e = rel_s + len(ref)
        if rel_s < 0 or rel_e > len(ref_seq):
            return None
        if ref_seq[rel_s:rel_e] != ref:
            return None
        out.append(ref_seq[cur - win_start_1based : rel_s])
        out.append(alt)
        cur = pos + len(ref)
    out.append(ref_seq[cur - win_start_1based :])
    return "".join(out)


def generate_haplotypes(ref_seq: str, win_start: int, vars_in_win):
    """Return map[hap_seq] -> list of variant tuples used (capped at first 7 variants in window)."""
    vars_in_win = vars_in_win[:7]
    haps = {}
    n = len(vars_in_win)
    for mask in range(1, 1 << n):
        chosen = [vars_in_win[i] for i in range(n) if (mask >> i) & 1]
        h = apply_variants(ref_seq, win_start, chosen)
        if h is not None and h != ref_seq:
            if h not in haps or len(chosen) > len(haps[h]):
                haps[h] = chosen
    return haps


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--query", required=True)
    ap.add_argument("--capture-bed", required=True)
    ap.add_argument("--hc-bed", required=True)
    ap.add_argument("--pad", type=int, default=0)
    ap.add_argument("--mode", choices=["germline", "somatic"], default="germline")
    ap.add_argument("--label", default="Local Haplotype-Equivalence Approximation")
    args = ap.parse_args()

    cap = load_bed(args.capture_bed, pad=args.pad)
    hc = load_bed(args.hc_bed, pad=0)
    eval_bed = intersect_beds(cap, hc)
    bed_idx = build_index(eval_bed)

    truth, _ = load_vcf(args.truth, bed_idx, mode=args.mode, pass_only=True)
    query, _ = load_vcf(args.query, bed_idx, mode=args.mode, pass_only=True)

    exact_tp = set(truth.keys()) & set(query.keys())
    rem_t = set(truth.keys()) - exact_tp
    rem_q = set(query.keys()) - exact_tp

    fa = IndexedFasta(args.fasta)
    hap_rescued_t = set()
    hap_rescued_q = set()

    by_chrom_all_t = defaultdict(list)
    by_chrom_all_q = defaultdict(list)
    for k in truth:
        by_chrom_all_t[k[0]].append(k)
    for k in query:
        by_chrom_all_q[k[0]].append(k)

    for chrom in sorted(set(by_chrom_all_t.keys()) & set(by_chrom_all_q.keys())):
        if chrom not in fa.fai:
            continue
        items = [("T", k) for k in by_chrom_all_t[chrom]] + [("Q", k) for k in by_chrom_all_q[chrom]]
        items.sort(key=lambda x: x[1][1])
        i = 0
        while i < len(items):
            j = i + 1
            max_end = items[i][1][1] + len(items[i][1][2])
            while j < len(items) and items[j][1][1] <= max_end + 35:
                max_end = max(max_end, items[j][1][1] + len(items[j][1][2]))
                j += 1
            cluster = items[i:j]
            i = j
            t_vars = [k for tag, k in cluster if tag == "T"]
            q_vars = [k for tag, k in cluster if tag == "Q"]
            if not (any(k in rem_t for k in t_vars) and any(k in rem_q for k in q_vars)):
                continue
            win_s = max(1, min(k[1] for _, k in cluster) - 20)
            win_e = max(k[1] + len(k[2]) for _, k in cluster) + 20
            ref_seq = fa.fetch(chrom, win_s, win_e)
            if not ref_seq:
                continue
            t_haps = generate_haplotypes(ref_seq, win_s, [(k[1], k[2], k[3]) for k in t_vars])
            q_haps = generate_haplotypes(ref_seq, win_s, [(k[1], k[2], k[3]) for k in q_vars])
            shared_haps = set(t_haps.keys()) & set(q_haps.keys())
            if shared_haps:
                def score_h(h):
                    tu = sum(1 for pos, ref, alt in t_haps[h] if (chrom, pos, ref, alt) in rem_t)
                    qu = sum(1 for pos, ref, alt in q_haps[h] if (chrom, pos, ref, alt) in rem_q)
                    return (tu + qu, len(t_haps[h]) + len(q_haps[h]))

                best_h = max(shared_haps, key=score_h)
                if score_h(best_h)[0] > 0:
                    for pos, ref, alt in t_haps[best_h]:
                        if (chrom, pos, ref, alt) in rem_t:
                            hap_rescued_t.add((chrom, pos, ref, alt))
                    for pos, ref, alt in q_haps[best_h]:
                        if (chrom, pos, ref, alt) in rem_q:
                            hap_rescued_q.add((chrom, pos, ref, alt))
                rem_tc = [k for k in t_vars if k in rem_t and k not in hap_rescued_t]
                rem_qc = [k for k in q_vars if k in rem_q and k not in hap_rescued_q]
                if rem_tc and rem_qc:
                    t_haps2 = generate_haplotypes(ref_seq, win_s, [(k[1], k[2], k[3]) for k in t_vars if k not in hap_rescued_t])
                    q_haps2 = generate_haplotypes(ref_seq, win_s, [(k[1], k[2], k[3]) for k in q_vars if k not in hap_rescued_q])
                    shared2 = set(t_haps2.keys()) & set(q_haps2.keys())
                    if shared2:
                        best_h2 = max(
                            shared2,
                            key=lambda h: sum(1 for p, r, a in t_haps2[h] if (chrom, p, r, a) in rem_t)
                            + sum(1 for p, r, a in q_haps2[h] if (chrom, p, r, a) in rem_q),
                        )
                        for pos, ref, alt in t_haps2[best_h2]:
                            if (chrom, pos, ref, alt) in rem_t:
                                hap_rescued_t.add((chrom, pos, ref, alt))
                        for pos, ref, alt in q_haps2[best_h2]:
                            if (chrom, pos, ref, alt) in rem_q:
                                hap_rescued_q.add((chrom, pos, ref, alt))
    fa.close()

    print(f"=== {args.label} ===")
    print(f"Eval intersection bp: {bed_total_bp(eval_bed):,} | Rescued: {len(hap_rescued_t)} truth / {len(hap_rescued_q)} query")
    for kind in ("ALL", "SNV", "INDEL"):
        t_keys = {k for k, m in truth.items() if kind == "ALL" or m["kind"] == kind}
        q_keys = {k for k, m in query.items() if kind == "ALL" or m["kind"] == kind}
        tp_t = len((exact_tp | hap_rescued_t) & t_keys)
        tp_q = len((exact_tp | hap_rescued_q) & q_keys)
        fn = len(t_keys) - tp_t
        fp = len(q_keys) - tp_q
        prec = tp_q / len(q_keys) if q_keys else 0.0
        rec = tp_t / len(t_keys) if t_keys else 0.0
        f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
        print(
            f"  {kind:5s}: Truth={len(t_keys):6d}  Query={len(q_keys):6d}  "
            f"TP_T={tp_t:6d}  FP={fp:4d}  FN={fn:4d}  "
            f"Prec={prec*100:6.2f}%  Rec={rec*100:6.2f}%  F1={f1*100:6.2f}%"
        )


if __name__ == "__main__":
    main()
