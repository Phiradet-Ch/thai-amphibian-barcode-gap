# -*- coding: utf-8 -*-
"""ขั้นที่ 12c — ตัดแต่งแนวเรียงและตรวจการซ้อนทับก่อนคำนวณระยะ

ทำไมต้องมีขั้นนี้แม้ตัดลำดับยาวผิดปกติไปแล้ว
  ลำดับสองเส้นอาจยาวปกติทั้งคู่ แต่ครอบคลุมคนละช่วงของยีน
  เมื่อจัดเรียงแล้วจึงแทบไม่ซ้อนทับกันเลย ระยะพันธุกรรมจะเป็น NaN
  ขั้นตอนนี้ตัดคอลัมน์ที่มีข้อมูลน้อยและลำดับที่ครอบคลุมสั้นออก
  แล้ว **รายงานการกระจายของการซ้อนทับ** ให้เห็นก่อนว่าจะมี NaN เท่าไร
"""
import os, sys, glob, argparse, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from lib.seqtools import read_fasta, write_fasta, encode

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "out")

def overlap_sample(mat, n_pairs=3000, seed=0):
    """สุ่มคู่มาประเมินการกระจายของจำนวนตำแหน่งที่เทียบได้"""
    n = mat.shape[0]
    if n < 2:
        return np.array([])
    rng = random.Random(seed)
    ok = mat >= 0
    vals = []
    total_pairs = n * (n - 1) // 2
    if total_pairs <= n_pairs:
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    else:
        pairs = set()
        while len(pairs) < n_pairs:
            i = rng.randrange(n); j = rng.randrange(n)
            if i != j:
                pairs.add((min(i, j), max(i, j)))
        pairs = list(pairs)
    for i, j in pairs:
        vals.append(int((ok[i] & ok[j]).sum()))
    return np.array(vals)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-col-occupancy", type=float, default=0.5,
                    help="คอลัมน์ต้องมีข้อมูลอย่างน้อยสัดส่วนนี้จึงเก็บไว้")
    ap.add_argument("--min-seq-coverage", type=float, default=0.5,
                    help="ลำดับต้องครอบคลุมช่วงที่เหลืออย่างน้อยสัดส่วนนี้")
    ap.add_argument("--min-overlap", type=int, default=100,
                    help="เกณฑ์การซ้อนทับที่ขั้นที่ 13 จะใช้")
    a = ap.parse_args()

    files = sorted(glob.glob(os.path.join(OUT, "*_aligned.fasta")))
    if not files:
        raise SystemExit("!! ไม่พบไฟล์ *_aligned.fasta — จัดเรียงลำดับก่อน")

    rows = []
    for f in files:
        stem = os.path.basename(f)[:-len("_aligned.fasta")]
        # ชื่อมาร์กเกอร์คือส่วนแรกก่อนขีดล่าง เพราะชื่อมาร์กเกอร์ไม่มีขีดล่าง
        # ส่วนที่เหลือเป็นป้ายของชุดข้อมูล เช่น _unaligned หรือ _ml300
        mk = stem.split("_")[0]
        heads, seqs = read_fasta(f)
        mat = encode(seqs)
        n, L = mat.shape
        occ = (mat >= 0).mean(axis=0)
        keep_col = occ >= a.min_col_occupancy
        if keep_col.sum() < 50:
            print(f"  {stem:<18} !! เหลือคอลัมน์เพียง {int(keep_col.sum())} "
                  f"ลดเกณฑ์ --min-col-occupancy แล้วลองใหม่")
            continue
        sub = mat[:, keep_col]
        cov = (sub >= 0).mean(axis=1)
        keep_seq = cov >= a.min_seq_coverage
        sub2 = sub[keep_seq]

        ov_before = overlap_sample(mat)
        ov_after = overlap_sample(sub2)
        pct_bad_before = 100 * (ov_before < a.min_overlap).mean() if len(ov_before) else 0
        pct_bad_after = 100 * (ov_after < a.min_overlap).mean() if len(ov_after) else 0

        kh = [h for h, k in zip(heads, keep_seq) if k]
        ks = ["".join(c for c, k in zip(s, keep_col) if k)
              for s, k in zip(seqs, keep_seq) if k]
        out = os.path.join(OUT, f"{stem}_trimmed.fasta")
        write_fasta(out, kh, ks)

        sp_before = len({h.split("|")[1] for h in heads})
        sp_after = len({h.split("|")[1] for h in kh})
        rows.append({"marker": mk, "dataset": stem, "aln_len_before": L,
                     "aln_len_after": int(keep_col.sum()),
                     "n_seq_before": n, "n_seq_after": int(keep_seq.sum()),
                     "n_species_before": sp_before, "n_species_after": sp_after,
                     "median_overlap_before": int(np.median(ov_before)) if len(ov_before) else 0,
                     "median_overlap_after": int(np.median(ov_after)) if len(ov_after) else 0,
                     "pct_pairs_below_min_before": round(pct_bad_before, 1),
                     "pct_pairs_below_min_after": round(pct_bad_after, 1)})
        print(f"\n=== {stem} ===")
        print(f"  ความยาวแนวเรียง {L:,} -> {int(keep_col.sum()):,} ตำแหน่ง")
        print(f"  จำนวนลำดับ      {n:,} -> {int(keep_seq.sum()):,}"
              f" | ชนิด {sp_before} -> {sp_after}")
        print(f"  การซ้อนทับมัธยฐาน {int(np.median(ov_before)) if len(ov_before) else 0:,}"
              f" -> {int(np.median(ov_after)) if len(ov_after) else 0:,} ตำแหน่ง")
        print(f"  คู่ที่ซ้อนทับต่ำกว่าเกณฑ์ {a.min_overlap} "
              f"{pct_bad_before:.1f}% -> {pct_bad_after:.1f}%")
        if pct_bad_after > 20:
            print(f"  !! ยังมีคู่ที่คำนวณระยะไม่ได้เกินหนึ่งในห้า")
            print(f"     ค่า D7 ที่ได้จะอิงข้อมูลไม่ครบ ต้องรายงานสัดส่วนนี้ในวิทยานิพนธ์")
        if sp_after < sp_before:
            print(f"  ! ชนิดหายไป {sp_before - sp_after} ชนิดจากการตัดแต่ง")

    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(OUT, "trim_summary.csv"), index=False, encoding="utf-8-sig")
    print(f"\n{'='*62}")
    print(t.to_string(index=False))
    print(f"\nไฟล์ที่ได้ *_trimmed.fasta พร้อมส่งเข้าขั้นที่ 13")
    for r in rows:
        print(f"  python3 13_identification.py out/{r['dataset']}_trimmed.fasta "
              f"--marker {r['marker']}")

if __name__ == "__main__":
    main()
