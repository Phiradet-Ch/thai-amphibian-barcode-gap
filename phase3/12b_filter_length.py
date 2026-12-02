# -*- coding: utf-8 -*-
"""ขั้นที่ 12b — ตัดลำดับที่ยาวผิดปกติออกก่อนจัดเรียง

เขียนไฟล์ใหม่ลงท้ายด้วย _filtered.fasta และรายงานว่าตัดอะไรออกไปบ้าง
ลำดับที่ถูกตัดบันทึกไว้ครบใน removed_by_length.csv เพื่อให้ตรวจย้อนได้
"""
import os, sys, glob, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from lib.seqtools import read_fasta, write_fasta

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "out")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cutoff", default="",
                    help="กำหนดเกณฑ์เอง เช่น ND1=1200,COI=1900")
    a = ap.parse_args()
    custom = {}
    for part in [x for x in a.cutoff.split(",") if x.strip()]:
        k, v = part.split("=")
        custom[k.strip()] = int(v)

    rep_path = os.path.join(OUT, "length_report.csv")
    if not os.path.exists(rep_path):
        raise SystemExit("!! ไม่พบ length_report.csv — รัน 12a_length_report.py ก่อน")
    rep = pd.read_csv(rep_path).set_index("marker")

    removed_rows, summary = [], []
    for f in sorted(glob.glob(os.path.join(OUT, "*_unaligned.fasta"))):
        mk = os.path.basename(f).replace("_unaligned.fasta", "")
        if mk not in rep.index:
            continue
        cut = custom.get(mk, int(rep.loc[mk, "suggested_cutoff"]))
        heads, seqs = read_fasta(f)
        keep_h, keep_s = [], []
        for h, s in zip(heads, seqs):
            n = len(s.replace("-", ""))
            if n <= cut:
                keep_h.append(h); keep_s.append(s)
            else:
                p = h.split("|")
                removed_rows.append({"marker": mk, "accession": p[0],
                                     "species": p[1] if len(p) > 1 else "",
                                     "length": n, "cutoff": cut})
        out = os.path.join(OUT, f"{mk}_filtered.fasta")
        write_fasta(out, keep_h, keep_s)
        lost_sp = len({h.split("|")[1] for h in heads}) - \
                  len({h.split("|")[1] for h in keep_h})
        summary.append({"marker": mk, "cutoff": cut, "before": len(heads),
                        "after": len(keep_h), "removed": len(heads)-len(keep_h),
                        "species_lost": lost_sp,
                        "max_len_after": max((len(s) for s in keep_s), default=0)})
        print(f"  {mk:<5} เกณฑ์ {cut:>5,} bp | {len(heads):>6,} -> {len(keep_h):>6,} "
              f"(ตัด {len(heads)-len(keep_h):,}) | ชนิดที่หายไป {lost_sp}")

    s = pd.DataFrame(summary)
    s.to_csv(os.path.join(OUT, "length_filter_summary.csv"),
             index=False, encoding="utf-8-sig")
    if removed_rows:
        pd.DataFrame(removed_rows).to_csv(
            os.path.join(OUT, "removed_by_length.csv"),
            index=False, encoding="utf-8-sig")
        print(f"\nลำดับที่ตัดออกทั้งหมดบันทึกไว้ที่ out/removed_by_length.csv")
    if len(s) and s.species_lost.sum():
        print(f"\n!! มีชนิดหายไปจากการตัด {int(s.species_lost.sum())} ครั้ง")
        print("   ตรวจ removed_by_length.csv ว่าชนิดนั้นเหลือลำดับในมาร์กเกอร์อื่นหรือไม่")
    print(f"\nไฟล์ที่ได้ *_filtered.fasta พร้อมนำไปจัดเรียงลำดับ")

if __name__ == "__main__":
    main()
