# -*- coding: utf-8 -*-
"""ขั้นที่ 19 — ทดสอบสมมติฐานที่ 1 ด้วยวิธีของ McNemar

สมมติฐานที่ 1  ความครอบคลุมของยีน 16S rRNA สูงกว่าความครอบคลุมของยีน COI

ทำไมจึงใช้วิธีของ McNemar
  ข้อมูลเป็นข้อมูลคู่ เพราะชนิดเดียวกันถูกวัดด้วยมาร์กเกอร์สองตำแหน่ง
  การทดสอบสัดส่วนสองกลุ่มแบบอิสระจึงใช้ไม่ได้

สมมติฐานว่างคืออะไร
  **มิใช่การสุ่มชนิดจากประชากร** เพราะการวิจัยนี้ใช้ทุกชนิดในรายการอ้างอิง
  หากเป็นความสมมาตรของความไม่ตรงกัน กล่าวคือทดสอบว่ากระบวนการสะสมข้อมูล
  ที่ผ่านมามีโอกาสผลิตชนิดที่มีเฉพาะ 16S เท่ากับชนิดที่มีเฉพาะ COI หรือไม่
  **สิ่งที่สุ่มคือกระบวนการฝากข้อมูล มิใช่การเลือกชนิด**

ค่า p คำนวณแบบแม่นตรงด้วยการแจกแจงทวินาม จึงไม่ต้องอาศัยการประมาณ
และไม่ต้องระบุเมล็ดสุ่ม
"""
import os, sys, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from math import comb
import pandas as pd
import config as cfg

def find(fn):
    for d in (cfg.DIR_OUT, os.path.join(cfg.BASE, "data")):
        p = os.path.join(d, fn)
        if os.path.exists(p):
            return p
    return None

def mcnemar_exact(b, c):
    """ค่า p สองทางแบบแม่นตรง จากการแจกแจงทวินามที่ p = 0.5

    ใช้เฉพาะคู่ที่ไม่ตรงกัน เพราะคู่ที่ตรงกันไม่ให้ข้อมูลเรื่องทิศทาง
    """
    n = b + c
    if n == 0:
        return 1.0, 0
    k = min(b, c)
    p = 2 * sum(comb(n, i) for i in range(k + 1)) / (2 ** n)
    return min(p, 1.0), n

def chi2_cc(b, c):
    """สถิติไคสแควร์พร้อมการแก้ความต่อเนื่องของ Yates ที่ df = 1"""
    n = b + c
    if n == 0:
        return 0.0
    return (abs(b - c) - 1) ** 2 / n

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-species",
                    default="per_species_marker_extended.csv.gz",
                    help="ตารางระดับชนิดคูณมาร์กเกอร์จากขั้นที่ 4")
    ap.add_argument("--a", default="16S", help="มาร์กเกอร์ที่คาดว่าครอบคลุมสูงกว่า")
    ap.add_argument("--b", default="COI", help="มาร์กเกอร์ที่ใช้เปรียบเทียบ")
    ap.add_argument("--field", default="n_seq",
                    choices=["n_seq", "n_seq_qc"],
                    help="นับว่ามีข้อมูลจากคอลัมน์ใด")
    ap.add_argument("--label", default=None)
    a = ap.parse_args()

    p = find(a.per_species)
    if not p:
        raise SystemExit(f"!! ไม่พบ {a.per_species} — รัน 04_metrics.py ก่อน")
    d = pd.read_csv(p)
    need = {"accepted_name", "marker", a.field}
    if not need <= set(d.columns):
        raise SystemExit(f"!! ขาดคอลัมน์ {need - set(d.columns)}")

    w = (d.pivot_table(index="accepted_name", columns="marker",
                       values=a.field, aggfunc="max")
           .fillna(0))
    for mk in (a.a, a.b):
        if mk not in w.columns:
            raise SystemExit(f"!! ไม่พบมาร์กเกอร์ {mk} ในตาราง")

    A = w[a.a] >= 1
    B = w[a.b] >= 1
    both   = int((A & B).sum())
    only_a = int((A & ~B).sum())
    only_b = int((~A & B).sum())
    neither= int((~A & ~B).sum())
    n = both + only_a + only_b + neither

    print(f"ชนิดทั้งหมดในตาราง {n}")
    print(f"นับว่ามีข้อมูลจากคอลัมน์ {a.field}\n")
    print(f"                 {a.b} มี   {a.b} ไม่มี    รวม")
    print(f"  {a.a} มี       {both:>6} {only_a:>8} {both+only_a:>8}")
    print(f"  {a.a} ไม่มี    {only_b:>6} {neither:>8} {only_b+neither:>8}")
    print(f"  รวม          {both+only_b:>6} {only_a+neither:>8} {n:>8}\n")

    cov_a = 100 * (both + only_a) / n
    cov_b = 100 * (both + only_b) / n
    print(f"ความครอบคลุม {a.a} {cov_a:.1f}%  |  {a.b} {cov_b:.1f}%  "
          f"ต่างกัน {cov_a - cov_b:.1f} จุดร้อยละ")

    pval, n_disc = mcnemar_exact(only_a, only_b)
    x2 = chi2_cc(only_a, only_b)
    print(f"\nการทดสอบของ McNemar")
    print(f"  คู่ที่ไม่ตรงกัน {n_disc} คู่ ({only_a} : {only_b})")
    print(f"  ไคสแควร์พร้อมการแก้ความต่อเนื่อง = {x2:.2f} ที่ df = 1")
    print(f"  **p สองทางแบบแม่นตรง = {pval:.3e}**")
    if pval < 0.05:
        hi = a.a if only_a > only_b else a.b
        print(f"  -> ปฏิเสธสมมติฐานว่างเรื่องความสมมาตร "
              f"ความครอบคลุมของ {hi} สูงกว่าอีกมาร์กเกอร์")
    else:
        print(f"  -> ปฏิเสธสมมติฐานว่างไม่ได้")

    print(f"\n**ตัวเลขที่ควรรายงานเป็นหลักคือ {only_a} ต่อ {only_b}**")
    print(f"  คือการเพิ่ม {a.b} เข้าไปในฐานข้อมูลที่มี {a.a} แล้ว "
          f"ได้ชนิดเพิ่ม {only_b} ชนิด")
    print(f"  ขณะที่การเพิ่ม {a.a} เข้าไปในฐานข้อมูลที่มี {a.b} แล้ว "
          f"ได้ชนิดเพิ่ม {only_a} ชนิด")
    print(f"  ค่า p ที่เล็กมากมิได้บอกสิ่งที่ตัวเลขคู่นี้ไม่ได้บอก "
          f"จึงรายงานเป็น p < 0.001 ก็เพียงพอ")

    tag = a.label or f"{a.a}_vs_{a.b}"
    rows = [{
        "marker_a": a.a, "marker_b": a.b, "count_field": a.field,
        "n_species": n, "both": both,
        "only_a": only_a, "only_b": only_b, "neither": neither,
        "coverage_a_pct": round(cov_a, 1), "coverage_b_pct": round(cov_b, 1),
        "diff_pct_points": round(cov_a - cov_b, 1),
        "n_discordant": n_disc,
        "chi2_continuity_corrected": round(x2, 2),
        "p_exact_two_sided": pval,
        "test": "McNemar exact (binomial)",
    }]
    out = os.path.join(cfg.DIR_OUT, f"hypothesis_test_h1_{tag}.csv")
    pd.DataFrame(rows).to_csv(out, index=False, encoding="utf-8-sig")
    print(f"\nบันทึกที่ {out}")

if __name__ == "__main__":
    main()
