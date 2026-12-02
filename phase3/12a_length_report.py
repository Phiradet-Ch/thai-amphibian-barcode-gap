# -*- coding: utf-8 -*-
"""ขั้นที่ 12a — ตรวจการกระจายความยาวก่อนจัดเรียงลำดับ

ทำไมต้องมีขั้นนี้
  ลำดับที่ยาวผิดปกติ เช่น ND1 ที่ยาว 3,900 bp ทั้งที่ยีนยาวราว 970 bp
  มักเป็นชิ้นส่วนจีโนมหลายยีนที่ผู้ฝากข้อมูลใส่ชื่อยีนเดียวไว้
  เมื่อนำมาจัดเรียงรวมกัน ความยาวของแนวเรียงจะพองตามลำดับที่ยาวที่สุด
  ลำดับสั้นจะกลายเป็นช่องว่างเกือบทั้งแถว การซ้อนทับระหว่างคู่จึงต่ำกว่าเกณฑ์
  ระยะพันธุกรรมกลายเป็น NaN จำนวนมาก แล้วค่า D7 จะเพี้ยนโดยไม่มีสัญญาณเตือน

สคริปต์นี้ไม่ตัดอะไรทิ้ง เพียงรายงานให้ตัดสินใจ
"""
import os, sys, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from lib.seqtools import read_fasta

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "out")

# ความยาวจริงของยีนในจีโนมไมโทคอนเดรียสัตว์มีกระดูกสันหลัง (bp โดยประมาณ)
GENE_LEN = {"COI": 1550, "CYTB": 1140, "ND1": 970, "ND2": 1040,
            "12S": 950, "16S": 1600}

def find_data(fn):
    for d in ("data", "out"):
        p = os.path.join(BASE, d, fn)
        if os.path.exists(p):
            return p
    return None

def main():
    files = sorted(glob.glob(os.path.join(OUT, "*_unaligned.fasta")))
    if not files:
        raise SystemExit("!! ไม่พบไฟล์ *_unaligned.fasta — รัน 10_export_fasta.py ก่อน")

    p_rec = find_data("records_master.csv.gz")
    rec = pd.read_csv(p_rec) if p_rec else pd.DataFrame()

    rows = []
    for f in files:
        mk = os.path.basename(f).replace("_unaligned.fasta", "")
        heads, seqs = read_fasta(f)
        L = np.array([len(s.replace("-", "")) for s in seqs])
        full = GENE_LEN.get(mk)
        q = np.percentile(L, [50, 75, 90, 95, 99])
        # เกณฑ์ที่เสนอ: ยาวกว่ายีนเต็มความยาว 1.2 เท่า ถือว่าน่าจะมีหลายยีนปนมา
        cutoff = int(full * 1.2) if full else int(q[4])
        over = int((L > cutoff).sum())
        rows.append({
            "marker": mk, "n_seq": len(L),
            "min": int(L.min()), "median": int(np.median(L)),
            "p75": int(q[1]), "p90": int(q[2]), "p95": int(q[3]), "p99": int(q[4]),
            "max": int(L.max()),
            "gene_len": full, "suggested_cutoff": cutoff,
            "n_over_cutoff": over,
            "pct_over_cutoff": round(100 * over / len(L), 2),
        })
        print(f"\n=== {mk} ({len(L):,} ลำดับ) ===")
        print(f"  ความยาวยีนจริงโดยประมาณ {full} bp")
        print(f"  ต่ำสุด {L.min():,} | มัธยฐาน {int(np.median(L)):,} | "
              f"p90 {int(q[2]):,} | p99 {int(q[4]):,} | สูงสุด {L.max():,}")
        print(f"  เกณฑ์ที่เสนอ {cutoff:,} bp -> เกินเกณฑ์ {over:,} ลำดับ "
              f"({100*over/len(L):.2f}%)")
        if over:
            idx = np.argsort(-L)[:5]
            print("  ห้าลำดับที่ยาวที่สุด")
            for i in idx:
                sp = heads[i].split("|")[1] if "|" in heads[i] else "?"
                print(f"    {L[i]:>6,} bp  {heads[i].split('|')[0]:<12} {sp}")
        # ผลกระทบต่อความยาวแนวเรียง
        if over:
            print(f"  ถ้าไม่ตัด แนวเรียงจะยาวอย่างน้อย {L.max():,} ตำแหน่ง")
            kept = L[L <= cutoff]
            if len(kept):
                print(f"  ถ้าตัดที่เกณฑ์ จะยาวอย่างน้อย {int(kept.max()):,} ตำแหน่ง")
            else:
                print(f"  !! ทุกลำดับเกินเกณฑ์ ตัดแล้วจะไม่เหลืออะไรเลย")

    # รายชื่อ accession ที่ปรากฏในหลายมาร์กเกอร์
    # เป็นต้นตอของลำดับยาวผิดปกติ เพราะหนึ่งเรคคอร์ดบรรจุหลายยีน
    # แล้วลำดับเต็มความยาวถูกส่งไปยังไฟล์ FASTA ของทุกมาร์กเกอร์
    from collections import defaultdict
    where = defaultdict(set)
    lens = {}
    for f in files:
        mk = os.path.basename(f).replace("_unaligned.fasta", "")
        hh, ss = read_fasta(f)
        for h, sq in zip(hh, ss):
            acc = h.split("|")[0]
            where[acc].add(mk)
            lens[acc] = len(sq.replace("-", ""))
    multi = {a: mks for a, mks in where.items() if len(mks) > 1}

    # หัวเรื่อง FASTA ใช้ record_id ซึ่งของเรคคอร์ดจาก BOLD เป็น processid
    # ไม่ใช่เลข accession ของ GenBank จึงต้องแปลงกลับเป็น gb_acc ก่อนเขียนรายชื่อ
    # มิฉะนั้นจะวางค่าอย่าง GBMTG429-16 ลง GENE_EXTRACTOR ซึ่ง NCBI หาไม่เจอ
    rmap = {}
    if "gb_acc" in rec.columns and "record_id" in rec.columns:
        for rid, gba in zip(rec["record_id"].astype(str), rec["gb_acc"].astype(str)):
            if gba and gba.lower() not in ("nan", "none", ""):
                rmap.setdefault(rid, gba)
    no_gb = sorted(a for a in multi if rmap.get(a, a) in ("", "nan", "None"))
    multi = {rmap.get(a, a): mks for a, mks in multi.items()}
    if multi:
        with open(os.path.join(OUT, "multi_marker_accessions.txt"), "w",
                  encoding="utf-8") as fh:
            for a in sorted(multi):
                fh.write(a + "\n")
        pd.DataFrame([{"accession": a, "n_markers": len(m),
                       "markers": ",".join(sorted(m)),
                       "length": max((lens[k] for k in lens
                                      if rmap.get(k, k) == a), default=0)}
                      for a, m in sorted(multi.items())]) \
          .sort_values("length", ascending=False) \
          .to_csv(os.path.join(OUT, "multi_marker_records.csv"),
                  index=False, encoding="utf-8-sig")
        long_multi = sum(1 for a in multi
                         if max((lens[k] for k in lens
                                 if rmap.get(k, k) == a), default=0) > 2000)
        print(f"\n{'='*62}")
        print(f"เรคคอร์ดที่ปรากฏในหลายมาร์กเกอร์ {len(multi):,} รายการ")
        print(f"  ในนั้นยาวเกิน 2,000 bp {long_multi:,} รายการ")
        print(f"  รายชื่อ -> out/multi_marker_accessions.txt")
        print(f"  รายละเอียด -> out/multi_marker_records.csv")
        if no_gb:
            with open(os.path.join(OUT, "multi_marker_no_gbacc.txt"), "w",
                      encoding="utf-8") as fh:
                fh.write("\n".join(no_gb) + "\n")
            print(f"  ! {len(no_gb)} รายการไม่มีเลข accession ของ GenBank "
                  f"จึงดึงช่วงยีนไม่ได้")
            print(f"    รายชื่อแยกไว้ที่ out/multi_marker_no_gbacc.txt")
        print(f"\n  แนะนำ: เปิด GENE_EXTRACTOR.html วางรายชื่อจากไฟล์แรก")
        print(f"  เพื่อดึงพิกัดยีนมาตัดเฉพาะช่วง แล้วรัน 10_export_fasta.py ใหม่")
        print(f"  วิธีนี้ไม่ทำให้ชนิดใดหายไปจากการวิเคราะห์")

    # เรคคอร์ดที่ยาวผิดปกติแต่ติดมาร์กเกอร์เดียว จึงไม่เข้าเกณฑ์ "หลายมาร์กเกอร์"
    # เช่น AB511292 ยาว 13,975 bp ติดเฉพาะ CYTB
    # กลุ่มนี้ก็ต้องดึงช่วงยีนเหมือนกัน แต่รายชื่อชุดแรกจับไม่ได้
    long_single = []
    for a, mks in where.items():
        if len(mks) > 1:
            continue
        mk = next(iter(mks))
        full = GENE_LEN.get(mk)
        if full and lens.get(a, 0) > full * 3:
            long_single.append((rmap.get(a, a), mk, lens[a]))
    if long_single:
        with open(os.path.join(OUT, "long_single_marker_accessions.txt"), "w",
                  encoding="utf-8") as fh:
            for a, _, _ in sorted(long_single):
                fh.write(a + "\n")
        pd.DataFrame([{"accession": a, "marker": m, "length": L}
                      for a, m, L in sorted(long_single, key=lambda x: -x[2])]) \
          .to_csv(os.path.join(OUT, "long_single_marker_records.csv"),
                  index=False, encoding="utf-8-sig")
        print(f"\nเรคคอร์ดยาวผิดปกติที่ติดมาร์กเกอร์เดียว {len(long_single)} รายการ")
        print(f"  (ยาวเกินสามเท่าของความยาวยีนจริง จึงน่าจะมีหลายยีนปนมาเช่นกัน)")
        for a, m, L in sorted(long_single, key=lambda x: -x[2])[:5]:
            print(f"    {L:>7,} bp  {a:<14} {m}")
        print(f"  รายชื่อ -> out/long_single_marker_accessions.txt")
        print(f"  นำไปวางใน GENE_EXTRACTOR.html รวมกับรายชื่อชุดแรกได้เลย")

    t = pd.DataFrame(rows)
    p = os.path.join(OUT, "length_report.csv")
    t.to_csv(p, index=False, encoding="utf-8-sig")
    print(f"\n{'='*62}")
    print(t[["marker","n_seq","median","p95","max","suggested_cutoff",
             "n_over_cutoff","pct_over_cutoff"]].to_string(index=False))
    print(f"\nบันทึกที่ {p}")
    print("\nขั้นถัดไป ถ้าเห็นด้วยกับเกณฑ์ที่เสนอ")
    print("  python3 12b_filter_length.py            # ใช้เกณฑ์ที่เสนอ")
    print("  python3 12b_filter_length.py --cutoff ND1=1200,COI=1900")
    print("                                          # กำหนดเองรายมาร์กเกอร์")

if __name__ == "__main__":
    main()
