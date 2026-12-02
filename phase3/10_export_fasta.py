# -*- coding: utf-8 -*-
"""ขั้นที่ 10 — แยกลำดับออกเป็นไฟล์ FASTA รายมาร์กเกอร์

อ่าน records_master.csv.gz (ผลขั้นที่ 3 ของระยะที่ 2) เพื่อรู้ว่าเรคคอร์ดใด
เป็นมาร์กเกอร์ใด แล้วดึงลำดับจาก genbank_browser.csv มาเขียนเป็น FASTA

หัวเรื่อง FASTA ใช้รูปแบบ  accession|ชื่อชนิด|ประเทศ
เพื่อให้ขั้นที่ 13 อ่านชื่อชนิดได้โดยไม่ต้องพึ่งไฟล์อื่น
"""
import os, sys, gzip, glob, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
from lib.seqtools import write_fasta, clean

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
OUT  = os.path.join(BASE, "out")
os.makedirs(OUT, exist_ok=True)

MARKERS = ["COI", "16S", "12S", "CYTB", "ND1", "ND2"]
MIN_LEN = {"COI": 400, "16S": 350, "12S": 300, "CYTB": 400, "ND1": 400, "ND2": 400}

def find(fn, dirs=("data", "out")):
    """หาไฟล์ในโฟลเดอร์ data/ หรือ out/ คืน None ถ้าไม่พบ"""
    for d in dirs:
        p = os.path.join(BASE, d, fn)
        if os.path.exists(p):
            return p
    return None

def load_sequences(rec):
    """โหลดลำดับนิวคลีโอไทด์ คืน (dict, ชื่อคอลัมน์ที่ใช้จับคู่)

    ลองสองแหล่งตามลำดับ
      1. sequences.csv.gz  จับคู่ด้วย row_uid  <- ผลลัพธ์ขั้นที่ 3 ของระยะที่ 2
      2. genbank_browser.csv จับคู่ด้วย accession <- ไฟล์จากเบราว์เซอร์

    แหล่งแรกเป็นทางที่ควรใช้ เพราะขั้นที่ 3 เขียนไว้ให้อยู่แล้ว
    และมีขนาดเล็กกว่าไฟล์จากเบราว์เซอร์มาก
    """
    p = find("sequences.csv.gz")
    if p:
        sq = pd.read_csv(p, dtype={"row_uid": "Int64"})
        sq = sq[sq["sequence"].notna()]
        m = dict(zip(sq["row_uid"].astype("Int64"), sq["sequence"]))
        print(f"ใช้ลำดับจาก {os.path.basename(p)} : {len(m):,} รายการ (จับคู่ด้วย row_uid)")
        if "row_uid" not in rec.columns:
            raise SystemExit("!! records_master ไม่มีคอลัมน์ row_uid จับคู่กับ "
                             "sequences.csv.gz ไม่ได้")
        return m, "row_uid"

    p = find("genbank_browser.csv")
    if p:
        sq = pd.read_csv(p, dtype=str, keep_default_na=False,
                         usecols=lambda c: c in ("accession", "sequence"))
        sq = sq[sq["sequence"].str.len() > 0].drop_duplicates("accession")
        m = dict(zip(sq["accession"], sq["sequence"]))
        print(f"ใช้ลำดับจาก {os.path.basename(p)} : {len(m):,} รายการ "
              f"(จับคู่ด้วย accession)")
        return m, "accession"

    raise SystemExit(
        "!! ไม่พบไฟล์ที่มีลำดับนิวคลีโอไทด์\n"
        "   ต้องมีอย่างใดอย่างหนึ่งใน data/ หรือ out/\n"
        "     sequences.csv.gz      <- ผลลัพธ์ขั้นที่ 3 ของระยะที่ 2 (แนะนำ)\n"
        "     genbank_browser.csv   <- ไฟล์ที่ดาวน์โหลดจากเบราว์เซอร์\n"
        "   ถ้าไม่มีทั้งสองไฟล์ ให้รัน 03_merge_classify.py ของระยะที่ 2 ใหม่\n"
        "   ซึ่งจะสร้าง out/sequences.csv.gz ให้เอง")

def load_gene_regions():
    """โหลดช่วงยีนจาก **ทุกไฟล์** ที่ชื่อขึ้นต้นด้วย gene_regions แล้วรวมกัน

    อ่านหลายไฟล์โดยเจตนา เพราะการดึงช่วงยีนทำหลายรอบ
    ถ้าอ่านไฟล์เดียวแล้วผู้ใช้วางไฟล์รอบสองทับไฟล์รอบแรก
    ช่วงยีนของรอบแรกจะหายไปทั้งหมด และ 10 จะกลับไปใช้ลำดับเต็มความยาว
    โดยที่บรรทัดสรุปยังขึ้นว่า "ไม่ถูกใช้ 0" เหมือนเดิม จึงตรวจไม่พบ

    ตั้งชื่อไฟล์รอบถัดไปว่า gene_regions_round2.csv ได้เลย ไม่ต้องรวมเอง
    """
    paths = []
    for d in ("data", "out"):
        paths += sorted(glob.glob(os.path.join(BASE, d, "gene_regions*.csv")))
    if not paths:
        return {}
    m, dup, per_file = {}, [], []
    for p in paths:
        g = pd.read_csv(p, dtype=str, keep_default_na=False)
        need = {"accession", "marker", "sequence"}
        if not need <= set(g.columns):
            print(f"  ! {os.path.basename(p)} ขาดคอลัมน์ {need - set(g.columns)} — ข้าม")
            continue
        g = g[g["sequence"].str.len() > 0]
        n_new = 0
        for r in g.itertuples():
            k = (r.accession, r.marker)
            if k in m:
                if m[k] != r.sequence:
                    dup.append(k)
                continue
            m[k] = r.sequence; n_new += 1
        per_file.append((os.path.basename(p), len(g), n_new))
    for fn, n_all, n_new in per_file:
        print(f"  ช่วงยีนจาก {fn}: {n_all:,} แถว | เพิ่มใหม่ {n_new:,}")
    print(f"ใช้ช่วงยีนรวม {len(m):,} ช่วง จาก {len(per_file)} ไฟล์")
    if dup:
        print(f"  ! พบ (accession, marker) ซ้ำที่ลำดับไม่ตรงกัน {len(dup)} รายการ")
        print(f"    ใช้ค่าจากไฟล์ที่อ่านก่อน — ตรวจว่าไฟล์ใดถูกต้อง")
        pd.DataFrame([{"accession": a, "marker": mk} for a, mk in dup[:200]]).to_csv(
            os.path.join(OUT, "gene_regions_conflicts.csv"),
            index=False, encoding="utf-8-sig")
    return m

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-len", default="",
                    help="ปรับความยาวขั้นต่ำรายมาร์กเกอร์ เช่น ND1=300,CYTB=350 "
                         "ใช้สำหรับการวิเคราะห์ความไว")
    ap.add_argument("--suffix", default="_unaligned",
                    help="คำต่อท้ายชื่อไฟล์ผลลัพธ์ ใช้แยกผลของแต่ละเกณฑ์")
    a = ap.parse_args()
    for part in [x for x in a.min_len.split(",") if x.strip()]:
        k, v = part.split("=")
        MIN_LEN[k.strip()] = int(v)
        print(f"  ปรับความยาวขั้นต่ำ {k.strip()} = {int(v)}")

    p = find("records_master.csv.gz")
    if not p:
        raise SystemExit("!! ไม่พบ records_master.csv.gz ใน data/ หรือ out/\n"
                         "   คัดลอกมาจากผลลัพธ์ขั้นที่ 3 ของระยะที่ 2")
    rec = pd.read_csv(p)
    print(f"records_master {len(rec):,} แถว")
    seqmap, key = load_sequences(rec)
    generegions = load_gene_regions()

    if "pass_qc" in rec.columns:
        rec = rec[rec["pass_qc"] == True]
        print(f"  คัดเฉพาะที่ผ่าน QC เหลือ {len(rec):,} แถว")

    summary = []
    matched_keys = set()
    for mk in MARKERS:
        sub = rec[rec["marker"] == mk].copy()
        if not len(sub):
            continue
        heads, seqs, n_noseq, n_short, n_gene, n_mito = [], [], 0, 0, 0, 0
        for _, r in sub.iterrows():
            # ชื่อที่ใช้แสดงในหัวเรื่อง FASTA
            acc = str(r.get("record_id") or r.get("gb_acc") or "")
            # กุญแจสำหรับค้นช่วงยีน ต้องเป็นเลข accession ของ GenBank เสมอ
            # เพราะ GENE_EXTRACTOR อ่านจาก GBSeq_primary-accession
            # เรคคอร์ดที่มาจาก BOLD มี record_id เป็น processid เช่น GBMTG429-16
            # ถ้าค้นด้วยค่านั้นจะไม่มีวันเจอ และจะตกไปใช้ลำดับเต็มโดยไม่มีสัญญาณเตือน
            gkey = str(r.get("gb_acc") or r.get("record_id") or "")

            s = generegions.get((gkey, mk), "")
            if s:
                n_gene += 1
                matched_keys.add((gkey, mk))
            else:
                # เรคคอร์ดที่กระจายมาจากจีโนมไมโทคอนเดรียทั้งวง ใช้ไม่ได้
                # ถ้าไม่มีช่วงยีนมาแทน เพราะลำดับที่เก็บไว้เป็นทั้งจีโนม
                # ตัวกรองนี้ต้องอยู่ **หลัง** การแทนช่วงยีน มิฉะนั้นจะตัดทิ้ง
                # เรคคอร์ดที่ช่วงยีนช่วยได้เต็มที่ที่สุดไปก่อนที่มันจะได้ทำงาน
                if bool(r.get("from_mitogenome", False)):
                    n_mito += 1; continue
                lookup = r.get("row_uid") if key == "row_uid" else acc
                s = seqmap.get(lookup, "")
            if not s:
                n_noseq += 1; continue
            s = clean(s).replace("-", "")
            if len(s) < MIN_LEN.get(mk, 300):
                n_short += 1; continue
            sp = str(r.get("accepted_name", "")).strip()
            ct = str(r.get("country", "") or "").split(":")[0].strip() or "NA"
            heads.append(f"{acc}|{sp}|{ct}")
            seqs.append(s)

        if not heads:
            print(f"  {mk:<5} ไม่มีลำดับที่ใช้ได้")
            continue
        p = os.path.join(OUT, f"{mk}{a.suffix}.fasta")
        write_fasta(p, heads, seqs)
        nsp = len({h.split("|")[1] for h in heads})
        summary.append({"marker": mk, "n_seq": len(heads), "n_species": nsp,
                        "median_len": int(pd.Series([len(s) for s in seqs]).median()),
                        "skipped_no_sequence": n_noseq, "skipped_too_short": n_short,
                        "skipped_from_mitogenome": n_mito,
                        "used_gene_region": n_gene})
        extra = f" | ใช้ช่วงยีน {n_gene:,}" if n_gene else ""
        print(f"  {mk:<5} {len(heads):>6,} ลำดับ | {nsp:>3} ชนิด "
              f"| ข้ามเพราะไม่มีลำดับ {n_noseq:,} สั้นเกินไป {n_short:,}{extra}")

    # ตรวจว่าช่วงยีนที่โหลดมาถูกใช้ครบหรือไม่
    # ถ้าจับคู่ไม่ติดจำนวนมาก แปลว่าใช้กุญแจผิด และการแก้จะล้มเหลวเงียบ ๆ
    if generegions:
        n_load = len(generegions)
        n_used = len(matched_keys)
        n_lost = n_load - n_used
        mark = "!! " if n_lost > 0.1 * n_load else "   "
        print(f"\n{mark}ช่วงยีนที่โหลดมา {n_load:,} | จับคู่ได้ {n_used:,} | "
              f"ไม่ถูกใช้ {n_lost:,}")
        if n_lost:
            un = sorted(set(generegions) - matched_keys)
            pd.DataFrame([{"accession": a, "marker": m} for a, m in un]).to_csv(
                os.path.join(OUT, "gene_regions_unused.csv"),
                index=False, encoding="utf-8-sig")
            print(f"   รายการที่ไม่ถูกใช้ -> out/gene_regions_unused.csv")
            if n_lost > 0.1 * n_load:
                print("   ตรวจว่ากุญแจที่ใช้ค้นตรงกับคอลัมน์ accession ใน "
                      "gene_regions.csv หรือไม่")

    s = pd.DataFrame(summary)
    s.to_csv(os.path.join(OUT, "fasta_export_summary.csv"),
             index=False, encoding="utf-8-sig")
    print(f"\nเขียนไฟล์ FASTA ที่ {OUT}")
    print("ขั้นถัดไป: จัดเรียงลำดับด้วย MAFFT แล้วรัน 13_identification.py")
    print("\nตัวอย่างคำสั่ง MAFFT")
    for mk in s.marker if len(s) else []:
        print(f"  mafft --auto --thread -1 out/{mk}_unaligned.fasta > out/{mk}_aligned.fasta")

if __name__ == "__main__":
    main()
