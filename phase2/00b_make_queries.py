# -*- coding: utf-8 -*-
"""ขั้นที่ 0b — สร้างคำค้นสำหรับดาวน์โหลดด้วยมือผ่านเว็บ NCBI

ใช้เมื่อเครื่องที่รันสคริปต์ต่ออินเทอร์เน็ตออกไม่ได้
สร้างคำค้นเป็นก้อน ๆ ให้คัดลอกไปวางในช่องค้นหาของ NCBI Nucleotide
แล้วดาวน์โหลดผลเป็นไฟล์ XML มาวางไว้ใน data/genbank_downloads/
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import config as cfg

CHUNK = 100          # จำนวนชื่อต่อหนึ่งคำค้น (ราว 4,300 ตัวอักษร ปลอดภัยสำหรับช่องค้นหา)
OUTDIR = os.path.join(cfg.BASE, "data", "queries")
os.makedirs(OUTDIR, exist_ok=True)
os.makedirs(os.path.join(cfg.BASE, "data", "genbank_downloads"), exist_ok=True)

def main():
    df = pd.read_csv(cfg.CHECKLIST)
    if cfg.TEST_MODE:
        df = df.head(cfg.TEST_N_SPP)
        print(f"[TEST_MODE] ใช้เฉพาะ {len(df)} ชนิดแรก")

    names, seen = [], set()
    for _, r in df.iterrows():
        cand = [str(r["accepted_name"]).strip()]
        if isinstance(r.get("synonyms"), str):
            cand += [s.strip() for s in r["synonyms"].split(";") if s.strip()]
        for n in cand:
            if n and n not in seen:
                seen.add(n); names.append(n)

    chunks = [names[i:i+CHUNK] for i in range(0, len(names), CHUNK)]
    index = []
    for i, c in enumerate(chunks, 1):
        q = " OR ".join(f'"{n}"[Organism]' for n in c)
        q = f"({q}) AND 1:{cfg.SLEN_MAX}[SLEN]"
        fn = os.path.join(OUTDIR, f"query_{i:02d}.txt")
        with open(fn, "w", encoding="utf-8") as f:
            f.write(q)
        index.append({"chunk": i, "n_names": len(c), "chars": len(q),
                      "file": os.path.basename(fn),
                      "expected_download": f"genbank_{i:02d}.xml"})
    pd.DataFrame(index).to_csv(os.path.join(OUTDIR, "index.csv"), index=False)

    print(f"\nสร้างคำค้น {len(chunks)} ก้อน จาก {len(names)} ชื่อ")
    print(f"ไฟล์อยู่ที่ {OUTDIR}")
    print("""
วิธีดาวน์โหลดด้วยมือ (ทำในเบราว์เซอร์บนเครื่องที่ต่อเน็ตได้)
------------------------------------------------------------------
1. เปิด https://www.ncbi.nlm.nih.gov/nuccore
2. เปิดไฟล์ query_01.txt คัดลอกข้อความทั้งหมด วางในช่องค้นหา กด Search
3. ที่มุมขวาบนของหน้าผลลัพธ์ กด "Send to"
      Choose Destination : File
      Format             : XML          <-- สำคัญ ต้องเลือก XML
   แล้วกด "Create File"
4. เปลี่ยนชื่อไฟล์ที่ได้เป็น genbank_01.xml
   วางไว้ในโฟลเดอร์ data/genbank_downloads/
5. ทำซ้ำกับ query_02.txt ... จนครบทุกก้อน
6. รัน python3 01b_import_genbank.py

หมายเหตุ
- ถ้าเลือก Format เป็น "GenBank" (ไฟล์ .gb หรือ .gbk) ก็ใช้ได้เหมือนกัน
  สคริปต์อ่านได้ทั้งสองรูปแบบ แต่ XML แม่นยำกว่าและอ่านเร็วกว่า
- ถ้าผลลัพธ์ก้อนใดมีเรคคอร์ดจำนวนมาก การสร้างไฟล์อาจใช้เวลาสักครู่
- ชื่อไฟล์ไม่จำเป็นต้องตรงตามที่แนะนำ ขอเพียงเป็นนามสกุล .xml .gb .gbk
  และอยู่ในโฟลเดอร์ data/genbank_downloads/
""")

if __name__ == "__main__":
    main()
