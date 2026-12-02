# -*- coding: utf-8 -*-
"""นับชนิดที่ค้นพบได้เฉพาะเมื่อสืบค้นด้วยชื่อพ้อง

เปลี่ยนข้อสังเกตรายกรณีให้เป็นตัวเลขที่อ้างอิงได้ในบทที่ 3 และบทที่ 5
โดยไม่ต้องเรียกฐานข้อมูลภายนอกเลย ใช้เฉพาะไฟล์ที่มีอยู่แล้ว

วางไฟล์นี้ใน phase2/ แล้วรัน
    python3 ตรวจชนิดที่พบเฉพาะจากชื่อพ้อง.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import config as cfg

def find(fn):
    for d in (cfg.DIR_OUT, os.path.join(cfg.BASE, "data")):
        p = os.path.join(d, fn)
        if os.path.exists(p):
            return p
    raise SystemExit(f"!! ไม่พบ {fn}")

g = pd.read_csv(find("genbank_records.csv.gz"))
need = {"accepted_name", "search_name"}
if not need <= set(g.columns):
    raise SystemExit(f"!! ขาดคอลัมน์ {need - set(g.columns)}")

# ------------------------------------------------------------------
# ใช้เฉพาะเรคคอร์ดจาก GenBank เท่านั้น
#
# เหตุผล คอลัมน์ search_name ของสองแหล่งไม่ได้หมายถึงสิ่งเดียวกัน
#   GenBank  = ชื่อที่ใช้สืบค้นจริง เพราะสืบค้นทีละชื่อ
#   BOLD     = ชื่อที่ติดมากับเรคคอร์ด เพราะสืบค้นทีละวงศ์แล้วกรองภายหลัง
#              จึงมีค่าอย่าง "Hylarana cf. taipehensis" ซึ่งไม่ใช่คำค้นของเรา
#
# ถ้านำแถวของ BOLD มารวม แถวที่ป้ายชื่อไม่ตรงกับชื่อที่ถูกต้อง
# จะถูกนับเป็น "ค้นด้วยชื่อที่ถูกต้องแล้วไม่เจอ" ทั้งที่ BOLD เทียบชื่อพ้องให้เองเช่นกัน
# ผลที่ได้จะสูงเกินจริง ตัวเลขจากสคริปต์นี้จึงเป็น **ขอบล่าง**
# ------------------------------------------------------------------
if "source_db" in g.columns:
    n_all = len(g)
    g = g[g["source_db"].astype(str).str.lower().str.contains("genbank|ncbi")]
    print(f"ใช้เฉพาะเรคคอร์ดจาก GenBank {len(g):,} จาก {n_all:,} แถว")
else:
    print("(ไม่มีคอลัมน์ source_db — ถือว่าไฟล์นี้เป็นของ GenBank ล้วน)")

g["accepted_name"] = g["accepted_name"].astype(str).str.strip()
g["search_name"] = g["search_name"].astype(str).str.strip()

by_accepted = set(g.loc[g.search_name == g.accepted_name, "accepted_name"])
all_sp = set(g["accepted_name"])
only_syn = sorted(all_sp - by_accepted)

print(f"\nชนิดที่มีเรคคอร์ดใน GenBank            {len(all_sp)}")
print(f"  พบได้จากการค้นด้วยชื่อที่ถูกต้อง       {len(by_accepted)}")
print(f"  **พบได้เฉพาะเมื่อค้นด้วยชื่อพ้อง**      {len(only_syn)}")
print(f"    คิดเป็นร้อยละ {100*len(only_syn)/max(len(all_sp),1):.1f} ของชนิดที่มีข้อมูล")

if only_syn:
    rows = []
    for sp in only_syn:
        sub = g[g.accepted_name == sp]
        rows.append({"accepted_name": sp, "n_records": len(sub),
                     "search_names": "; ".join(sorted(set(sub.search_name))[:5])})
    t = pd.DataFrame(rows).sort_values("n_records", ascending=False)
    out = os.path.join(cfg.DIR_OUT, "species_found_only_by_synonym.csv")
    t.to_csv(out, index=False, encoding="utf-8-sig")
    print(f"\nสิบชนิดที่มีเรคคอร์ดมากที่สุดในกลุ่มนี้")
    print(t.head(10).to_string(index=False))
    print(f"\nบันทึกที่ {out}")
    print(f"\n**ตัวเลขนี้คือขอบล่างของจำนวนชนิดที่จะถูกนับเป็น Absent อย่างผิดพลาด**")
    print(f"หากการวิจัยสืบค้นด้วยชื่อที่ถูกต้องเพียงอย่างเดียว")
    print(f"ตัวเลขจริงสูงกว่านี้ เพราะประเมินผลของฝั่ง BOLD ไม่ได้จากไฟล์ที่มี")
