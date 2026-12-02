# -*- coding: utf-8 -*-
"""ขั้นที่ 0 — ตรวจสภาพแวดล้อมก่อนเริ่มดึงข้อมูลจริง
   รันคำสั่งนี้ก่อนเสมอ ใช้เวลาไม่ถึงหนึ่งนาที"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

ok = True
def line(status, msg, hint=""):
    global ok
    print(f"[{'OK ' if status else 'FAIL'}] {msg}")
    if not status:
        ok = False
        if hint: print(f"       -> {hint}")

print("=" * 62)
print("ตรวจสภาพแวดล้อมก่อนเริ่มระยะที่ 2")
print("=" * 62)

line(sys.version_info >= (3, 8), f"Python {sys.version.split()[0]}",
     "ต้องเป็น Python 3.8 ขึ้นไป")

try:
    import pandas as pd
    line(True, f"pandas {pd.__version__}")
except ImportError:
    line(False, "pandas", "ติดตั้งด้วย: pip install pandas")

try:
    import config as cfg
    line(True, "อ่าน config.py ได้")
except Exception as e:
    line(False, f"config.py: {e}")
    raise SystemExit(1)

line(os.path.exists(cfg.CHECKLIST),
     f"พบไฟล์ checklist: {os.path.basename(cfg.CHECKLIST)}",
     f"วางไฟล์ thai_amphibians_extended.csv ไว้ที่ {cfg.CHECKLIST}")

if os.path.exists(cfg.CHECKLIST):
    df = pd.read_csv(cfg.CHECKLIST)
    need = {"accepted_name", "synonyms", "family", "order_name", "iucn"}
    line(not (need - set(df.columns)), f"checklist มีคอลัมน์ครบ ({len(df)} ชนิด)",
         f"ขาด: {need - set(df.columns)}")
    if "asw_occurrence" in df.columns:
        n_core = (df.asw_occurrence == "Natural Resident").sum()
        print(f"       ชุดหลัก {n_core} ชนิด | ชุดขยาย {len(df)} ชนิด")
    n_names = len(df) + sum(
        len([x for x in str(s).split(";") if x.strip()])
        for s in df.synonyms.fillna(""))
    print(f"       คำค้นทั้งหมดที่จะใช้ {n_names} ชื่อ")

line(bool(cfg.NCBI_EMAIL) and "your.email" not in cfg.NCBI_EMAIL,
     f"ตั้งอีเมลแล้ว: {cfg.NCBI_EMAIL}",
     "แก้ NCBI_EMAIL ใน config.py เป็นอีเมลจริง (NCBI กำหนดให้ระบุ)")

if cfg.NCBI_API_KEY:
    line(True, "มี NCBI API key (10 คำขอ/วินาที)")
else:
    print("[WARN] ไม่มี NCBI API key — จะช้ากว่าปกติราว 3 เท่า")
    print("       ขอฟรีที่หน้าบัญชี NCBI แล้วใส่ใน config.py")

print("-" * 62)
print("ทดสอบการเชื่อมต่อ (ใช้เวลาสักครู่)")
try:
    from lib import ncbi
    t0 = time.time()
    count, we, qk = ncbi.esearch(cfg, '"Microhyla heymonsi"[Organism]')
    line(True, f"เรียก NCBI esearch ได้ ({time.time()-t0:.1f} วิ) "
               f"— พบ {count} เรคคอร์ดสำหรับ Microhyla heymonsi")
    if count:
        raw = ncbi.efetch_gb_xml(cfg, we, qk, 0, 2)
        recs = ncbi.parse_gbset(raw)
        line(len(recs) > 0, f"เรียก efetch และแปลง XML ได้ ({len(recs)} เรคคอร์ด)")
        if recs:
            r = recs[0]
            print(f"       ตัวอย่าง: {r['accession']} | {str(r['definition'])[:60]}")
            print(f"       ประเทศ: {r['country_raw']} | voucher: {r['voucher_raw']}")
except Exception as e:
    line(False, f"เรียก NCBI ไม่ได้: {type(e).__name__}: {str(e)[:150]}",
         "สภาพแวดล้อมนี้อาจต่ออินเทอร์เน็ตออกไม่ได้ ให้แจ้งผู้ดูแลหรือย้ายไปรันที่อื่น")

try:
    import urllib.request
    url = ("https://www.boldsystems.org/index.php/API_Public/combined"
           "?taxon=Microhyla%20heymonsi&format=tsv")
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(req, timeout=90) as r:
        txt = r.read(4000).decode("utf-8", errors="replace")
    line("\t" in txt or txt.strip() == "",
         f"เรียก BOLD API ได้ (ได้ข้อมูล {len(txt)} ตัวอักษร)")
except Exception as e:
    print(f"[WARN] เรียก BOLD ไม่ได้: {type(e).__name__}: {str(e)[:120]}")
    print("       BOLD ไม่จำเป็นต่อการเริ่มงาน ข้ามขั้นที่ 2 ไปก่อนได้")
    print("       แต่จะทำให้ไม่มีข้อมูล BIN สำหรับมิติที่ 6")

print("=" * 62)
if ok:
    print("พร้อมเริ่มงาน")
    print("ขั้นตอนถัดไป: ตั้ง TEST_MODE = True ใน config.py แล้วรัน")
    print("  python3 01_fetch_genbank.py")
else:
    print("มีรายการที่ต้องแก้ก่อน — ดูบรรทัดที่ขึ้นว่า FAIL")
raise SystemExit(0 if ok else 1)
