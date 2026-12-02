# -*- coding: utf-8 -*-
"""ตรวจว่าไฟล์ในโฟลเดอร์นี้เป็นเวอร์ชันล่าสุดหรือไม่

รันด้วย:  python3 tools/check_version.py
"""
import os, sys, hashlib
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# ข้อความที่ต้องมีอยู่ในไฟล์ ถ้าเป็นเวอร์ชันล่าสุด
MARKERS = {
    "01c_import_browser.py": [
        ("ambiguous_attribution", "ตัดข้อมูลซ้ำด้วยเกณฑ์ที่มีหลักฐานรองรับ"),
        ("_org_species",          "รู้ว่าชื่อที่ NCBI ติดมาคือชนิดใด"),
        ("PREDICTED",             "ตัดเรคคอร์ดที่ทำนายจากจีโนม"),
    ],
    "lib/util.py": [
        ("รอบที่ 1 ชื่อหลักทั้งหมด", "ชื่อหลักมีลำดับความสำคัญเหนือชื่อพ้อง"),
        ("longest_orf_fraction",     "วัดช่วงสะอาดที่ยาวที่สุดแทนการมี stop หรือไม่"),
        ('VERT_MITO_STOPS = {"TAA", "TAG"}', "ไม่นับ AGA/AGG เป็น stop codon"),
        ("MITO_PARTIAL",      "มีหมวดจีโนมไมโทคอนเดรียบางส่วน"),
        ("REPORT_CATEGORIES", "มีหมวดรายงาน UCE / D-loop / ยีนนอกขอบเขต"),
        ("build_name_index",         "มีฟังก์ชันสร้างดัชนีชื่อ"),
        ("epithet_stem",             "จับคู่ชื่อที่ต่างกันที่เพศคำได้"),
    ],
    "config.py": [
        ("PHASE2_DOWNLOADS", "ตั้งโฟลเดอร์ข้อมูลผ่าน environment variable ได้"),
        ("DIR_DOWNLOADS",    "มีตัวแปร DIR_DOWNLOADS"),
        ("MITO_FULL_MIN",    "เกณฑ์ความยาวจีโนมไมโทคอนเดรียบางส่วน"),
        ("BRI_DEFINITION",   "เลือกนิยาม D1/D2 ที่ใช้เป็นหลักได้"),
    ],
    "04_metrics.py": [
        ("bri_dims_used",         "ปรับน้ำหนัก BRI เมื่อมิติใดไม่มีข้อมูล"),
        ("sensitivity_thresholds", "วิเคราะห์ความไวต่อเกณฑ์แบ่งชั้น"),
        ("D6_meaning",             "อธิบายความหมายของค่า D6"),
        ("D1_alt",                 "D1 ทางเลือก = สัดส่วนมาร์กเกอร์หลักที่มีข้อมูล"),
        ("D2_alt",                 "D2 ทางเลือก = ความลึกแบบลอการิทึมถึง 20 ลำดับ"),
        ("BRI_alt",                "BRI ที่ใช้ D1_alt/D2_alt แทน (น้ำหนักเดิม ครบ 6 มิติ)"),
        ("operational_criteria",   "ตารางเกณฑ์เชิงปฏิบัติที่ไม่ต้องพึ่งดัชนี"),
        ("criteria_class",         "จัดชั้นอิงเกณฑ์ตรง ไม่ผ่านการตัดค่าดัชนี"),
    ],
    "02b_import_bold.py": [
        ("insdc_acs",     "รองรับสคีมา BCDM ของ BOLD"),
        ("split_coord",   "แยกช่องพิกัดรวม [lat, lon]"),
        ("CRITICAL_COLS", "ตรวจคอลัมน์สำคัญก่อนเดินต่อ"),
    ],
    "03_merge_classify.py": [
        ("EmptyDataError", "ดักไฟล์ผลลัพธ์ว่างเปล่า"),
        ("MITO_PARTIAL", "แยกหมวดจีโนมไมโทคอนเดรียบางส่วน"),
        ("orf_warning",  "ผลตรวจ stop codon เป็นธงเตือน ไม่ใช่เกณฑ์ตัดออก"),
    ],
    "tests/test_pipeline.py": [
        ("phase2_test_", "ชุดทดสอบใช้โฟลเดอร์ชั่วคราว ไม่แตะข้อมูลจริง"),
    ],
}

print("=" * 64)
print("ตรวจเวอร์ชันของไฟล์ใน", BASE)
print("=" * 64)
v = os.path.join(BASE, "VERSION.txt")
if os.path.exists(v):
    print(open(v, encoding="utf-8").read().strip())
else:
    print("!! ไม่พบ VERSION.txt — น่าจะเป็นเวอร์ชันเก่ากว่า v5")
print("-" * 64)

ok = True
for fn, marks in MARKERS.items():
    path = os.path.join(BASE, fn)
    if not os.path.exists(path):
        print(f"[หาย] {fn}")
        ok = False
        continue
    text = open(path, encoding="utf-8").read()
    md5 = hashlib.md5(text.encode("utf-8")).hexdigest()[:8]
    miss = [d for m, d in marks if m not in text]
    if miss:
        ok = False
        print(f"[เก่า] {fn}  (md5 {md5})")
        for d in miss:
            print(f"        ขาด: {d}")
    else:
        print(f"[ใหม่] {fn}  (md5 {md5})")

# ไฟล์ที่ไม่ควรอยู่ตำแหน่งราก
stray = [f for f in ("util.py", "test_pipeline.py", "make_mock.py",
                     "test_parser.py", "test_flatfile.py")
         if os.path.exists(os.path.join(BASE, f))]
if stray:
    ok = False
    print("\n!! พบไฟล์วางผิดตำแหน่งที่รากโฟลเดอร์:", ", ".join(stray))
    print("   ไฟล์เหล่านี้ต้องอยู่ใน lib/ หรือ tests/ เท่านั้น")
    print("   ให้ลบไฟล์ที่รากทิ้ง เพราะอาจเป็นเวอร์ชันเก่าที่ทำให้สับสน")

print("-" * 64)
print("พร้อมใช้งาน" if ok else "ยังไม่ใช่เวอร์ชันล่าสุด — ดาวน์โหลด phase2.zip ใหม่แล้วแตกทับ")
sys.exit(0 if ok else 1)
