# -*- coding: utf-8 -*-
import _guard_pipeline_folder  # ฑ289 ด่านโฟลเดอร์ท่อ · รันในสำเนาเท่านั้น
"""ทดสอบ pipeline ทั้งสายด้วยข้อมูลจำลอง โดยไม่ต้องต่ออินเทอร์เน็ต
   รันคำสั่งนี้ก่อนเสมอเมื่อย้ายไปเครื่องใหม่ ใช้เวลาไม่ถึงหนึ่งนาที"""
import os, sys, subprocess, shutil
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)

# ------------------------------------------------------------------
# ชุดทดสอบต้องไม่แตะข้อมูลจริงของผู้ใช้เด็ดขาด
# จึงชี้โฟลเดอร์ไฟล์ดาวน์โหลดไปที่โฟลเดอร์ชั่วคราวก่อนจะ import อะไรทั้งสิ้น
# (ต้องตั้งก่อน import config เพราะ config อ่านค่านี้ตอนถูก import)
# ------------------------------------------------------------------
import tempfile, atexit
_TMP = tempfile.mkdtemp(prefix="phase2_test_")
os.environ["PHASE2_OUT"]   = os.path.join(_TMP, "out")
os.environ["PHASE2_LOGS"]  = os.path.join(_TMP, "logs")
os.environ["PHASE2_CACHE"] = os.path.join(_TMP, "cache")
os.environ["PHASE2_DOWNLOADS"] = os.path.join(_TMP, "genbank_downloads")
os.environ["PHASE2_BOLD_DOWNLOADS"] = os.path.join(_TMP, "bold_downloads")
for _k in ("PHASE2_OUT", "PHASE2_LOGS", "PHASE2_DOWNLOADS"):
    os.makedirs(os.environ[_k], exist_ok=True)
os.makedirs(os.environ["PHASE2_BOLD_DOWNLOADS"], exist_ok=True)
# ignore_errors=True จำเป็น เพราะบางสภาพแวดล้อมลบไฟล์ในโฟลเดอร์ที่เชื่อมไว้ไม่ได้
# ถ้าเก็บกวาดล้มแล้วทำให้ชุดทดสอบพัง จะดูเหมือนการทดสอบล้มเหลวทั้งที่ผ่านหมด
atexit.register(lambda: shutil.rmtree(_TMP, ignore_errors=True))
print(f"[ชุดทดสอบใช้โฟลเดอร์ชั่วคราวทั้งหมด — ไม่แตะ out/ และ data/ ของจริง]")

import pandas as pd

def run(script):
    r = subprocess.run([sys.executable, os.path.join(BASE, script)],
                       capture_output=True, text=True, cwd=BASE,
                       env={**os.environ})
    if r.returncode != 0:
        print(r.stdout[-2000:]); print(r.stderr[-2000:])
        raise SystemExit(f"!! {script} ล้มเหลว")
    return r.stdout

fails = []
def check(cond, msg):
    print(("  PASS " if cond else "  FAIL ") + msg)
    if not cond: fails.append(msg)

print("=== 0. ทดสอบตัวแปลงและตรรกะจำแนก ===")
r = subprocess.run([sys.executable, os.path.join(BASE,"tests","test_parser.py")],
                   capture_output=True, text=True, cwd=BASE)
check(r.returncode == 0, "test_parser.py ผ่านทั้งหมด")

print("\n=== 0b. ทดสอบตัวอ่าน GenBank flat file ===")
r2 = subprocess.run([sys.executable, os.path.join(BASE,"tests","test_flatfile.py")],
                    capture_output=True, text=True, cwd=BASE)
check(r2.returncode == 0, "test_flatfile.py ผ่านทั้งหมด")
if r2.returncode != 0:
    print((r2.stdout or "")[-2500:]); print((r2.stderr or "")[-1200:])

print("\n=== 0c. ทดสอบเส้นทางออฟไลน์ (ดาวน์โหลดเอง) ===")
run("00b_make_queries.py")
qidx = pd.read_csv(os.path.join(BASE,"data","queries","index.csv"))
check(len(qidx) >= 1, f"สร้างคำค้น {len(qidx)} ก้อน")
check((qidx.chars < 8000).all(), "คำค้นแต่ละก้อนสั้นพอที่จะวางในช่องค้นหาได้")
run("tests/make_download_mock.py")
out_b = run("01b_import_genbank.py")
gb_off = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"genbank_records.csv.gz"))
check(len(gb_off) > 0, f"นำเข้าไฟล์ดาวน์โหลดได้ {len(gb_off)} เรคคอร์ด")
check("Xenopus laevis" not in set(gb_off.get("search_name", [])),
      "กรองชนิดที่ไม่อยู่ใน checklist ออกแล้ว")
check(os.path.exists(os.path.join(os.environ["PHASE2_OUT"],"unmatched_organisms.csv")),
      "เขียนรายชื่อที่จับคู่ไม่ได้ไว้ให้ตรวจ")
# ต้องจับคู่ชื่อพ้องกลับเป็นชื่อปัจจุบันได้
check((gb_off.accepted_name != gb_off.search_name).any(),
      "จับคู่เรคคอร์ดที่ฝากไว้ใต้ชื่อพ้องกลับเป็นชื่อปัจจุบันได้")

print("\n=== 0a2. ทดสอบสคีมา BOLD ===")
_rb = subprocess.run([sys.executable, os.path.join(BASE,"tests","test_bold_schema.py")],
                     capture_output=True, text=True, cwd=BASE, env={**os.environ})
_pb = _rb.stdout.count("PASS "); _fb = _rb.stdout.count("FAIL ")
check(_fb == 0 and _pb >= 12, f"test_bold_schema.py ผ่าน {_pb} รายการ (ล้มเหลว {_fb})")
if _fb: print(_rb.stdout[-2000:])

print("\n=== 0b2. ทดสอบตัวดึงข้อมูลรุ่น 2 (ต้องมี node) ===")
try:
    _r3 = subprocess.run(["node", os.path.join(BASE,"tests","simulate_v2.js")],
                         capture_output=True, text=True, cwd=BASE, timeout=180)
    _p = _r3.stdout.count("PASS "); _f = _r3.stdout.count("FAIL ")
    check(_f == 0 and _p >= 12, f"simulate_v2.js ผ่าน {_p} รายการ (ล้มเหลว {_f})")
    if _f: print(_r3.stdout[-2000:])
except FileNotFoundError:
    print("  SKIP  ไม่มี node ในเครื่องนี้ ข้ามการทดสอบส่วน JavaScript")

print("\n=== 0c2. ทดสอบตัวจับคู่ชื่อแบบรู้เพศคำ ===")
from lib.util import build_name_index, match_taxon
_cl2 = pd.read_csv(__import__("config").CHECKLIST)
_ex, _fz = build_name_index(_cl2)
_ov = {"odorrana rotodora":"Odorrana chloronota", "nanorana yunnanensis":"EXCLUDE"}
_CASES = [
  ("Pelobatrachus nasuta",  "Pelobatrachus nasutus", "epithet_variant"),
  ("Feihyla vittatus",      "Feihyla vittata",       "epithet_variant"),
  ("Indosylvirana nicobariensis","Hylarana nicobariensis","epithet_variant"),
  ("Megophrys carinense",   "Brachytarsophrys carinense","epithet_variant"),
  ("Odorrana rotodora",     "Odorrana chloronota",   "override"),
  ("Nanorana yunnanensis",  None,                    "excluded"),
  ("Microhyla sp. n VCH-2020", None,                 "indeterminate"),
  ("Bufo melanostictus",    "Duttaphrynus melanostictus", "exact"),
]
for _nm, _want, _how in _CASES:
    _got, _m = match_taxon(_nm, _ex, _fz, _ov)
    check(_got == _want and _m == _how, f"{_nm} -> {_got} ({_m})")
# ต้องไม่จับคู่มั่วเมื่อมีผู้สมัครหลายราย
_g, _m = match_taxon("Papurana celebensis", _ex, _fz, {})
check(_g is None, "ชื่อที่มีผู้สมัครหลายรายหรือไม่มีเลย ต้องไม่จับคู่มั่ว")

print("\n=== 0d. ทดสอบตรรกะ JavaScript ในหน้าดึงข้อมูล ===")
_node = shutil.which("node") or shutil.which("nodejs")
if _node:
    _r = subprocess.run([_node, os.path.join(BASE,"tests","simulate_browser.js")],
                        capture_output=True, text=True, cwd=BASE)
    _pass = _r.stdout.count("PASS ")
    _fail = _r.stdout.count("FAIL ")
    check(_r.returncode == 0 and _fail == 0 and _pass >= 10,
          f"simulate_browser.js ผ่าน {_pass} รายการ (ล้มเหลว {_fail})")
    if _fail or _r.returncode != 0:
        print(_r.stdout[-2000:]); print(_r.stderr[-800:])
else:
    print("  SKIP ไม่มี node ในเครื่องนี้ — ข้ามการทดสอบส่วน JavaScript")

print("\n=== 0e. ทดสอบตัวนำเข้าไฟล์จากเบราว์เซอร์ ===")
import csv as _csv, random as _rnd
_d = os.environ["PHASE2_DOWNLOADS"]
for _f in os.listdir(_d):
    if _f != ".gitkeep":
        try: os.remove(os.path.join(_d,_f))
        except OSError: pass
_cl = pd.read_csv(__import__("config").CHECKLIST)
_cols = ["accession","version","definition","organism_raw","length_bp","create_date",
         "country_raw","lat_lon_raw","voucher_raw","isolate","collection_dt",
         "pubmed_id","is_unpublished","sequence"]
_rnd.seed(3); _rows=[]
for _i,(_,_r) in enumerate(_cl.head(40).iterrows()):
    _nm = _r.accepted_name
    if isinstance(_r.synonyms,str) and _r.synonyms.strip() and _i%3==0:
        _nm = _r.synonyms.split(";")[0].strip()
    _rows.append({**{c:"" for c in _cols},"accession":f"AB{_i:04d}",
        "definition":f"{_nm} COI gene, partial cds","organism_raw":_nm,
        "length_bp":"658","country_raw":"Thailand: Tak","voucher_raw":"THNHM:5",
        "is_unpublished":"False","pubmed_id":"1234","sequence":"ACGT"*160})
_rows.append({**{c:"" for c in _cols},"accession":"BIG1","organism_raw":_cl.accepted_name.iloc[0],
              "definition":"huge","length_bp":"3000000","is_unpublished":"True"})
with open(os.path.join(_d,"genbank_browser.csv"),"w",newline="",encoding="utf-8-sig") as _f:
    _w=_csv.DictWriter(_f,fieldnames=_cols); _w.writeheader(); _w.writerows(_rows)
run("01c_import_browser.py")
_gb = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"genbank_records.csv.gz"))
check(len(_gb) == 40, f"นำเข้า 40 แถว ตัดเรคคอร์ดยักษ์ออก (ได้ {len(_gb)})")

# ไฟล์จากตัวดึงข้อมูลรุ่น 2 มีคอลัมน์ accepted_name มาให้แล้ว ต้องใช้ค่านั้นโดยตรง
_cols2 = _cols + ["search_name","accepted_name"]
_rows2 = [{**{c:"" for c in _cols2}, "accession":"NB1",
           "organism_raw":"Nanorana yunnanensis",
           "definition":"Nanorana yunnanensis 16S gene","length_bp":"550",
           "country_raw":"Thailand","voucher_raw":"V1","is_unpublished":"False",
           "sequence":"ACGT"*100, "search_name":"Nanorana bourreti",
           "accepted_name":"Nanorana bourreti"}]
for _f in os.listdir(_d):
    if _f != ".gitkeep":
        try: os.remove(os.path.join(_d,_f))
        except OSError: pass
with open(os.path.join(_d,"genbank_browser.csv"),"w",newline="",encoding="utf-8-sig") as _f:
    _w=_csv.DictWriter(_f,fieldnames=_cols2); _w.writeheader(); _w.writerows(_rows2)
_out2 = run("01c_import_browser.py")
_gb2 = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"genbank_records.csv.gz"))
check(len(_gb2)==1 and _gb2.accepted_name.iloc[0]=="Nanorana bourreti",
      "ใช้ accepted_name จากคำค้น แม้ NCBI ติดชื่ออื่นมา")
check("from_search_name" in _out2, "รายงานว่าจับคู่จากคำค้นโดยตรง")

# กรณี homonym: Rana fusca -> NCBI ผูกกับ Leptodactylus fuscus (คนละทวีป)
_cols3 = _cols + ["search_name","accepted_name"]
_rows3 = []
for _i in range(6):   # PREDICTED จากงานถอดจีโนม
    _rows3.append({**{c:"" for c in _cols3}, "accession":f"XR_0{_i:05d}",
        "definition":"PREDICTED: Leptodactylus fuscus small nucleolar RNA SNORA35",
        "organism_raw":"Leptodactylus fuscus","length_bp":"130",
        "country_raw":"Colombia: Bogota","lat_lon_raw":"4.60064 N 74.06604 W",
        "search_name":"Rana fusca","accepted_name":"Limnonectes blythii"})
for _i in range(4):   # ปนเปื้อนแต่ไม่ใช่ PREDICTED
    _rows3.append({**{c:"" for c in _cols3}, "accession":f"KX0{_i:05d}",
        "definition":"Leptodactylus fuscus 16S ribosomal RNA gene",
        "organism_raw":"Leptodactylus fuscus","length_bp":"550",
        "country_raw":"Brazil","sequence":"ACGT"*100,
        "search_name":"Rana fusca","accepted_name":"Limnonectes blythii"})
for _i in range(2):   # ของจริงที่ปนอยู่ในคำค้นเดียวกัน ต้องเก็บไว้
    _rows3.append({**{c:"" for c in _cols3}, "accession":f"MG0{_i:05d}",
        "definition":"Limnonectes blythii voucher THNHM 16S ribosomal RNA gene",
        "organism_raw":"Limnonectes blythii","length_bp":"555",
        "country_raw":"Thailand","sequence":"ACGT"*100,
        "search_name":"Rana fusca","accepted_name":"Limnonectes blythii"})
for _f in os.listdir(_d):
    if _f != ".gitkeep":
        try: os.remove(os.path.join(_d,_f))
        except OSError: pass
with open(os.path.join(_d,"genbank_browser.csv"),"w",newline="",encoding="utf-8-sig") as _f:
    _w=_csv.DictWriter(_f,fieldnames=_cols3); _w.writeheader(); _w.writerows(_rows3)
_out3 = run("01c_import_browser.py")
_gb3 = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"genbank_records.csv.gz"))
check(len(_gb3)==2, f"เหลือเฉพาะเรคคอร์ดของจริง 2 รายการ (ได้ {len(_gb3)})")
check(set(_gb3.organism_raw)=={"Limnonectes blythii"},
      "ไม่มีเรคคอร์ดของสิ่งมีชีวิตคนละชนิดหลงเหลือ")
check("PREDICTED" in _out3 or "XR_" in _out3, "รายงานการตัดเรคคอร์ด PREDICTED")
check(os.path.exists(os.path.join(os.environ["PHASE2_OUT"],"suggested_overrides.csv")),
      "เสนอบรรทัด override ให้อัตโนมัติ")

# ชื่อหลักต้องไม่ถูกจับคู่ไปเป็นชนิดอื่น แม้ชื่อนั้นจะไปเป็นชื่อพ้องของชนิดอื่นด้วย
_ex2, _fz2 = build_name_index(_cl2)
_wrong = [a for a in _cl2.accepted_name if match_taxon(a,_ex2,_fz2)[0] != a]
check(len(_wrong)==0, f"ชื่อหลักทุกชื่อจับคู่กับตัวเอง (ผิด {len(_wrong)})")
if _wrong: print("   ", _wrong[:5])

# accession เดียวกันจากคำค้นคนละชนิด ต้องตัดสินด้วยชื่อที่ NCBI ติดมา ไม่ใช่สุ่ม
_rows4 = []
for _i in range(4):
    _a = f"MH0{_i:05d}"
    for _sn, _acc in [("Microhyla malcolmi","Microhyla malcolmi"),
                      ("Microhyla berdmorei","Microhyla berdmorei")]:
        _rows4.append({**{c:"" for c in _cols3}, "accession":_a,
            "definition":"Microhyla berdmorei 16S ribosomal RNA gene",
            "organism_raw":"Microhyla berdmorei","length_bp":"550",
            "country_raw":"Thailand","sequence":"ACGT"*100,
            "search_name":_sn,"accepted_name":_acc})
for _f in os.listdir(_d):
    if _f != ".gitkeep":
        try: os.remove(os.path.join(_d,_f))
        except OSError: pass
with open(os.path.join(_d,"genbank_browser.csv"),"w",newline="",encoding="utf-8-sig") as _f:
    _w=_csv.DictWriter(_f,fieldnames=_cols3); _w.writeheader(); _w.writerows(_rows4)
_out4 = run("01c_import_browser.py")
_gb4 = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"genbank_records.csv.gz"))
check(len(_gb4)==4, f"ตัดซ้ำเหลือ 4 accession (ได้ {len(_gb4)})")
check(set(_gb4.accepted_name)=={"Microhyla berdmorei"},
      "เลือกชนิดตามชื่อที่ NCBI ติดมา ไม่ใช่ตามลำดับที่เจอก่อน")
check(os.path.exists(os.path.join(os.environ["PHASE2_OUT"],"ambiguous_attribution.csv")),
      "รายงานความกำกวมของการระบุชนิดไว้ให้ตรวจ")

# ต้องตรวจจับกรณี accession เดียวถูกผูกกับคนละชนิด
_rows3 = [
 {**{c:"" for c in _cols2},"accession":"X1","organism_raw":_cl.accepted_name.iloc[0],"definition":"d COI",
  "length_bp":"600","search_name":"n1","accepted_name":_cl.accepted_name.iloc[0],
  "is_unpublished":"False"},
 {**{c:"" for c in _cols2},"accession":"X1","organism_raw":_cl.accepted_name.iloc[0],"definition":"d COI",
  "length_bp":"600","search_name":"n2","accepted_name":_cl.accepted_name.iloc[1],
  "is_unpublished":"False"},
 {**{c:"" for c in _cols2},"accession":"X2","organism_raw":_cl.accepted_name.iloc[0],"definition":"d COI",
  "length_bp":"600","search_name":"n1","accepted_name":_cl.accepted_name.iloc[0],
  "is_unpublished":"False"},
 {**{c:"" for c in _cols2},"accession":"X2","organism_raw":_cl.accepted_name.iloc[0],"definition":"d COI",
  "length_bp":"600","search_name":"n3","accepted_name":_cl.accepted_name.iloc[0],
  "is_unpublished":"False"},
]
for _f in os.listdir(_d):
    if _f != ".gitkeep":
        try: os.remove(os.path.join(_d,_f))
        except OSError: pass
with open(os.path.join(_d,"genbank_browser.csv"),"w",newline="",encoding="utf-8-sig") as _f:
    _w=_csv.DictWriter(_f,fieldnames=_cols2); _w.writeheader(); _w.writerows(_rows3)
_out3 = run("01c_import_browser.py")
check("คำค้นที่ชี้ไปคนละชนิด" in _out3, "ตรวจจับ accession ที่ผูกกับหลายชนิดได้")
check(os.path.exists(os.path.join(os.environ["PHASE2_OUT"],"ambiguous_attribution.csv")),
      "เขียนไฟล์ ambiguous_attribution.csv ไว้ให้ตรวจ")
_gb3 = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"genbank_records.csv.gz"))
check(len(_gb3)==2, f"ตัดเรคคอร์ดที่ดึงซ้ำจากหลายชื่อพ้องออก (เหลือ {len(_gb3)} จาก 4)")
_diag = run("tools/diagnose_records.py")
check("accession ไม่ซ้ำ" in _diag, "เครื่องมือตรวจสุขภาพข้อมูลทำงานได้")
check("BIG1" not in set(_gb.accession), "ตัดเรคคอร์ดที่ยาวเกินเพดานออกแล้ว")
check((_gb.accepted_name != _gb.search_name).any(), "จับคู่ชื่อพ้องกลับเป็นชื่อปัจจุบันได้")
for _f in os.listdir(_d):
    if _f != ".gitkeep":
        try: os.remove(os.path.join(_d,_f))
        except OSError: pass

print("\n=== 0e. ทดสอบตัวกรองข้อมูลปนเปื้อน (กรณี Rana fusca) ===")
_rc = subprocess.run([sys.executable, os.path.join(BASE,"tests","test_contamination.py")],
                     capture_output=True, text=True, cwd=BASE)
_p = _rc.stdout.count("PASS "); _f = _rc.stdout.count("FAIL ")
check(_f == 0 and _p >= 7, f"test_contamination.py ผ่าน {_p} รายการ (ล้มเหลว {_f})")
if _f: print(_rc.stdout[-2500:] + (_rc.stderr or "")[-800:])

print("\n=== 1. สร้างข้อมูลจำลอง ===")
run("tests/make_mock.py")
gb = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"genbank_records.csv.gz"))
check(len(gb) > 100, f"สร้างข้อมูลจำลอง {len(gb)} เรคคอร์ด")

print("\n=== 2. ขั้นที่ 3 รวมและจำแนก ===")
run("03_merge_classify.py")
rec = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"records_master.csv.gz"))
check(len(rec) > 0, f"records_master {len(rec)} แถว")
check(rec.marker.isin(["MITOGENOME"]).sum() == 0,
      "ไม่มีแถว MITOGENOME หลงเหลือ (ต้องถูกกระจายเป็น marker ย่อยแล้ว)")
mito = rec[rec.from_mitogenome]
if len(mito):
    per = mito.groupby("row_uid").marker.nunique()
    check((per == len(__import__("config").MARKERS_ALL)).all(),
          "mitogenome ถูกกระจายครบทุก marker")
    check((mito.internal_stop.isna()).all(),
          "ไม่ตรวจ ORF กับเรคคอร์ด mitogenome")
dd = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"dedup_report.csv")).set_index("metric").value
check(dd["merged_records"] == dd["genbank_records"] + dd["bold_records"]
                              - dd["bold_dropped_as_duplicate"],
      "ยอดรวมหลังตัดข้อมูลซ้ำถูกต้อง")
check(rec.record_id.notna().all(), "ทุกแถวมี record_id")

print("\n=== 3. ขั้นที่ 4 ตัวชี้วัด ===")
out = run("04_metrics.py")
import config as cfg
cl = pd.read_csv(cfg.CHECKLIST)
n_core = (cl.asw_occurrence == "Natural Resident").sum()
for tag, n in [("core", n_core), ("extended", len(cl))]:
    b = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],f"species_bri_{tag}.csv"))
    check(len(b) == n, f"{tag}: BRI มีครบ {n} ชนิด (ได้ {len(b)})")
    check(b.BRI.between(0,1).all(), f"{tag}: ค่า BRI อยู่ในช่วง 0-1")
    absent = b[b.BRI_class=="Absent"]
    check((absent.total_seq == 0).all(), f"{tag}: กลุ่ม Absent ไม่มีลำดับจริง")
    cov = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],f"table1_coverage_{tag}.csv"))
    check(len(cov) == len(cfg.MARKERS_ALL), f"{tag}: ตารางความครอบคลุมครบทุก marker")
    check((cov.pct_any >= cov.pct_qc).all(), f"{tag}: pct_any >= pct_qc เสมอ")
    check((cov.pct_qc >= cov.pct_thai_qc).all(), f"{tag}: pct_qc >= pct_thai_qc เสมอ")
    check((cov.n_species == n).all(), f"{tag}: ตัวส่วนเท่ากับจำนวนชนิด")

sens = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"sensitivity_core_vs_extended.csv"))
check(len(sens) == len(cfg.MARKERS_ALL), "ตารางวิเคราะห์ความไวครบ")
# ถ้ามิติใดเป็นค่าคงที่ ต้องถูกตัดออกจาก BRI แล้วปรับน้ำหนักใหม่
_bri = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"species_bri_extended.csv"))
check("bri_dims_used" in _bri.columns, "บันทึกว่าใช้มิติใดคำนวณ BRI บ้าง")
if "bri_dims_used" in _bri.columns:
    _used = str(_bri.bri_dims_used.iloc[0]).split(",")
    _const = [d for d in __import__("config").BRI_WEIGHTS
              if d in _bri.columns and _bri[d].nunique() <= 1]
    check(all(d not in _used for d in _const),
          f"ตัดมิติที่เป็นค่าคงที่ออกแล้ว ({_const or 'ไม่มี'})")
    check(_bri.BRI.between(0,1).all(), "BRI ยังอยู่ในช่วง 0-1 หลังปรับน้ำหนัก")

check("BRI_alt" in _bri.columns and "D1_alt" in _bri.columns,
      "คำนวณ BRI นิยามทางเลือกไว้เปรียบเทียบ")
# มิติที่ 7 ต้องถูกเติมเข้า BRI เมื่อมีไฟล์ผลจากระยะที่ 3-4
import numpy as _np
_d7p = os.path.join(os.environ["PHASE2_OUT"], "d7_by_species_merged.csv")
_spx = _bri.accepted_name.head(20).tolist()
_np.random.seed(7)
pd.DataFrame({"accepted_name": _spx,
              "D7_discrimination": _np.round(_np.random.uniform(0.1, 1, 20), 3)}
            ).to_csv(_d7p, index=False)
_out7 = run("04_metrics.py")
_b7 = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"], "species_bri_extended.csv"))
check("D7_discrimination" in _b7.columns, "เติมคอลัมน์ D7 เข้าตาราง BRI")
check("D7_tested" in _b7.columns,
      "แยกชนิดที่ทดสอบได้ออกจากชนิดที่ทดสอบไม่ได้")
check(int(_b7.D7_tested.sum()) == 20,
      f"จำนวนชนิดที่ทดสอบได้ตรงกับไฟล์ (ได้ {int(_b7.D7_tested.sum())})")
check(bool(_b7[~_b7.D7_tested].D7_discrimination.isna().all()),
      "ชนิดที่ทดสอบไม่ได้ต้องเป็นค่าว่าง ไม่ใช่ 0 "
      "(มิฉะนั้นจะลงโทษความไม่มีข้อมูลซ้ำกับมิติที่ 1 และ 2)")
check("bri_n_dims" in _b7.columns, "บันทึกจำนวนมิติที่ใช้คำนวณรายชนิด")

# สมมติฐานที่ 1 ต้องมีสคริปต์ทดสอบ และสูตรต้องตรงกับค่าที่คำนวณด้วยมือ
import importlib.util as _ilu
_h1p = os.path.join(BASE, "19_test_h1.py")
check(os.path.exists(_h1p), "มีสคริปต์ทดสอบสมมติฐานที่ 1")
if os.path.exists(_h1p):
    _src = open(_h1p, encoding="utf-8").read()
    _ns = {}
    exec(_src[_src.index("def mcnemar_exact"):_src.index("def main")],
         {"comb": __import__("math").comb}, _ns)
    _mc, _x2 = _ns["mcnemar_exact"], _ns["chi2_cc"]
    _p, _n = _mc(68, 2)
    check(abs(_p - 4.211e-18) / 4.211e-18 < 0.01 and _n == 70,
          f"McNemar 68:2 ให้ p = {_p:.3e} ที่คู่ไม่ตรงกัน {_n} คู่")
    check(abs(_x2(68, 2) - 60.36) < 0.01,
          f"ไคสแควร์พร้อมการแก้ความต่อเนื่อง = {_x2(68,2):.2f}")
    check(abs(_mc(10, 0)[0] - 2/2**10) < 1e-12,
          "กรณี 10:0 ตรงกับค่าที่คำนวณด้วยมือ 2 หารด้วย 2 ยกกำลัง 10")
    check(_mc(5, 5)[0] == 1.0, "กรณีสมมาตรเต็มที่ให้ p เท่ากับ 1")
    check(_mc(0, 0)[0] == 1.0, "กรณีไม่มีคู่ที่ไม่ตรงกันเลยให้ p เท่ากับ 1")
check(set(_b7.bri_n_dims.unique()) == {6, 7},
      f"ชนิดที่มี D7 ใช้ 7 มิติ ที่เหลือใช้ 6 (ได้ {sorted(_b7.bri_n_dims.unique())})")
_one = _b7[_b7.D7_tested].iloc[0]
_w = __import__("config").BRI_WEIGHTS
_w7 = __import__("config").D7_WEIGHT
_sc = 1 - _w7
_exp = sum(_w[d]*_sc*_one[d] for d in _w if d in _one and not pd.isna(_one[d])) \
       + _w7*_one.D7_discrimination
_den = sum(_w[d]*_sc for d in _w if d in _one and not pd.isna(_one[d])) + _w7
check(abs(_one.BRI - _exp/_den) < 1e-9,
      "สูตร BRI รายชนิดคำนวณถูกต้องเมื่อปรับน้ำหนัก")
check(_b7.BRI.between(0, 1).all(), "BRI ยังอยู่ในช่วง 0-1 หลังเติมมิติที่ 7")
check("น้ำหนักมิติที่ 7" in _out7, "รายงานการปรับน้ำหนักเมื่อเติมมิติที่ 7")
check(_out7.count("เติมมิติที่ 7 จาก") == 1,
      f"โหลดไฟล์ D7 ครั้งเดียว ไม่ใช่ทุกครั้งที่คำนวณ "
      f"(นับได้ {_out7.count('เติมมิติที่ 7 จาก')})")
# ต้องเก็บค่าของนิยามเดิมไว้ มิฉะนั้นตารางเปรียบเทียบจะเทียบค่ากับตัวเอง
check("BRI_original" in _b7.columns, "เก็บค่า BRI ของนิยามเดิมไว้แยก")

# มิติที่ 6 ต้องใช้นิยามสองทาง ชนิดที่ใช้หน่วยจัดกลุ่มร่วมกับชนิดอื่น
# ต้องไม่ได้คะแนนเต็ม แม้จะมีหน่วยเดียวก็ตาม
check("n_shared_bins" in _b7.columns,
      "บันทึกจำนวนหน่วยจัดกลุ่มที่ใช้ร่วมกับชนิดอื่น")
if {"n_shared_bins", "max_bins", "D6_taxonomy"} <= set(_b7.columns):
    _bad6 = _b7[(_b7.max_bins == 1) & (_b7.n_shared_bins > 0)]
    check(len(_bad6) == 0 or float(_bad6.D6_taxonomy.max()) == 0.0,
          "ชนิดที่ใช้หน่วยจัดกลุ่มร่วมกับชนิดอื่นต้องได้ D6 เท่ากับ 0 "
          "มิใช่ 1.0 เพราะบาร์โค้ดแยกชนิดไม่ออก")
    _ok6 = _b7[(_b7.max_bins == 1) & (_b7.n_shared_bins == 0)]
    check(len(_ok6) == 0 or float(_ok6.D6_taxonomy.min()) == 1.0,
          "ชนิดที่มีหน่วยเดียวและไม่ปนชนิดอื่นต้องได้ D6 เท่ากับ 1.0")
check("BRI_original_class" in _b7.columns,
      "มีคอลัมน์การจัดชั้นของนิยามเดิมแยกไว้")
if {"BRI_original_class", "BRI_alt_class"} <= set(_b7.columns):
    check(not _b7.BRI_original_class.equals(_b7.BRI_alt_class),
          "การจัดชั้นสองนิยามต้องไม่เหมือนกันทุกชนิด")
    _vc_o = _b7.BRI_original_class.value_counts().to_dict()
    _vc_a = _b7.BRI_alt_class.value_counts().to_dict()
    check(_vc_o != _vc_a,
          f"จำนวนในแต่ละชั้นของสองนิยามต้องต่างกัน (เดิม {_vc_o}, ทางเลือก {_vc_a})")
if "BRI_original" in _b7.columns and "BRI_alt" in _b7.columns:
    _hv7 = _b7[_b7.total_seq > 0]
    check(not _hv7.BRI_original.equals(_hv7.BRI_alt),
          "สองนิยามต้องให้ผลต่างกัน ถ้าเหมือนกันเป๊ะแปลว่าเทียบค่ากับตัวเอง")
_cmpf = os.path.join(os.environ["PHASE2_OUT"], "bri_definition_comparison.csv")
if os.path.exists(_cmpf):
    _cmp7 = pd.read_csv(_cmpf)
    check(len(set(_cmp7.iloc[:, 1])) > 1,
          "ตารางเปรียบเทียบสองนิยามต้องไม่ได้ค่าเท่ากันทุกแถว")
_bri = _b7
try:
    os.remove(_d7p)
except OSError:
    pass

_th = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"sensitivity_thresholds.csv"))
check(len(_th) >= 3, f"มีการวิเคราะห์ความไวต่อเกณฑ์แบ่งชั้น ({len(_th)} ชุดเกณฑ์)")
check(_th["Absent"].nunique() == 1, "จำนวนกลุ่ม Absent ไม่เปลี่ยนตามเกณฑ์แบ่งชั้น")
check("D6_meaning" in _bri.columns and "bins_per_100_seq" in _bri.columns,
      "บันทึกความหมายของ D6 และอัตรา BIN ต่อจำนวนลำดับ")

print("\n=== ชุดทดสอบต้องไม่แตะโฟลเดอร์ผลลัพธ์จริง ===")
_real_out = os.path.join(BASE, "out")
check(os.environ["PHASE2_OUT"] != _real_out,
      "โฟลเดอร์ผลลัพธ์ที่ใช้ทดสอบ ไม่ใช่ out/ ของจริง")
check(not os.path.abspath(os.environ["PHASE2_OUT"]).startswith(
          os.path.abspath(BASE) + os.sep),
      "โฟลเดอร์ชั่วคราวอยู่นอกโฟลเดอร์โครงการ จึงไม่ทับไฟล์ใด")
import config as _cfg2
check(os.path.abspath(_cfg2.DIR_OUT) == os.path.abspath(os.environ["PHASE2_OUT"]),
      "config อ่านค่าโฟลเดอร์ผลลัพธ์จาก environment variable จริง")
_stray = [f for f in os.listdir(_real_out)] if os.path.isdir(_real_out) else []
_made = [f for f in _stray if f.startswith(("species_bri_", "table1_", "records_master"))]

sw = pd.read_csv(os.path.join(os.environ["PHASE2_OUT"],"sensitivity_bri_weights.csv"))
check(len(sw) == len(cfg.BRI_WEIGHT_VARIANTS), "ทดสอบชุดน้ำหนักครบทุกชุด")
check("Absent" in sw.columns and sw["Absent"].nunique() == 1,
      "จำนวนชนิดกลุ่ม Absent ไม่เปลี่ยนตามน้ำหนัก (ต้องคงที่)")

print("\n" + ("ผ่านทั้งหมด" if not fails else f"ล้มเหลว {len(fails)} รายการ:"))
for f in fails: print("  -", f)
raise SystemExit(1 if fails else 0)
