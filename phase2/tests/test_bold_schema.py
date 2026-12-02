# -*- coding: utf-8 -*-
import _guard_pipeline_folder  # ฑ289 ด่านโฟลเดอร์ท่อ · รันในสำเนาเท่านั้น
"""ทดสอบว่า 02b รองรับสคีมา BCDM ของ BOLD และหยุดเมื่อจับคู่คอลัมน์ไม่ได้"""
import os, sys, csv, subprocess, tempfile, shutil, re
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)

_T = tempfile.mkdtemp(prefix="phase2_bold_")
os.environ["PHASE2_BOLD_DOWNLOADS"] = os.path.join(_T, "bold")
os.makedirs(os.environ["PHASE2_BOLD_DOWNLOADS"], exist_ok=True)
import pandas as pd, config as cfg

fails = []
def check(c, m):
    print(("  PASS " if c else "  FAIL ") + m)
    if not c: fails.append(m)

# ---------- ทดสอบ split_coord แยกต่างหาก ----------
src = open(os.path.join(BASE, "02b_import_bold.py"), encoding="utf-8").read()
ns = {}
exec(src[src.index("def split_coord"):src.index("def pick(")], {"re": re}, ns)
sc = ns["split_coord"]
print("=== ทดสอบ split_coord ===")
check(sc("[14.43, 101.41]") == (14.43, 101.41), "แยกรูปแบบ [lat, lon]")
check(sc("5.89,98.53") == (5.89, 98.53), "แยกรูปแบบ lat,lon")
check(sc("[-2.5, -101.0]") == (-2.5, -101.0), "รองรับค่าติดลบ")
check(sc("") == (None, None), "ค่าว่างคืน None")
check(sc("[200, 300]") == (None, None), "ค่านอกช่วงที่เป็นไปได้คืน None")
check(sc("[13.7]") == (None, None), "มีเลขตัวเดียวคืน None")

def write_tsv(path, rows, cols):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(rows)

def run02b():
    return subprocess.run([sys.executable, os.path.join(BASE, "02b_import_bold.py")],
                          capture_output=True, text=True, cwd=BASE,
                          env={**os.environ})

cl = pd.read_csv(cfg.CHECKLIST).head(5)
D = os.environ["PHASE2_BOLD_DOWNLOADS"]

# ---------- สคีมา BCDM ใหม่ ----------
print("\n=== ทดสอบสคีมา BCDM (ชื่อคอลัมน์ใหม่) ===")
cols = ["processid","bin_uri","insdc_acs","species","marker_code",
        "country/ocean","coord","inst","catalognum","nuc"]
rows = [{"processid":f"ABAAP{i:03d}-09","bin_uri":f"BOLD:AAE{4000+i}",
         "insdc_acs":f"GQ18{i:04d}","species":sp,"marker_code":"COI-5P",
         "country/ocean":"Thailand","coord":"[14.43, 101.41]",
         "inst":"THNHM","catalognum":str(i),"nuc":"ACGT"*160}
        for i, sp in enumerate(cl.accepted_name)]
for f in os.listdir(D): os.remove(os.path.join(D, f))
write_tsv(os.path.join(D, "bold_bcdm.tsv"), rows, cols)
r = run02b()
check(r.returncode == 0, "รันผ่านกับสคีมา BCDM")
if r.returncode == 0:
    d = pd.read_csv(os.path.join(cfg.DIR_OUT, "bold_records.csv.gz"))
    check(d["gb_acc"].notna().all(), "จับคู่ insdc_acs เป็น gb_acc ได้ครบ")
    check(d["lat"].notna().all() and abs(d["lat"].iloc[0]-14.43) < .01,
          "แยกพิกัดจากช่อง coord ได้ถูกต้อง")
    check(abs(d["lon"].iloc[0]-101.41) < .01, "ลำดับเป็น [lat, lon] ไม่ใช่ [lon, lat]")
    check(d["bin_uri"].notna().all(), "อ่าน bin_uri ได้")
else:
    print(r.stdout[-800:])

# ---------- สคีมาเก่า ต้องยังใช้ได้ ----------
print("\n=== ทดสอบสคีมาเดิม ===")
cols_old = ["processid","bin_uri","genbank_accession","species_name","markercode",
            "country","lat","lon","institution_storing","catalognum","nucleotides"]
rows_old = [{"processid":f"OLD{i:03d}","bin_uri":f"BOLD:XX{i}",
             "genbank_accession":f"AB{i:05d}","species_name":sp,
             "markercode":"COI-5P","country":"Thailand","lat":"14.4","lon":"101.4",
             "institution_storing":"THNHM","catalognum":str(i),
             "nucleotides":"ACGT"*160} for i, sp in enumerate(cl.accepted_name)]
for f in os.listdir(D): os.remove(os.path.join(D, f))
write_tsv(os.path.join(D, "bold_old.tsv"), rows_old, cols_old)
r = run02b()
check(r.returncode == 0, "รันผ่านกับสคีมาเดิม")
if r.returncode == 0:
    d = pd.read_csv(os.path.join(cfg.DIR_OUT, "bold_records.csv.gz"))
    check(d["gb_acc"].notna().all(), "จับคู่ genbank_accession ได้")
    check(d["lat"].notna().all(), "อ่าน lat/lon แยกช่องได้")

# ---------- สคีมาที่จับคู่ไม่ได้ ต้องหยุด ----------
print("\n=== ทดสอบสคีมาที่จับคู่ไม่ได้ ต้องหยุดไม่ให้เดินต่อ ===")
cols_bad = ["pid","binid","acc_no","sp_name","mk","ctry","xy","museum","cat","seq"]
rows_bad = [{"pid":f"P{i}","binid":"B","acc_no":"A","sp_name":sp,"mk":"COI-5P",
             "ctry":"Thailand","xy":"14,101","museum":"M","cat":"1","seq":"ACGT"*100}
            for i, sp in enumerate(cl.accepted_name)]
for f in os.listdir(D): os.remove(os.path.join(D, f))
write_tsv(os.path.join(D, "bold_bad.tsv"), rows_bad, cols_bad)
r = run02b()
check(r.returncode != 0, "หยุดเมื่อคอลัมน์สำคัญจับคู่ไม่ได้ ไม่เดินต่อเงียบ ๆ")
check("คอลัมน์สำคัญจับคู่ไม่ได้" in r.stdout, "แจ้งสาเหตุที่อ่านเข้าใจ")
check("ชื่อคอลัมน์ที่พบในไฟล์จริง" in r.stdout, "แสดงชื่อคอลัมน์จริงให้แก้ตาม")

shutil.rmtree(_T, ignore_errors=True)
print("\n" + ("ผ่านทั้งหมด" if not fails else f"ล้มเหลว {len(fails)} รายการ"))
for f in fails: print("  -", f)
raise SystemExit(1 if fails else 0)
