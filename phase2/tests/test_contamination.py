# -*- coding: utf-8 -*-
import _guard_pipeline_folder  # ฑ289 ด่านโฟลเดอร์ท่อ · รันในสำเนาเท่านั้น
"""ทดสอบตัวกรองข้อมูลปนเปื้อน — กรณีชื่อพ้องร่วม (homonym) อย่าง Rana fusca
ที่ NCBI ผูกไว้กับสิ่งมีชีวิตคนละชนิดคนละทวีป"""
import os, sys, csv, subprocess
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)
import pandas as pd
import config as cfg

fails = []
def check(c, m):
    print(("  PASS " if c else "  FAIL ") + m)
    if not c: fails.append(m)

# ใช้โฟลเดอร์ชั่วคราวเสมอ ห้ามแตะข้อมูลจริงของผู้ใช้
D = os.environ.get("PHASE2_DOWNLOADS")
if not D:
    import tempfile, atexit, shutil as _sh
    _T = tempfile.mkdtemp(prefix="phase2_contam_")
    D = os.path.join(_T, "genbank_downloads")
    os.environ["PHASE2_DOWNLOADS"] = D
    atexit.register(lambda: _sh.rmtree(_T, ignore_errors=True))
os.makedirs(D, exist_ok=True)
os.makedirs(D, exist_ok=True)
keep = [f for f in os.listdir(D) if f != ".gitkeep"]
for f in keep:
    os.rename(os.path.join(D, f), os.path.join(D, f + ".bak"))

COLS = ["accession","version","definition","organism_raw","length_bp","create_date",
        "country_raw","lat_lon_raw","voucher_raw","isolate","collection_dt",
        "pubmed_id","is_unpublished","sequence","search_name","accepted_name"]

def mk(n, pre, dfn, org, sn, an, ln="658"):
    return [{**{c: "" for c in COLS}, "accession": f"{pre}{i:06d}", "definition": dfn,
             "organism_raw": org, "length_bp": ln, "country_raw": "X",
             "is_unpublished": "False", "sequence": "ACGT"*100,
             "search_name": sn, "accepted_name": an} for i in range(n)]

rows = (mk(30, "XR_", "PREDICTED: Leptodactylus fuscus ncRNA", "Leptodactylus fuscus",
           "Rana fusca", "Limnonectes blythii", "120")
      + mk(10, "MK", "Leptodactylus fuscus COI gene", "Leptodactylus fuscus",
           "Rana fusca", "Limnonectes blythii")
      + mk(7, "AB", "Limnonectes blythii 16S gene", "Limnonectes blythii",
           "Limnonectes blythii", "Limnonectes blythii")
      + mk(5, "MN", "Nanorana yunnanensis 16S gene", "Nanorana yunnanensis",
           "Nanorana bourreti", "Nanorana bourreti")
      + mk(3, "NC_", "Fejervarya limnocharis mitochondrion, complete genome",
           "Fejervarya limnocharis", "Fejervarya limnocharis",
           "Fejervarya limnocharis", "16500"))

with open(os.path.join(D, "genbank_browser.csv"), "w", newline="",
          encoding="utf-8-sig") as f:
    w = csv.DictWriter(f, fieldnames=COLS); w.writeheader(); w.writerows(rows)

r = subprocess.run([sys.executable, os.path.join(BASE, "01c_import_browser.py")],
                   capture_output=True, text=True, cwd=BASE)
if r.returncode != 0:
    print(r.stdout[-1500:]); print(r.stderr[-1500:])
    raise SystemExit("!! 01c ล้มเหลว")

g = pd.read_csv(os.path.join(cfg.DIR_OUT, "genbank_records.csv.gz"))
check(len(g) == 12, f"เหลือ 12 เรคคอร์ดที่ถูกต้อง (ได้ {len(g)})")
check(not g.accession.astype(str).str.startswith(("XR_", "NC_")).any(),
      "ตัดเรคคอร์ด PREDICTED และ RefSeq ออกแล้ว")
check("Leptodactylus fuscus" not in set(g.organism_raw),
      "ตัดสิ่งมีชีวิตนอก checklist (Leptodactylus) ออกแล้ว")
check((g.accepted_name == "Limnonectes blythii").sum() == 7,
      "เก็บเรคคอร์ดจริงของ Limnonectes blythii ไว้ครบ 7 รายการ")
check((g.accepted_name == "Nanorana bourreti").sum() == 5,
      "เก็บเรคคอร์ดที่ NCBI ใช้ชื่ออื่นในสกุลเดียวกันไว้ ไม่ตัดทิ้ง")
for fn in ["excluded_predicted_refseq.csv", "excluded_wrong_organism.csv",
           "organism_mismatch_review.csv"]:
    check(os.path.exists(os.path.join(cfg.DIR_OUT, fn)), f"เขียนไฟล์ {fn}")

for f in os.listdir(D):
    if f != ".gitkeep":
        os.remove(os.path.join(D, f)) if not f.endswith(".bak") else \
        os.rename(os.path.join(D, f), os.path.join(D, f[:-4]))

print("\n" + ("ผ่านทั้งหมด" if not fails else f"ล้มเหลว {len(fails)} รายการ"))
raise SystemExit(1 if fails else 0)
