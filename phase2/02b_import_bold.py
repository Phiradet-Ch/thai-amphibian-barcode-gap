# -*- coding: utf-8 -*-
"""ขั้นที่ 2b — อ่านไฟล์ BOLD ที่ดาวน์โหลดด้วยมือ แทนการเรียก API

ข้อมูล BOLD จำเป็นสำหรับมิติที่ 6 (ความน่าเชื่อถือทางอนุกรมวิธาน)
เพราะเป็นแหล่งเดียวที่ให้หมายเลข BIN ซึ่งใช้ตรวจว่าหน่วยจัดกลุ่มเชิงโมเลกุล
สอดคล้องกับชื่อชนิดหรือไม่ ถ้าไม่มีข้อมูลนี้ D6 จะไม่ได้วัดอะไรเลย

วิธีดาวน์โหลด — ค้นทีละวงศ์ เพียงสิบครั้ง
  1. เปิด https://www.boldsystems.org/index.php/Public_SearchTerms
  2. พิมพ์ชื่อวงศ์ในช่อง Taxonomy ทีละวงศ์ ตามรายการนี้
       Rhacophoridae, Dicroglossidae, Ranidae, Microhylidae, Megophryidae,
       Bufonidae, Salamandridae, Ichthyophiidae, Ceratobatrachidae, Hylidae
  3. ในหน้าผลลัพธ์ เลือกดาวน์โหลดแบบ Combined (TSV)
     หรือ Sequence + Specimen data
  4. วางไฟล์ .tsv หรือ .txt ทั้งหมดไว้ใน data/bold_downloads/
  5. รัน python3 02b_import_bold.py

การค้นทีละวงศ์ครอบคลุมกว่าการค้นทีละชนิด และหลีกเลี่ยงปัญหาชื่อพ้องเสียง
เพราะสคริปต์จะกรองให้เหลือเฉพาะชนิดใน checklist เอง

ข้ามขั้นนี้ไปก่อนได้ ส่วนอื่นทำงานปกติ แต่ดัชนี BRI จะยังไม่สมบูรณ์
เพราะขาดมิติที่ 6 และตารางที่ 4 (ความไม่สอดคล้องของ BIN) จะว่างเปล่า
"""
import os, sys, glob, csv, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import config as cfg
from lib.util import (build_name_index, normalise_taxon, is_thailand, has_real_voucher, log_row)

INDIR = os.environ.get("PHASE2_BOLD_DOWNLOADS", os.path.join(cfg.BASE,"data","bold_downloads"))

# ชื่อคอลัมน์ที่ BOLD อาจใช้ เรียงตามลำดับความชอบ
# BOLD เปลี่ยนมาใช้สคีมา BCDM ซึ่งมีราว 87 คอลัมน์และเปลี่ยนชื่อหลายช่อง
# ชื่อสำคัญที่ต่างไปคือ insdc_acs (เดิม genbank_accession)
# และ coord ที่เก็บพิกัดรวมไว้ช่องเดียวในรูป "[lat, lon]"
COLMAP = {
    "processid":   ["processid", "process_id", "sampleid", "sample_id"],
    "bin_uri":     ["bin_uri", "bin", "bin_url", "bin_uri_new"],
    "gb_acc":      ["insdc_acs", "genbank_accession", "gb_acs",
                    "genbank_acc", "accession"],
    "taxon":       ["species", "species_name", "identification", "taxon"],
    "markercode":  ["marker_code", "markercode", "marker"],
    "country":     ["country/ocean", "country_ocean", "country", "geoid_country",
                    "country_iso"],
    "lat":         ["lat", "latitude", "decimal_latitude"],
    "lon":         ["lon", "longitude", "decimal_longitude"],
    "coord":       ["coord", "coordinates", "lat_lon", "latlon"],
    # ห้ามใส่ inst หรือ institution_storing เป็นตัวสำรองของ museumid
    # เพราะสองช่องนั้นเก็บ **ชื่อสถาบัน** ที่เก็บรักษาตัวอย่าง
    # มิใช่เลขทะเบียนของตัวอย่าง
    # หากใช้เป็นตัวสำรอง เรคคอร์ดที่ไม่มีเลขทะเบียนจะถูกนับว่ามีตัวอย่างอ้างอิง
    # ซึ่งดันค่ามิติที่ 4 ให้สูงเกินจริง (เคยทำให้ 207 แถวผิดมาแล้ว)
    "museumid":    ["museumid", "museum_id"],
    "catalognum":  ["catalognum", "catalog_num", "catalognumber",
                    "specimen_catalognumber"],
    "nucleotides": ["nuc", "nucleotides", "sequence"],
}

# คอลัมน์ที่ถ้าจับคู่ไม่ได้เลย จะทำให้ผลลัพธ์ผิดโดยไม่มีสัญญาณเตือน
# gb_acc ใช้ตัดข้อมูลซ้ำกับ GenBank และใช้ยก BIN ไปผูกกับเรคคอร์ด GenBank
# ถ้าว่างทั้งหมด เรคคอร์ดจะถูกนับซ้ำ และมิติที่ 6 จะวัดไม่ได้ ทั้งที่หน้าจอดูปกติ
CRITICAL_COLS = ["gb_acc", "bin_uri", "taxon"]

def split_coord(v):
    """แยกช่องพิกัดที่ BOLD เก็บรวมไว้ในรูป "[lat, lon]" หรือ "lat,lon"
       คืน (lat, lon) เป็นตัวเลข หรือ (None, None) ถ้าแปลงไม่ได้

       ยืนยันลำดับด้วยข้อมูลจริงแล้วว่าเป็น [lat, lon] ไม่ใช่ [lon, lat]
       โดยตรวจกับเรคคอร์ดที่ระบุประเทศไทย ค่าตัวแรกอยู่ในช่วง 5-15
       ตัวที่สองอยู่ในช่วง 97-102 ซึ่งตรงกรอบประเทศไทยแบบไม่กำกวม"""
    if v in (None, "", "None"):
        return (None, None)
    m = re.findall(r"-?\d+\.?\d*", str(v))
    if len(m) < 2:
        return (None, None)
    try:
        a, b = float(m[0]), float(m[1])
    except ValueError:
        return (None, None)
    if abs(a) > 90 or abs(b) > 180:
        return (None, None)
    return (a, b)

def pick(row, keys):
    for k in keys:
        v = row.get(k)
        if v not in (None, "", "None"):
            return v
    return None

def build_name_map(df):
    m = {}
    for _, r in df.iterrows():
        acc = str(r["accepted_name"]).strip()
        cand = [acc]
        if isinstance(r.get("synonyms"), str):
            cand += [s.strip() for s in r["synonyms"].split(";") if s.strip()]
        for n in cand:
            if n:
                b, _ = normalise_taxon(n)
                m.setdefault(n.lower(), acc)
                if b: m.setdefault(b.lower(), acc)
    return m

def main():
    os.makedirs(INDIR, exist_ok=True)
    files = sorted(sum([glob.glob(os.path.join(INDIR, p))
                        for p in ("*.tsv", "*.txt", "*.csv")], []))
    if not files:
        print(f"!! ไม่พบไฟล์ใน {INDIR}")
        print("   ดูวิธีดาวน์โหลดในหัวไฟล์นี้ หรือข้ามขั้นนี้ไปก่อนก็ได้")
        print("   ถ้าข้าม จะไม่มีข้อมูล BIN สำหรับมิติที่ 6 แต่ส่วนอื่นทำงานได้ปกติ")
        pd.DataFrame().to_csv(os.path.join(cfg.DIR_OUT, "bold_records.csv.gz"),
                              index=False, compression="gzip")
        return

    df = pd.read_csv(cfg.CHECKLIST)
    name_map, _ = build_name_index(df)   # ฑ338: ใช้ดัชนีของ lib.util ที่ให้ชื่อหลักชนะ
    rows, raw_rows, unmatched = [], [], 0

    for path in files:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            sample = f.read(8000); f.seek(0)
            delim = "\t" if sample.count("\t") > sample.count(",") else ","
            rdr = csv.DictReader(f, delimiter=delim)
            n_in = n_keep = 0
            for raw in rdr:
                n_in += 1
                row = {(k or "").strip().lower(): v for k, v in raw.items()}
                rec = {k: pick(row, v) for k, v in COLMAP.items()}
                raw_rows.append(rec)
                taxon = rec.get("taxon") or ""
                b, flag = normalise_taxon(taxon)
                acc = name_map.get(taxon.lower()) or name_map.get((b or "").lower())
                if acc is None:
                    unmatched += 1; continue
                rec["taxon_binom"] = b; rec["taxon_flag"] = flag
                rec["accepted_name"] = acc; rec["search_name"] = taxon
                rows.append(rec); n_keep += 1
        print(f"  {os.path.basename(path):<32} อ่าน {n_in:>6} | ตรง checklist {n_keep:>6}")
        log_row(os.path.join(cfg.DIR_LOGS, "import_bold.csv"),
                {"file": os.path.basename(path), "n_read": n_in, "n_kept": n_keep})

    # ---------- ตรวจว่าคอลัมน์สำคัญจับคู่ได้จริง (ก่อนอย่างอื่นทั้งหมด) ----------
    # ต้องตรวจจากเรคคอร์ดดิบก่อนกรองด้วย checklist มิฉะนั้นถ้าคอลัมน์ชื่อชนิด
    # จับคู่ไม่ได้ ทุกแถวจะถูกกรองทิ้งแล้วออกจากฟังก์ชันไปก่อนถึงการตรวจ
    rd = pd.DataFrame(raw_rows)
    if len(rd):
        print("\n  ตรวจการจับคู่ชื่อคอลัมน์:")
        problems = []
        for c in CRITICAL_COLS:
            filled = int(rd[c].notna().sum()) if c in rd.columns else 0
            pct = 100 * filled / max(len(rd), 1)
            print(f"    {'OK ' if pct >= 1 else '!! '}{c:<12} "
                  f"มีค่า {filled:>6,} / {len(rd):,}  ({pct:5.1f}%)")
            if pct < 1:
                problems.append(c)
        if "coord" in rd.columns and ("lat" not in rd.columns or rd["lat"].isna().all()):
            parsed = rd["coord"].map(split_coord)
            n_ll = sum(1 for x in parsed if x[0] is not None)
            print(f"    แยกพิกัดจากช่องรวม coord ได้ {n_ll:,} / {len(rd):,} "
                  f"({100*n_ll/max(len(rd),1):.1f}%)")
        if problems:
            cols_seen = sorted({k for r in raw_rows for k in r if r[k] is not None})
            all_cols = sorted({c for r in raw_rows for c in r})
            print(f"\n!! คอลัมน์สำคัญจับคู่ไม่ได้: {', '.join(problems)}")
            print("   BOLD น่าจะเปลี่ยนชื่อคอลัมน์อีกแล้ว")
            print("   ถ้าเดินต่อ ตัวเลขจะผิดโดยไม่มีสัญญาณเตือน")
            print("   โดยเฉพาะ gb_acc ที่ใช้ตัดข้อมูลซ้ำกับ GenBank และผูก BIN")
            print(f"\n   ชื่อคอลัมน์ที่พบในไฟล์จริง:")
            for pth in files[:1]:
                with open(pth, "r", encoding="utf-8", errors="replace") as fh:
                    hdr = fh.readline().strip()
                dl = "\t" if hdr.count("\t") > hdr.count(",") else ","
                print("   " + ", ".join(h.strip() for h in hdr.split(dl))[:600])
            raise SystemExit("   >>> หยุดไว้ก่อน แก้ COLMAP ให้ตรงแล้วรันใหม่")

    if not rows:
        print("!! ไม่มีเรคคอร์ดใดตรงกับ checklist")
        pd.DataFrame().to_csv(os.path.join(cfg.DIR_OUT, "bold_records.csv.gz"),
                              index=False, compression="gzip")
        return

    d = pd.DataFrame(rows)
    if "coord" in d.columns and ("lat" not in d.columns or d["lat"].isna().all()):
        parsed = d["coord"].map(split_coord)
        d["lat"] = [p[0] for p in parsed]
        d["lon"] = [p[1] for p in parsed]

    d["from_thailand"] = d["country"].map(is_thailand)
    d["voucher_raw"] = d["museumid"].fillna("") + " " + d["catalognum"].fillna("")
    d["has_voucher"] = d["voucher_raw"].map(has_real_voucher)

    # การถอดตัวสำรองออกทำให้เสียตาข่ายรองรับกรณีสคีมาเปลี่ยนชื่อคอลัมน์
    # จึงต้องเตือนให้เห็นแทน มิฉะนั้นช่องที่หายไปจะกลายเป็นค่าว่างเงียบ ๆ
    # แล้วมิติที่ 4 จะตกลงทั้งชุดโดยไม่มีใครรู้ว่าเพราะอะไร
    _n = len(d)
    _empty = int((d["voucher_raw"].str.strip() == "").sum())
    if _n and _empty / _n > 0.90:
        print(f"  !! เรคคอร์ด {_empty:,} จาก {_n:,} ({100*_empty/_n:.1f}%) "
              f"ไม่มีทั้งเลขทะเบียนและเลขแคตตาล็อก")
        print(f"     ตรวจว่าสคีมาของ BOLD เปลี่ยนชื่อคอลัมน์หรือไม่")
        print(f"     คอลัมน์ที่พบในไฟล์: {sorted(d.columns)[:20]}")
    else:
        print(f"  มีเลขทะเบียนหรือเลขแคตตาล็อก {_n - _empty:,} จาก {_n:,} เรคคอร์ด")
    seq = d["nucleotides"].fillna("")
    d["length_bp"] = seq.str.replace(r"[^ACGTNacgtn]", "", regex=True).str.len()
    d["n_ambiguous"] = seq.str.replace(r"[ACGTacgt\-]", "", regex=True).str.len()
    d.loc[d["length_bp"] == 0, "length_bp"] = pd.NA
    d["source_db"] = "BOLD"
    d = d.drop_duplicates(subset=["processid", "markercode"])

    out = os.path.join(cfg.DIR_OUT, "bold_records.csv.gz")
    d.to_csv(out, index=False, compression="gzip")
    print(f"\nนำเข้าสำเร็จ {len(d)} เรคคอร์ด | BIN {d.bin_uri.dropna().nunique()} | "
          f"จากไทย {int(d.from_thailand.sum())}")
    print(f"  ตัดเรคคอร์ดที่ไม่อยู่ใน checklist ออก {unmatched}")
    print(f"  บันทึกที่ {out}")

if __name__ == "__main__":
    main()
