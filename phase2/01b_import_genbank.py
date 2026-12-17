# -*- coding: utf-8 -*-
"""ขั้นที่ 1b — อ่านไฟล์ GenBank ที่ดาวน์โหลดด้วยมือ แทนการเรียก API

ใช้แทน 01_fetch_genbank.py เมื่อเครื่องต่ออินเทอร์เน็ตออกไม่ได้
อ่านทุกไฟล์ .xml .gb .gbk .txt ใน data/genbank_downloads/
ผลลัพธ์เหมือนกันทุกประการ ขั้นที่ 3 และ 4 ใช้ต่อได้เลย
"""
import os, sys, glob, gzip
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import config as cfg
from lib.ncbi import parse_any
from lib.util import (build_name_index, normalise_taxon, is_thailand, has_real_voucher,
                      parse_latlon, log_row)

INDIR = cfg.DIR_DOWNLOADS

def build_name_map(df):
    """ชื่อทุกชื่อ (ปัจจุบัน + พ้อง) -> ชื่อที่ยอมรับ"""
    m = {}
    for _, r in df.iterrows():
        acc = str(r["accepted_name"]).strip()
        cand = [acc]
        if isinstance(r.get("synonyms"), str):
            cand += [s.strip() for s in r["synonyms"].split(";") if s.strip()]
        for n in cand:
            if n:
                m.setdefault(n.lower(), acc)
                b, _ = normalise_taxon(n)
                if b: m.setdefault(b.lower(), acc)
    return m

def read_file(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        return parse_any(f.read())

def main():
    os.makedirs(INDIR, exist_ok=True)
    files = sorted(sum([glob.glob(os.path.join(INDIR, p)) for p in
                        ("*.xml", "*.gb", "*.gbk", "*.txt", "*.seq",
                         "*.xml.gz", "*.gb.gz")], []))
    if not files:
        raise SystemExit(
            f"!! ไม่พบไฟล์ใน {INDIR}\n"
            f"   รัน python3 00b_make_queries.py ก่อน แล้วดาวน์โหลดตามคำแนะนำ")

    df = pd.read_csv(cfg.CHECKLIST)
    name_map, _ = build_name_index(df)   # ฑ338: ใช้ดัชนีของ lib.util ที่ให้ชื่อหลักชนะ

    rows, unmatched = [], {}
    for path in files:
        try:
            recs = read_file(path)
        except Exception as e:
            print(f"!! อ่าน {os.path.basename(path)} ไม่ได้: {e}")
            continue
        print(f"  {os.path.basename(path):<28} {len(recs):>6} เรคคอร์ด")
        log_row(os.path.join(cfg.DIR_LOGS, "import_genbank.csv"),
                {"file": os.path.basename(path), "n_records": len(recs)})
        for r in recs:
            org = r.get("organism_raw") or ""
            binom, flag = normalise_taxon(org)
            acc = name_map.get(org.lower()) or name_map.get((binom or "").lower())
            if acc is None:
                unmatched[org] = unmatched.get(org, 0) + 1
                continue          # ไม่ใช่ชนิดใน checklist — ตัดทิ้ง
            r = dict(r)
            r["organism_binom"] = binom
            r["taxon_flag"] = flag
            r["accepted_name"] = acc
            r["search_name"] = org
            rows.append(r)

    if not rows:
        raise SystemExit("!! ไม่มีเรคคอร์ดใดตรงกับ checklist เลย — "
                         "ตรวจว่าดาวน์โหลดผลจากคำค้นที่ถูกต้องหรือไม่")

    d = pd.DataFrame(rows)
    ll = d["lat_lon_raw"].map(parse_latlon)
    d["lat"] = [x[0] for x in ll]; d["lon"] = [x[1] for x in ll]
    d["from_thailand"] = d["country_raw"].map(is_thailand)
    d["has_voucher"]   = d["voucher_raw"].map(has_real_voucher)
    d["is_published"]  = (~d["is_unpublished"].fillna(True)) & d["pubmed_id"].notna()
    d["source_db"]     = "GenBank"
    before = len(d)
    d = d.drop_duplicates(subset="accession", keep="first")

    out = os.path.join(cfg.DIR_OUT, "genbank_records.csv.gz")
    d.to_csv(out, index=False, compression="gzip")

    print(f"\nนำเข้าสำเร็จ {len(d)} เรคคอร์ด จาก {len(files)} ไฟล์"
          f" (ตัดซ้ำออก {before-len(d)})")
    print(f"  ชนิดที่มีข้อมูล {d.accepted_name.nunique()} / {len(df)}")
    print(f"  จากไทย {int(d.from_thailand.sum())} | "
          f"มี voucher {int(d.has_voucher.sum())} | "
          f"มีพิกัด {int(d.lat.notna().sum())} | "
          f"ตีพิมพ์แล้ว {int(d.is_published.sum())}")
    print(f"  บันทึกที่ {out}")

    if unmatched:
        u = (pd.DataFrame([{"organism": k, "n": v} for k, v in unmatched.items()])
               .sort_values("n", ascending=False))
        p = os.path.join(cfg.DIR_OUT, "unmatched_organisms.csv")
        u.to_csv(p, index=False, encoding="utf-8-sig")
        print(f"\n! มี {int(u.n.sum())} เรคคอร์ดจาก {len(u)} ชื่อ ที่ไม่ตรงกับ checklist")
        print(f"  รายชื่ออยู่ใน {p} — เปิดดูด้วยตา")
        print("  ถ้าพบชื่อที่ควรอยู่ใน checklist แสดงว่าตกชื่อพ้องไป ให้เติมแล้วรันใหม่")
        print(u.head(10).to_string(index=False))

    missing = sorted(set(df.accepted_name) - set(d.accepted_name))
    if missing:
        pd.DataFrame({"accepted_name": missing}).to_csv(
            os.path.join(cfg.DIR_OUT, "species_no_genbank_data.csv"),
            index=False, encoding="utf-8-sig")
        print(f"\n  ชนิดที่ไม่พบข้อมูลเลย {len(missing)} ชนิด "
              f"(บันทึกไว้ใน out/species_no_genbank_data.csv)")

if __name__ == "__main__":
    main()
