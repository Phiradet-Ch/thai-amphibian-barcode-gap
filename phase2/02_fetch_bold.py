# -*- coding: utf-8 -*-
"""ขั้นที่ 2 — ดึงข้อมูลจาก BOLD Systems

BOLD ให้ข้อมูลที่ GenBank ไม่มี คือ BIN ซึ่งใช้ตรวจความสอดคล้อง
ระหว่างหน่วยจัดกลุ่มเชิงโมเลกุลกับชื่อชนิด (มิติที่ 6)

หมายเหตุ: BOLD เปลี่ยน API หลายครั้ง สคริปต์จึงลองหลาย endpoint
และจับคู่ชื่อคอลัมน์แบบยืดหยุ่น ถ้าโครงสร้างเปลี่ยนอีกให้แก้ที่ COLMAP
"""
import os, sys, io, time, csv, urllib.parse, urllib.request
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import config as cfg
from lib.util import (load_search_names, cache_get, cache_put, with_retry,
                      log_row, normalise_taxon, is_thailand, has_real_voucher)

BOLD_CACHE = os.path.join(cfg.DIR_CACHE, "bold")
LOG        = os.path.join(cfg.DIR_LOGS, "fetch_bold.csv")

ENDPOINTS = [
    "https://www.boldsystems.org/index.php/API_Public/combined?taxon={t}&format=tsv",
    "http://v3.boldsystems.org/index.php/API_Public/combined?taxon={t}&format=tsv",
]

COLMAP = {
    "processid":   ["processid", "process_id"],
    "sampleid":    ["sampleid", "sample_id"],
    "bin_uri":     ["bin_uri", "bin"],
    "gb_acc":      ["genbank_accession", "gb_acs", "genbank_acc"],
    "taxon":       ["species_name", "species", "identification"],
    "markercode":  ["markercode", "marker_code", "marker"],
    "country":     ["country", "country/ocean", "country_ocean"],
    "province":    ["province_state", "province", "region"],
    "lat":         ["lat", "latitude", "decimal_latitude"],
    "lon":         ["lon", "longitude", "decimal_longitude"],
    "museumid":    ["museumid", "museum_id", "institution_storing"],
    "catalognum":  ["catalognum", "catalog_num", "catalognumber"],
    "nucleotides": ["nucleotides", "nuc", "sequence"],
}

def _download(url, timeout=180):
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")

def fetch_bold_taxon(name):
    for tpl in ENDPOINTS:
        url = tpl.format(t=urllib.parse.quote(name))
        txt = with_retry(lambda: _download(url), tries=cfg.BOLD_RETRY,
                         base=2.0, label=f"bold {name}")
        if txt is None:
            continue
        if not txt.strip() or "\t" not in txt.splitlines()[0]:
            return []          # ไม่มีข้อมูลสำหรับชื่อนี้ ถือว่าสำเร็จ
        rdr = csv.DictReader(io.StringIO(txt), delimiter="\t")
        return [{(k or "").strip().lower(): v for k, v in row.items()} for row in rdr]
    return None                # ล้มเหลวทุก endpoint

def pick(row, keys):
    for k in keys:
        if k in row and row[k] not in (None, "", "None"):
            return row[k]
    return None

def fetch_one(name):
    cached = cache_get(BOLD_CACHE, name)
    if cached is not None:
        return cached, True
    raw = fetch_bold_taxon(name)
    time.sleep(cfg.BOLD_SLEEP)
    if raw is None:
        return None, False
    out = []
    for row in raw:
        rec = {k: pick(row, v) for k, v in COLMAP.items()}
        out.append(rec)
    log_row(LOG, {"timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
                  "search_name": name, "n_records": len(out)})
    cache_put(BOLD_CACHE, name, out)
    return out, False

def main():
    df, pairs = load_search_names(cfg.CHECKLIST, cfg.TEST_MODE, cfg.TEST_N_SPP)
    print(f"BOLD: คำค้น {len(pairs)} ชื่อ"
          f"{'  [TEST_MODE]' if cfg.TEST_MODE else ''}", flush=True)

    rows, t0, failed = [], time.time(), []
    for i, (acc, nm) in enumerate(pairs, 1):
        recs, _ = fetch_one(nm)
        if recs is None:
            failed.append(nm); recs = []
        for r in recs:
            r = dict(r); r["search_name"] = nm; r["accepted_name"] = acc
            rows.append(r)
        if i % 25 == 0 or i == len(pairs):
            el = (time.time() - t0) / 60
            print(f"  [{i}/{len(pairs)}] {len(rows)} เรคคอร์ด | {el:.1f} นาที",
                  flush=True)

    if not rows:
        print("!! ไม่ได้เรคคอร์ดจาก BOLD เลย")
        print("   ถ้า failed จำนวนมาก อาจเป็นเพราะ endpoint เปลี่ยน — แจ้งเพื่อปรับสคริปต์")
        pd.DataFrame().to_csv(os.path.join(cfg.DIR_OUT, "bold_records.csv.gz"),
                              index=False, compression="gzip")
        return

    d = pd.DataFrame(rows)
    taxa = d["taxon"].map(normalise_taxon)
    d["taxon_binom"] = [t[0] for t in taxa]
    d["taxon_flag"]  = [t[1] for t in taxa]
    d["from_thailand"] = d["country"].map(is_thailand)
    d["voucher_raw"]   = d["museumid"].fillna("") + " " + d["catalognum"].fillna("")
    d["has_voucher"]   = d["voucher_raw"].map(has_real_voucher)
    seq = d["nucleotides"].fillna("")
    d["length_bp"]   = seq.str.replace(r"[^ACGTNacgtn]", "", regex=True).str.len()
    d["n_ambiguous"] = seq.str.replace(r"[ACGTacgt\-]", "", regex=True).str.len()
    d["source_db"]   = "BOLD"
    d.loc[d["length_bp"] == 0, "length_bp"] = pd.NA

    # BOLD คืนผลของ taxon ที่ค้นและลูกหลานทั้งหมด จึงต้องกรองซ้ำ
    keep = (d["taxon_binom"].str.lower() == d["search_name"].str.lower()) | \
           (d["taxon_flag"] != "determinate")
    dropped = int((~keep).sum())
    d = d[keep].drop_duplicates(subset=["processid", "markercode"])

    out = os.path.join(cfg.DIR_OUT, "bold_records.csv.gz")
    d.to_csv(out, index=False, compression="gzip")
    nb = d["bin_uri"].dropna().nunique()
    print(f"\nเสร็จ: {len(d)} เรคคอร์ด (ตัดชนิดที่ไม่ตรงคำค้นออก {dropped})")
    print(f"  BIN {nb} | จากไทย {int(d.from_thailand.sum())} | "
          f"มี accession ของ GenBank {int(d.gb_acc.notna().sum())}")
    print(f"  บันทึกที่ {out}")
    if failed:
        print(f"!! ดึงไม่สำเร็จ {len(failed)} ชื่อ (รันซ้ำเพื่อลองใหม่)")

if __name__ == "__main__":
    main()
