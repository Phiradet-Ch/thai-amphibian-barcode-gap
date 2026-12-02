# -*- coding: utf-8 -*-
"""ขั้นที่ 1 — ดึงลำดับทั้งหมดของแต่ละชนิดจาก NCBI GenBank

กลยุทธ์: ค้นด้วย [Organism] ไม่ใช่ด้วยชื่อยีน แล้วจำแนก marker ในเครื่อง
เหตุผล: การค้นด้วยชื่อยีนจะพลาดเรคคอร์ดที่ผู้ฝากใส่ annotation ผิดรูปแบบ
        ซึ่งมีสัดส่วนไม่น้อยและประมาณขนาดการสูญหายไม่ได้

มี cache รายชื่อ — หยุดกลางคันแล้วรันซ้ำได้ ไม่ต้องดึงใหม่
"""
import os, sys, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import config as cfg
from lib import ncbi
from lib.util import (load_search_names, cache_get, cache_put, with_retry,
                      log_row, normalise_taxon, is_thailand, has_real_voucher,
                      parse_latlon)

GB_CACHE = os.path.join(cfg.DIR_CACHE, "genbank")
LOG      = os.path.join(cfg.DIR_LOGS, "fetch_genbank.csv")

def fetch_one(search_name):
    cached = cache_get(GB_CACHE, search_name)
    if cached is not None:
        return cached, True

    term = f'"{search_name}"[Organism] AND 1:{cfg.SLEN_MAX}[SLEN]'
    res = with_retry(lambda: ncbi.esearch(cfg, term),
                     tries=cfg.NCBI_RETRY, label=f"esearch {search_name}")
    time.sleep(cfg.NCBI_SLEEP)
    if res is None:
        return None, False          # ไม่ cache ความล้มเหลว จะได้ลองใหม่รอบหน้า
    count, webenv, qkey = res
    log_row(LOG, {"timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
                  "search_name": search_name, "term": term, "count": count})
    if count == 0:
        cache_put(GB_CACHE, search_name, [])
        return [], False

    recs = []
    for start in range(0, count, cfg.NCBI_BATCH):
        raw = with_retry(
            lambda: ncbi.efetch_gb_xml(cfg, webenv, qkey, start, cfg.NCBI_BATCH),
            tries=cfg.NCBI_RETRY, label=f"efetch {search_name}[{start}]")
        time.sleep(cfg.NCBI_SLEEP)
        if raw is None:
            continue
        try:
            recs.extend(ncbi.parse_gbset(raw))
        except Exception as e:
            print(f"   ! แปลง XML ล้มเหลว {search_name} offset {start}: {e}", flush=True)

    # cache เฉพาะเมื่อได้ครบตามจำนวนที่ค้นเจอ ป้องกันการเก็บผลไม่สมบูรณ์
    if len(recs) == count:
        cache_put(GB_CACHE, search_name, recs)
    else:
        print(f"   ! {search_name}: คาดว่า {count} ได้ {len(recs)} — ไม่ cache",
              flush=True)
    return recs, False

def main():
    df, pairs = load_search_names(cfg.CHECKLIST, cfg.TEST_MODE, cfg.TEST_N_SPP)
    print(f"checklist {len(df)} ชนิด | คำค้น {len(pairs)} ชื่อ"
          f"{'  [TEST_MODE]' if cfg.TEST_MODE else ''}", flush=True)
    if not cfg.NCBI_API_KEY:
        print("!! ไม่ได้ตั้ง NCBI_API_KEY — จะช้ากว่าปกติราว 3 เท่า", flush=True)

    rows, t0, n_cached, failed = [], time.time(), 0, []
    for i, (acc, nm) in enumerate(pairs, 1):
        recs, from_cache = fetch_one(nm)
        if recs is None:
            failed.append(nm); recs = []
        n_cached += from_cache
        for r in recs:
            r = dict(r)
            r["search_name"] = nm
            r["accepted_name"] = acc
            rows.append(r)
        if i % 25 == 0 or i == len(pairs):
            el = (time.time() - t0) / 60
            eta = el / i * (len(pairs) - i)
            print(f"  [{i}/{len(pairs)}] {len(rows)} เรคคอร์ด | "
                  f"{el:.1f} นาที | เหลืออีกราว {eta:.0f} นาที", flush=True)

    if not rows:
        print("!! ไม่ได้เรคคอร์ดใดเลย — ตรวจการเชื่อมต่อและอีเมลใน config.py")
        return

    d = pd.DataFrame(rows)
    taxa = d["organism_raw"].map(normalise_taxon)
    d["organism_binom"] = [t[0] for t in taxa]
    d["taxon_flag"]     = [t[1] for t in taxa]
    ll = d["lat_lon_raw"].map(parse_latlon)
    d["lat"] = [x[0] for x in ll]
    d["lon"] = [x[1] for x in ll]
    d["from_thailand"] = d["country_raw"].map(is_thailand)
    d["has_voucher"]   = d["voucher_raw"].map(has_real_voucher)
    d["is_published"]  = (~d["is_unpublished"].fillna(True)) & d["pubmed_id"].notna()
    d["source_db"]     = "GenBank"
    d = d.drop_duplicates(subset="accession", keep="first")

    out = os.path.join(cfg.DIR_OUT, "genbank_records.parquet")
    try:
        d.to_parquet(out, index=False)
    except Exception:
        out = os.path.join(cfg.DIR_OUT, "genbank_records.csv.gz")
        d.to_csv(out, index=False, compression="gzip")

    print(f"\nเสร็จ: {len(d)} เรคคอร์ด (ใช้ cache {n_cached}/{len(pairs)} ชื่อ)")
    print(f"  จากไทย {int(d.from_thailand.sum())} | "
          f"มี voucher {int(d.has_voucher.sum())} | "
          f"มีพิกัด {int(d.lat.notna().sum())} | "
          f"ตีพิมพ์แล้ว {int(d.is_published.sum())}")
    print(f"  บันทึกที่ {out}")
    if failed:
        print(f"!! ดึงไม่สำเร็จ {len(failed)} ชื่อ (รันสคริปต์ซ้ำเพื่อลองใหม่):")
        for f in failed[:20]: print("   -", f)

if __name__ == "__main__":
    main()
