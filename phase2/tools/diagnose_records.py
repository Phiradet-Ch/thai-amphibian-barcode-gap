# -*- coding: utf-8 -*-
"""เครื่องมือตรวจสอบข้อมูลที่นำเข้า — ใช้ตอบคำถามว่าตัวเลขที่ได้น่าเชื่อถือหรือไม่

รันหลัง 01c_import_browser.py:
    python3 tools/diagnose_records.py

ตรวจสี่เรื่อง
  1. เรคคอร์ดซ้ำ — ชื่อพ้องหลายชื่อชี้ไปที่เรคคอร์ดชุดเดียวกันหรือไม่
  2. พิกัดภูมิศาสตร์ — ค่าที่แปลงได้สมเหตุสมผลหรือไม่ ตรงกับประเทศที่ระบุหรือไม่
  3. การกระจายของข้อมูลรายชนิด — มีชนิดใดครองข้อมูลผิดปกติหรือไม่
  4. ความสอดคล้องกับไฟล์ counts_per_name.csv
"""
import os, sys, glob
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pandas as pd
import config as cfg

def sec(t):
    print("\n" + "=" * 66)
    print(t)
    print("=" * 66)

def main():
    p = os.path.join(cfg.DIR_OUT, "genbank_records.csv.gz")
    if not os.path.exists(p):
        raise SystemExit(f"!! ไม่พบ {p} — รัน 01c_import_browser.py ก่อน")
    d = pd.read_csv(p, dtype=str, keep_default_na=False, low_memory=False)
    d["length_bp"] = pd.to_numeric(d["length_bp"], errors="coerce")
    n = len(d)
    print(f"เรคคอร์ดทั้งหมดในไฟล์ {n:,}")

    # ---------- 1. ซ้ำ ----------
    sec("1. ตรวจเรคคอร์ดซ้ำ")
    uniq_acc = d["accession"].nunique()
    print(f"accession ไม่ซ้ำ {uniq_acc:,} / {n:,}")
    if uniq_acc < n:
        print(f"  !! มีเรคคอร์ดซ้ำ {n-uniq_acc:,} รายการ — ต้องตัดออกก่อนคำนวณ")
        dup = d[d.duplicated("accession", keep=False)]
        print("  ตัวอย่าง accession ที่ซ้ำและชื่อค้นที่ทำให้ได้มา:")
        for acc, g in list(dup.groupby("accession"))[:5]:
            names = sorted(set(g.get("search_name", pd.Series(dtype=str))))
            print(f"    {acc}: {len(g)} ครั้ง จากคำค้น {names}")
    else:
        print("  ไม่มีเรคคอร์ดซ้ำ")

    # ตรวจจากไฟล์ดิบก่อนตัดซ้ำ เพราะไฟล์ผลลัพธ์ตัดซ้ำไปแล้ว
    rawfiles = [f for f in glob.glob(os.path.join(cfg.DIR_DOWNLOADS, "*.csv"))
                if "counts_per_name" not in os.path.basename(f)]
    if rawfiles:
        rw = pd.read_csv(rawfiles[0], dtype=str, keep_default_na=False,
                         low_memory=False)
        print(f"\nไฟล์ดิบก่อนตัดซ้ำ {len(rw):,} แถว | "
              f"accession ไม่ซ้ำ {rw['accession'].nunique():,}")
        factor = len(rw) / max(rw["accession"].nunique(), 1)
        print(f"  ตัวคูณความซ้ำ {factor:.2f} "
              f"(ชื่อพ้องกี่ชื่อโดยเฉลี่ยที่คืนเรคคอร์ดเดียวกัน)")
        if "search_name" in rw.columns:
            per_acc = rw.groupby("accession")["search_name"].nunique()
            print(f"  accession ที่ได้จากคำค้นมากกว่าหนึ่งชื่อ: "
                  f"{int((per_acc > 1).sum()):,}")
            print("  (เป็นเรื่องปกติ เพราะชื่อพ้องหลายชื่อชี้ไปที่ข้อมูลชุดเดียวกัน)")

    # ---------- 2. พิกัด ----------
    sec("2. ตรวจพิกัดภูมิศาสตร์ (สำคัญที่สุดของมิติที่ 3)")
    lat = pd.to_numeric(d.get("lat", pd.Series(dtype=str)), errors="coerce")
    lon = pd.to_numeric(d.get("lon", pd.Series(dtype=str)), errors="coerce")
    has = lat.notna() & lon.notna()
    print(f"มีพิกัด {int(has.sum()):,} / {n:,} = {100*has.mean():.1f}%")
    raw = d.get("lat_lon_raw", pd.Series([""]*n))
    nonempty = raw.astype(str).str.strip().ne("")
    print(f"มีข้อความ lat_lon ดิบ {int(nonempty.sum()):,} = {100*nonempty.mean():.1f}%")
    fail = int((nonempty & ~has).sum())
    print(f"มีข้อความดิบแต่แปลงไม่ได้ {fail:,}")
    if fail:
        print("  ตัวอย่างรูปแบบที่แปลงไม่ได้:")
        for v in d.loc[nonempty & ~has, "lat_lon_raw"].value_counts().head(8).items():
            print(f"    {v[0]!r}  ({v[1]:,} ครั้ง)")

    if has.any():
        print(f"\nช่วงค่า lat {lat[has].min():.2f} ถึง {lat[has].max():.2f} | "
              f"lon {lon[has].min():.2f} ถึง {lon[has].max():.2f}")
        bad = has & ((lat.abs() > 90) | (lon.abs() > 180))
        print(f"พิกัดนอกช่วงที่เป็นไปได้: {int(bad.sum()):,}")
        # ประเทศไทยอยู่ราว lat 5.6-20.5 N, lon 97.3-105.7 E
        in_th_box = has & lat.between(5.0, 21.0) & lon.between(97.0, 106.0)
        says_th = d.get("country_raw", pd.Series([""]*n)).astype(str)\
                   .str.contains("Thailand", case=False, na=False)
        print(f"พิกัดตกในกรอบประเทศไทย {int(in_th_box.sum()):,}")
        print(f"ระบุประเทศว่าไทย {int(says_th.sum()):,}")
        agree = int((in_th_box & says_th).sum())
        print(f"  ตรงกันทั้งสองอย่าง {agree:,}")
        print(f"  ระบุว่าไทยแต่พิกัดอยู่นอกกรอบ {int((says_th & has & ~in_th_box).sum()):,}")
        print(f"  พิกัดอยู่ในกรอบไทยแต่ไม่ได้ระบุประเทศว่าไทย "
              f"{int((in_th_box & ~says_th).sum()):,}")
        vc = (d.loc[has, "lat_lon_raw"].value_counts()
              if "lat_lon_raw" in d.columns else pd.Series(dtype=int))
        if len(vc):
            print(f"\nพิกัดที่ไม่ซ้ำกัน {vc.size:,} ค่า")
            print("ห้าค่าที่พบบ่อยที่สุด:")
            for k, v in vc.head(5).items():
                print(f"    {k}  ({v:,} เรคคอร์ด)")
            top_share = 100 * vc.head(5).sum() / has.sum()
            print(f"  ห้าค่าแรกคิดเป็น {top_share:.1f}% ของเรคคอร์ดที่มีพิกัด")
            if top_share > 50:
                print("  ! กระจุกตัวสูงมาก ตรวจว่ามาจากงานวิจัยชิ้นเดียวหรือไม่")

    # ---------- 3. การกระจายรายชนิด ----------
    sec("3. การกระจายของข้อมูลรายชนิด")
    per_sp = d["accepted_name"].value_counts()
    print(f"ชนิดที่มีข้อมูล {per_sp.size} | มัธยฐาน {int(per_sp.median()):,} "
          f"เรคคอร์ดต่อชนิด")
    print("สิบชนิดที่มีข้อมูลมากที่สุด:")
    for k, v in per_sp.head(10).items():
        print(f"    {k:<34} {v:>7,}  ({100*v/n:4.1f}%)")
    print(f"  สิบอันดับแรกรวมกัน {100*per_sp.head(10).sum()/n:.1f}% ของข้อมูลทั้งหมด")

    # ---------- 4. เทียบกับ counts_per_name ----------
    sec("4. เทียบกับไฟล์ counts_per_name.csv")
    cfiles = glob.glob(os.path.join(cfg.DIR_DOWNLOADS, "counts_per_name*.csv"))
    if not cfiles:
        print("ไม่พบไฟล์ counts_per_name.csv — ข้ามการตรวจนี้")
        print("(ไม่จำเป็นต่อการวิเคราะห์ แต่ใช้ยืนยันว่าดึงข้อมูลครบ)")
    else:
        c = pd.read_csv(cfiles[0])
        c["n_found"] = pd.to_numeric(c["n_found"], errors="coerce")
        total_found = int(c["n_found"].sum())
        print(f"ผลรวม n_found จากทุกคำค้น {total_found:,}")
        print(f"เรคคอร์ดในไฟล์ข้อมูล      {n:,}")
        if total_found:
            print(f"อัตราส่วน {n/total_found:.2f}")
            print("  ถ้าต่ำกว่า 1 มาก แปลว่ามีการตัดซ้ำเกิดขึ้นแล้ว (ปกติ)")
            print("  ถ้าใกล้ 1 แปลว่าแทบไม่มีชื่อพ้องที่ชี้ไปข้อมูลชุดเดียวกัน")
        print(f"\nคำค้นที่ NCBI ไม่รู้จักชื่อ: "
              f"{int((c.get('name_not_in_ncbi','no')=='yes').sum())}")
        top = c.sort_values("n_found", ascending=False).head(10)
        print("สิบคำค้นที่ให้ผลมากที่สุด:")
        for _, r in top.iterrows():
            print(f"    {str(r.search_name):<34} {int(r.n_found):>7,} "
                  f"-> {r.accepted_name}")

    # ---------- 5. องค์ประกอบของมาร์กเกอร์ ----------
    sec("5. เรคคอร์ดเหล่านี้เป็นมาร์กเกอร์อะไรบ้าง")
    from lib.util import classify_marker
    marks = [classify_marker(t, l) for t, l in
             zip(d["definition"], d["length_bp"])]
    flat = {}
    for m in marks:
        for x in m:
            flat[x] = flat.get(x, 0) + 1
    tot = sum(flat.values())
    for k, v in sorted(flat.items(), key=lambda x: -x[1]):
        print(f"    {k:<20} {v:>8,}  ({100*v/tot:5.1f}%)")
    core = sum(v for k, v in flat.items()
               if k in cfg.MARKERS_ALL or k == "MITOGENOME")
    print(f"\n  เข้าข่ายมาร์กเกอร์ที่งานนี้ใช้ {core:,} / {tot:,} "
          f"= {100*core/tot:.1f}%")
    other = flat.get("UNCLASSIFIED", 0) + flat.get("NUCLEAR_OR_GENOMIC", 0)
    if other > 0.3 * tot:
        print(f"  ! เรคคอร์ดที่ไม่ใช่มาร์กเกอร์เป้าหมายมีถึง {100*other/tot:.1f}%")
        print("    น่าจะเป็นยีนนิวเคลียสหรือข้อมูลจากงานจีโนมิกส์ขนาดใหญ่")
        print("    ขั้นที่ 3 จะคัดออกให้เอง ตัวเลขความครอบคลุมจึงไม่ได้รับผลกระทบ")
        print("    แต่ตัวเลข 'จำนวนเรคคอร์ดทั้งหมด' ที่รายงานในวิทยานิพนธ์")
        print("    ควรใช้ตัวเลขหลังคัดกรองมาร์กเกอร์แล้ว ไม่ใช่ตัวเลขดิบ")
        ex = d[[("UNCLASSIFIED" in m or "NUCLEAR_OR_GENOMIC" in m)
                for m in marks]]["definition"].value_counts().head(8)
        print("\n    ตัวอย่าง definition ที่ไม่เข้าข่าย:")
        for k, v in ex.items():
            print(f"      {str(k)[:72]}  ({v:,})")

    sec("สรุปสิ่งที่ต้องดู")
    print("- ถ้าข้อ 1 พบเรคคอร์ดซ้ำ ต้องแก้ก่อนคำนวณทุกตัวชี้วัด")
    print("- ถ้าข้อ 2 พบว่าพิกัดกระจุกที่ค่าไม่กี่ค่า ให้ตรวจว่ามาจากงานชิ้นเดียวหรือไม่")
    print("- ถ้าข้อ 3 พบชนิดเดียวครองเกิน 20% ให้ระบุไว้ในข้อจำกัดของงาน")

if __name__ == "__main__":
    main()
