# -*- coding: utf-8 -*-
"""ขั้นที่ 17 — รวมค่ามิติที่ 7 จากทุกมาร์กเกอร์ให้เหลือค่าเดียวต่อชนิด

อ่านไฟล์ D7_by_species_*.csv ทุกไฟล์ที่ขั้นที่ 13 สร้างไว้ แล้วรวมเป็นตารางเดียว
เพื่อนำไปเติมเป็นมิติที่ 7 ของดัชนี BRI ในระยะที่ 2

วิธีรวมสองแบบ รายงานทั้งคู่เสมอ
  best  ค่าสูงสุดข้ามมาร์กเกอร์
        ตอบคำถามว่า "ชนิดนี้ระบุได้ด้วยบาร์โค้ดหรือไม่" เพราะผู้ใช้เลือกมาร์กเกอร์ได้
        ถ้ามาร์กเกอร์ใดมาร์กเกอร์หนึ่งระบุได้ ก็ถือว่าระบุได้
  mean  ค่าเฉลี่ยถ่วงน้ำหนักด้วยจำนวนลำดับ
        ตอบคำถามว่า "โดยเฉลี่ยแล้วข้อมูลของชนิดนี้ระบุได้ดีเพียงใด"
        เข้มงวดกว่าและไม่ถูกดันด้วยมาร์กเกอร์ที่มีลำดับน้อย

ค่าเริ่มต้นที่ส่งต่อไปคือ best เพราะตรงกับคำถามวิจัยมากกว่า
แต่ทั้งสองค่าอยู่ในไฟล์ผลลัพธ์ให้ทำการวิเคราะห์ความไวได้
"""
import os, sys, glob, argparse, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "out")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pattern", default="D7_by_species_*.csv")
    ap.add_argument("--markers", default="COI,16S,12S,CYTB,ND1,ND2",
                    help="เฉพาะมาร์กเกอร์เหล่านี้เท่านั้นที่นำมารวม")
    ap.add_argument("--prefer-label", default="",
                    help="เมื่อมาร์กเกอร์หนึ่งมีหลายไฟล์ ให้ใช้ไฟล์ที่มีป้ายนี้ "
                         "เช่น clean")
    ap.add_argument("--allow-multi", action="store_true",
                    help="ยอมให้มาร์กเกอร์หนึ่งมีหลายไฟล์ โดยรู้ตัวว่ากำลังทำอะไร")
    ap.add_argument("--exclude-label", default="",
                    help="ข้ามไฟล์ที่มีป้ายกำกับเหล่านี้ คั่นด้วยจุลภาค "
                         "เช่น ml300 สำหรับชุดวิเคราะห์ความไว")
    a = ap.parse_args()
    want = [m.strip() for m in a.markers.split(",") if m.strip()]
    skip = [x.strip() for x in a.exclude_label.split(",") if x.strip()]

    files = sorted(glob.glob(os.path.join(OUT, a.pattern)))
    if not files:
        raise SystemExit(f"!! ไม่พบไฟล์ {a.pattern} ใน out/ — รันขั้นที่ 13 ก่อน")

    frames, picked = [], []
    for f in files:
        stem = os.path.basename(f).replace("D7_by_species_", "").replace(".csv", "")
        mk = stem.split("_")[0]
        label = stem[len(mk):].lstrip("_")
        if mk not in want:
            print(f"  ข้าม {os.path.basename(f)} (มาร์กเกอร์ {mk} ไม่อยู่ในรายการ)")
            continue
        if any(s and s in label for s in skip):
            print(f"  ข้าม {os.path.basename(f)} (ป้ายกำกับ {label})")
            continue
        d = pd.read_csv(f)
        need = {"species", "D7_discrimination"}
        if not need <= set(d.columns):
            print(f"  ! {os.path.basename(f)} ขาดคอลัมน์ {need - set(d.columns)}")
            continue
        d = d.rename(columns={"species": "accepted_name"})
        d["marker"] = mk
        if "n_seq" not in d.columns:
            d["n_seq"] = 1
        sel = d[["accepted_name", "marker", "D7_discrimination", "n_seq"]]
        frames.append(sel)
        picked.append((mk, label, os.path.basename(f), sel))
        print(f"  {os.path.basename(f):<34} {mk:<5} {len(d):>4} ชนิด")

    if not frames:
        raise SystemExit("!! ไม่มีไฟล์ที่ใช้ได้")

    # ------------------------------------------------------------------
    # มาร์กเกอร์หนึ่งต้องมาจากชุดข้อมูลเดียวเท่านั้น
    # เพราะ D7_best เป็นค่าสูงสุด การมีหลายชุดจะดันค่าขึ้นทางเดียว
    # และค่าที่ไหลเข้าดัชนี BRI จะเป็นค่าสูงสุดข้ามชุด ไม่ใช่ผลของชุดที่เลือกไว้
    # จึงหยุดและให้ผู้ใช้ระบุ แทนที่จะเลือกให้เองเงียบ ๆ
    # ------------------------------------------------------------------
    by_marker = {}
    for mk, lbl, fn, d in picked:
        by_marker.setdefault(mk, []).append((lbl, fn, d))
    multi = {mk: v for mk, v in by_marker.items() if len(v) > 1}
    if multi:
        pref = a.prefer_label.strip()
        resolved = {}
        unresolved = {}
        for mk, v in multi.items():
            hit = [x for x in v if pref and pref in x[0]]
            if len(hit) == 1:
                resolved[mk] = hit[0]
            else:
                unresolved[mk] = v
        if unresolved and not a.allow_multi:
            print(f"\n!! มาร์กเกอร์ต่อไปนี้มีมากกว่าหนึ่งชุดข้อมูล")
            for mk, v in unresolved.items():
                print(f"   {mk}")
                for lbl, fn, _ in v:
                    print(f"     {fn}   (ป้าย: {lbl or 'ไม่มี'})")
            print(f"\n   D7_best เป็นค่าสูงสุด การรวมหลายชุดจะดันค่าขึ้นทางเดียว")
            print(f"   ระบุด้วย --prefer-label เช่น --prefer-label clean")
            print(f"   หรือ --exclude-label เพื่อตัดชุดที่ไม่ต้องการออก")
            raise SystemExit("   >>> หยุดไว้ก่อน เพื่อไม่ให้ค่าปนข้ามชุด")
        for mk, one in resolved.items():
            by_marker[mk] = [one]
            print(f"  เลือก {one[1]} สำหรับ {mk} ตาม --prefer-label")

    long = pd.concat([d for v in by_marker.values() for _, _, d in v],
                     ignore_index=True)

    g = long.groupby("accepted_name")
    out = pd.DataFrame({
        "accepted_name": g.size().index,
        "n_markers": g.size().values,
        "D7_best": g["D7_discrimination"].max().values,
        "D7_mean_weighted": g.apply(
            lambda x: float(np.average(x.D7_discrimination, weights=x.n_seq))
            if x.n_seq.sum() > 0 else np.nan, include_groups=False).values,
        "total_seq_used": g["n_seq"].sum().values,
    })
    best_mk = (long.sort_values("D7_discrimination", ascending=False)
                   .drop_duplicates("accepted_name")[["accepted_name", "marker"]]
                   .rename(columns={"marker": "best_marker"}))
    out = out.merge(best_mk, on="accepted_name", how="left")
    # คอลัมน์นี้ = D7_best (ค่าสูงสุดข้ามมาร์กเกอร์) คงไว้เพื่อความเข้ากันได้เท่านั้น
    # ดัชนี BRI ไม่ได้อ่านคอลัมน์นี้: 04_metrics.py เลือกคอลัมน์ตาม config.D7_SOURCE = "D7_mean_weighted"
    # (ตรวจแล้ว species_bri_extended.D7_discrimination = D7_mean_weighted ทั้ง 206 ชนิด · ฑ308)
    out["D7_discrimination"] = out["D7_best"]

    wide = long.pivot_table(index="accepted_name", columns="marker",
                            values="D7_discrimination")
    wide.columns = [f"D7_{c}" for c in wide.columns]
    out = out.merge(wide.reset_index(), on="accepted_name", how="left")

    p = os.path.join(OUT, "d7_by_species_merged.csv")
    out.round(4).to_csv(p, index=False, encoding="utf-8-sig")

    print(f"\nรวมได้ {len(out)} ชนิด จาก {long.marker.nunique()} มาร์กเกอร์")
    print(f"  D7 (best)  มัธยฐาน {out.D7_best.median():.3f} | "
          f"เฉลี่ย {out.D7_best.mean():.3f} | "
          f"เท่ากับ 1 จำนวน {int((out.D7_best == 1).sum())} ชนิด")
    print(f"  D7 (mean)  มัธยฐาน {out.D7_mean_weighted.median():.3f} | "
          f"เฉลี่ย {out.D7_mean_weighted.mean():.3f}")
    print(f"  ส่วนต่างเฉลี่ยระหว่างสองวิธี "
          f"{(out.D7_best - out.D7_mean_weighted).mean():+.3f}")
    print(f"\n  มาร์กเกอร์ที่ให้ค่าสูงสุดบ่อยที่สุด")
    for k, v in out.best_marker.value_counts().items():
        print(f"    {k:<6} {v:>4} ชนิด")
    print(f"\n  จำนวนมาร์กเกอร์ที่มีข้อมูลต่อชนิด")
    for k, v in out.n_markers.value_counts().sort_index().items():
        print(f"    {k} มาร์กเกอร์ : {v:>4} ชนิด")
    print(f"\nบันทึกที่ {p}")
    print("นำไฟล์นี้ไปวางใน phase2/out/ หรือ phase2/data/ แล้วรัน 04_metrics.py")
    print("เพื่อคำนวณดัชนี BRI ให้ครบเจ็ดมิติ")

if __name__ == "__main__":
    main()
