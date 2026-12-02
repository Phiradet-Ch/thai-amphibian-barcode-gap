# -*- coding: utf-8 -*-
"""ขั้นที่ 14 — ตรวจสอบไขว้ระหว่างช่องว่างบาร์โค้ดกับความไม่สอดคล้องของ BIN

ทำไมต้องมีขั้นนี้
  ผลจากขั้นที่ 13 พบว่า 16S มีระยะภายในชนิดสูงกว่าระยะระหว่างชนิด
  ซึ่งอธิบายได้สามทาง (ก) มีชนิดซ่อนเร้นที่ยังถูกรวมเป็นชนิดเดียว
  (ข) มีลำดับที่ระบุชนิดผิดในฐานข้อมูล (ค) การจัดเรียงลำดับผิดพลาด
  สามข้อนี้แยกจากกันไม่ได้ด้วยข้อมูลระยะพันธุกรรมเพียงอย่างเดียว

  แต่ข้อมูล BIN จาก BOLD เป็นหลักฐานอิสระที่สร้างจากวิธีคนละแบบ
  ถ้าชนิดที่มีระยะภายในชนิดสูง เป็นชนิดเดียวกับที่มีหลาย BIN
  ข้อ (ก) และ (ข) ได้รับการสนับสนุนจากสองวิธีที่ไม่เกี่ยวข้องกัน
  ส่วนข้อ (ค) อธิบายความสอดคล้องนี้ไม่ได้ เพราะ BIN ไม่ได้มาจากการจัดเรียงของเรา

วิธีใช้
  python3 14_gap_vs_bin.py --gap out/barcode_gap_16S.csv --marker 16S
"""
import os, sys, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "out")

def find(fn):
    for d in ("data", "out"):
        p = os.path.join(BASE, d, fn)
        if os.path.exists(p):
            return p
    return None

def spearman(x, y):
    """สหสัมพันธ์อันดับ คำนวณเองเพื่อไม่ต้องพึ่ง scipy"""
    ok = (~pd.isna(x)) & (~pd.isna(y))
    if ok.sum() < 3:
        return np.nan, int(ok.sum())
    rx = pd.Series(x[ok]).rank().values
    ry = pd.Series(y[ok]).rank().values
    if rx.std() == 0 or ry.std() == 0:
        return np.nan, int(ok.sum())
    return float(np.corrcoef(rx, ry)[0, 1]), int(ok.sum())

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gap", required=True, help="ไฟล์ barcode_gap_<tag>.csv")
    ap.add_argument("--marker", default=None)
    ap.add_argument("--label", default=None,
                    help="ป้ายกำกับชุดข้อมูล ต่อท้ายชื่อไฟล์ผลลัพธ์ "
                         "ถ้าไม่ระบุจะเดาจากชื่อไฟล์และสถิติที่เลือก")
    ap.add_argument("--intra-stat", default="median",
                    choices=["median", "p90", "max"],
                    help="สถิติที่ใช้แทนระยะภายในชนิด ค่าเริ่มต้นคือมัธยฐาน "
                         "ซึ่งทนต่อลำดับที่วางผิดในแนวเรียง")
    ap.add_argument("--bri", default="species_bri_extended.csv",
                    help="ไฟล์จากระยะที่ 2 ที่มีคอลัมน์ max_bins")
    a = ap.parse_args()
    base = os.path.basename(a.gap).replace("barcode_gap_", "").replace(".csv", "")
    mk = a.marker or base.split("_")[0]
    # ป้ายกำกับต้องแยกทั้งชุดข้อมูลและสถิติที่ใช้ มิฉะนั้นการรันหลายชุด
    # เพื่อเปรียบเทียบจะเขียนทับกันเอง แล้วเหลือแต่ผลของชุดสุดท้าย
    if a.label is None:
        rest = base[len(mk):].lstrip("_") if base.startswith(mk) else base
        parts = [x for x in (rest, a.intra_stat) if x]
        a.label = "_".join(parts)
    tag = mk if a.label in ("", mk) else f"{mk}_{a.label}"
    print(f"ป้ายกำกับผลลัพธ์: {tag}")

    g = pd.read_csv(a.gap)
    pb = find(a.bri)
    if not pb:
        raise SystemExit(f"!! ไม่พบ {a.bri} ใน data/ หรือ out/\n"
                         f"   คัดลอกมาจากผลลัพธ์ขั้นที่ 4 ของระยะที่ 2")
    b = pd.read_csv(pb)
    need = {"accepted_name", "max_bins"}
    if not need <= set(b.columns):
        raise SystemExit(f"!! {a.bri} ขาดคอลัมน์ {need - set(b.columns)}")

    # สรุประดับชนิด
    ok = g[g.get("gap_assessable", True) == True] if "gap_assessable" in g.columns else g
    # ใช้สถิติที่ทนค่าผิดปกติเป็นค่าเริ่มต้น
    # ลำดับที่ถูกวางผิดในแนวเรียงเพียงเส้นเดียว ดันค่าสูงสุดของทั้งชนิดได้
    # ในชนิดที่มีหลายร้อยลำดับ ค่าสูงสุดจึงสะท้อนลำดับที่แย่ที่สุด ไม่ใช่ตัวชนิด
    STAT = {"median": lambda x: x.median(),
            "p90":    lambda x: x.quantile(0.90),
            "max":    lambda x: x.max()}[a.intra_stat]
    per = (ok.groupby("species")
             .agg(n_seq=("species", "size"),
                  intra=("max_intra", STAT),
                  intra_max=("max_intra", "max"),
                  min_inter=("min_inter", "min"),
                  pct_with_gap=("has_gap", lambda x: 100 * pd.to_numeric(x, errors="coerce").mean()))
             .reset_index())
    print(f"  ใช้สถิติระยะภายในชนิด: {a.intra_stat}")

    keep = [c for c in ["accepted_name", "max_bins", "bins_per_100_seq",
                        "endemic_th", "iucn", "family"] if c in b.columns]
    m = per.merge(b[keep], left_on="species", right_on="accepted_name", how="left")
    m["multi_bin"] = m.max_bins > 1
    m["no_gap"] = m.pct_with_gap < 50

    print(f"=== {tag} : {len(m)} ชนิด ===")
    print(f"  มีข้อมูล BIN {int(m.max_bins.notna().sum())} ชนิด")

    rho, n = spearman(m.intra.values, m.max_bins.values)
    print(f"\nสหสัมพันธ์อันดับระหว่างระยะภายในชนิดกับจำนวน BIN")
    print(f"  rho (ดิบ) = {rho:.3f}  (n = {n})")
    print(f"  ยังตีความไม่ได้จนกว่าจะควบคุมจำนวนลำดับต่อชนิด")

    # ควบคุมจำนวนลำดับ เพราะชนิดที่มีลำดับมากย่อมมีทั้ง BIN มากขึ้น
    # และมีโอกาสมีลำดับที่วางผิดมากขึ้นด้วย ความสัมพันธ์ที่เห็นจึงอาจเป็นของปลอม
    # ที่ส่งผ่านตัวแปรที่สาม ต้องตัดอิทธิพลนั้นออกก่อนจึงจะสรุปได้
    def partial_spearman(x, y, z):
        ok3 = (~pd.isna(x)) & (~pd.isna(y)) & (~pd.isna(z))
        if ok3.sum() < 5:
            return np.nan, int(ok3.sum())
        rx = pd.Series(x[ok3]).rank().values
        ry = pd.Series(y[ok3]).rank().values
        rz = pd.Series(z[ok3]).rank().values
        def resid(v, u):
            b = np.polyfit(u, v, 1)
            return v - (b[0] * u + b[1])
        ex, ey = resid(rx, rz), resid(ry, rz)
        if ex.std() == 0 or ey.std() == 0:
            return np.nan, int(ok3.sum())
        return float(np.corrcoef(ex, ey)[0, 1]), int(ok3.sum())

    prho, pn = partial_spearman(m.intra.values, m.max_bins.values, m.n_seq.values)
    print(f"\nสหสัมพันธ์เมื่อควบคุมจำนวนลำดับต่อชนิดแล้ว")
    print(f"  rho (partial) = {prho:.3f}  (n = {pn})")
    if not np.isnan(prho) and not np.isnan(rho):
        print(f"  ลดลงจากค่าดิบ {prho - rho:+.3f}")
        print("\nการตีความ")
        if prho >= 0.4:
            print("  สองวิธีชี้ไปทางเดียวกันอย่างชัดเจนแม้ควบคุมจำนวนลำดับแล้ว")
            print("  สนับสนุนว่าเป็นความหลากหลายที่ยังไม่ถูกแยกชนิด")
            print("  มิใช่สิ่งประดิษฐ์จากการจัดเรียงลำดับ")
        elif prho >= 0.25:
            print("  ยังคงมีความสัมพันธ์อยู่บ้างหลังควบคุมจำนวนลำดับ")
            print("  รายงานได้แต่ต้องระบุว่าอ่อนกว่าค่าดิบมาก")
        elif prho <= -0.25:
            print("  !! ความสัมพันธ์เป็นไปในทางตรงข้ามกับสมมติฐาน")
            print("     ชนิดที่ระยะภายในสูงกลับมี BIN น้อยลง ต้องหาสาเหตุก่อนรายงาน")
        else:
            print("  !! ความสัมพันธ์ที่เห็นในค่าดิบส่วนใหญ่ส่งผ่านจำนวนลำดับต่อชนิด")
            print("     ชนิดที่มีลำดับมากย่อมมีทั้ง BIN มากขึ้นและมีโอกาส")
            print("     มีลำดับที่วางผิดมากขึ้นด้วย")
            print("     ไม่ควรสรุปว่าสองวิธีชี้ตรงกันจากตัวเลขนี้")
        if rho - prho > 0.3:
            print(f"  ค่าดิบสูงเกินจริงไป {rho-prho:.3f} "
                  f"ต้องรายงานทั้งสองค่าคู่กันในวิทยานิพนธ์")

    sub = m[m.max_bins.notna()]
    if len(sub):
        ct = pd.crosstab(sub.no_gap, sub.multi_bin)
        ct.index = ["มีช่องว่างบาร์โค้ด", "ไม่มีช่องว่างบาร์โค้ด"][:len(ct)]
        ct.columns = ["BIN เดียว", "หลาย BIN"][:len(ct.columns)]
        print(f"\nตารางไขว้")
        print(ct.to_string())
        both = int(((sub.no_gap) & (sub.multi_bin)).sum())
        print(f"\n  ชนิดที่ทั้งไม่มีช่องว่างบาร์โค้ดและมีหลาย BIN: {both}")
        print(f"  สองวิธีอิสระชี้ตรงกันว่าชนิดเหล่านี้น่าจะเป็นกลุ่มชนิดซ่อนเร้น")

    top = m.sort_values("intra", ascending=False).head(15)
    cols = [c for c in ["species", "family", "n_seq", "intra", "intra_max", "min_inter",
                        "pct_with_gap", "max_bins", "bins_per_100_seq",
                        "endemic_th", "iucn"] if c in top.columns]
    print(f"\nสิบห้าชนิดที่มีระยะภายในชนิดสูงที่สุด")
    print(top[cols].round(3).to_string(index=False))

    p = os.path.join(OUT, f"gap_vs_bin_{tag}.csv")
    m.round(4).to_csv(p, index=False, encoding="utf-8-sig")
    print(f"\nบันทึกที่ {p}")

if __name__ == "__main__":
    main()
