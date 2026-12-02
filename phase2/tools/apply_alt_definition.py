# -*- coding: utf-8 -*-
"""สร้างตารางรายงานที่ใช้นิยาม BRI ทางเลือกเป็นค่าหลัก

ไม่แก้ 04_metrics.py และไม่เปลี่ยนนิยามใดในระบบ
อ่านผลลัพธ์ที่ 04_metrics.py คำนวณไว้แล้ว (ซึ่งมีทั้ง BRI และ BRI_alt อยู่ในไฟล์)
แล้วสร้างตารางชุดใหม่ที่รายงาน BRI_alt เป็นค่าหลัก

เหตุผลที่ทำแบบนี้แทนการแก้ 04_metrics.py
  - ในระบบยังมีนิยามเดียว คือที่ 04_metrics.py คำนวณ ไม่มีการนิยามซ้ำที่ใดอีก
  - เครื่องมือนี้ทำหน้าที่ "เลือกว่ารายงานคอลัมน์ใด" เท่านั้น
  - ถ้าเปลี่ยนใจกลับไปใช้นิยามเดิม เพียงไม่รันเครื่องมือนี้ ไม่ต้องแก้โค้ดกลับ

รันด้วย:  python3 tools/apply_alt_definition.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pandas as pd, numpy as np
import config as cfg

NEED = ["BRI", "BRI_alt", "total_seq"]

def build(tag):
    src = os.path.join(cfg.DIR_OUT, f"species_bri_{tag}.csv")
    if not os.path.exists(src):
        print(f"  ข้าม {tag}: ไม่พบ {os.path.basename(src)}")
        return None
    d = pd.read_csv(src)
    missing = [c for c in NEED if c not in d.columns]
    if missing:
        print(f"!! {os.path.basename(src)} ขาดคอลัมน์ {missing}")
        print("   แปลว่า 04_metrics.py บนเครื่องยังไม่ใช่รุ่นที่คำนวณ BRI_alt")
        return None

    # ตรวจว่าเป็นนิยามทางเลือกจริง ไม่ใช่การตัด D6 ทิ้ง
    gap = float((d["BRI"] - d["BRI_alt"]).abs().max())
    print(f"  {tag}: ส่วนต่างสูงสุดระหว่างสองนิยาม {gap:.4f}")
    if gap < 0.15:
        print("  !! ส่วนต่างน้อยผิดปกติ นิยามทางเลือกควรต่างได้ถึงราว 0.30")
        print("     ตรวจว่า BRI_alt มาจาก D1_alt/D2_alt จริงหรือไม่ก่อนใช้ผล")
        return None

    # จัดชั้นด้วยเกณฑ์เดิม แต่ใช้ค่าจากนิยามทางเลือก
    d["BRI_primary"] = d["BRI_alt"]
    d["class_primary"] = np.select(
        [d.total_seq == 0, d.BRI_primary >= 0.70, d.BRI_primary >= 0.40],
        ["Absent", "Barcode-ready", "Partially covered"], default="Data-deficient")

    # คะแนนลำดับความสำคัญต้องคำนวณใหม่ เพราะสูตรใช้ 1 - BRI
    for c in ["w_iucn", "w_endemic", "w_taxo"]:
        if c not in d.columns:
            print(f"!! ขาดคอลัมน์ {c} คำนวณคะแนนลำดับความสำคัญใหม่ไม่ได้")
            return None
    d["priority_primary"] = (0.40 * (1 - d.BRI_primary) + 0.25 * d.w_iucn
                             + 0.20 * d.w_endemic + 0.15 * d.w_taxo)
    d = d.sort_values("priority_primary", ascending=False)

    out = os.path.join(cfg.DIR_OUT, f"species_bri_{tag}_ALT.csv")
    d.to_csv(out, index=False, encoding="utf-8-sig")

    d[d.class_primary == "Absent"][["accepted_name","family","order_name",
                                    "iucn","endemic_th"]] \
        .to_csv(os.path.join(cfg.DIR_OUT, f"table3_absent_{tag}_ALT.csv"),
                index=False, encoding="utf-8-sig")
    d.head(50)[["accepted_name","family","iucn","endemic_th",
                "BRI_primary","class_primary","priority_primary"]] \
        .to_csv(os.path.join(cfg.DIR_OUT, f"table5_priority_{tag}_ALT.csv"),
                index=False, encoding="utf-8-sig")

    print(f"    การจัดชั้นด้วยนิยามทางเลือก:")
    for k, v in d.class_primary.value_counts().items():
        print(f"      {k:<20} {v:>4}")

    # เทียบสิบอันดับแรกกับของเดิม
    if "priority" in d.columns:
        old = d.sort_values("priority", ascending=False).accepted_name.head(10).tolist()
        new = d.accepted_name.head(10).tolist()
        same = len(set(old) & set(new))
        print(f"    สิบอันดับแรกซ้ำกับนิยามเดิม {same}/10 ชนิด")
        if same >= 8:
            print("      -> ข้อสรุปเชิงนโยบายไม่เปลี่ยน")
        else:
            print("      -> อันดับเปลี่ยนพอสมควร ต้องรายงานทั้งสองชุด")
        cmpdf = pd.DataFrame({"อันดับ": range(1, 11),
                              "นิยามเดิม": old, "นิยามทางเลือก": new})
        cmpdf.to_csv(os.path.join(cfg.DIR_OUT, f"priority_top10_compare_{tag}.csv"),
                     index=False, encoding="utf-8-sig")
    return d

def main():
    print("=" * 62)
    print("สร้างตารางรายงานที่ใช้ BRI นิยามทางเลือกเป็นค่าหลัก")
    print("=" * 62)
    ok = False
    for tag in ["core", "extended"]:
        if build(tag) is not None:
            ok = True
        print()
    if ok:
        print("ไฟล์ที่สร้าง (ลงท้ายด้วย _ALT):")
        print("  species_bri_<ชุด>_ALT.csv      ค่า BRI_primary และ class_primary")
        print("  table3_absent_<ชุด>_ALT.csv    ชนิดกลุ่ม Absent")
        print("  table5_priority_<ชุด>_ALT.csv  ห้าสิบอันดับแรก")
        print("  priority_top10_compare_<ชุด>.csv  เทียบสิบอันดับแรกสองนิยาม")
        print("\nไฟล์เดิมไม่ถูกแก้ ใช้เป็นภาคผนวกการวิเคราะห์ความไวได้ทันที")
    else:
        print("ไม่ได้สร้างไฟล์ใด — ดูข้อความข้างบน")

if __name__ == "__main__":
    main()
