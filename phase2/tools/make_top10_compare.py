# -*- coding: utf-8 -*-
"""สร้างตารางเปรียบเทียบสิบอันดับแรกของ priority สองนิยาม

อ่าน  out/species_bri_{core,extended}.csv
เขียน out/priority_top10_compare_{core,extended}.csv

คอลัมน์ฝั่งซ้ายคือการจัดอันดับด้วย priority_alt (นิยามหลักใหม่)
คอลัมน์ฝั่งขวาคือการจัดอันดับด้วย priority เดิม (ภาคผนวก)
คอลัมน์ "อันดับเดิมของชนิดนี้" และ "อันดับใหม่ของชนิดนี้" ทำให้เห็นว่า
ชนิดเดียวกันขยับไปกี่อันดับเมื่อเปลี่ยนนิยาม โดยไม่ต้องไล่จับคู่ด้วยตา

ไม่พึ่ง scipy — Spearman คำนวณจาก Pearson ของอันดับ ซึ่งเป็นนิยามเดียวกัน
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pandas as pd
import config as cfg

COLS = ["อันดับ", "ชนิด_นิยามใหม่", "วงศ์", "IUCN", "ถิ่นเดียว",
        "BRI_alt", "priority_alt", "อันดับเดิมของชนิดนี้",
        "ชนิด_นิยามเดิม", "BRI", "priority", "อันดับใหม่ของชนิดนี้"]


def spearman(x, y):
    return x.rank().corr(y.rank())


def build(scope):
    path = os.path.join(cfg.DIR_OUT, "species_bri_%s.csv" % scope)
    d = pd.read_csv(path)
    for c in ("priority_alt", "BRI_alt"):
        if c not in d.columns:
            raise SystemExit("!! %s ไม่มีคอลัมน์ %s — ต้องรันขั้นที่ 4 "
                             "ด้วยเวอร์ชันที่คำนวณนิยามทางเลือกก่อน"
                             % (os.path.basename(path), c))

    rank_alt = {n: i + 1 for i, n in enumerate(
        d.sort_values("priority_alt", ascending=False).accepted_name)}
    rank_old = {n: i + 1 for i, n in enumerate(
        d.sort_values("priority", ascending=False).accepted_name)}

    a = d.sort_values("priority_alt", ascending=False).head(10).reset_index(drop=True)
    b = d.sort_values("priority",     ascending=False).head(10).reset_index(drop=True)

    rows = []
    for i in range(10):
        x, y = a.loc[i], b.loc[i]
        rows.append({
            "อันดับ": i + 1,
            "ชนิด_นิยามใหม่": x.accepted_name,
            "วงศ์": x.family,
            "IUCN": x.iucn,
            "ถิ่นเดียว": bool(x.endemic_th),
            "BRI_alt": round(float(x.BRI_alt), 4),
            "priority_alt": round(float(x.priority_alt), 4),
            "อันดับเดิมของชนิดนี้": rank_old[x.accepted_name],
            "ชนิด_นิยามเดิม": y.accepted_name,
            "BRI": round(float(y.BRI), 4),
            "priority": round(float(y.priority), 4),
            "อันดับใหม่ของชนิดนี้": rank_alt[y.accepted_name],
        })
    t = pd.DataFrame(rows, columns=COLS)

    overlap = len(set(a.accepted_name) & set(b.accepted_name))
    rho = spearman(d.priority_alt, d.priority)
    endemic = int(a.endemic_th.sum())

    summary = {c: "" for c in COLS}
    summary["อันดับ"] = "สรุป"
    summary["ชนิด_นิยามใหม่"] = "ซ้อนทับสิบอันดับแรก %d/10" % overlap
    summary["วงศ์"] = "Spearman ทั้งชุด %.3f" % rho
    summary["IUCN"] = "ถิ่นเดียวในสิบอันดับแรก %d/10" % endemic

    out = pd.concat([t, pd.DataFrame([summary], columns=COLS)], ignore_index=True)
    dest = os.path.join(cfg.DIR_OUT, "priority_top10_compare_%s.csv" % scope)
    # utf-8-sig เพื่อให้ Excel บนวินโดวส์อ่านภาษาไทยได้ถูกต้อง
    out.to_csv(dest, index=False, encoding="utf-8-sig")

    print("\n=== %s (%d ชนิด) ===" % (scope, len(d)))
    print(t.to_string(index=False))
    print("ซ้อนทับสิบอันดับแรก %d/10 | Spearman %.3f | ถิ่นเดียว %d/10"
          % (overlap, rho, endemic))
    print("บันทึกที่ %s" % dest)


if __name__ == "__main__":
    for s in ("core", "extended"):
        build(s)
