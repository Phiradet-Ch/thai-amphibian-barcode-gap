# -*- coding: utf-8 -*-
"""ขั้นที่ 19 — ตรวจความสอดคล้องสองทางระหว่างหน่วยจัดกลุ่มกับชื่อชนิด

ทำไมต้องมีขั้นนี้
  มิติที่ 6 ในปัจจุบันนับว่าชนิดที่มีหน่วยจัดกลุ่มเพียงหน่วยเดียว "สอดคล้อง"
  โดยมิได้ตรวจว่าหน่วยนั้นมีชนิดอื่นปนอยู่หรือไม่ ซึ่งเป็นเงื่อนไขทางเดียว

  ความสอดคล้องสองทางกำหนดว่า ชนิดนั้นต้องมีหน่วยจัดกลุ่มเพียงหน่วยเดียว
  **และ** หน่วยนั้นต้องมีเฉพาะชนิดนั้นอยู่ ซึ่งเป็นนิยามที่งานอื่นใช้
  เมื่อรายงานค่า taxonomically concordant

สคริปต์นี้เป็นเครื่องมือวินิจฉัย **ยังไม่แก้ค่ามิติที่ 6**
ให้ดูตัวเลขก่อนแล้วจึงตัดสินว่าจะปรับนิยามหรือไม่
"""
import os, sys, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import config as cfg

def find(fn):
    for d in (cfg.DIR_OUT, os.path.join(cfg.BASE, "data")):
        p = os.path.join(d, fn)
        if os.path.exists(p):
            return p
    return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bold", default="bold_records.csv.gz")
    ap.add_argument("--bri", default="species_bri_extended.csv")
    ap.add_argument("--skip-check", action="store_true",
                    help="ข้ามการตรวจว่าไฟล์ BOLD ตรงกับชุดที่ผลิตผลในบทที่ 4")
    a = ap.parse_args()

    pb = find(a.bold)
    if not pb:
        raise SystemExit(f"!! ไม่พบ {a.bold}")
    b = pd.read_csv(pb, dtype=str, keep_default_na=False)
    need = {"bin_uri", "accepted_name"}
    if not need <= set(b.columns):
        raise SystemExit(f"!! ขาดคอลัมน์ {need - set(b.columns)} "
                         f"(มี {sorted(b.columns)[:15]})")
    b = b[(b.bin_uri.str.strip() != "") & (b.accepted_name.str.strip() != "")]
    b["bin_uri"] = b.bin_uri.str.strip()
    b["accepted_name"] = b.accepted_name.str.strip()
    print(f"เรคคอร์ด BOLD ที่มีทั้งหน่วยจัดกลุ่มและชื่อชนิด {len(b):,}")

    # ------------------------------------------------------------------
    # ตรวจก่อนคำนวณว่าไฟล์นี้เป็นชุดเดียวกับที่ผลิตผลในบทที่ 4 หรือไม่
    #
    # จำเป็นเพราะไฟล์ในโฟลเดอร์ผลลัพธ์เคยถูกเขียนทับด้วยข้อมูลทดสอบมาแล้ว
    # และผลที่คำนวณจากข้อมูลผิดชุดจะ "ดูใช้ได้" โดยไม่มีสัญญาณเตือนใด
    # จึงต้องหยุด มิใช่เพียงเตือน
    # ------------------------------------------------------------------
    pr = find(a.bri)
    if pr and not a.skip_check:
        bri = pd.read_csv(pr)
        if "max_bins" in bri.columns and "accepted_name" in bri.columns:
            n_expect = int((bri.max_bins > 0).sum())
            n_here = b.accepted_name.nunique()
            print(f"ตรวจความสอดคล้องกับ {os.path.basename(pr)}")
            print(f"  ชนิดที่มีข้อมูลหน่วยจัดกลุ่ม: คาดว่า {n_expect} | พบในไฟล์นี้ {n_here}")
            ref = dict(zip(bri.accepted_name.astype(str).str.strip(), bri.max_bins))
            here = b.groupby("accepted_name")["bin_uri"].nunique().to_dict()
            common = set(ref) & set(here)
            match = sum(1 for k in common if int(ref[k]) == int(here[k]))
            print(f"  ค่าจำนวนหน่วยจัดกลุ่มตรงกัน {match} จาก {len(common)} ชนิดที่มีร่วมกัน")
            bad = (abs(n_here - n_expect) > max(2, 0.05 * n_expect)
                   or (len(common) and match < 0.9 * len(common)))
            if bad:
                print(f"\n!! ไฟล์ {os.path.basename(pb)} ไม่ตรงกับชุดข้อมูลที่ผลิตผลในบทที่ 4")
                print(f"   ผลที่คำนวณจากไฟล์นี้จะไม่มีความหมาย และจะดูใช้ได้โดยไม่มีสัญญาณเตือน")
                print(f"   ตรวจว่าไฟล์นี้ถูกเขียนทับด้วยข้อมูลทดสอบหรือไม่")
                print(f"   หากแน่ใจว่าถูกต้องแล้ว ใช้ --skip-check เพื่อข้ามการตรวจนี้")
                raise SystemExit("   >>> หยุดไว้ก่อน เพื่อไม่ให้ผลิตตัวเลขจากข้อมูลผิดชุด")
            print(f"  ผ่านการตรวจ")

    # จำนวนหน่วยจัดกลุ่มต่อชนิด และจำนวนชนิดต่อหน่วยจัดกลุ่ม
    bins_per_sp = b.groupby("accepted_name")["bin_uri"].nunique()
    sp_per_bin = b.groupby("bin_uri")["accepted_name"].nunique()
    shared_bins = set(sp_per_bin[sp_per_bin > 1].index)

    rows = []
    for sp, nb in bins_per_sp.items():
        mybins = set(b.loc[b.accepted_name == sp, "bin_uri"])
        n_shared = len(mybins & shared_bins)
        if nb == 1 and n_shared == 0:
            cat = "concordant"          # สอดคล้องสองทาง
        elif nb > 1 and n_shared == 0:
            cat = "multiple_bins"       # แตกหลายหน่วย แต่ไม่ปนกับชนิดอื่น
        elif nb == 1 and n_shared > 0:
            cat = "merged"              # ใช้หน่วยร่วมกับชนิดอื่น
        else:
            cat = "mixed"               # ทั้งแตกและปน
        rows.append({"accepted_name": sp, "n_bins": int(nb),
                     "n_shared_bins": n_shared, "category": cat})
    t = pd.DataFrame(rows)

    n = len(t)
    print(f"ชนิดที่มีข้อมูลหน่วยจัดกลุ่ม {n}")
    print(f"\nการจำแนกแบบสองทาง")
    labels = {"concordant": "สอดคล้องสองทาง (หน่วยเดียว ไม่ปนชนิดอื่น)",
              "multiple_bins": "หลายหน่วย ไม่ปนชนิดอื่น",
              "merged": "ใช้หน่วยร่วมกับชนิดอื่น",
              "mixed": "ทั้งแตกหลายหน่วยและปนกับชนิดอื่น"}
    for k, lab in labels.items():
        c = int((t.category == k).sum())
        print(f"  {lab:<44} {c:>4} ({100*c/max(n,1):.1f}%)")

    print(f"\nเทียบกับนิยามทางเดียวที่ใช้อยู่ในมิติที่ 6")
    one_way = int((t.n_bins == 1).sum())
    two_way = int((t.category == "concordant").sum())
    print(f"  นับว่าสอดคล้องด้วยนิยามทางเดียว (หน่วยเดียว)   {one_way} "
          f"({100*one_way/max(n,1):.1f}%)")
    print(f"  นับว่าสอดคล้องด้วยนิยามสองทาง                  {two_way} "
          f"({100*two_way/max(n,1):.1f}%)")
    diff = one_way - two_way
    if diff == 0:
        print(f"\n  **ไม่มีชนิดใดใช้หน่วยจัดกลุ่มร่วมกับชนิดอื่น**")
        print(f"  นิยามทางเดียวกับสองทางให้ผลเหมือนกันในชุดข้อมูลนี้")
        print(f"  ค่ามิติที่ 6 ที่คำนวณไว้แล้วไม่ต้องแก้")
    else:
        print(f"\n  **มี {diff} ชนิดที่นิยามทางเดียวนับว่าสอดคล้อง "
              f"แต่นิยามสองทางไม่นับ**")
        print(f"  คิดเป็นร้อยละ {100*diff/max(n,1):.1f} ของชนิดที่มีข้อมูล")
        print(f"  **ค่ามิติที่ 6 ของชนิดเหล่านี้สูงเกินจริง และดัชนีรวมสูงตามไปด้วย**")
        print(f"\n  ชนิดที่ได้รับผล")
        sub = t[(t.n_bins == 1) & (t.n_shared_bins > 0)]
        print(sub.head(20).to_string(index=False))

    p = os.path.join(cfg.DIR_OUT, "bin_concordance_twoway.csv")
    t.to_csv(p, index=False, encoding="utf-8-sig")
    print(f"\nบันทึกที่ {p}")

if __name__ == "__main__":
    main()
