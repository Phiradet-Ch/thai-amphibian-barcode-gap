# -*- coding: utf-8 -*-
"""ขั้นที่ 13 — ช่องว่างบาร์โค้ดและการทดสอบความสำเร็จในการระบุชนิด (มิติที่ 7)

ใช้วิธี Best Match, Best Close Match และ All Species Barcodes
ตาม Meier, Shiyang, Vaidya และ Ng (2006)

  Best Match (BM)          หาลำดับที่ใกล้ที่สุด แล้วดูว่าชื่อชนิดตรงกันหรือไม่
  Best Close Match (BCM)   เหมือน BM แต่ถ้าระยะเกินเกณฑ์จะตอบว่า "ระบุไม่ได้"
                           แยกกรณีระบุผิดออกจากกรณีไม่มีข้อมูลใกล้พอ
  All Species Barcodes     ต้องตรงทุกลำดับที่อยู่ในระยะเกณฑ์ ไม่ใช่แค่ตัวที่ใกล้ที่สุด

รับไฟล์ FASTA ที่จัดเรียงลำดับแล้ว หัวเรื่องรูปแบบ  accession|ชื่อชนิด|ประเทศ
"""
import os, sys, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from lib.seqtools import read_fasta, encode, pairwise_distances

def species_of(header):
    parts = header.split("|")
    return parts[1].strip() if len(parts) > 1 else header.strip()

def barcode_gap(D, sp):
    """คืนตารางรายลำดับ: ระยะภายในชนิดสูงสุด และระยะถึงเพื่อนบ้านต่างชนิดที่ใกล้ที่สุด"""
    n = len(sp)
    rows = []
    for i in range(n):
        same = np.array([j != i and sp[j] == sp[i] for j in range(n)])
        diff = np.array([sp[j] != sp[i] for j in range(n)])
        d_in = D[i][same]
        d_out = D[i][diff]
        d_in = d_in[~np.isnan(d_in)]
        d_out = d_out[~np.isnan(d_out)]
        rows.append({
            "index": i, "species": sp[i],
            "n_conspecific": len(d_in),
            "max_intra": float(np.max(d_in)) if len(d_in) else np.nan,
            "min_inter": float(np.min(d_out)) if len(d_out) else np.nan,
        })
    t = pd.DataFrame(rows)
    # ประเมินช่องว่างได้ก็ต่อเมื่อมีทั้งลำดับร่วมชนิดและลำดับต่างชนิดให้เทียบ
    # ชนิดที่มีลำดับเดียวจะไม่มี max_intra จึงประเมินไม่ได้ ไม่ใช่ "ไม่มีช่องว่าง"
    # ถ้าไม่แยกสองกรณีนี้ การนับ has_gap == False ตรง ๆ จะได้ตัวเลขต่ำกว่าความจริง
    t["gap_assessable"] = t.max_intra.notna() & t.min_inter.notna()
    # ต้องแยกจากกันจริง ไม่ใช่แค่ชนกันพอดี จึงใช้ < ไม่ใช่ <=
    t["has_gap"] = np.where(t.gap_assessable, t.max_intra < t.min_inter, np.nan)
    return t

def d7_by_species(res):
    """มิติที่ 7 รายชนิด = สัดส่วนลำดับของชนิดนั้นที่ Best Close Match ระบุถูก
       นับเฉพาะลำดับที่ทดสอบได้ (คอลัมน์ testable จาก identification_test)
       ลำดับที่ทดสอบไม่ได้คือ หลังตัดลำดับที่ทดสอบออกจากคลังแล้ว ไม่เหลือลำดับร่วมชนิด
       ที่คำนวณระยะได้ การทดสอบจึงยืนยันไม่ได้ว่าระบุได้หรือไม่ (ไม่ใช่ระบุไม่ได้)
       ลำดับเหล่านี้ไม่เข้าตัวส่วน และชนิดที่ไม่เหลือลำดับที่ทดสอบได้จะไม่มีค่า
       (ไม่ใช่ 0) แบบเดียวกับชนิดที่ไม่มีข้อมูลในระดับดัชนี · ฑ179 ฑ181"""
    if "testable" not in res.columns:
        raise ValueError("ต้องมีคอลัมน์ testable จาก identification_test")
    usable = res[res.testable.astype(bool)]
    if not len(usable):
        return pd.DataFrame(columns=["species", "D7_discrimination", "n_seq"])
    g = usable.groupby("species")["BCM"]
    return pd.DataFrame({
        "species": g.size().index,
        "D7_discrimination": g.apply(lambda x: (x == "correct").mean()).values,
        "n_seq": g.size().values,
    })

def identification_test(D, sp, threshold):
    """คืน DataFrame ผลรายลำดับของทั้งสามวิธี"""
    n = len(sp)
    out = []
    for i in range(n):
        d = D[i].copy()
        d[i] = np.nan
        if np.all(np.isnan(d)):
            out.append({"index": i, "species": sp[i], "BM": "no_data",
                        "BCM": "no_data", "ASB": "no_data",
                        "nearest_dist": np.nan, "nearest_species": None,
                        "testable": False})
            continue
        # ทดสอบได้ก็ต่อเมื่อยังเหลือลำดับร่วมชนิดอื่นที่คำนวณระยะได้
        testable = any(sp[j] == sp[i] and not np.isnan(d[j])
                       for j in range(n) if j != i)
        best = np.nanmin(d)
        hits = [j for j in range(n) if j != i and not np.isnan(d[j])
                and abs(d[j] - best) < 1e-12]
        hit_sp = {sp[j] for j in hits}

        # Best Match
        if hit_sp == {sp[i]}:
            bm = "correct"
        elif sp[i] in hit_sp:
            bm = "ambiguous"
        else:
            bm = "incorrect"

        # Best Close Match
        bcm = "no_identification" if best > threshold else bm

        # All Species Barcodes
        close = [j for j in range(n) if j != i and not np.isnan(d[j])
                 and d[j] <= threshold]
        if not close:
            asb = "no_identification"
        else:
            close_sp = {sp[j] for j in close}
            asb = "correct" if close_sp == {sp[i]} else (
                  "ambiguous" if sp[i] in close_sp else "incorrect")

        out.append({"index": i, "species": sp[i], "BM": bm, "BCM": bcm,
                    "ASB": asb, "nearest_dist": float(best),
                    "nearest_species": sorted(hit_sp)[0], "testable": testable})
    return pd.DataFrame(out)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta", help="ไฟล์ FASTA ที่จัดเรียงลำดับแล้ว")
    ap.add_argument("--marker", default="COI")
    ap.add_argument("--label", default=None,
                    help="ป้ายกำกับชุดข้อมูล ต่อท้ายชื่อไฟล์ผลลัพธ์ "
                         "ถ้าไม่ระบุจะเดาจากชื่อไฟล์ที่ป้อนเข้ามา")
    ap.add_argument("--model", default="K2P", choices=["K2P", "p"])
    ap.add_argument("--threshold", type=float, default=0.03,
                    help="เกณฑ์ระยะสูงสุดของ Best Close Match (ค่าเริ่มต้น 0.03)")
    ap.add_argument("--min-overlap", type=int, default=100)
    ap.add_argument("--outdir", default=None)
    a = ap.parse_args()
    outdir = a.outdir or os.path.join(os.path.dirname(os.path.abspath(__file__)), "out")
    os.makedirs(outdir, exist_ok=True)

    # ป้ายกำกับชุดข้อมูล ป้องกันไม่ให้ผลของชุดหนึ่งเขียนทับอีกชุดเงียบ ๆ
    # เช่นรัน ND1_unaligned_trimmed แล้วตามด้วย ND1_ml300_trimmed
    # ถ้าใช้ชื่อไฟล์เดียวกัน ผลของชุดแรกจะหายไปโดยไม่มีสัญญาณเตือน
    if a.label is None:
        stem = os.path.basename(a.fasta)
        for suf in ("_trimmed.fasta", "_aligned.fasta", ".fasta"):
            if stem.endswith(suf):
                stem = stem[:-len(suf)]; break
        rest = stem[len(a.marker):].lstrip("_") if stem.startswith(a.marker) else stem
        a.label = rest or a.marker
    # ถ้าป้ายกำกับขึ้นต้นด้วยชื่อมาร์กเกอร์อยู่แล้ว ไม่ต้องเติมซ้ำ
    # มิฉะนั้น --label 12S_strict จะได้ชื่อไฟล์ 12S_12S_strict
    if a.label in ("", a.marker, "unaligned"):
        tag = a.marker
    elif a.label.startswith(a.marker):
        tag = a.label
    else:
        tag = f"{a.marker}_{a.label}"
    print(f"ป้ายกำกับผลลัพธ์: {tag}")

    heads, seqs = read_fasta(a.fasta)
    if not heads:
        raise SystemExit("!! ไฟล์ว่างเปล่า")
    sp = [species_of(h) for h in heads]
    print(f"อ่าน {len(heads)} ลำดับ | {len(set(sp))} ชนิด | ความยาวที่จัดเรียงแล้ว {len(seqs[0])}")

    mat = encode(seqs)
    D, N = pairwise_distances(mat, a.model, a.min_overlap)
    frac_nan = float(np.isnan(D[np.triu_indices(len(sp), 1)]).mean())
    print(f"คู่ที่คำนวณระยะไม่ได้ {100*frac_nan:.1f}% "
          f"(ซ้อนทับน้อยกว่า {a.min_overlap} bp หรือระยะอิ่มตัว)")

    gap = barcode_gap(D, sp)
    gap.to_csv(os.path.join(outdir, f"barcode_gap_{tag}.csv"),
               index=False, encoding="utf-8-sig")
    ok = gap[gap.gap_assessable]
    n_no = len(gap) - len(ok)
    if len(ok):
        print(f"\nช่องว่างบาร์โค้ด: มีช่องว่าง {int(ok.has_gap.sum())}/{len(ok)} ลำดับ "
              f"({100*ok.has_gap.mean():.1f}% ของลำดับที่ประเมินได้)")
        if n_no:
            print(f"  ประเมินไม่ได้ {n_no} ลำดับ (ไม่มีลำดับร่วมชนิดหรือต่างชนิดให้เทียบ)")
        print(f"  ระยะภายในชนิดสูงสุด มัธยฐาน {ok.max_intra.median():.4f}")
        print(f"  ระยะถึงเพื่อนบ้านต่างชนิด มัธยฐาน {ok.min_inter.median():.4f}")

    res = identification_test(D, sp, a.threshold)
    res.to_csv(os.path.join(outdir, f"identification_{tag}.csv"),
               index=False, encoding="utf-8-sig")

    print(f"\nผลการทดสอบการระบุชนิด (เกณฑ์ {a.threshold})")
    # ตัวหารคือลำดับที่ทดสอบได้เท่านั้น ลำดับที่ทดสอบไม่ได้รายงานแยกในคอลัมน์ของตัวเอง
    # ตัวหารทุกลำดับผสมอำนาจจำแนกกับความพอเพียงของข้อมูลไว้ในเลขเดียว · ฑ182
    tst = res.testable.astype(bool)
    n_unt = int((~tst).sum())
    print(f"ลำดับที่ทดสอบไม่ได้ {n_unt} จาก {len(res)} "
          f"(ไม่เหลือลำดับร่วมชนิดที่คำนวณระยะได้)")
    summ = []
    for m in ["BM", "BCM", "ASB"]:
        vc = res.loc[tst, m].value_counts()
        tot = int(tst.sum())
        row = {"วิธี": m}
        for k in ["correct", "ambiguous", "incorrect", "no_identification", "no_data"]:
            row[k] = int(vc.get(k, 0))
        row["ทดสอบไม่ได้"] = n_unt
        row["ร้อยละถูกต้อง"] = round(100 * row["correct"] / tot, 1) if tot else float("nan")
        summ.append(row)
    sdf = pd.DataFrame(summ)
    print(sdf.to_string(index=False))
    sdf.to_csv(os.path.join(outdir, f"identification_summary_{tag}.csv"),
               index=False, encoding="utf-8-sig")

    d7 = d7_by_species(res)
    d7.to_csv(os.path.join(outdir, f"D7_by_species_{tag}.csv"),
              index=False, encoding="utf-8-sig")
    print(f"\nเขียน D7 รายชนิด {len(d7)} ชนิด -> out/D7_by_species_{tag}.csv")
    print("นำไปรวมกับดัชนี BRI ของระยะที่ 2 เพื่อให้ครบเจ็ดมิติ")

if __name__ == "__main__":
    main()
