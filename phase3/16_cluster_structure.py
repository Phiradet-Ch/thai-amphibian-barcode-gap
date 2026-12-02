# -*- coding: utf-8 -*-
"""ขั้นที่ 16 — ตรวจโครงสร้างการแบ่งก้อนภายในชนิด ด้วยเกณฑ์ที่ไม่ขึ้นกับหน่วยวัด

ปัญหาที่แก้
  ขั้นที่ 15 ใช้เกณฑ์ระยะสัมบูรณ์ (K2P > 0.5) ซึ่งอ้างอิงระยะระหว่างวงศ์
  แต่ยีน rRNA กับยีนที่แปลรหัสมีอัตราการเปลี่ยนแปลงและจำนวน indel ต่างกันมาก
  เกณฑ์เดียวกันจึงไม่ได้วัดสิ่งเดียวกันในแต่ละมาร์กเกอร์
  ผลคืออัตราการติดธงต่างกันหกถึงยี่สิบเท่าระหว่างมาร์กเกอร์
  และตารางเปรียบเทียบข้ามมาร์กเกอร์ใช้ไม่ได้

ทางแก้ที่ไม่ต้องดึงเกณฑ์จากข้อมูล
  ใช้ **อัตราส่วน** แทนระยะสัมบูรณ์
  แบ่งลำดับของแต่ละชนิดเป็นสองก้อน แล้ววัดว่า
      อัตราส่วนการแยก = ระยะเฉลี่ยระหว่างก้อน / ระยะเฉลี่ยภายในก้อน
  อัตราส่วนไม่มีหน่วย จึงเทียบข้ามมาร์กเกอร์ได้โดยตรง

  เกณฑ์ที่ใช้มาจากตรรกะของช่องว่างบาร์โค้ดเอง ซึ่งกำหนดว่าระยะระหว่างชนิด
  ต้องมากกว่าระยะภายในชนิดอย่างชัดเจน มิใช่ค่าที่เลือกจากการดูการกระจายของข้อมูล
"""
import os, sys, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from lib.seqtools import read_fasta, encode, pairwise_distances

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "out")

def species_of(h):
    p = h.split("|")
    return p[1].strip() if len(p) > 1 else h.strip()

def split_two(sub):
    """แบ่งเป็นสองก้อนอย่างง่าย โดยใช้คู่ที่ไกลที่สุดเป็นแกน
       แล้วให้แต่ละลำดับไปอยู่กับแกนที่ใกล้กว่า
       ไม่ใช้การสุ่ม จึงให้ผลเดิมทุกครั้ง"""
    n = sub.shape[0]
    v = np.where(np.isnan(sub), -1, sub)
    i, j = np.unravel_index(np.argmax(v), v.shape)
    if i == j:
        return None
    lab = np.zeros(n, dtype=int)
    for k in range(n):
        di, dj = sub[k, i], sub[k, j]
        if np.isnan(di) and np.isnan(dj):
            lab[k] = 0
        elif np.isnan(di):
            lab[k] = 1
        elif np.isnan(dj):
            lab[k] = 0
        else:
            lab[k] = 0 if di <= dj else 1
    return lab

def stats(sub, lab):
    a, b = lab == 0, lab == 1
    if a.sum() < 1 or b.sum() < 1:
        return None
    def mean_of(mask_r, mask_c, same):
        m = sub[np.ix_(mask_r, mask_c)]
        if same:
            iu = np.triu_indices(m.shape[0], 1)
            vals = m[iu]
        else:
            vals = m.ravel()
        vals = vals[~np.isnan(vals)]
        return float(np.mean(vals)) if len(vals) else np.nan
    wa = mean_of(a, a, True)
    wb = mean_of(b, b, True)
    within = np.nanmean([x for x in (wa, wb) if not np.isnan(x)]) \
             if not (np.isnan(wa) and np.isnan(wb)) else np.nan
    between = mean_of(a, b, False)
    return dict(n_a=int(a.sum()), n_b=int(b.sum()),
                within=within, between=between,
                ratio=(between / within) if (within and within > 0
                                             and not np.isnan(between)) else np.nan)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("--marker", default=None)
    ap.add_argument("--label", default=None,
                    help="ป้ายกำกับชุดข้อมูล ถ้าไม่ระบุจะเดาจากชื่อไฟล์")
    ap.add_argument("--max-peel", type=int, default=3,
                    help="จำนวนรอบสูงสุดที่ยอมปอกลำดับผิดปกติออกแล้วแบ่งใหม่")
    ap.add_argument("--model", default="K2P", choices=["K2P", "p"])
    ap.add_argument("--min-overlap", type=int, default=100)
    ap.add_argument("--min-seq", type=int, default=6,
                    help="ชนิดที่มีลำดับน้อยกว่านี้ ไม่นำมาวิเคราะห์โครงสร้าง")
    ap.add_argument("--min-minor-frac", type=float, default=0.10,
                    help="ก้อนเล็กต้องมีสัดส่วนอย่างน้อยเท่านี้จึงถือว่าเป็นก้อนจริง")
    ap.add_argument("--min-ratio", type=float, default=3.0,
                    help="อัตราส่วนการแยกขั้นต่ำ ที่ถือว่าแบ่งก้อนชัดเจน")
    a = ap.parse_args()
    stem = os.path.basename(a.fasta)
    for suf in ("_trimmed.fasta", "_aligned.fasta", ".fasta"):
        if stem.endswith(suf):
            stem = stem[:-len(suf)]; break
    mk = a.marker or stem.split("_")[0]
    if a.label is None:
        rest = stem[len(mk):].lstrip("_") if stem.startswith(mk) else stem
        a.label = rest
    tag = mk if a.label in ("", mk, "unaligned") else f"{mk}_{a.label}"
    print(f"ป้ายกำกับผลลัพธ์: {tag}")

    heads, seqs = read_fasta(a.fasta)
    sp = np.array([species_of(h) for h in heads])
    D, _ = pairwise_distances(encode(seqs), a.model, a.min_overlap)
    print(f"อ่าน {len(heads):,} ลำดับ | {len(set(sp)):,} ชนิด")

    rows = []
    for spn in sorted(set(sp)):
        idx = np.where(sp == spn)[0]
        if len(idx) < a.min_seq:
            continue
        # ---------------------------------------------------------------
        # แบ่งแบบปอกทีละชั้น
        #
        # การแบ่งครั้งเดียวมีจุดอ่อน คือถ้ามีลำดับผิดปกติเพียงเส้นเดียว
        # มันจะชนะการแบ่งไปทั้งครั้ง เพราะเป็นคู่ที่ไกลที่สุดเสมอ
        # โครงสร้างที่แท้จริงของชนิดจึงยังค้างอยู่ในก้อนใหญ่และตรวจไม่พบ
        #
        # จึงปอกก้อนเล็กที่เล็กเกินเกณฑ์ออกแล้วแบ่งก้อนที่เหลือใหม่
        # ทำซ้ำได้ไม่เกินจำนวนรอบที่กำหนด แล้วรายงานว่าปอกไปกี่เส้น
        # ---------------------------------------------------------------
        cur = list(idx)
        peeled = 0
        best = None
        for _ in range(a.max_peel + 1):
            sub = D[np.ix_(cur, cur)]
            lab = split_two(sub)
            if lab is None:
                break
            st = stats(sub, lab)
            if st is None:
                break
            minor_n = min(st["n_a"], st["n_b"])
            minor = minor_n / len(cur)
            best = (st, len(cur), minor, peeled)
            if minor >= a.min_minor_frac or len(cur) - minor_n < a.min_seq:
                break
            # ก้อนเล็กเกินเกณฑ์ ถือว่าเป็นลำดับผิดปกติ ปอกออกแล้วลองใหม่
            small = 0 if st["n_a"] < st["n_b"] else 1
            cur = [cur[k] for k in range(len(cur)) if lab[k] != small]
            peeled += minor_n
        if best is None:
            continue
        st, n_used, minor, peeled_used = best
        rows.append({"species": spn, "n_seq": len(idx),
                     "n_used": n_used, "n_peeled": peeled_used,
                     "n_major": max(st["n_a"], st["n_b"]),
                     "n_minor": min(st["n_a"], st["n_b"]),
                     "minor_frac": round(minor, 3),
                     "within": st["within"], "between": st["between"],
                     "sep_ratio": st["ratio"]})
    t = pd.DataFrame(rows)
    if not len(t):
        raise SystemExit("!! ไม่มีชนิดใดที่มีลำดับพอจะวิเคราะห์โครงสร้าง")

    t["structured"] = (t.sep_ratio >= a.min_ratio) & (t.minor_frac >= a.min_minor_frac)
    n_st = int(t.structured.sum())
    print(f"\nวิเคราะห์ได้ {len(t)} ชนิด (ที่มีลำดับตั้งแต่ {a.min_seq} เส้นขึ้นไป)")
    print(f"  แบ่งก้อนชัดเจน {n_st} ชนิด "
          f"(อัตราส่วน >= {a.min_ratio} และก้อนเล็ก >= {100*a.min_minor_frac:.0f}%)")
    print(f"  อัตราส่วนการแยก มัธยฐาน {t.sep_ratio.median():.2f} | "
          f"p90 {t.sep_ratio.quantile(0.9):.2f} | สูงสุด {t.sep_ratio.max():.2f}")

    if n_st:
        cols = ["species", "n_seq", "n_peeled", "n_minor", "minor_frac",
                "within", "between", "sep_ratio"]
        print(f"\n  สิบห้าชนิดที่แบ่งก้อนชัดที่สุด")
        print(t[t.structured].sort_values("sep_ratio", ascending=False)
                .head(15)[cols].round(4).to_string(index=False))

    print("\nความไวต่อเกณฑ์อัตราส่วน")
    for r in (2.0, 3.0, 5.0, 10.0):
        k = int(((t.sep_ratio >= r) & (t.minor_frac >= a.min_minor_frac)).sum())
        print(f"  >= {r:<5} : {k:>4} ชนิด ({100*k/len(t):.1f}%)")

    p = os.path.join(OUT, f"cluster_structure_{tag}.csv")
    t.round(4).to_csv(p, index=False, encoding="utf-8-sig")
    n_peel = int((t.n_peeled > 0).sum())
    if n_peel:
        print(f"\n  ชนิดที่ต้องปอกลำดับผิดปกติออกก่อนจึงเห็นโครงสร้าง {n_peel} ชนิด")
        print(f"  รวม {int(t.n_peeled.sum())} เส้น — ดูคอลัมน์ n_peeled")

    print(f"\nบันทึกที่ {p}")
    print("อัตราส่วนไม่มีหน่วย จึงนำไปเทียบข้ามมาร์กเกอร์ได้โดยตรง")

if __name__ == "__main__":
    main()
