# -*- coding: utf-8 -*-
"""ขั้นที่ 15 — ตรวจหาลำดับที่ถูกวางผิดในแนวเรียง

ปัญหาที่แก้
  ลำดับสองเส้นที่ครอบคลุมคนละช่วงของยีน อาจถูกโปรแกรมจัดเรียงวางให้ทับกัน
  ในคอลัมน์เดียวกันทั้งที่ไม่ใช่ตำแหน่งเดียวกันจริง ระยะพันธุกรรมจะพุ่งถึงจุดอิ่มตัว
  ค่า K2P ที่เกิน 1.0 ภายในชนิดเดียวกันเป็นไปไม่ได้ทางชีววิทยาสำหรับยีนเหล่านี้

  ลำดับเสียหายเพียงหนึ่งเส้นในชนิดที่มีหลายร้อยลำดับ ก็ดันค่า max_intra
  ของทั้งชนิดได้ จึงต้องตรวจหาและรายงานก่อนนำค่าไปตีความ

เกณฑ์ที่ใช้
  ลำดับใดที่ **ระยะมัธยฐานเทียบกับลำดับร่วมชนิด** เกินค่าที่กำหนด ถือว่าน่าสงสัย
  ใช้มัธยฐานเพราะทนต่อค่าผิดปกติ ลำดับที่ปกติจะมีระยะต่ำกับพวกร่วมชนิดเกือบทั้งหมด
  ส่วนลำดับที่วางผิดจะมีระยะสูงกับแทบทุกเส้น

  ค่าเริ่มต้น 0.5 เลือกเพราะ K2P ระดับนั้นสูงกว่าความต่างระหว่างวงศ์
  ของยีนไมโทคอนเดรียเหล่านี้ จึงเป็นไปไม่ได้ที่จะเกิดภายในชนิดเดียวกัน
  ไม่ใช่ค่าที่ปรับให้เข้ากับข้อมูล
"""
import os, sys, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from lib.seqtools import read_fasta, write_fasta, encode, pairwise_distances

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "out")

def species_of(h):
    p = h.split("|")
    return p[1].strip() if len(p) > 1 else h.strip()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("--marker", default=None)
    ap.add_argument("--model", default="K2P", choices=["K2P", "p"])
    ap.add_argument("--min-overlap", type=int, default=100)
    ap.add_argument("--max-median-intra", type=float, default=0.5,
                    help="ระยะมัธยฐานกับลำดับร่วมชนิดที่เกินค่านี้ ถือว่าวางผิด")
    ap.add_argument("--max-suspect-frac", type=float, default=0.10,
                    help="สัดส่วนสูงสุดของลำดับที่ติดธงต่อชนิด ที่ยังถือว่าเป็น "
                         "ความผิดพลาดรายเส้น เกินกว่านี้ถือว่าเป็นโครงสร้างของชนิด")
    ap.add_argument("--cluster-max-dist", type=float, default=0.10,
                    help="ระยะมัธยฐานระหว่างลำดับที่ติดธงด้วยกันเอง ที่ถือว่าเกาะกลุ่ม")
    ap.add_argument("--write-clean", action="store_true",
                    help="เขียนไฟล์ FASTA ที่คัดลำดับน่าสงสัยออกแล้ว")
    a = ap.parse_args()
    tag = a.marker or os.path.basename(a.fasta).split("_")[0]

    heads, seqs = read_fasta(a.fasta)
    sp = [species_of(h) for h in heads]
    print(f"อ่าน {len(heads):,} ลำดับ | {len(set(sp)):,} ชนิด")

    D, N = pairwise_distances(encode(seqs), a.model, a.min_overlap)
    n = len(sp)
    rows = []
    for i in range(n):
        same = np.array([j != i and sp[j] == sp[i] for j in range(n)])
        d_all = D[i][same]
        n_pair = int(same.sum())
        # ระยะที่คำนวณไม่ได้เพราะอิ่มตัว ก็เป็นสัญญาณว่าลำดับนั้นวางผิด
        # ไม่ควรตัดทิ้งเงียบ ๆ เพราะจะทำให้ลำดับที่แย่ที่สุดรอดจากการตรวจ
        n_nan = int(np.isnan(d_all).sum())
        d = d_all[~np.isnan(d_all)]
        seq_clean = seqs[i].replace("-", "")
        resolved = sum(1 for c in seq_clean if c in "ACGT")
        rows.append({
            "index": i, "accession": heads[i].split("|")[0], "species": sp[i],
            "n_conspecific": n_pair,
            "n_intra_uncomputable": n_nan,
            "pct_intra_uncomputable": round(100 * n_nan / max(n_pair, 1), 1),
            "median_intra": float(np.median(d)) if len(d) else np.nan,
            "max_intra": float(np.max(d)) if len(d) else np.nan,
            "aligned_len": len(seqs[i]),
            "resolved_bases": resolved,
            "resolved_frac": round(resolved / max(len(seq_clean), 1), 3),
        })
    t = pd.DataFrame(rows)
    # ติดธงเมื่อระยะมัธยฐานสูงเกินเกณฑ์ หรือคำนวณระยะกับพวกร่วมชนิด
    # ไม่ได้เกินครึ่ง ซึ่งแปลว่าอิ่มตัวจนวัดไม่ได้
    t["flagged"] = (t.median_intra > a.max_median_intra) | \
                   ((t.n_conspecific > 0) & (t.pct_intra_uncomputable > 50))

    # ------------------------------------------------------------------
    # แยก "ลำดับที่วางผิด" ออกจาก "กลุ่มที่แตกต่างภายในชื่อเดียวกัน"
    #
    # เหตุผลเชิงโครงสร้าง มิใช่การดูข้อมูลแล้วเลือกเกณฑ์ที่พอดี
    #   ความผิดพลาดของการจัดเรียงเกิดกับลำดับแต่ละเส้นอย่างเป็นอิสระ
    #   ลำดับที่เสียหายสองเส้นจึงไม่มีเหตุผลใดที่จะคล้ายกันเอง
    #
    #   ส่วนชื่อที่ครอบคลุมมากกว่าหนึ่งชนิด จะแบ่งลำดับออกเป็นก้อน
    #   ตัววัดที่ใช้มัธยฐานจะติดธงเฉพาะก้อนที่เป็นส่วนน้อย
    #   และลำดับในก้อนนั้นย่อมคล้ายกันเอง เพราะเป็นชนิดเดียวกันจริง
    #
    # จึงแยกด้วยคำถามว่า ลำดับที่ติดธงในชนิดเดียวกันคล้ายกันเองหรือไม่
    # ประกอบกับสัดส่วนต่อชนิด
    # ------------------------------------------------------------------
    t["category"] = "ok"
    t["frac_flagged_in_species"] = np.nan
    t["median_dist_within_flagged"] = np.nan
    idx_by_sp = {}
    for _, r in t[t.flagged].iterrows():
        idx_by_sp.setdefault(r.species, []).append(int(r["index"]))
    for spn, idxs in idx_by_sp.items():
        n_sp = int((t.species == spn).sum())
        frac = len(idxs) / max(n_sp, 1)
        if len(idxs) >= 2:
            sub = D[np.ix_(idxs, idxs)]
            vals = sub[np.triu_indices(len(idxs), 1)]
            vals = vals[~np.isnan(vals)]
            med_within = float(np.median(vals)) if len(vals) else np.nan
        else:
            med_within = np.nan
        clustered = (not np.isnan(med_within)) and med_within <= a.cluster_max_dist
        if clustered and frac > a.max_suspect_frac:
            cat = "divergent_cluster"
        elif len(idxs) == 1 or (not clustered and frac <= a.max_suspect_frac):
            cat = "misplaced"
        else:
            cat = "unclear"
        sel = t["index"].isin(idxs)
        t.loc[sel, "category"] = cat
        t.loc[sel, "frac_flagged_in_species"] = round(frac, 3)
        t.loc[sel, "median_dist_within_flagged"] = med_within

    # ตัดออกเฉพาะที่วินิจฉัยว่าเป็นลำดับวางผิดเท่านั้น
    t["suspect"] = t.category == "misplaced"

    n_flag = int(t.flagged.sum())
    print(f"\nเกณฑ์ระยะมัธยฐานกับลำดับร่วมชนิด > {a.max_median_intra}")
    print(f"  ลำดับที่ติดธง {n_flag:,} จาก {len(t):,} "
          f"({100*n_flag/max(len(t),1):.2f}%)")
    print(f"\nการวินิจฉัยหลังแยกประเภท "
          f"(สัดส่วน > {a.max_suspect_frac} และเกาะกลุ่ม <= {a.cluster_max_dist})")
    for cat, lab in [("misplaced", "ลำดับวางผิดในแนวเรียง (ตัดออก)"),
                     ("divergent_cluster", "กลุ่มแตกต่างภายในชื่อเดียวกัน (เก็บไว้)"),
                     ("unclear", "ยังวินิจฉัยไม่ได้ (เก็บไว้ ต้องดูด้วยตา)")]:
        k = int((t.category == cat).sum())
        nsp = t[t.category == cat].species.nunique()
        print(f"  {lab:<44} {k:>5,} ลำดับ | {nsp} ชนิด")

    dc = t[t.category == "divergent_cluster"]
    if len(dc):
        g = (dc.groupby("species")
               .agg(n_flagged=("index", "size"),
                    frac=("frac_flagged_in_species", "first"),
                    dist_within=("median_dist_within_flagged", "first"))
               .reset_index().sort_values("n_flagged", ascending=False))
        print(f"\n  ชนิดที่มีกลุ่มแตกต่างภายในชื่อเดียวกัน")
        print(g.head(12).round(3).to_string(index=False))
        g.to_csv(os.path.join(OUT, f"divergent_clusters_{tag}.csv"),
                 index=False, encoding="utf-8-sig")
        print(f"  -> out/divergent_clusters_{tag}.csv")
        print(f"  กลุ่มนี้ไม่ถูกตัดออก เพราะอาจเป็นชนิดซ่อนเร้น")
        print(f"  ตรวจไขว้กับจำนวน BIN ในขั้นที่ 14 ก่อนตีความ")

    n_sus = int(t.suspect.sum())
    if n_sus:
        cols = ["accession", "species", "n_conspecific", "median_intra",
                "max_intra", "frac_flagged_in_species", "resolved_frac"]
        print(f"\n  สิบลำดับที่วินิจฉัยว่าวางผิดและมีระยะสูงที่สุด")
        print(t[t.suspect].sort_values("median_intra", ascending=False,
                                       na_position="first")
                .head(10)[cols].round(3).to_string(index=False))
        t[t.suspect].to_csv(os.path.join(OUT, f"misplaced_sequences_{tag}.csv"),
                            index=False, encoding="utf-8-sig")
        print(f"  -> out/misplaced_sequences_{tag}.csv")

    # ความไวต่อเกณฑ์
    print("\nความไวต่อเกณฑ์ที่เลือก")
    for th in (0.3, 0.5, 0.75, 1.0):
        k = int(((t.median_intra > th) |
                 ((t.n_conspecific > 0) & (t.pct_intra_uncomputable > 50))).sum())
        print(f"  > {th:<5} : {k:>5,} ลำดับ ({100*k/max(len(t),1):.2f}%)")

    t.to_csv(os.path.join(OUT, f"intra_stats_{tag}.csv"),
             index=False, encoding="utf-8-sig")

    if a.write_clean:
        keep = ~t.suspect.values
        out = os.path.join(OUT, f"{os.path.basename(a.fasta)[:-6]}_clean.fasta")
        write_fasta(out, [h for h, k in zip(heads, keep) if k],
                    [s for s, k in zip(seqs, keep) if k])
        lost = len(set(sp)) - len({s for s, k in zip(sp, keep) if k})
        print(f"\nเขียนไฟล์ที่คัดออกแล้ว {out}")
        print(f"  เหลือ {int(keep.sum()):,} ลำดับ | ชนิดที่หายไป {lost}")
        if lost:
            print("  ! มีชนิดหายไปจากการคัด ตรวจก่อนใช้ผล")

if __name__ == "__main__":
    main()
