# -*- coding: utf-8 -*-
"""ขั้นที่ 3 — รวมสองฐาน ตัดข้อมูลซ้ำ จำแนก marker ตั้งธงคุณภาพ

ผลลัพธ์: out/records_master.csv.gz  (หนึ่งแถว = หนึ่งลำดับ-หนึ่ง marker)
        out/unclassified_definitions.csv  <- ต้องเปิดดูด้วยตาทุกครั้ง
"""
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import config as cfg
from lib.util import classify_marker, has_internal_stop

def read_any(base):
    """อ่านไฟล์ผลลัพธ์ของขั้นก่อนหน้า
       ไฟล์ว่างเปล่าถือว่าไม่มีข้อมูล ไม่ใช่ข้อผิดพลาด
       เกิดขึ้นได้เมื่อยังไม่ได้นำเข้า BOLD ซึ่งเป็นขั้นที่ข้ามได้"""
    for ext, fn in [(".parquet", pd.read_parquet), (".csv.gz", pd.read_csv)]:
        p = os.path.join(cfg.DIR_OUT, base + ext)
        if not os.path.exists(p):
            continue
        try:
            return fn(p)
        except pd.errors.EmptyDataError:
            print(f"  (ไฟล์ {os.path.basename(p)} ว่างเปล่า ถือว่าไม่มีข้อมูล)")
            return pd.DataFrame()
        except Exception as e:
            print(f"  ! อ่าน {os.path.basename(p)} ไม่ได้: "
                  f"{type(e).__name__}: {str(e)[:100]}")
            return pd.DataFrame()
    return pd.DataFrame()

def main():
    gb = read_any("genbank_records")
    bd = read_any("bold_records")
    print(f"GenBank {len(gb)} | BOLD {len(bd)}")
    if gb.empty and bd.empty:
        raise SystemExit("!! ไม่มีข้อมูลให้ประมวลผล — รันขั้นที่ 1 และ 2 ก่อน")

    # ---------- ปรับให้เป็นสคีมาเดียวกัน ----------
    def col(d, name, default=None):
        return d[name] if name in d.columns else pd.Series([default]*len(d), index=d.index)

    gb_std = pd.DataFrame({
        "record_id":   col(gb, "accession"),
        "accepted_name": col(gb, "accepted_name"),
        "source_db":   "GenBank",
        "marker_text": col(gb, "definition"),
        "length_bp":   col(gb, "length_bp"),
        "sequence":    col(gb, "sequence"),
        "country":     col(gb, "country_raw"),
        "lat": col(gb, "lat"), "lon": col(gb, "lon"),
        "voucher":     col(gb, "voucher_raw"),
        "has_voucher": col(gb, "has_voucher"),
        "from_thailand": col(gb, "from_thailand"),
        "bin_uri":     None,
        "gb_acc":      col(gb, "accession"),
        "taxon_flag":  col(gb, "taxon_flag"),
        "is_published": col(gb, "is_published"),
        "create_date": col(gb, "create_date"),
    }) if len(gb) else pd.DataFrame()

    bd_std = pd.DataFrame({
        "record_id":   col(bd, "processid"),
        "accepted_name": col(bd, "accepted_name"),
        "source_db":   "BOLD",
        "marker_text": col(bd, "markercode"),
        "length_bp":   col(bd, "length_bp"),
        "sequence":    col(bd, "nucleotides"),
        "country":     col(bd, "country"),
        "lat": col(bd, "lat"), "lon": col(bd, "lon"),
        "voucher":     col(bd, "voucher_raw"),
        "has_voucher": col(bd, "has_voucher"),
        "from_thailand": col(bd, "from_thailand"),
        "bin_uri":     col(bd, "bin_uri"),
        "gb_acc":      col(bd, "gb_acc"),
        "taxon_flag":  col(bd, "taxon_flag"),
        "is_published": None,
        "create_date": None,
    }) if len(bd) else pd.DataFrame()

    # ---------- ตัดข้อมูลซ้ำระหว่างสองฐาน ----------
    # BOLD mirror ข้อมูลจาก GenBank จำนวนมาก ถ้าไม่ตัดจะนับซ้ำ
    # กติกา: เก็บฝั่ง GenBank (metadata ครบกว่า) แต่ยก bin_uri จาก BOLD มาผูก
    def nover(s):
        return s.fillna("").astype(str).str.replace(r"\.\d+$", "", regex=True)

    if len(gb_std) and len(bd_std):
        gb_acc_set = set(nover(gb_std["gb_acc"])) - {""}
        bd_std["_acc"] = nover(bd_std["gb_acc"])
        bin_lookup = (bd_std[bd_std["_acc"].ne("") & bd_std["bin_uri"].notna()]
                      .drop_duplicates("_acc").set_index("_acc")["bin_uri"])
        gb_std["_acc"] = nover(gb_std["gb_acc"])
        gb_std["bin_uri"] = gb_std["_acc"].map(bin_lookup)
        is_dupe = bd_std["_acc"].isin(gb_acc_set) & bd_std["_acc"].ne("")
        n_dupe = int(is_dupe.sum())
        merged = pd.concat([gb_std.drop(columns="_acc"),
                            bd_std[~is_dupe].drop(columns="_acc")],
                           ignore_index=True)
    else:
        n_dupe = 0
        merged = pd.concat([d for d in [gb_std, bd_std] if len(d)], ignore_index=True)

    pd.DataFrame([{"metric": "genbank_records", "value": len(gb_std)},
                  {"metric": "bold_records", "value": len(bd_std)},
                  {"metric": "bold_dropped_as_duplicate", "value": n_dupe},
                  {"metric": "merged_records", "value": len(merged)}]
                 ).to_csv(os.path.join(cfg.DIR_OUT, "dedup_report.csv"), index=False)
    print(f"รวม: {len(gb_std)} + {len(bd_std)} - ซ้ำ {n_dupe} = {len(merged)}")

    # ---------- จำแนก marker ----------
    merged["marker_list"] = [classify_marker(t, l) for t, l in
                             zip(merged["marker_text"], merged["length_bp"])]
    merged["row_uid"] = range(len(merged))
    rec = merged.explode("marker_list").rename(columns={"marker_list": "marker"})

    # mitogenome มี marker ครบทุกตัวในเรคคอร์ดเดียว
    # ถ้านับเป็น 1 ลำดับ ความครอบคลุมจะต่ำกว่าความจริงมาก
    # จีโนมไมโทคอนเดรียบางส่วนที่ยาวพอ ถือว่าครอบคลุมทุกมาร์กเกอร์เช่นเดียวกับทั้งวง
    long_partial = ((rec["marker"] == "MITO_PARTIAL")
                    & (rec["length_bp"].fillna(0) >= cfg.MITO_FULL_MIN))
    n_promoted = int(long_partial.sum())
    rec.loc[long_partial, "marker"] = "MITOGENOME"

    mito = rec[rec["marker"] == "MITOGENOME"].drop(columns="marker")
    if len(mito):
        mito = mito.merge(pd.DataFrame({"marker": cfg.MARKERS_ALL}), how="cross")
        mito["from_mitogenome"] = True
    rec = rec[rec["marker"] != "MITOGENOME"].copy()
    rec["from_mitogenome"] = False
    rec = pd.concat([rec, mito], ignore_index=True) if len(mito) else rec

    # ลำดับไมโทคอนเดรียบางส่วนที่สั้นกว่าเกณฑ์ ยังระบุมาร์กเกอร์ไม่ได้
    # เก็บแยกไว้รายงาน ไม่นับเป็นความครอบคลุมของมาร์กเกอร์ใด
    mp = rec[rec["marker"] == "MITO_PARTIAL"]
    if len(mp) or n_promoted:
        print(f"\n  ลำดับไมโทคอนเดรียบางส่วน: ยาวพอจึงนับเป็นทุกมาร์กเกอร์ {n_promoted:,} | "
              f"สั้นเกินไปจึงเก็บแยก {len(mp):,}")
        if len(mp):
            (mp.groupby("accepted_name")
               .agg(n=("record_id", "size"),
                    median_len=("length_bp", "median"))
               .reset_index().sort_values("n", ascending=False)
               .to_csv(os.path.join(cfg.DIR_OUT, "mito_partial_by_species.csv"),
                       index=False, encoding="utf-8-sig"))
            print(f"    รายชนิดอยู่ใน out/mito_partial_by_species.csv")
            print(f"    ความยาวมัธยฐาน {mp['length_bp'].median():,.0f} bp")

    # ---------- ธงคุณภาพ (มิติที่ 5) ----------
    rec["min_len_req"] = rec["marker"].map(cfg.MIN_LEN)
    rec["pass_length"] = rec["length_bp"].notna() & rec["min_len_req"].notna() & \
                         (rec["length_bp"] >= rec["min_len_req"])
    seq = rec["sequence"].fillna("")
    rec["n_ambiguous"] = seq.str.replace(r"[ACGTacgt\-]", "", regex=True).str.len()
    rec["ambig_prop"] = (rec["n_ambiguous"] / rec["length_bp"]).where(
                         rec["length_bp"].fillna(0) > 0)
    rec["pass_ambig"] = rec["ambig_prop"].isna() | (rec["ambig_prop"] <= cfg.MAX_AMBIG_PROP)
    # ตรวจ stop codon เฉพาะยีนที่แปลรหัส และเฉพาะเรคคอร์ดที่เป็นยีนเดี่ยว
    # ไม่ตรวจเรคคอร์ดที่มาจากจีโนมไมโทคอนเดรียทั้งวง เพราะลำดับนั้นมีทั้งยีน
    # ที่แปลรหัส rRNA และ tRNA ปนกัน จึงมี stop codon ในทุกกรอบโดยธรรมชาติ
    # ถ้าตรวจด้วย จะตั้งธงว่าเป็น NUMT ผิดทั้งหมด และทำให้ชนิดที่มีเฉพาะ
    # ข้อมูล mitogenome ตกเกณฑ์คุณภาพยกแผง
    coding = rec["marker"].isin(["COI", "CYTB", "ND1", "ND2"]) & (~rec["from_mitogenome"])
    rec["internal_stop"] = None
    rec.loc[coding, "internal_stop"] = [has_internal_stop(s) for s in
                                        rec.loc[coding, "sequence"].fillna("")]
    # ผลตรวจ stop codon เป็น "ธงเตือนให้ตรวจ" ไม่ใช่เกณฑ์ตัดออก
    # เพราะแยกไม่ได้ระหว่าง NUMT จริงกับลำดับที่ฝากมาพร้อมบริเวณที่ไม่แปลรหัส
    # (ยีน ND1 และ ND2 มักฝากมาพร้อม tRNA ขนาบข้าง ซึ่งมี stop เป็นธรรมดา)
    rec["orf_warning"] = rec["internal_stop"] == True
    rec["pass_qc"] = rec["pass_length"] & rec["pass_ambig"]

    out = os.path.join(cfg.DIR_OUT, "records_master.csv.gz")
    rec.drop(columns=["sequence"]).to_csv(out, index=False, compression="gzip")
    rec[["row_uid", "sequence"]].dropna().to_csv(
        os.path.join(cfg.DIR_OUT, "sequences.csv.gz"), index=False, compression="gzip")

    print("\nจำนวนตาม marker:")
    print(rec["marker"].value_counts().to_string())
    print(f"\nผ่าน QC {int(rec.pass_qc.sum())} / {len(rec)} "
          f"({100*rec.pass_qc.mean():.1f}%)")
    nstop = int(rec["orf_warning"].sum())
    if nstop:
        print(f"  ! ธงเตือน: ไม่พบกรอบการอ่านที่สะอาดยาวพอ {nstop:,} เรคคอร์ด "
              f"(อาจเป็น NUMT — เป็นธงเตือน ไม่ได้ตัดออกจาก QC)")
        (rec[rec["orf_warning"]].groupby(["accepted_name", "marker"]).size()
            .reset_index(name="n").sort_values("n", ascending=False)
            .to_csv(os.path.join(cfg.DIR_OUT, "orf_warnings.csv"),
                    index=False, encoding="utf-8-sig"))
        print(f"    รายละเอียด out/orf_warnings.csv")

    # ตารางแยกประเภทเรคคอร์ดที่ไม่ใช่มาร์กเกอร์เป้าหมาย สำหรับบทที่ 4
    from lib.util import REPORT_CATEGORIES
    nontarget = ["MITO_PARTIAL", "MITO_OTHER_GENE", "CONTROL_REGION",
                 "UCE", "NUCLEAR_MARKER", "NUCLEAR_OR_GENOMIC", "UNCLASSIFIED"]
    comp = (rec[rec["marker"].isin(nontarget)]
              .groupby("marker").size().reset_index(name="n"))
    if len(comp):
        tot_all = len(rec)
        comp["pct_of_all"] = (100 * comp.n / tot_all).round(1)
        comp = comp.sort_values("n", ascending=False)
        comp.to_csv(os.path.join(cfg.DIR_OUT, "nontarget_composition.csv"),
                    index=False, encoding="utf-8-sig")
        print("\n  แยกประเภทเรคคอร์ดที่ไม่ใช่มาร์กเกอร์เป้าหมาย "
              "(ใช้ทำตารางในบทที่ 4):")
        LABEL = {"UCE": "UCE / ultraconserved element",
                 "NUCLEAR_MARKER": "ยีนนิวเคลียสมาตรฐาน (RAG1, POMC, TYR, BDNF ฯลฯ)",
                 "MITO_OTHER_GENE": "ยีนไมโทคอนเดรียนอกขอบเขต (ND3-ND6, COII, COIII, tRNA)",
                 "CONTROL_REGION": "D-loop / control region",
                 "MITO_PARTIAL": "จีโนมไมโทคอนเดรียบางส่วน ระบุยีนไม่ได้",
                 "NUCLEAR_OR_GENOMIC": "ข้อมูลระดับจีโนมนิวเคลียส",
                 "UNCLASSIFIED": "ยังจำแนกไม่ได้"}
        for _, r in comp.iterrows():
            print(f"    {LABEL.get(r.marker, r.marker):<52} {r.n:>7,}  ({r.pct_of_all:4.1f}%)")
        print(f"    บันทึกที่ out/nontarget_composition.csv")

    unc = merged[merged["marker_list"].map(lambda L: "UNCLASSIFIED" in L)]
    unc_summary = unc["marker_text"].value_counts().head(100).reset_index()
    unc_summary.columns = ["definition", "n"]
    unc_summary.to_csv(os.path.join(cfg.DIR_OUT, "unclassified_definitions.csv"),
                       index=False, encoding="utf-8-sig")
    print(f"\n>>> จำแนกไม่ได้ {len(unc)} เรคคอร์ด — เปิด "
          f"out/unclassified_definitions.csv ตรวจด้วยตา")
    print(">>> ถ้าพบรูปแบบที่ควรจำแนกได้ ให้เพิ่ม pattern ใน lib/util.py "
          "แล้วรันขั้นที่ 3 ใหม่ (ไม่ต้องดึงข้อมูลใหม่ เพราะ cache ยังอยู่)")

if __name__ == "__main__":
    main()
