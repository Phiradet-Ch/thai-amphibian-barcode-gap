# -*- coding: utf-8 -*-
"""ขั้นที่ 4 — ตัวชี้วัดความสมบูรณ์ D1–D6 ดัชนี BRI และคะแนนลำดับความสำคัญ

รายงานผลคู่ขนานสองชุดตามข้อ 3.4.4 ของโครงร่าง
  ชุดหลัก  = asw_occurrence == 'Natural Resident'
  ชุดขยาย  = ทุกชนิดใน checklist

D7 (อำนาจจำแนก) ต้องรอผลจากระยะที่ 4 จึงจะเติมได้
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd, numpy as np
import config as cfg

# แคชไฟล์ D7 ไว้ เพราะ bri_table ถูกเรียกหลายรอบสำหรับชุดน้ำหนักต่าง ๆ
_D7_CACHE = None

# pandas 2.2 ขึ้นไปต้องใช้ include_groups=False ส่วนเวอร์ชันเก่ายังไม่รู้จักพารามิเตอร์นี้
def gapply(gb, fn):
    try:
        return gb.apply(fn, include_groups=False)
    except TypeError:
        return gb.apply(fn)

IUCN_W = {"CR":1.0, "EN":0.9, "VU":0.75, "NT":0.55, "DD":0.7, "LC":0.3, "NE":0.6}

def per_species(checklist, rec):
    grid = checklist[["accepted_name"]].merge(
        pd.DataFrame({"marker": cfg.MARKERS_ALL}), how="cross")
    r = rec[rec["marker"].isin(cfg.MARKERS_ALL)]
    agg = (r.groupby(["accepted_name", "marker"])
             .agg(n_seq=("record_id", "size"),
                  n_seq_qc=("pass_qc", "sum"),
                  n_thai=("from_thailand", "sum"),
                  n_thai_qc=("from_thailand", lambda s: 0),  # แทนที่ด้านล่าง
                  n_voucher=("has_voucher", "sum"),
                  n_coords=("lat", lambda s: s.notna().sum()),
                  n_from_mito=("from_mitogenome", "sum"),
                  n_bins=("bin_uri", lambda s: s.dropna().nunique()),
                  median_len=("length_bp", "median"))
             .reset_index())
    # ------------------------------------------------------------------
    # ความสอดคล้องสองทางของหน่วยจัดกลุ่มเชิงโมเลกุล
    #
    # การนับว่าชนิดหนึ่ง "สอดคล้อง" เพราะมีหน่วยจัดกลุ่มเพียงหน่วยเดียว
    # เป็นเงื่อนไขทางเดียว ซึ่งไม่ได้ตรวจว่าหน่วยนั้นมีชนิดอื่นปนอยู่หรือไม่
    # ชนิดที่ใช้หน่วยร่วมกับชนิดอื่นคือกรณีที่บาร์โค้ดแยกชนิดไม่ออก
    # ซึ่งเป็นความล้มเหลวที่มิติที่ 6 ตั้งใจจะวัดโดยตรง จึงต้องได้คะแนนศูนย์
    #
    # ต้องคำนวณจาก records_master มิใช่จาก bold_records
    # เพราะหน่วยจัดกลุ่มจำนวนมากถูกผูกกับเรคคอร์ดของ GenBank ผ่านเลขทะเบียน
    # การใช้ไฟล์ BOLD ลำพังจะเห็นชนิดน้อยกว่าความจริง
    # ------------------------------------------------------------------
    _b = rec[rec["bin_uri"].notna() & (rec["bin_uri"].astype(str).str.strip() != "")]
    _sp_per_bin = _b.groupby("bin_uri")["accepted_name"].nunique()
    _shared = set(_sp_per_bin[_sp_per_bin > 1].index)
    _shared_tbl = (_b.assign(_s=_b["bin_uri"].isin(_shared))
                     .groupby("accepted_name")["_s"]
                     .apply(lambda x: int(x.sum()))
                     .rename("n_shared_bins").reset_index())

    thai_qc = (r.assign(_x=r["from_thailand"].fillna(False) & r["pass_qc"].fillna(False))
                 .groupby(["accepted_name", "marker"])["_x"].sum().reset_index())
    agg = agg.drop(columns="n_thai_qc").merge(thai_qc, on=["accepted_name","marker"],
                                              how="left").rename(columns={"_x":"n_thai_qc"})
    m = grid.merge(agg, on=["accepted_name","marker"], how="left")
    for c in [c for c in m.columns if c.startswith("n_")]:
        m[c] = m[c].fillna(0).astype(int)
    m = m.merge(_shared_tbl, on="accepted_name", how="left")
    m["n_shared_bins"] = m["n_shared_bins"].fillna(0).astype(int)
    return m.merge(checklist, on="accepted_name", how="left")

def coverage_table(psm):
    return (gapply(psm.groupby("marker"), lambda g: pd.Series({
                  "n_species":     len(g),
                  "pct_any":       100*(g.n_seq >= 1).mean(),
                  "pct_qc":        100*(g.n_seq_qc >= 1).mean(),
                  "pct_thai_qc":   100*(g.n_thai_qc >= 1).mean(),
                  "pct_depth3":    100*(g.n_seq_qc >= 3).mean(),
                  "pct_depth5":    100*(g.n_seq_qc >= 5).mean(),
                  "median_n_seq":  g.n_seq.median(),
                  "total_seq":     g.n_seq.sum()}))
              .reset_index().sort_values("pct_any", ascending=False))

def bri_table(psm, weights):
    core_cnt = (psm[psm.marker.isin(cfg.MARKERS_CORE)]
                  .groupby("accepted_name")["n_seq"]
                  .apply(lambda x: int((x >= 1).sum()))
                  .rename("core_present").reset_index())
    psm = psm.merge(core_cnt, on="accepted_name", how="left")
    psm["core_present"] = psm["core_present"].fillna(0).astype(int)

    s = (psm.groupby(["accepted_name","family","order_name","endemic_th","iucn",
                      "asw_occurrence"], dropna=False)
           .agg(markers_present=("n_seq", lambda x:(x>=1).sum()),
                core_markers_present=("core_present", "max"),
                total_seq=("n_seq","sum"), total_seq_qc=("n_seq_qc","sum"),
                total_thai=("n_thai","sum"), total_voucher=("n_voucher","sum"),
                total_coords=("n_coords","sum"), max_bins=("n_bins","max"),
                n_shared_bins=("n_shared_bins", "max"))
           .reset_index())
    s["D1_coverage"] = (s.markers_present > 0).astype(float)
    s["D2_depth"]    = np.minimum(s.total_seq_qc / 5, 1.0)

    # ------------------------------------------------------------------
    # นิยามทางเลือกของ D1 และ D2 สำหรับเปรียบเทียบ
    #
    # นิยามเดิมมีปัญหาเชิงโครงสร้าง คือ D1 เป็น 1 สำหรับทุกชนิดที่มีลำดับ
    # อย่างน้อยหนึ่งมาร์กเกอร์ และ D2 อิ่มตัวเป็น 1 ตั้งแต่มีลำดับครบห้า
    # สองมิตินี้รวมกันมีน้ำหนัก 0.45 หรือ 45% ของดัชนี
    # ผลคือเกือบครึ่งของดัชนีเป็นค่าคงที่สำหรับชนิดที่มีข้อมูล
    # ค่า BRI จึงกองอยู่ในช่วงแคบและแยกชนิดออกจากกันได้ไม่ดี
    #
    # นิยามทางเลือกแก้ที่ตัวมิติ ไม่ใช่ที่เกณฑ์แบ่งชั้น
    #   D1 = สัดส่วนมาร์กเกอร์หลักที่มีข้อมูล (0, 0.25, 0.5, 0.75, 1)
    #        ชนิดที่มีเฉพาะ 16S ย่อมพร้อมน้อยกว่าชนิดที่มีครบทั้งสี่
    #   D2 = ความลึกแบบลอการิทึม ยังแยกได้ต่อไปจนถึงราว 20 ลำดับ
    #        แทนการอิ่มตัวตั้งแต่ลำดับที่ห้า
    # ------------------------------------------------------------------
    n_core = len(cfg.MARKERS_CORE)
    s["D1_alt"] = (s.core_markers_present / n_core).clip(0, 1)
    s["D2_alt"] = (np.log1p(s.total_seq_qc) / np.log1p(20)).clip(0, 1)

    s["D3_local"]    = np.where(s.total_seq > 0, s.total_thai / s.total_seq.replace(0,np.nan), 0)
    s["D4_voucher"]  = np.where(s.total_seq > 0, s.total_voucher / s.total_seq.replace(0,np.nan), 0)
    s["D5_quality"]  = np.where(s.total_seq > 0, s.total_seq_qc / s.total_seq.replace(0,np.nan), 0)
    # นิยามสองทาง ชนิดจะได้คะแนนเต็มก็ต่อเมื่อมีหน่วยจัดกลุ่มเดียว
    # **และ** หน่วยนั้นไม่มีชนิดอื่นปนอยู่
    s["D6_taxonomy"] = np.select(
        [(s.max_bins == 1) & (s.n_shared_bins == 0), s.max_bins == 0],
        [1.0, 0.5], default=0.0)
    # บันทึกความหมายของ D6 ไว้ให้ชัด เพราะค่า 0.5 หมายถึง "ไม่มีข้อมูล BIN"
    # ไม่ใช่ "ความน่าเชื่อถือปานกลาง" ซึ่งเป็นคนละเรื่องกันโดยสิ้นเชิง
    #
    # สี่หมวดที่แยกไว้ สองหมวดหลังได้คะแนนศูนย์เท่ากัน แต่ล้มเหลวคนละแบบ
    #   หลายหน่วย ไม่ปนชนิดอื่น = ชื่อเดียวครอบคลุมความหลากหลายมากกว่าหนึ่งกลุ่ม
    #   ใช้หน่วยร่วมกับชนิดอื่น = บาร์โค้ดแยกชนิดนี้จากชนิดอื่นไม่ออก
    # ทั้งสองแบบทำให้ระบุชนิดด้วยบาร์โค้ดไม่ได้เท่ากัน จึงให้คะแนนเท่ากัน
    # แต่ต้องรายงานแยก เพราะนำไปสู่ข้อเสนอแนะคนละอย่าง
    s["D6_meaning"] = np.select(
        [(s.max_bins == 1) & (s.n_shared_bins == 0),
         s.max_bins == 0,
         (s.max_bins == 1) & (s.n_shared_bins > 0),
         (s.max_bins > 1) & (s.n_shared_bins == 0)],
        ["หน่วยเดียว สอดคล้องสองทาง",
         "ไม่มีข้อมูลหน่วยจัดกลุ่ม",
         "หน่วยเดียว แต่ใช้ร่วมกับชนิดอื่น",
         "หลายหน่วย ไม่ปนชนิดอื่น"],
        default="ทั้งแตกหลายหน่วยและปนกับชนิดอื่น")
    # จำนวน BIN ขึ้นกับจำนวนตัวอย่างที่มีคนศึกษาด้วย ไม่ใช่แค่ความหลากหลายจริง
    # จึงรายงานอัตราส่วนไว้ประกอบ เพื่อไม่ให้ตีความชนิดที่มีลำดับมากผิดไป
    s["bins_per_100_seq"] = np.where(
        s.total_seq > 0, (100 * s.max_bins / s.total_seq).round(2), np.nan)
    s[["D3_local","D4_voucher","D5_quality"]] = s[["D3_local","D4_voucher","D5_quality"]].fillna(0)
    # ------------------------------------------------------------------
    # ถ้ามิติใดไม่มีข้อมูลรองรับเลย ให้ตัดออกแล้วปรับน้ำหนักที่เหลือให้รวมเป็น 1
    # แทนการปล่อยให้มิตินั้นเป็นค่าคงที่ ซึ่งจะบวกคะแนนเท่ากันให้ทุกชนิด
    # โดยไม่ได้วัดอะไรเลย และทำให้ BRI ดูสูงกว่าความเป็นจริงอย่างเป็นระบบ
    # กรณีที่พบบ่อยคือ D6 ซึ่งต้องใช้ข้อมูล BIN จาก BOLD
    # ------------------------------------------------------------------
    # ------------------------------------------------------------------
    # เติมมิติที่ 7 ถ้ามีไฟล์ผลจากระยะที่ 3-4
    # ชนิดที่ไม่มีค่า D7 คือชนิดที่ไม่มีลำดับพอจะทดสอบการระบุชนิดได้
    # ปล่อยเป็นค่าว่าง ไม่ใส่ 0 แล้วปรับน้ำหนักรายชนิด (ดูเหตุผลในบล็อกด้านล่าง)
    # บันทึกแยกใน D7_tested เพื่อแยกจากชนิดที่ทดสอบแล้วระบุไม่ได้ [ฑ291 แก้ความเห็นเท่านั้น]
    # ------------------------------------------------------------------
    w7 = float(getattr(cfg, "D7_WEIGHT", 0.0))
    global _D7_CACHE
    p_d7 = None
    for cand in (os.path.join(cfg.DIR_OUT, "d7_by_species_merged.csv"),
                 os.path.join(cfg.BASE, "data", "d7_by_species_merged.csv")):
        if os.path.exists(cand):
            p_d7 = cand; break
    if p_d7 and w7 > 0:
        if _D7_CACHE is None:
            _D7_CACHE = (pd.read_csv(p_d7), True)
        else:
            _D7_CACHE = (_D7_CACHE[0], False)
        d7, first = _D7_CACHE[0], _D7_CACHE[1]
        want_col = str(getattr(cfg, "D7_SOURCE", "D7_best"))
        col = next((c for c in (want_col, "D7_best", "D7_discrimination")
                    if c in d7.columns), None)
        if col is None:
            raise SystemExit(f"!! {os.path.basename(p_d7)} ไม่มีคอลัมน์ที่ใช้ได้")
        if first and col != want_col:
            print(f"    ! ไม่พบคอลัมน์ {want_col} ใช้ {col} แทน")
        m7 = dict(zip(d7["accepted_name"].astype(str).str.strip(), d7[col]))
        s["D7_discrimination"] = s["accepted_name"].astype(str).str.strip().map(m7)
        s["D7_tested"] = s["D7_discrimination"].notna()
        n_t = int(s["D7_tested"].sum())
        if first:
            print(f"\n  เติมมิติที่ 7 จาก {os.path.basename(p_d7)} "
                  f"คอลัมน์ {col}: ทดสอบได้ {n_t}/{len(s)} ชนิด")
        # ชนิดที่ทดสอบไม่ได้ ปล่อยเป็นค่าว่าง ไม่ใส่ 0
        # เพราะ "ไม่มีข้อมูลพอจะทดสอบ" ถูกวัดไปแล้วโดยมิติที่ 1 และ 2
        # การใส่ 0 อีกครั้งเท่ากับลงโทษความไม่มีข้อมูลซ้ำสามรอบในดัชนีเดียว
        # และเป็นความผิดพลาดแบบเดียวกับที่พบในมิติที่ 6 ซึ่งค่ากลางหมายถึง
        # "ไม่รู้" มิใช่ "ก้ำกึ่ง"
        if first:
            print(f"    ชนิดที่ทดสอบไม่ได้ปล่อยเป็นค่าว่าง แล้วปรับน้ำหนักรายชนิด")
        # ปรับน้ำหนักหกมิติเดิมตามสัดส่วนเดิม แล้วเติมมิติที่ 7
        scale = 1.0 - w7
        weights = {k: v * scale for k, v in weights.items()}
        weights["D7_discrimination"] = w7
        if first:
            print(f"    น้ำหนักมิติที่ 7 = {w7:.2f} "
                  f"หกมิติเดิมถูกปรับด้วยตัวคูณ {scale:.2f}")
    elif p_d7 and w7 <= 0:
        print(f"\n  พบไฟล์ D7 แต่ D7_WEIGHT = 0 จึงไม่ใช้มิติที่ 7")

    dims = list(weights)
    usable, dropped = [], []
    for d in dims:
        if s[d].nunique(dropna=True) <= 1:
            dropped.append(d)
        else:
            usable.append(d)
    if dropped:
        tot = sum(weights[d] for d in usable)
        w = {d: weights[d] / tot for d in usable}
        print(f"\n  ! มิติที่ไม่มีข้อมูลรองรับ (ค่าคงที่ทุกชนิด): {', '.join(dropped)}")
        print(f"    ตัดออกจากดัชนี BRI แล้วปรับน้ำหนักที่เหลือให้รวมเป็น 1")
        for d in usable:
            print(f"      {d:<14} {weights[d]:.2f} -> {w[d]:.3f}")
        if "D6_taxonomy" in dropped:
            print("    หมายเหตุ D6 ต้องใช้ข้อมูล BIN จาก BOLD "
                  "ถ้ายังไม่ได้นำเข้า ค่า BRI นี้ยังไม่สมบูรณ์")
    else:
        w = weights
        usable = dims
    # ------------------------------------------------------------------
    # คำนวณ BRI โดยปรับน้ำหนักรายชนิด
    # มิติที่ไม่มีข้อมูลสำหรับชนิดใด จะถูกตัดออกเฉพาะชนิดนั้น
    # แล้วน้ำหนักของมิติที่เหลือถูกปรับให้รวมเป็น 1
    # เป็นกลไกเดียวกับที่ใช้ตัดมิติที่เป็นค่าคงที่ทั้งชุด จึงไม่เกิดนิยามสองแบบ
    # ------------------------------------------------------------------
    W = np.array([w[d] for d in usable])
    V = s[usable].to_numpy(dtype=float)
    mask = ~np.isnan(V)
    wsum = (mask * W).sum(axis=1)
    contrib = np.where(mask, V, 0.0) * W
    s["BRI"] = np.where(wsum > 0, contrib.sum(axis=1) / wsum, np.nan)
    s["bri_dims_used"] = [",".join([d for d, m in zip(usable, row) if m])
                          for row in mask]
    s["bri_n_dims"] = mask.sum(axis=1)
    n_partial = int((s.bri_n_dims < len(usable)).sum())
    if n_partial and _D7_CACHE is not None and _D7_CACHE[1]:
        print(f"    ชนิดที่คำนวณจากมิติไม่ครบ {n_partial} ชนิด "
              f"(ปรับน้ำหนักเฉพาะชนิดนั้น)")

    # BRI ฉบับนิยามทางเลือก ใช้น้ำหนักชุดเดียวกัน ต่างเฉพาะนิยาม D1 และ D2
    alt_cols = [("D1_alt" if d == "D1_coverage" else
                 "D2_alt" if d == "D2_depth" else d) for d in usable]
    Va = s[alt_cols].to_numpy(dtype=float)
    ma = ~np.isnan(Va)
    wa = (ma * W).sum(axis=1)
    ca = np.where(ma, Va, 0.0) * W
    s["BRI_alt"] = np.where(wa > 0, ca.sum(axis=1) / wa, np.nan)
    s["BRI_original"] = s["BRI"]

    # เลือกนิยามที่ใช้เป็นหลักตามค่าใน config
    use_alt = str(getattr(cfg, "BRI_DEFINITION", "original")).lower() == "alt"
    # เก็บค่าของนิยามเดิมไว้เสมอ ก่อนจะสลับค่าหลัก
    # มิฉะนั้นตารางเปรียบเทียบสองนิยามจะเทียบค่าเดียวกันกับตัวเอง
    # แล้วได้ผลเหมือนกันเป๊ะ ซึ่งดูเหมือนข้อมูลบอกว่าสองนิยามไม่ต่างกัน
    s["BRI_original"] = s["BRI"]
    if use_alt:
        s["BRI"] = s["BRI_alt"]
    s["bri_definition"] = "alt" if use_alt else "original"
    s["BRI_class"] = np.select(
        [s.total_seq == 0, s.BRI >= 0.70, s.BRI >= 0.40],
        ["Absent", "Barcode-ready", "Partially covered"], default="Data-deficient")
    # การจัดชั้นของนิยามเดิม คำนวณจาก BRI_original เสมอ
    # มิฉะนั้นเมื่อสลับนิยามหลักแล้ว ตารางเปรียบเทียบจะเทียบค่ากับตัวเอง
    s["BRI_original_class"] = np.select(
        [s.total_seq == 0, s.BRI_original >= 0.70, s.BRI_original >= 0.40],
        ["Absent", "Barcode-ready", "Partially covered"], default="Data-deficient")
    s["BRI_alt_class"] = np.select(
        [s.total_seq == 0, s.BRI_alt >= 0.70, s.BRI_alt >= 0.40],
        ["Absent", "Barcode-ready", "Partially covered"], default="Data-deficient")

    # ------------------------------------------------------------------
    # การจัดชั้นแบบอิงเกณฑ์ตรง ไม่ผ่านการตัดค่าดัชนี
    #
    # เกิดจากปัญหาว่าเส้นแบ่ง 0.70 และ 0.40 เป็นค่าที่กำหนดขึ้นเพื่อสื่อสาร
    # ไม่ได้มาจากธรรมชาติของข้อมูล เมื่อค่าดัชนีกระจุกใกล้เส้น
    # จำนวนในแต่ละชั้นจึงอ่อนไหวต่อการขยับเกณฑ์เพียงเล็กน้อย
    #
    # การจัดชั้นชุดนี้ใช้เงื่อนไขที่ตีความได้โดยตรงแทน จึงไม่มีเส้นแบ่งให้ขยับ
    # ใช้เป็นการตรวจสอบความคงทนควบคู่กับการจัดชั้นจากดัชนี
    #   Absent            ไม่มีลำดับของมาร์กเกอร์เป้าหมายเลย
    #   Data-deficient    มีมาร์กเกอร์หลักน้อยกว่า 2 ตำแหน่ง หรือลำดับผ่าน QC น้อยกว่า 3
    #   Barcode-ready     มีมาร์กเกอร์หลักตั้งแต่ 3 ตำแหน่ง และลำดับผ่าน QC ตั้งแต่ 5
    #                     และมีลำดับจากตัวอย่างในไทยอย่างน้อยหนึ่งลำดับ
    #                     และไม่พบความไม่สอดคล้องของ BIN
    #   Partially covered นอกเหนือจากนั้น
    # ------------------------------------------------------------------
    ready = ((s.core_markers_present >= 3) & (s.total_seq_qc >= 5)
             & (s.total_thai >= 1)
             & (s.max_bins <= 1) & (s.n_shared_bins == 0))
    deficient = (s.total_seq > 0) & ((s.core_markers_present < 2) | (s.total_seq_qc < 3))
    s["criteria_class"] = np.select(
        [s.total_seq == 0, deficient, ready],
        ["Absent", "Data-deficient", "Barcode-ready"], default="Partially covered")
    s["w_gap"]     = 1 - s.BRI
    s["w_iucn"]    = s.iucn.map(IUCN_W).fillna(0.5)
    s["w_endemic"] = np.where(s.endemic_th.astype(str).str.lower().isin(["true","1"]), 1.0, 0.4)
    # ความไม่แน่นอนทางอนุกรมวิธานรวมทั้งสองแบบ คือแตกหลายหน่วย
    # และใช้หน่วยร่วมกับชนิดอื่น ทั้งสองแบบต้องการการทบทวนเหมือนกัน
    s["w_taxo"]    = np.where((s.max_bins > 1) | (s.n_shared_bins > 0), 1.0, 0.3)
    s["priority"]  = .40*s.w_gap + .25*s.w_iucn + .20*s.w_endemic + .15*s.w_taxo
    return s.sort_values("priority", ascending=False)

def run(label, checklist, rec):
    print(f"\n{'='*62}\n### {label}: {len(checklist)} ชนิด\n{'='*62}")
    psm = per_species(checklist, rec)
    cov = coverage_table(psm)
    bri = bri_table(psm, cfg.BRI_WEIGHTS)

    tag = label
    cov.to_csv(os.path.join(cfg.DIR_OUT, f"table1_coverage_{tag}.csv"), index=False)
    (gapply(psm[psm.marker.isin(cfg.MARKERS_CORE)].groupby(["family","marker"]),
            lambda g: pd.Series({"n_species":len(g),
                                 "pct_any":100*(g.n_seq>=1).mean(),
                                 "pct_thai_qc":100*(g.n_thai_qc>=1).mean()}))
        .reset_index()
        .pivot(index="family", columns="marker", values=["pct_any","pct_thai_qc"])
        .round(1).to_csv(os.path.join(cfg.DIR_OUT, f"table2_by_family_{tag}.csv")))
    bri[bri.BRI_class=="Absent"][["accepted_name","family","order_name","iucn","endemic_th"]] \
        .to_csv(os.path.join(cfg.DIR_OUT, f"table3_absent_{tag}.csv"), index=False)
    bri[bri.max_bins>1][["accepted_name","family","max_bins","total_seq"]] \
        .to_csv(os.path.join(cfg.DIR_OUT, f"table4_bin_discordance_{tag}.csv"), index=False)
    bri.head(50)[["accepted_name","family","iucn","endemic_th","BRI","BRI_class","priority"]] \
        .to_csv(os.path.join(cfg.DIR_OUT, f"table5_priority_{tag}.csv"), index=False)
    bri.to_csv(os.path.join(cfg.DIR_OUT, f"species_bri_{tag}.csv"), index=False)

    # ------------------------------------------------------------------
    # เกณฑ์เชิงปฏิบัติที่ตีความได้โดยตรง ไม่ต้องพึ่งค่าดัชนีหรือเส้นแบ่งใด
    # มีไว้รายงานควบคู่กับ BRI เพราะผู้อ่านเข้าใจได้ทันทีว่าหมายถึงอะไร
    # และไม่ขึ้นกับการเลือกน้ำหนักหรือเกณฑ์แบ่งชั้น
    # ------------------------------------------------------------------
    def n_with(mask_fn, label):
        n = int(sum(mask_fn(g) for _, g in psm.groupby("accepted_name")))
        return {"เกณฑ์": label, "จำนวนชนิด": n,
                "ร้อยละ": round(100 * n / len(checklist), 1)}

    def has(g, marker, col="n_seq_qc", k=1):
        v = g[g.marker == marker][col]
        return bool(len(v)) and int(v.iloc[0]) >= k

    crit = [
        n_with(lambda g: has(g, "COI"), "มีลำดับ COI ที่ผ่าน QC อย่างน้อย 1"),
        n_with(lambda g: has(g, "16S"), "มีลำดับ 16S ที่ผ่าน QC อย่างน้อย 1"),
        n_with(lambda g: has(g, "COI") or has(g, "16S"),
               "มี COI หรือ 16S ที่ผ่าน QC อย่างน้อย 1"),
        n_with(lambda g: has(g, "COI") and has(g, "16S"),
               "มีทั้ง COI และ 16S ที่ผ่าน QC"),
        n_with(lambda g: all(has(g, m) for m in cfg.MARKERS_CORE),
               "มีครบทั้งสี่มาร์กเกอร์หลักที่ผ่าน QC"),
        n_with(lambda g: has(g, "COI", "n_thai_qc") or has(g, "16S", "n_thai_qc"),
               "มี COI หรือ 16S จากตัวอย่างในไทยที่ผ่าน QC"),
        n_with(lambda g: has(g, "COI", "n_thai_qc", 3) or has(g, "16S", "n_thai_qc", 3),
               "มี COI หรือ 16S จากตัวอย่างในไทยตั้งแต่ 3 ลำดับ"),
    ]
    cdf = pd.DataFrame(crit)
    cdf.to_csv(os.path.join(cfg.DIR_OUT, f"operational_criteria_{tag}.csv"),
               index=False, encoding="utf-8-sig")
    print("\nเกณฑ์เชิงปฏิบัติ (ตีความได้โดยไม่ต้องพึ่งดัชนี):")
    print(cdf.to_string(index=False))
    psm.to_csv(os.path.join(cfg.DIR_OUT, f"per_species_marker_{tag}.csv.gz"),
               index=False, compression="gzip")

    print("\nความครอบคลุมรายมาร์กเกอร์ (%):")
    print(cov[["marker","pct_any","pct_qc","pct_thai_qc","pct_depth3","total_seq"]]
          .round(1).to_string(index=False))
    print(f"\nนิยาม D1/D2 ที่ใช้เป็นหลัก: {bri.bri_definition.iloc[0]}")
    print("การจัดชั้น BRI:")
    order = ["Barcode-ready", "Partially covered", "Data-deficient", "Absent"]
    tab = pd.DataFrame({
        "นิยามเดิม": bri.BRI_original_class.value_counts(),
        "นิยามทางเลือก": bri.BRI_alt_class.value_counts(),
        "อิงเกณฑ์ตรง": bri.criteria_class.value_counts()}).reindex(order).fillna(0).astype(int)
    print(tab.to_string())
    agree = 100 * (bri.BRI_alt_class == bri.criteria_class).mean()
    print(f"  นิยามทางเลือกกับการจัดชั้นอิงเกณฑ์ตรงให้ผลตรงกัน {agree:.1f}% ของชนิด")
    agree0 = 100 * (bri.BRI_original_class == bri.criteria_class).mean()
    print(f"  นิยามเดิมกับการจัดชั้นอิงเกณฑ์ตรงให้ผลตรงกัน {agree0:.1f}% ของชนิด")
    tot_seq, tot_thai = bri.total_seq.sum(), bri.total_thai.sum()
    pct = 100*tot_thai/tot_seq if tot_seq else 0
    print(f"\nลำดับที่มาจากตัวอย่างในไทย: {tot_thai}/{tot_seq} = {pct:.1f}%"
          f"   (สมมติฐาน H2 ตั้งไว้ < 50%) -> "
          f"{'สนับสนุน H2' if pct < 50 else 'ขัดแย้งกับ H2'}")
    return cov, bri

def main():
    checklist = pd.read_csv(cfg.CHECKLIST)
    rec = pd.read_csv(os.path.join(cfg.DIR_OUT, "records_master.csv.gz"))
    keep = ["accepted_name","family","order_name","endemic_th","iucn","asw_occurrence"]
    cl = checklist[[c for c in keep if c in checklist.columns]].copy()
    if "asw_occurrence" not in cl.columns:
        cl["asw_occurrence"] = "Natural Resident"

    core = cl[cl.asw_occurrence == "Natural Resident"]
    cov_c, bri_c = run("core", core, rec)
    cov_e, bri_e = run("extended", cl, rec)

    # ---------- การวิเคราะห์ความไว ----------
    print(f"\n{'='*62}\n### การวิเคราะห์ความไว\n{'='*62}")
    cmp = cov_c[["marker","pct_any"]].merge(cov_e[["marker","pct_any"]],
                on="marker", suffixes=("_core","_extended"))
    cmp["diff"] = (cmp.pct_any_extended - cmp.pct_any_core).round(1)
    print("\nความครอบคลุมสองชุดเทียบกัน:")
    print(cmp.round(1).to_string(index=False))
    oc = list(cov_c.sort_values("pct_any",ascending=False).marker)
    oe = list(cov_e.sort_values("pct_any",ascending=False).marker)
    if oc == oe:
        print(f"\nลำดับมาร์กเกอร์เหมือนกันทั้งสองชุด: ใช่ — ผลคงทน")
    else:
        moved = [m for m in oc if oc.index(m) != oe.index(m)]
        maxdiff = cmp["diff"].abs().max()
        print(f"\nลำดับมาร์กเกอร์ต่างกัน: {' , '.join(moved)}")
        print(f"  core     : {' > '.join(oc)}")
        print(f"  extended : {' > '.join(oe)}")
        print(f"  ส่วนต่างสูงสุด {maxdiff:.1f} จุดร้อยละ — "
              f"{'ต่างเล็กน้อย ตรวจว่ามีนัยสำคัญหรือไม่ก่อนรายงาน' if maxdiff < 3 else 'ต่างมาก ต้องรายงาน'}")
    cmp.to_csv(os.path.join(cfg.DIR_OUT, "sensitivity_core_vs_extended.csv"), index=False)

    rows = []
    for name, w in cfg.BRI_WEIGHT_VARIANTS.items():
        b = bri_table(per_species(cl, rec), w)
        rows.append({"weights": name, **b.BRI_class.value_counts().to_dict()})
    sw = pd.DataFrame(rows).fillna(0)
    sw.to_csv(os.path.join(cfg.DIR_OUT, "sensitivity_bri_weights.csv"), index=False)
    print("\nความไวต่อชุดน้ำหนัก BRI:")
    print(sw.to_string(index=False))

    # ---------- ความไวต่อเกณฑ์แบ่งชั้น ----------
    # เกณฑ์ 0.70 กับ 0.40 เป็นค่าที่กำหนดขึ้นเอง ไม่ได้มาจากธรรมชาติของข้อมูล
    # ถ้าชนิดจำนวนมากอยู่ใกล้เส้นแบ่ง การขยับเกณฑ์เล็กน้อยจะเปลี่ยนผลมาก
    # จึงต้องรายงานไว้ เพื่อไม่ให้ตีความจำนวนในแต่ละชั้นว่าเป็นค่าที่แน่นอน
    rows_t = []
    for hi, lo in [(0.60,0.35), (0.65,0.375), (0.70,0.40), (0.75,0.425), (0.80,0.45)]:
        cls = np.select([bri_e.total_seq == 0, bri_e.BRI >= hi, bri_e.BRI >= lo],
                        ["Absent", "Barcode-ready", "Partially covered"],
                        default="Data-deficient")
        c = pd.Series(cls).value_counts()
        rows_t.append({"hi": hi, "lo": lo,
                       "Barcode-ready": int(c.get("Barcode-ready", 0)),
                       "Partially covered": int(c.get("Partially covered", 0)),
                       "Data-deficient": int(c.get("Data-deficient", 0)),
                       "Absent": int(c.get("Absent", 0))})
    st = pd.DataFrame(rows_t)
    st.to_csv(os.path.join(cfg.DIR_OUT, "sensitivity_thresholds.csv"), index=False)
    print("\nความไวต่อเกณฑ์แบ่งชั้น (ชุดขยาย):")
    print(st.to_string(index=False))
    # ---------- เปรียบเทียบอำนาจแยกแยะของนิยาม D1/D2 สองแบบ ----------
    if "BRI_alt" in bri_e.columns:
        have = bri_e[bri_e.total_seq > 0]
        rows_c = []
        orig_col = "BRI_original" if "BRI_original" in have.columns else "BRI"
        for lab, col in [("นิยามเดิม", orig_col), ("นิยามทางเลือก", "BRI_alt")]:
            v = have[col]
            rows_c.append({"นิยาม": lab, "มัธยฐาน": round(v.median(), 3),
                           "ส่วนเบี่ยงเบน": round(v.std(), 3),
                           "พิสัยควอไทล์": round(v.quantile(.75) - v.quantile(.25), 3),
                           "ในช่วง 0.65-0.75": int(v.between(0.65, 0.75).sum()),
                           "ร้อยละ": round(100 * v.between(0.65, 0.75).mean(), 1)})
        cmp_bri = pd.DataFrame(rows_c)
        cmp_bri.to_csv(os.path.join(cfg.DIR_OUT, "bri_definition_comparison.csv"),
                       index=False, encoding="utf-8-sig")
        print("\nเปรียบเทียบนิยาม D1/D2 สองแบบ (เฉพาะชนิดที่มีข้อมูล):")
        print(cmp_bri.to_string(index=False))
        print("  นิยามเดิม     D1 = มีลำดับหรือไม่ (0/1) | D2 = อิ่มตัวที่ 5 ลำดับ")
        print("  นิยามทางเลือก D1 = สัดส่วนมาร์กเกอร์หลักที่มี | D2 = ลอการิทึมถึง 20 ลำดับ")
        if len(cmp_bri) == 2 and cmp_bri.iloc[1]["ส่วนเบี่ยงเบน"] > cmp_bri.iloc[0]["ส่วนเบี่ยงเบน"]:
            print("  -> นิยามทางเลือกกระจายกว้างกว่า แยกชนิดออกจากกันได้ดีกว่า")

    near = bri_e[(bri_e.BRI >= 0.65) & (bri_e.BRI < 0.75)]
    print(f"\n  ชนิดที่ค่า BRI อยู่ในช่วง 0.65-0.75 (ใกล้เส้นแบ่ง): {len(near)}")
    if len(near) > 0.1 * len(bri_e):
        print("  ! มีชนิดกระจุกใกล้เส้นแบ่งมาก ต้องรายงานค่า BRI แบบต่อเนื่องควบคู่")
        print("    ไม่ควรรายงานเฉพาะจำนวนในแต่ละชั้น")

    if not any("D7" in c for c in bri_e.columns):
        print(f"\n>>> D7 (อำนาจจำแนก) ยังว่าง — เติมหลังทำระยะที่ 3-4")
        print(f"    วาง out/d7_by_species_merged.csv จากระยะที่ 3 แล้วรันใหม่")
    print(f">>> ไฟล์ผลลัพธ์ทั้งหมดอยู่ใน {cfg.DIR_OUT}")

if __name__ == "__main__":
    main()
