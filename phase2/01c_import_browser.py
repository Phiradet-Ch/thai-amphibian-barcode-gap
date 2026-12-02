# -*- coding: utf-8 -*-
"""ขั้นที่ 1c — นำเข้าไฟล์ CSV ที่ได้จาก GENBANK_DOWNLOADER.html

ใช้เมื่อดึงข้อมูลด้วยเครื่องมือเบราว์เซอร์แทนการกด Send to ทีละก้อน
ผลลัพธ์เหมือน 01_fetch_genbank.py และ 01b_import_genbank.py ทุกประการ
"""
import os, sys, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd
import config as cfg
from lib.util import (normalise_taxon, is_thailand, has_real_voucher,
                      parse_latlon, log_row, build_name_index, match_taxon)

INDIR = cfg.DIR_DOWNLOADS
NEED = ["accession", "definition", "organism_raw", "length_bp"]

def load_overrides():
    """ตารางแก้ไขด้วยมือ — ผู้วิจัยเป็นคนตัดสิน ไม่ใช่โปรแกรมเดา"""
    p = os.path.join(cfg.BASE, "data", "name_overrides.csv")
    if not os.path.exists(p):
        return {}
    d = pd.read_csv(p, dtype=str, keep_default_na=False)
    out = {}
    for _, r in d.iterrows():
        k = str(r.get("genbank_organism", "")).strip()
        v = str(r.get("accepted_name", "")).strip()
        if k and v:
            out[k.lower()] = v
    print(f"  โหลดตารางแก้ไขด้วยมือ {len(out)} รายการ")
    return out

def main():
    files = sorted(glob.glob(os.path.join(INDIR, "*.csv")))
    if not files:
        raise SystemExit(
            f"!! ไม่พบไฟล์ .csv ใน {INDIR}\n"
            f"   เปิด GENBANK_DOWNLOADER.html ในเบราว์เซอร์ กดดึงข้อมูล\n"
            f"   แล้วกดบันทึกไฟล์ CSV มาวางไว้ที่นี่")

    parts = []
    for p in files:
        d = pd.read_csv(p, dtype=str, keep_default_na=False)
        missing = [c for c in NEED if c not in d.columns]
        if missing:
            print(f"!! ข้าม {os.path.basename(p)} เพราะขาดคอลัมน์ {missing}")
            continue
        print(f"  {os.path.basename(p):<32} {len(d):>7} แถว")
        log_row(os.path.join(cfg.DIR_LOGS, "import_browser.csv"),
                {"file": os.path.basename(p), "n_rows": len(d)})
        parts.append(d)
    if not parts:
        raise SystemExit("!! ไม่มีไฟล์ที่ใช้ได้")

    d = pd.concat(parts, ignore_index=True)
    d["length_bp"] = pd.to_numeric(d["length_bp"], errors="coerce")

    # ตัดเรคคอร์ดที่ยาวเกินเพดานอีกชั้น เผื่อไฟล์มาจากแหล่งอื่น
    before = len(d)
    d = d[d["length_bp"].fillna(0) <= 25000]
    if before != len(d):
        print(f"  ตัดเรคคอร์ดที่ยาวเกิน 25,000 bp ออก {before-len(d)} รายการ")

    # ตัดเรคคอร์ดที่เป็นผลการทำนายจากการอ่านจีโนมอัตโนมัติ (accession XR_/XM_/XP_
    # หรือ definition ขึ้นต้นด้วย PREDICTED:) เรคคอร์ดกลุ่มนี้ไม่ใช่ลำดับอ้างอิง
    # ที่ได้จากตัวอย่างจริง จึงใช้เป็นบาร์โค้ดอ้างอิงไม่ได้ตามนิยามของงานนี้
    pred = (d["accession"].astype(str).str.match(r"^(XR|XM|XP)_")
            | d["definition"].astype(str).str.upper().str.startswith("PREDICTED"))
    if pred.any():
        d.loc[pred].to_csv(os.path.join(cfg.DIR_OUT, "predicted_records_removed.csv"),
                           index=False, encoding="utf-8-sig")
        print(f"  ตัดเรคคอร์ดที่เป็นการทำนายจากจีโนม (PREDICTED / XR_ / XM_) ออก "
              f"{int(pred.sum()):,} รายการ")
        print(f"    บันทึกไว้ที่ out/predicted_records_removed.csv")
        d = d[~pred].copy()

    # ---------- ตัดเรคคอร์ดที่มาจากการทำนายอัตโนมัติ ----------
    # accession ขึ้นต้นด้วย XR_/XM_/XP_ และ definition ขึ้นต้นด้วย PREDICTED:
    # เป็นผลจากการ annotate จีโนมโดยอัตโนมัติ ไม่ใช่ลำดับที่ได้จากการหาลำดับ
    # ของตัวอย่างจริง จึงไม่ใช่ข้อมูลบาร์โค้ดและต้องไม่นับในทุกตัวชี้วัด
    # ส่วน NR_/NM_ เป็นเรคคอร์ด RefSeq ที่คัดลอกมาจากเรคคอร์ดต้นทางอีกที
    # ถ้านับด้วยจะกลายเป็นการนับซ้ำ
    acc = d["accession"].astype(str)
    dfn = d["definition"].astype(str)
    is_pred = acc.str.match(r"^(XR|XM|XP)_") | dfn.str.startswith("PREDICTED:")
    is_refseq = acc.str.match(r"^(NR|NM|NC|NG)_")
    drop_auto = is_pred | is_refseq
    if drop_auto.any():
        rep = (d[drop_auto].assign(kind=lambda x: ["PREDICTED" if p else "RefSeq"
                                    for p in is_pred[drop_auto]])
                 .groupby(["accepted_name", "search_name", "organism_raw", "kind"])
                 .size().reset_index(name="n").sort_values("n", ascending=False))
        rep.to_csv(os.path.join(cfg.DIR_OUT, "excluded_predicted_refseq.csv"),
                   index=False, encoding="utf-8-sig")
        print(f"\n  ตัดเรคคอร์ดที่มาจากการทำนายอัตโนมัติและ RefSeq ออก "
              f"{int(drop_auto.sum()):,} รายการ")
        print(f"    (PREDICTED {int(is_pred.sum()):,} | RefSeq {int(is_refseq.sum()):,})")
        print(f"    รายละเอียดใน out/excluded_predicted_refseq.csv")
        d = d[~drop_auto].copy()

    cl = pd.read_csv(cfg.CHECKLIST)

    taxa = d["organism_raw"].map(normalise_taxon)
    d["organism_binom"] = [t[0] for t in taxa]
    d["taxon_flag"]     = [t[1] for t in taxa]

    exact, fuzzy = build_name_index(cl)
    overrides = load_overrides()
    valid = set(cl["accepted_name"].astype(str).str.strip())

    # ถ้าไฟล์มีคอลัมน์ accepted_name อยู่แล้ว (ได้จากตัวดึงข้อมูลรุ่น 2 ที่ค้นทีละชื่อ)
    # ให้ใช้ค่านั้นเป็นหลัก เพราะเรารู้แน่ชัดว่าเรคคอร์ดมาจากคำค้นชื่อใด
    # ไม่ต้องเดาจากชื่อที่ NCBI ติดมา ซึ่งอาจเป็นชื่อปัจจุบันของ NCBI ที่ต่างจากของเรา
    # ตารางแก้ไขด้วยมือใช้ได้กับทั้งชื่อที่ NCBI ติดมาและชื่อที่ใช้ค้น
    if overrides and "search_name" in d.columns:
        sn = d["search_name"].astype(str).str.lower()
        drop_sn = sn.isin([k for k, v in overrides.items() if v == "EXCLUDE"])
        if drop_sn.any():
            d.loc[drop_sn].to_csv(
                os.path.join(cfg.DIR_OUT, "excluded_by_search_name.csv"),
                index=False, encoding="utf-8-sig")
            print(f"  ตัดออกตามคำค้นที่ตั้ง EXCLUDE ไว้ {int(drop_sn.sum()):,} เรคคอร์ด "
                  f"(out/excluded_by_search_name.csv)")
            d = d[~drop_sn].copy()

    has_direct = ("accepted_name" in d.columns
                  and d["accepted_name"].astype(str).str.strip().isin(valid).any())
    if has_direct:
        print("  พบคอลัมน์ accepted_name จากตัวดึงข้อมูล — ใช้ค่านั้นโดยตรง")
        direct = d["accepted_name"].astype(str).str.strip()
        ok = direct.isin(valid)
        matched = [(a, "from_search_name") if o else match_taxon(org, exact, fuzzy, overrides)
                   for a, o, org in zip(direct, ok, d["organism_raw"])]
    else:
        matched = [match_taxon(o, exact, fuzzy, overrides) for o in d["organism_raw"]]
    d["accepted_name"] = [m[0] for m in matched]
    d["match_method"]  = [m[1] for m in matched]

    print("\n  วิธีที่จับคู่ชื่อได้:")
    for k, v in d["match_method"].value_counts().items():
        print(f"    {k:18s} {v:>7,}")

    # เรคคอร์ดที่ระบุชนิดไม่แน่นอน เก็บแยกเป็นผลการวิจัยเรื่องความหลากหลาย
    # ที่ยังไม่ได้รับการพรรณนา ตามข้อ 3.2.3 ของโครงร่าง ไม่ทิ้งเงียบ ๆ
    indet = d[d["match_method"] == "indeterminate"]
    if len(indet):
        indet.to_csv(os.path.join(cfg.DIR_OUT, "indeterminate_records.csv"),
                     index=False, encoding="utf-8-sig")
        print(f"\n  เรคคอร์ดที่ระบุชนิดไม่แน่นอน (sp./cf./aff.) {len(indet)} รายการ")
        print(f"    เก็บแยกไว้ที่ out/indeterminate_records.csv")

    # ---------- ตรวจว่าชื่อที่ NCBI คืนมา เป็นชนิดที่เราตั้งใจค้นจริงหรือไม่ ----------
    # ชื่อพ้องเก่าบางชื่อเป็นชื่อพ้องร่วม (homonym) ที่ NCBI ผูกไว้กับสิ่งมีชีวิต
    # คนละชนิดคนละทวีป เช่น "Rana fusca" ที่ NCBI ผูกกับ Leptodactylus fuscus
    # ของอเมริกาใต้ ไม่ใช่ Limnonectes blythii ของเอเชีย
    # กติกา: ถ้าสกุลของชื่อที่ NCBI คืนมาไม่ปรากฏที่ใดเลยใน checklist
    #        ถือว่าเป็นสิ่งมีชีวิตนอกขอบเขตงานวิจัย ตัดออกอัตโนมัติ
    #        ถ้าสกุลนั้นมีใน checklist แต่ชื่อไม่ตรงชนิด ให้เก็บไว้และตั้งธงให้ตรวจ
    known_genera = set()
    for _, r in cl.iterrows():
        pool = [str(r["accepted_name"])]
        if isinstance(r.get("synonyms"), str):
            pool += [x.strip() for x in r["synonyms"].split(";") if x.strip()]
        for nm in pool:
            g = nm.replace("(", " ").split()
            if g: known_genera.add(g[0].lower())

    def org_ok(org, expected):
        """เรคคอร์ดนี้ดูเป็นชนิดที่เราตั้งใจค้นหรือไม่"""
        if not isinstance(org, str) or not org.strip():
            return "no_organism"
        got, _ = match_taxon(org, exact, fuzzy, None)
        if got == expected:
            return "ok"
        g = org.split()[0].lower() if org.split() else ""
        return "other_genus_in_checklist" if g in known_genera else "outside_checklist"

    d["organism_check"] = [org_ok(o, a) for o, a in
                           zip(d["organism_raw"], d["accepted_name"])]
    outside = d["organism_check"] == "outside_checklist"
    if outside.any():
        rep = (d[outside].groupby(["accepted_name", "search_name", "organism_raw"])
                 .size().reset_index(name="n").sort_values("n", ascending=False))
        rep.to_csv(os.path.join(cfg.DIR_OUT, "excluded_wrong_organism.csv"),
                   index=False, encoding="utf-8-sig")
        print(f"\n  ตัดเรคคอร์ดที่ NCBI คืนมาเป็นสิ่งมีชีวิตนอก checklist ออก "
              f"{int(outside.sum()):,} รายการ")
        print(f"    รายละเอียดใน out/excluded_wrong_organism.csv")
        print(rep.head(8).to_string(index=False))

        # เสนอบรรทัดที่ควรเพิ่มใน name_overrides.csv
        # คำค้นใดที่คืนข้อมูลนอก checklist เกือบทั้งหมด แปลว่าน่าจะเป็นชื่อพ้องเสียง
        # ที่ NCBI ผูกไว้กับสิ่งมีชีวิตคนละชนิด เช่น Rana fusca -> Leptodactylus fuscus
        by_name = d[outside].groupby("search_name").size().reset_index(name="n_bad")
        tot = d.groupby("search_name").size().reset_index(name="n_total")
        sug = by_name.merge(tot, on="search_name")
        sug["pct_bad"] = (100 * sug.n_bad / sug.n_total).round(1)
        sug = sug.sort_values("n_bad", ascending=False)
        sug["recommend"] = ["ควรตัด" if p >= 50 else "ตรวจด้วยตา"
                            for p in sug.pct_bad]
        if len(sug):
            out_sug = pd.DataFrame({
                "genbank_organism": sug.search_name,
                "accepted_name": "EXCLUDE",
                "reason": ("คำค้นนี้คืนข้อมูลของสิ่งมีชีวิตนอก checklist "
                           + sug.pct_bad.astype(str) + "% "
                           "น่าจะเป็นชื่อพ้องเสียงที่ NCBI ผูกกับคนละชนิด"),
                "n_bad": sug.n_bad, "n_total": sug.n_total,
                "pct_bad": sug.pct_bad, "recommend": sug.recommend})
            out_sug.to_csv(os.path.join(cfg.DIR_OUT, "suggested_overrides.csv"),
                           index=False, encoding="utf-8-sig")
            n_rec = int((sug.recommend == "ควรตัด").sum())
            print(f"\n    >>> คำค้นที่คืนข้อมูลนอก checklist {len(sug)} ชื่อ "
                  f"(แนะนำให้ตัด {n_rec} ชื่อ) -> out/suggested_overrides.csv")
            print("        ตรวจแล้วคัดลอกสามคอลัมน์แรกไปต่อท้าย data/name_overrides.csv")
            print(out_sug[["genbank_organism","n_bad","n_total","pct_bad","recommend"]]
                  .head(10).to_string(index=False))

        d = d[~outside].copy()

    review = d["organism_check"] == "other_genus_in_checklist"
    if review.any():
        rep = (d[review].groupby(["accepted_name", "search_name", "organism_raw"])
                 .size().reset_index(name="n").sort_values("n", ascending=False))
        rep.to_csv(os.path.join(cfg.DIR_OUT, "organism_mismatch_review.csv"),
                   index=False, encoding="utf-8-sig")
        print(f"\n  ! {int(review.sum()):,} เรคคอร์ดที่ NCBI คืนชื่ออื่นในสกุลที่มีใน checklist")
        print(f"    เก็บไว้ก่อน แต่ต้องตรวจด้วยตา -> out/organism_mismatch_review.csv")
        print(rep.head(8).to_string(index=False))

    excluded = d[d["match_method"] == "excluded"]
    if len(excluded):
        e = excluded["organism_raw"].value_counts().reset_index()
        e.columns = ["organism", "n"]
        e.to_csv(os.path.join(cfg.DIR_OUT, "excluded_by_override.csv"),
                 index=False, encoding="utf-8-sig")
        print(f"\n  ตัดออกตามตารางแก้ไขด้วยมือ {len(excluded)} เรคคอร์ด "
              f"จาก {len(e)} ชื่อ (out/excluded_by_override.csv)")

    unmatched = d[d["accepted_name"].isna()
                  & (~d["match_method"].isin(["indeterminate", "excluded"]))]
    d = d[d["accepted_name"].notna()].copy()
    if "search_name" not in d.columns:
        d["search_name"] = d["organism_raw"]

    ll = d["lat_lon_raw"].map(parse_latlon)
    d["lat"] = [x[0] for x in ll]; d["lon"] = [x[1] for x in ll]
    d["from_thailand"] = d["country_raw"].map(is_thailand)
    d["has_voucher"]   = d["voucher_raw"].map(has_real_voucher)
    d["is_unpublished"] = d["is_unpublished"].astype(str).str.lower().eq("true")
    d["pubmed_id"] = d["pubmed_id"].replace("", pd.NA)
    d["is_published"] = (~d["is_unpublished"]) & d["pubmed_id"].notna()
    d["source_db"] = "GenBank"

    n_before = len(d)

    # ------------------------------------------------------------------
    # ตัดเรคคอร์ดซ้ำแบบมีเกณฑ์ ไม่ใช่ "เก็บอันแรกที่เจอ"
    # accession เดียวกันอาจถูกดึงมาจากคำค้นหลายชื่อที่ชี้ไปคนละชนิด
    # เกิดขึ้นเมื่อ NCBI ยังไม่ได้รับการแยกชนิดตามอนุกรมวิธานล่าสุด
    # เกณฑ์: ให้ชนิดที่ตรงกับชื่อที่ NCBI ติดมาบนเรคคอร์ดนั้นเป็นผู้ได้ไป
    # เพราะเป็นหลักฐานเดียวที่เรามีว่าผู้ฝากข้อมูลคิดว่าตัวอย่างนั้นเป็นชนิดใด
    # ------------------------------------------------------------------
    if d["accession"].duplicated().any():
        org_species = [match_taxon(o, exact, fuzzy, None)[0]
                       for o in d["organism_raw"]]
        d["_org_species"] = org_species
        d["_pref"] = (d["_org_species"] == d["accepted_name"]).astype(int)
        conflict = (d.groupby("accession")["accepted_name"].nunique() > 1)
        conf_acc = set(conflict[conflict].index)
        if conf_acc:
            cd = (d[d["accession"].isin(conf_acc)]
                  .groupby(["accession", "organism_raw"])["accepted_name"]
                  .apply(lambda x: " | ".join(sorted(set(x))))
                  .reset_index(name="candidate_species"))
            summ = (cd.groupby(["organism_raw", "candidate_species"])
                      .size().reset_index(name="n_accessions")
                      .sort_values("n_accessions", ascending=False))
            summ.to_csv(os.path.join(cfg.DIR_OUT, "ambiguous_attribution.csv"),
                        index=False, encoding="utf-8-sig")
            print(f"\n!! accession {len(conf_acc):,} รายการถูกดึงมาจากคำค้นที่ชี้ไปคนละชนิด")
            print(f"   เกิดจากอนุกรมวิธานของ NCBI ยังไม่ตามการแยกชนิดล่าสุด")
            print(f"   ระบบเลือกให้ชนิดที่ตรงกับชื่อที่ NCBI ติดมา")
            print(f"   รายละเอียด out/ambiguous_attribution.csv — ต้องรายงานในวิทยานิพนธ์")
            print(summ.head(10).to_string(index=False))
        d = (d.sort_values(["accession", "_pref"], ascending=[True, False])
               .drop_duplicates(subset="accession", keep="first")
               .drop(columns=["_pref", "_org_species"]))
    else:
        d = d.drop_duplicates(subset="accession", keep="first")
    if n_before != len(d):
        print(f"\n  ตัดเรคคอร์ดที่ถูกดึงซ้ำจากชื่อพ้องหลายชื่อออก "
              f"{n_before - len(d):,} แถว (เหลือ {len(d):,})")
        print(f"     ตัวเลขทุกตัวด้านล่างคำนวณจากฐาน accession ไม่ซ้ำ")

    out = os.path.join(cfg.DIR_OUT, "genbank_records.csv.gz")
    d.to_csv(out, index=False, compression="gzip")

    if len(d) == 0:
        print("\n!! ไม่เหลือเรคคอร์ดใดเลยหลังคัดกรอง")
        print("   ตรวจไฟล์ใน out/ ที่ขึ้นต้นด้วย excluded_ เพื่อดูว่าถูกตัดด้วยเหตุใด")
        return

    print(f"\nนำเข้าสำเร็จ {len(d)} เรคคอร์ด")
    print(f"  ชนิดที่มีข้อมูล {d.accepted_name.nunique()} / {len(cl)}")
    def _n(col):
        v = d[col] if col in d.columns else pd.Series(dtype=bool)
        return int(pd.Series(v).fillna(False).astype(bool).sum())
    print(f"  จากไทย {_n('from_thailand')} | "
          f"มี voucher {_n('has_voucher')} | "
          f"มีพิกัด {int(d.lat.notna().sum())} | "
          f"ตีพิมพ์แล้ว {_n('is_published')}")
    print(f"  มีลำดับนิวคลีโอไทด์ {int((d.get('sequence','').astype(str).str.len()>0).sum())}")
    print(f"  บันทึกที่ {out}")

    if len(unmatched):
        u = (unmatched.groupby(["organism_raw", "match_method"])
                      .size().reset_index(name="n")
                      .sort_values("n", ascending=False))
        u["suggest_override"] = ""
        p = os.path.join(cfg.DIR_OUT, "unmatched_organisms.csv")
        u.to_csv(p, index=False, encoding="utf-8-sig")
        print(f"\n! {len(unmatched)} เรคคอร์ดจาก {len(u)} ชื่อ ยังจับคู่ไม่ได้")
        print(f"  ดู {p}")
        print("  วิธีแก้: เติมบรรทัดใน data/name_overrides.csv แล้วรันสคริปต์นี้ใหม่")
        print("          ใส่ EXCLUDE ในช่อง accepted_name ถ้าต้องการตัดชื่อนั้นออก")
        print(u.head(15).to_string(index=False))

    missing = sorted(set(cl.accepted_name) - set(d.accepted_name))
    if missing:
        pd.DataFrame({"accepted_name": missing}).to_csv(
            os.path.join(cfg.DIR_OUT, "species_no_genbank_data.csv"),
            index=False, encoding="utf-8-sig")
        print(f"\n  ชนิดที่ไม่พบข้อมูลเลย {len(missing)} ชนิด "
              f"(ดู out/species_no_genbank_data.csv)")

if __name__ == "__main__":
    main()
