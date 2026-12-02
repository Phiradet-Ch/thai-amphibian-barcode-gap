# -*- coding: utf-8 -*-
import _guard_pipeline_folder  # ฑ289 ด่านโฟลเดอร์ท่อ · รันในสำเนาเท่านั้น
"""ทดสอบตัวแปลง XML และตรรกะจำแนก marker โดยไม่ต้องต่ออินเทอร์เน็ต"""
import os, sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lib.ncbi import parse_gbset
from lib.util import (classify_marker, is_thailand, has_real_voucher,
                      parse_latlon, normalise_taxon, has_internal_stop)

XML = b"""<?xml version="1.0"?>
<GBSet>
 <GBSeq>
  <GBSeq_locus>AB123456</GBSeq_locus>
  <GBSeq_length>658</GBSeq_length>
  <GBSeq_primary-accession>AB123456</GBSeq_primary-accession>
  <GBSeq_accession-version>AB123456.1</GBSeq_accession-version>
  <GBSeq_definition>Microhyla heymonsi cytochrome c oxidase subunit I (COI) gene, partial cds; mitochondrial</GBSeq_definition>
  <GBSeq_organism>Microhyla heymonsi</GBSeq_organism>
  <GBSeq_create-date>15-JAN-2015</GBSeq_create-date>
  <GBSeq_update-date>02-FEB-2020</GBSeq_update-date>
  <GBSeq_references>
   <GBReference>
    <GBReference_journal>Mol Ecol Resour 12 (2), 247-258 (2012)</GBReference_journal>
    <GBReference_pubmed>22145866</GBReference_pubmed>
   </GBReference>
  </GBSeq_references>
  <GBSeq_feature-table>
   <GBFeature>
    <GBFeature_key>source</GBFeature_key>
    <GBFeature_quals>
     <GBQualifier><GBQualifier_name>organism</GBQualifier_name><GBQualifier_value>Microhyla heymonsi</GBQualifier_value></GBQualifier>
     <GBQualifier><GBQualifier_name>country</GBQualifier_name><GBQualifier_value>Thailand: Chiang Mai</GBQualifier_value></GBQualifier>
     <GBQualifier><GBQualifier_name>lat_lon</GBQualifier_name><GBQualifier_value>18.79 N 98.98 E</GBQualifier_value></GBQualifier>
     <GBQualifier><GBQualifier_name>specimen_voucher</GBQualifier_name><GBQualifier_value>THNHM:12345</GBQualifier_value></GBQualifier>
    </GBFeature_quals>
   </GBFeature>
  </GBSeq_feature-table>
  <GBSeq_sequence>acgtacgtacgtacgtacgt</GBSeq_sequence>
 </GBSeq>
 <GBSeq>
  <GBSeq_length>1543</GBSeq_length>
  <GBSeq_primary-accession>MN000001</GBSeq_primary-accession>
  <GBSeq_definition>Limnonectes blythii 12S ribosomal RNA gene and 16S ribosomal RNA gene, partial sequence; mitochondrial</GBSeq_definition>
  <GBSeq_organism>Limnonectes blythii</GBSeq_organism>
  <GBSeq_feature-table>
   <GBFeature>
    <GBFeature_key>source</GBFeature_key>
    <GBFeature_quals>
     <GBQualifier><GBQualifier_name>geo_loc_name</GBQualifier_name><GBQualifier_value>Malaysia</GBQualifier_value></GBQualifier>
     <GBQualifier><GBQualifier_name>specimen_voucher</GBQualifier_name><GBQualifier_value>N/A</GBQualifier_value></GBQualifier>
    </GBFeature_quals>
   </GBFeature>
  </GBSeq_feature-table>
 </GBSeq>
 <GBSeq>
  <GBSeq_length>16712</GBSeq_length>
  <GBSeq_primary-accession>KY000002</GBSeq_primary-accession>
  <GBSeq_definition>Tylototriton uyenoi mitochondrion, complete genome</GBSeq_definition>
  <GBSeq_organism>Tylototriton uyenoi</GBSeq_organism>
  <GBSeq_references><GBReference><GBReference_journal>Unpublished</GBReference_journal></GBReference></GBSeq_references>
  <GBSeq_feature-table>
   <GBFeature><GBFeature_key>source</GBFeature_key><GBFeature_quals>
     <GBQualifier><GBQualifier_name>country</GBQualifier_name><GBQualifier_value>Thailand</GBQualifier_value></GBQualifier>
   </GBFeature_quals></GBFeature>
  </GBSeq_feature-table>
 </GBSeq>
</GBSet>"""

def check(cond, msg):
    print(("  PASS " if cond else "  FAIL ") + msg)
    return bool(cond)

fails = 0
print("=== ทดสอบตัวแปลง GBSet XML ===")
recs = parse_gbset(XML)
fails += not check(len(recs) == 3, f"อ่านได้ 3 เรคคอร์ด (ได้ {len(recs)})")
r0, r1, r2 = recs
fails += not check(r0["accession"] == "AB123456", "accession")
fails += not check(r0["length_bp"] == 658, "length_bp เป็นตัวเลข")
fails += not check(r0["country_raw"] == "Thailand: Chiang Mai", "อ่านฟิลด์ country (แบบเก่า)")
fails += not check(r1["country_raw"] == "Malaysia", "อ่านฟิลด์ geo_loc_name (แบบใหม่)")
fails += not check(r0["voucher_raw"] == "THNHM:12345", "specimen_voucher")
fails += not check(r0["pubmed_id"] == "22145866", "pubmed_id")
fails += not check(r0["is_unpublished"] is False, "งานตีพิมพ์แล้ว")
fails += not check(r2["is_unpublished"] is True, "งานยังไม่ตีพิมพ์")
fails += not check(r1["length_bp"] == 1543 and r1["country_raw"] == "Malaysia",
                   "เรคคอร์ดที่ไม่มี lat_lon ไม่ทำให้พัง")

print("\n=== ทดสอบ metadata helper ===")
fails += not check(is_thailand(r0["country_raw"]) is True, "ตรวจไทยจาก 'Thailand: Chiang Mai'")
fails += not check(is_thailand(r1["country_raw"]) is False, "Malaysia ไม่ใช่ไทย")
fails += not check(has_real_voucher(r0["voucher_raw"]) is True, "voucher จริง")
fails += not check(has_real_voucher(r1["voucher_raw"]) is False, "voucher 'N/A' ไม่นับ")
fails += not check(parse_latlon(r0["lat_lon_raw"]) == (18.79, 98.98), "แปลงพิกัด")
fails += not check(parse_latlon(None) == (None, None), "ไม่มีพิกัดไม่พัง")
fails += not check(parse_latlon("2.5 S 101.0 W") == (-2.5, -101.0), "พิกัดซีกใต้/ตะวันตก")

print("\n=== ทดสอบจำแนก marker ===")
CASES = [
 ("Limnonectes blythii voucher X 16S ribosomal RNA gene, partial sequence", 540, ["16S"]),
 ("Microhyla heymonsi cytochrome c oxidase subunit I (COI) gene, partial cds", 658, ["COI"]),
 ("Rana sp. clone 7 cox1 gene, partial cds", 610, ["COI"]),
 ("Occidozyga lima voucher A COI-5P", 652, ["COI"]),
 ("Odorrana chloronota cytochrome b (cytb) gene, complete cds; mitochondrial", 1140, ["CYTB"]),
 ("Leptobrachium chapaense 12S ribosomal RNA gene and 16S ribosomal RNA gene", 1500, ["12S","16S"]),
 ("Microhyla butleri mitochondrial DNA, partial: 12S rRNA, tRNA-Val, 16S rRNA", 2400, ["12S","16S"]),
 ("Tylototriton uyenoi mitochondrion, complete genome", 16400, ["MITOGENOME"]),
 ("Kurixalus bisacculus mitogenome", 16800, ["MITOGENOME"]),
 ("Polypedates megacephalus NADH dehydrogenase subunit 1 (ND1) gene", 900, ["ND1"]),
 ("Amolops marmoratus large subunit ribosomal RNA gene, partial sequence", 500, ["16S"]),
 ("Hylarana erythraea 18S ribosomal RNA gene, partial sequence", 1800, ["NUCLEAR_OR_GENOMIC"]),
 ("Nanorana yunnanensis chromosome 3 genomic scaffold", 250000, ["NUCLEAR_OR_GENOMIC"]),
 ("Kaloula pulchra recombination activating protein 1 (RAG1) gene", 1400, ["NUCLEAR_MARKER"]),
 ("Duttaphrynus melanostictus tyrosinase (Tyr) exon 1", 530, ["NUCLEAR_MARKER"]),
 ("Sylvirana nigrovittata 16S rRNA gene, partial sequence; mitochondrial", 560, ["16S"]),
 ("Chiromantis doriae cytochrome oxidase subunit 1 gene", 640, ["COI"]),
 # จีโนมไมโทคอนเดรียบางส่วนที่ไม่บอกว่ามียีนใด ต้องแยกเป็นหมวดของตัวเอง
 ("Kaloula baleata voucher TNHC67086 mitochondrion, partial genome", 2400, ["MITO_PARTIAL"]),
 ("Sp mitochondrion, partial genome", 800, ["MITO_PARTIAL"]),
 # ยาวเข้าเกณฑ์จีโนมทั้งวง ให้ถือเป็น MITOGENOME
 ("Limnonectes blythii mitochondrion, partial genome", 15000, ["MITOGENOME"]),
 # หมวดรายงาน — ไม่ใช่มาร์กเกอร์เป้าหมาย แต่ต้องระบุได้ว่าคืออะไร
 ("Xyz COXIII gene, tRNA-Gly, ND3 gene, tRNA-Arg; mitochondrial", 900, ["MITO_OTHER_GENE"]),
 ("Xyz NADH dehydrogenase subunit 4 (ND4) gene, partial cds", 800, ["MITO_OTHER_GENE"]),
 ("Xyz d-loop, partial sequence; mitochondrial", 800, ["CONTROL_REGION"]),
 ("Xyz mitochondrial control region, partial sequence", 700, ["CONTROL_REGION"]),
 ("Xyz anonymous locus UCE-2543 genomic sequence", 700, ["UCE"]),
 ("Xyz proopiomelanocortin (POMC) gene, partial cds", 500, ["NUCLEAR_MARKER"]),
 ("Xyz recombination activating protein 1 (RAG1) gene", 1400, ["NUCLEAR_MARKER"]),
 # หมวดรายงานต้องไม่กลืนมาร์กเกอร์เป้าหมาย
 ("Xyz NADH dehydrogenase subunit 1 (ND1) gene, partial cds", 900, ["ND1"]),
 ("Xyz NADH dehydrogenase subunit 2 (ND2) gene, partial cds", 1000, ["ND2"]),
]
for text, ln, exp in CASES:
    got = classify_marker(text, ln)
    fails += not check(got == sorted(exp), f"{text[:52]:<52} -> {got}")

print("\n=== ทดสอบ normalise ชื่อ ===")
NAMES = [("Microhyla heymonsi","Microhyla heymonsi","determinate"),
         ("Limnonectes cf. kohchangae","Limnonectes kohchangae","cf"),
         ("Leptobrachella aff. bourreti","Leptobrachella bourreti","aff"),
         ("Microhyla sp. 3","Microhyla sp.","sp"),
         ("Rana (Sylvirana) nigrovittata","Rana nigrovittata","determinate"),
         ("Odorrana livida subsp. major","Odorrana livida","determinate")]
for raw, exp_n, exp_f in NAMES:
    b, f = normalise_taxon(raw)
    fails += not check(f == exp_f, f"{raw:<32} flag={f}")

print("\n=== ทดสอบ stop codon (ธงเตือน NUMT) ===")
import random as _rnd
_rnd.seed(7)
_ALL = [a+b+c for a in "ACGT" for b in "ACGT" for c in "ACGT"]
_NO_STOP = [c for c in _ALL if c not in ("TAA","TAG","AGA","AGG")]
_NO_TT   = [c for c in _ALL if c not in ("TAA","TAG")]
_g = lambda n, pool: "".join(_rnd.choice(pool) for _ in range(n))

fails += not check(has_internal_stop(_g(300,_NO_STOP)) is False, "ยีนสะอาดไม่ติดธง")
# AGA/AGG พบเป็นปกติในยีนที่ AT สูงอย่าง ND1/ND2 ต้องไม่ถูกนับเป็น stop
fails += not check(has_internal_stop(_g(300,_NO_TT)) is False,
                   "ยีนที่มี AGA/AGG ปนอยู่ ต้องไม่ติดธง")
# ND1/ND2 มักฝากมาพร้อม tRNA ขนาบข้าง ซึ่งมี stop เป็นธรรมดา
_flank = "".join(_rnd.choice("ACGT") for _ in range(70))
fails += not check(has_internal_stop(_flank + _g(250,_NO_STOP) + _flank) is False,
                   "ยีนสะอาดที่มีบริเวณไม่แปลรหัสขนาบข้าง ต้องไม่ติดธง")
_fp = sum(has_internal_stop(_g(300,_NO_TT)) for _ in range(50))
fails += not check(_fp == 0, f"ยีนที่มี AGA/AGG 50 ลำดับ ติดธงผิด {_fp} ลำดับ")
_tp = sum(has_internal_stop("".join(_rnd.choice("ACGT") for _ in range(600)))
          for _ in range(50))
fails += not check(_tp >= 35, f"ลำดับสุ่มคล้าย NUMT 50 ลำดับ จับได้ {_tp}")
fails += not check(has_internal_stop("AC"*5) is None, "ลำดับสั้นเกินไปคืน None")

print("\n=== voucher ต้องไม่นับชื่อสถาบันหรือข้อความว่าไม่มีตัวอย่าง ===")
from lib.util import has_real_voucher as _hv
for _v, _want, _why in [
    ("ITBCZ 11100", True,  "เลขทะเบียนจริง"),
    ("AUP_00115", True,    "เลขทะเบียนจริงแบบมีขีดล่าง"),
    ("Mined from GenBank, NCBI", False,
     "ข้อความนี้แปลว่าไม่มีตัวอย่างอ้างอิง ห้ามนับว่ามี"),
    ("mined from genbank", False, "ตรวจไม่สนตัวพิมพ์"),
    ("No voucher", False,  "ระบุตรง ๆ ว่าไม่มี"),
    ("unvouchered specimen", False, "ระบุว่าไม่มีตัวอย่าง"),
    ("", False,            "ค่าว่าง"),
    ("ab", False,          "สั้นเกินไป"),
]:
    fails += not check(_hv(_v) == _want,
                       f"has_real_voucher({_v!r}) -> {_want} : {_why}")

print("\n=== COLMAP ของ 02b — ห้ามมีชื่อสถาบันเป็นตัวสำรองของ museumid ===")
_src = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                         "02b_import_bold.py"), encoding="utf-8").read()
_line = [l for l in _src.splitlines() if l.strip().startswith('"museumid"')]
if _line:
    _l = _line[0]
    # ตรวจว่า "ไม่มี" ชื่อสถาบันอยู่ในรายการเลย มิใช่เพียงอยู่ทีหลัง
    # เพราะการวางไว้ท้ายรายการก็ยังถูกหยิบมาใช้เมื่อช่องหน้าว่าง
    for _bad in ("inst", "institution_storing", "institution"):
        fails += not check(f'"{_bad}"' not in _l,
                           f'museumid ต้องไม่มี "{_bad}" เป็นตัวสำรอง '
                           f'เพราะเป็นชื่อสถาบัน มิใช่เลขทะเบียนตัวอย่าง')
    fails += not check('"museumid"' in _l.split(":", 1)[1],
                       "museumid ต้องยังอยู่ในรายการของตัวเอง")
else:
    fails += not check(False, "ไม่พบบรรทัด museumid ใน COLMAP")


print(f"\n{'ผ่านทั้งหมด' if fails==0 else str(fails)+' รายการล้มเหลว'}")
raise SystemExit(1 if fails else 0)
