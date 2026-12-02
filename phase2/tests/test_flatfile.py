# -*- coding: utf-8 -*-
import _guard_pipeline_folder  # ฑ289 ด่านโฟลเดอร์ท่อ · รันในสำเนาเท่านั้น
"""ทดสอบตัวอ่าน GenBank flat file เทียบกับ XML ว่าให้ผลตรงกัน"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lib.ncbi import parse_gbflat, parse_any

FLAT = """LOCUS       AB123456                 658 bp    DNA     linear   VRT 15-JAN-2015
DEFINITION  Microhyla heymonsi cytochrome c oxidase subunit I (COI) gene,
            partial cds; mitochondrial.
ACCESSION   AB123456
VERSION     AB123456.1
KEYWORDS    .
SOURCE      mitochondrion Microhyla heymonsi
  ORGANISM  Microhyla heymonsi
            Eukaryota; Metazoa; Chordata; Amphibia; Anura; Microhylidae.
REFERENCE   1  (bases 1 to 658)
  AUTHORS   Che,J. and Zhang,Y.
  TITLE     Universal COI primers for DNA barcoding amphibians
  JOURNAL   Mol Ecol Resour 12 (2), 247-258 (2012)
   PUBMED   22145866
FEATURES             Location/Qualifiers
     source          1..658
                     /organism="Microhyla heymonsi"
                     /organelle="mitochondrion"
                     /mol_type="genomic DNA"
                     /specimen_voucher="THNHM:12345"
                     /db_xref="taxon:242522"
                     /country="Thailand: Chiang Mai, Doi Inthanon"
                     /lat_lon="18.79 N 98.98 E"
                     /collection_date="2011-06-15"
     gene            1..658
                     /gene="COI"
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
       61 acgtacgtac gtacgtacgt
//
LOCUS       MN000001                1543 bp    DNA     linear   VRT 01-JAN-2020
DEFINITION  Limnonectes blythii 12S ribosomal RNA gene and 16S ribosomal RNA
            gene, partial sequence; mitochondrial.
ACCESSION   MN000001
VERSION     MN000001.2
SOURCE      mitochondrion Limnonectes blythii
  ORGANISM  Limnonectes blythii
REFERENCE   1
  JOURNAL   Unpublished
FEATURES             Location/Qualifiers
     source          1..1543
                     /organism="Limnonectes blythii"
                     /geo_loc_name="Malaysia"
                     /specimen_voucher="N/A"
ORIGIN
        1 ttttccccaa aa
//
"""

def check(c, m):
    print(("  PASS " if c else "  FAIL ") + m)
    return 0 if c else 1

fails = 0
print("=== ทดสอบตัวอ่าน GenBank flat file ===")
r = parse_gbflat(FLAT)
fails += check(len(r) == 2, f"อ่านได้ 2 เรคคอร์ด (ได้ {len(r)})")
a, b = r
fails += check(a["accession"] == "AB123456", "accession")
fails += check(a["version"] == "AB123456.1", "version")
fails += check(a["length_bp"] == 658, "length_bp")
fails += check(a["organism_raw"] == "Microhyla heymonsi", "organism")
fails += check("cytochrome c oxidase subunit I" in (a["definition"] or ""),
               "definition ต่อบรรทัดที่ตัดขึ้นบรรทัดใหม่ได้")
fails += check(a["country_raw"] == "Thailand: Chiang Mai, Doi Inthanon",
               "country (แบบเก่า) รวมทั้งบรรทัด")
fails += check(b["country_raw"] == "Malaysia", "geo_loc_name (แบบใหม่)")
fails += check(a["lat_lon_raw"] == "18.79 N 98.98 E", "lat_lon")
fails += check(a["voucher_raw"] == "THNHM:12345", "specimen_voucher")
fails += check(a["pubmed_id"] == "22145866", "pubmed_id")
fails += check(a["is_unpublished"] is False, "งานตีพิมพ์แล้ว")
fails += check(b["is_unpublished"] is True, "งานยังไม่ตีพิมพ์")
fails += check(a["sequence"] is not None and a["sequence"].startswith("acgtacgt")
               and " " not in a["sequence"], "ลำดับถูกตัดเลขบรรทัดและช่องว่างออก")
fails += check(b["voucher_raw"] == "N/A", "voucher 'N/A' อ่านได้ (ไปกรองทีหลัง)")

print("\n=== ทดสอบการเดารูปแบบไฟล์อัตโนมัติ ===")
fails += check(len(parse_any(FLAT)) == 2, "เดาว่าเป็น flat file ถูก")
XML = b'<?xml version="1.0"?><GBSet><GBSeq><GBSeq_primary-accession>X1</GBSeq_primary-accession><GBSeq_length>100</GBSeq_length></GBSeq></GBSet>'
fails += check(len(parse_any(XML)) == 1, "เดาว่าเป็น XML ถูก")
try:
    parse_any("something else entirely")
    fails += check(False, "ไฟล์รูปแบบแปลกต้องขึ้น error")
except ValueError:
    fails += check(True, "ไฟล์รูปแบบแปลกขึ้น error ที่อ่านรู้เรื่อง")

print("\n" + ("ผ่านทั้งหมด" if fails == 0 else f"ล้มเหลว {fails} รายการ"))
raise SystemExit(1 if fails else 0)
