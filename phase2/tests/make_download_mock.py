# -*- coding: utf-8 -*-
"""สร้างไฟล์ดาวน์โหลดจำลอง (ทั้ง XML และ flat file) เพื่อทดสอบ 01b"""
import os, sys, random
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pandas as pd, config as cfg

random.seed(7)
INDIR = cfg.DIR_DOWNLOADS
os.makedirs(INDIR, exist_ok=True)
for f in os.listdir(INDIR):
    os.remove(os.path.join(INDIR, f))

df = pd.read_csv(cfg.CHECKLIST).head(40)
names = []
for _, r in df.iterrows():
    names.append((r.accepted_name, r.accepted_name))
    if isinstance(r.synonyms, str):
        for s in r.synonyms.split(";")[:1]:
            if s.strip(): names.append((r.accepted_name, s.strip()))

DEFS = ["cytochrome c oxidase subunit I (COI) gene, partial cds; mitochondrial",
        "16S ribosomal RNA gene, partial sequence; mitochondrial",
        "mitochondrion, complete genome"]

xml, flat, n = [], [], 0
for acc_name, used in names:
    for _ in range(random.randint(0, 3)):
        n += 1
        d = random.choice(DEFS)
        ln = 16700 if "complete genome" in d else random.choice([658, 540])
        ctry = random.choice(["Thailand: Nan", "Viet Nam", None])
        if n % 2:      # ครึ่งหนึ่งเป็น XML
            q = ""
            if ctry: q += f'<GBQualifier><GBQualifier_name>country</GBQualifier_name><GBQualifier_value>{ctry}</GBQualifier_value></GBQualifier>'
            q += '<GBQualifier><GBQualifier_name>specimen_voucher</GBQualifier_name><GBQualifier_value>THNHM:9</GBQualifier_value></GBQualifier>'
            xml.append(f"""<GBSeq>
<GBSeq_primary-accession>XX{n:05d}</GBSeq_primary-accession>
<GBSeq_accession-version>XX{n:05d}.1</GBSeq_accession-version>
<GBSeq_length>{ln}</GBSeq_length>
<GBSeq_definition>{used} {d}</GBSeq_definition>
<GBSeq_organism>{used}</GBSeq_organism>
<GBSeq_feature-table><GBFeature><GBFeature_key>source</GBFeature_key>
<GBFeature_quals>{q}</GBFeature_quals></GBFeature></GBSeq_feature-table>
<GBSeq_sequence>{"acgt"*30}</GBSeq_sequence>
</GBSeq>""")
        else:          # อีกครึ่งเป็น flat file
            c = f'                     /country="{ctry}"\n' if ctry else ""
            flat.append(f"""LOCUS       YY{n:05d}{ln:>20} bp    DNA     linear   VRT 01-JAN-2020
DEFINITION  {used} {d}.
ACCESSION   YY{n:05d}
VERSION     YY{n:05d}.1
SOURCE      mitochondrion {used}
  ORGANISM  {used}
FEATURES             Location/Qualifiers
     source          1..{ln}
                     /organism="{used}"
{c}                     /specimen_voucher="KUHE:77"
ORIGIN
        1 {"acgt "*10}
//""")

# ใส่ชนิดที่ไม่อยู่ใน checklist เพื่อทดสอบการกรอง
xml.append("""<GBSeq><GBSeq_primary-accession>ZZ99999</GBSeq_primary-accession>
<GBSeq_length>600</GBSeq_length>
<GBSeq_definition>Xenopus laevis COI gene</GBSeq_definition>
<GBSeq_organism>Xenopus laevis</GBSeq_organism></GBSeq>""")

with open(os.path.join(INDIR, "genbank_01.xml"), "w", encoding="utf-8") as f:
    f.write('<?xml version="1.0"?>\n<GBSet>\n' + "\n".join(xml) + "\n</GBSet>\n")
with open(os.path.join(INDIR, "genbank_02.gb"), "w", encoding="utf-8") as f:
    f.write("\n".join(flat) + "\n")
print(f"สร้างไฟล์จำลอง: XML {len(xml)} เรคคอร์ด | flat {len(flat)} เรคคอร์ด")
