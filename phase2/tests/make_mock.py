# -*- coding: utf-8 -*-
"""สร้างข้อมูลจำลองเหมือนผลจริงจาก GenBank/BOLD เพื่อทดสอบขั้นที่ 3 และ 4
   โดยไม่ต้องต่ออินเทอร์เน็ต"""
import os, sys, random
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pandas as pd
import config as cfg

random.seed(42)
cl = pd.read_csv(cfg.CHECKLIST)
COUNTRIES = ["Thailand: Chiang Mai","Thailand","Viet Nam","Malaysia","China",
             "Myanmar","Laos", None]
DEFS = {
 "COI":  "{sp} cytochrome c oxidase subunit I (COI) gene, partial cds; mitochondrial",
 "16S":  "{sp} 16S ribosomal RNA gene, partial sequence; mitochondrial",
 "12S":  "{sp} 12S ribosomal RNA gene, partial sequence; mitochondrial",
 "CYTB": "{sp} cytochrome b (cytb) gene, partial cds; mitochondrial",
 "ND2":  "{sp} NADH dehydrogenase subunit 2 (ND2) gene, partial cds",
 "MITO": "{sp} mitochondrion, complete genome",
 "RAG1": "{sp} recombination activating protein 1 (RAG1) gene, partial cds",
 "ODD":  "{sp} mtDNA for ribosomal protein, partial",     # จงใจให้จำแนกไม่ได้
}
LEN = {"COI":658,"16S":540,"12S":390,"CYTB":1050,"ND2":900,"MITO":16700,"RAG1":1400,"ODD":300}

gb, bd = [], []
acc_n = 0
for i, r in cl.iterrows():
    sp = r.accepted_name
    # จงใจให้ ~18% ของชนิดไม่มีข้อมูลเลย
    if random.random() < 0.18:
        continue
    n = random.choice([1,1,2,3,5,8])
    for _ in range(n):
        acc_n += 1
        kind = random.choices(list(DEFS), weights=[25,35,10,10,5,4,7,4])[0]
        ln = LEN[kind]
        if kind in ("COI","16S","12S","CYTB","ND2") and random.random() < 0.15:
            ln = int(ln * 0.4)                       # ลำดับสั้นเกินเกณฑ์
        if kind in ("COI","CYTB","ND2","ND1"):
            # ยีนที่แปลรหัส: สร้างโคดอนที่ไม่ใช่ stop เพื่อให้เหมือนลำดับจริง
            CODONS = [a+b+c for a in "ACGT" for b in "ACGT" for c in "ACGT"
                      if (a+b+c) not in ("TAA","TAG","AGA","AGG")]
            seq = "".join(random.choice(CODONS) for _ in range(min(ln,900)//3))
            if random.random() < 0.04:          # จงใจใส่ NUMT ปลอม
                seq = "TAA".join([seq[:60], seq[60:120], seq[120:]])
        else:
            seq = "".join(random.choice("ACGT") for _ in range(min(ln, 900)))
        if random.random() < 0.05:
            seq = seq[:50] + "N"*40 + seq[90:]       # เบสกำกวมเยอะ
        ctry = random.choice(COUNTRIES)
        gb.append(dict(
            accession=f"MK{acc_n:06d}", version=f"MK{acc_n:06d}.1",
            definition=DEFS[kind].format(sp=sp), organism_raw=sp,
            length_bp=ln, create_date="12-MAR-2019", update_date="01-JAN-2021",
            country_raw=ctry,
            lat_lon_raw="18.79 N 98.98 E" if (ctry or "").startswith("Thailand")
                        and random.random()<0.5 else None,
            voucher_raw=random.choice(["THNHM:123","N/A",None,"KUHE:4455"]),
            isolate=None, collection_dt=None,
            pubmed_id=str(random.randint(10**7,10**8)) if random.random()<0.6 else None,
            is_unpublished=random.random()<0.3, sequence=seq,
            search_name=sp, accepted_name=sp))
    if random.random() < 0.45:
        nb = random.choice([1,1,1,2])                # บางชนิดมีหลาย BIN
        for b in range(random.randint(1,3)):
            bd.append(dict(
                processid=f"BOLD{acc_n}{b}", sampleid=f"S{acc_n}{b}",
                bin_uri=f"BOLD:AA{random.randint(1000,1000+nb)}",
                gb_acc=f"MK{acc_n:06d}" if random.random()<0.5 else None,
                taxon=sp, markercode="COI-5P",
                country=random.choice(COUNTRIES), province=None,
                lat=None, lon=None, museumid="THNHM", catalognum=str(acc_n),
                nucleotides="ACGT"*160,
                search_name=sp, accepted_name=sp))

from lib.util import normalise_taxon, is_thailand, has_real_voucher, parse_latlon
g = pd.DataFrame(gb)
t = g.organism_raw.map(normalise_taxon)
g["organism_binom"]=[x[0] for x in t]; g["taxon_flag"]=[x[1] for x in t]
ll = g.lat_lon_raw.map(parse_latlon); g["lat"]=[x[0] for x in ll]; g["lon"]=[x[1] for x in ll]
g["from_thailand"]=g.country_raw.map(is_thailand)
g["has_voucher"]=g.voucher_raw.map(has_real_voucher)
g["is_published"]=(~g.is_unpublished) & g.pubmed_id.notna()
g["source_db"]="GenBank"
g.to_csv(os.path.join(cfg.DIR_OUT,"genbank_records.csv.gz"),index=False,compression="gzip")

b = pd.DataFrame(bd)
tb = b.taxon.map(normalise_taxon)
b["taxon_binom"]=[x[0] for x in tb]; b["taxon_flag"]=[x[1] for x in tb]
b["from_thailand"]=b.country.map(is_thailand)
b["voucher_raw"]=b.museumid.fillna("")+" "+b.catalognum.fillna("")
b["has_voucher"]=b.voucher_raw.map(has_real_voucher)
b["length_bp"]=b.nucleotides.str.len(); b["n_ambiguous"]=0; b["source_db"]="BOLD"
b.to_csv(os.path.join(cfg.DIR_OUT,"bold_records.csv.gz"),index=False,compression="gzip")
print(f"สร้างข้อมูลจำลอง: GenBank {len(g)} | BOLD {len(b)} | ชนิดที่มีข้อมูล {g.accepted_name.nunique()}/{len(cl)}")
