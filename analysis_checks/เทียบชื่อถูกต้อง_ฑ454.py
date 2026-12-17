# ฑ454 · แทนสถานการณ์ name-to-TaxID ด้วยพฤติกรรมของ "<ชื่อ>"[Organism] ณ วันดึง (21 ส.ค. 2569) · อ่านอย่างเดียว
# [Organism] ของ NCBI จับคู่ชื่อผ่าน NCBI Taxonomy (รวมชื่อพ้องที่ NCBI บันทึก) → ชื่อที่คืน 0 = NCBI ไม่ผูกชื่อนี้กับหน่วยที่มีลำดับ
import pandas as pd, hashlib, json, os
H=os.path.expanduser('~/mnt/phase2/data/genbank_downloads/'); md=lambda p:hashlib.md5(open(p,'rb').read()).hexdigest()[:8]
C=H+'counts_per_name.csv'; G=H+'genbank_browser.csv'
SP=open('../../../ชนิดที่พบได้เฉพาะจากการค้นชื่อพ้อง_GenBank.csv',encoding='utf-8-sig').read() if False else None
L=pd.read_csv(os.path.expanduser('~/mnt/Cowork/Claude outputs/ชนิดที่พบได้เฉพาะจากการค้นชื่อพ้อง_GenBank.csv'),encoding='utf-8-sig')
c=pd.read_csv(C); g=pd.read_csv(G,low_memory=False,usecols=['accession','search_name','organism_raw'])
R={'อินพุต':{'counts_per_name':md(C),'genbank_browser':md(G),'รายชื่อ9':md(os.path.expanduser('~/mnt/Cowork/Claude outputs/ชนิดที่พบได้เฉพาะจากการค้นชื่อพ้อง_GenBank.csv'))},'ชนิด':[]}
for _,r in L.iterrows():
    v=r.accepted_name; s=r['ชื่อพ้องที่ใช้ค้นแล้วพบ']
    n=int(c[c.search_name==v].n_found.iloc[0]); gv=g[g.search_name==v]
    R['ชนิด'].append({'ชื่อถูกต้อง':v,'n_ค้นชื่อถูกต้อง':n,'organism_บนเรคคอร์ด':gv.organism_raw.value_counts().to_dict(),
        'ชื่อพ้อง':s,'n_ค้นชื่อพ้อง':int(c[c.search_name==s].n_found.iloc[0]),'organism_จากชื่อพ้อง':g[g.search_name==s].organism_raw.value_counts().head(3).to_dict(),'ลำดับผ่านQC':int(r['ลำดับผ่าน QC'])})
R['สรุป']={'ชื่อถูกต้องคืน0':sum(x['n_ค้นชื่อถูกต้อง']==0 for x in R['ชนิด']),'ลำดับผ่านQCรวม':sum(x['ลำดับผ่านQC'] for x in R['ชนิด'])}
s=json.dumps(R,ensure_ascii=False,indent=1); assert not os.path.exists('ผล_เทียบชื่อถูกต้อง_ฑ454.json')
open('ผล_เทียบชื่อถูกต้อง_ฑ454.json','w',encoding='utf-8').write(s); print(s); print(hashlib.md5(s.encode()).hexdigest()[:8])
