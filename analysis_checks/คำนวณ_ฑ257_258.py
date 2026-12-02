import os,json,hashlib
import pandas as pd
H=os.path.expanduser('~/mnt/'); D=H+'Cowork/Claude outputs/รอบคำนวณได้_20261111/'
md=lambda p:hashlib.md5(open(p,'rb').read()).hexdigest()[:8]
assert md(D+'ประกาศ_ฑ257_TH.md')=='4b9951de' and md(D+'ประกาศ_ฑ258_TH.md')=='17eead38'
R={}
# ---------- ฑ257 ----------
RM=H+'phase2/out/records_master.csv.gz'; GR=H+'phase3/data/gene_regions.csv'
q={'อินพุต':{'records_master':md(RM),'gene_regions':md(GR)}}
assert q['อินพุต']['records_master']=='71b9c047'
rm=pd.read_csv(RM,usecols=['record_id','source_db','marker','from_mitogenome'])
g=rm[rm.source_db=='GenBank']; vc=g.record_id.astype(str).value_counts(); multi=vc[vc>1]
q['ตัวควบคุม']=dict(เลขทะเบียน=int(len(multi)),แถว=int(multi.sum())); q['ตัวควบคุม']['ผ่าน']=(q['ตัวควบคุม']['เลขทะเบียน'],q['ตัวควบคุม']['แถว'])==(1662,3576)
if q['ตัวควบคุม']['ผ่าน']:
    gr=pd.read_csv(GR,dtype=str,keep_default_na=False); gr=gr[gr.sequence.str.len()>0]
    ga=set(gr.accession); q['ตัวควบคุมรอง']=dict(เลขใน_gene_regions=len(ga),อยู่ใน_rm=len(ga&set(g.record_id.astype(str)))); q['ตัวควบคุมรอง']['ผ่าน']=ga<=set(g.record_id.astype(str))
    if q['ตัวควบคุมรอง']['ผ่าน']:
        M=set(multi.index); nocoord=M-ga
        mito=set(g[g.from_mitogenome.astype(str).str.lower().isin(['true','1'])].record_id.astype(str))
        q['ผล']={'ก':len(nocoord),'ข':len(nocoord-mito)}
        q['ทาง']='หยุด' if False else (3 if q['ผล']['ก']!=q['ผล']['ข'] else (1 if q['ผล']['ก']==486 else 2))
        q['รายงานเพิ่ม']=dict(เซตหลายยีนที่มีพิกัด=len(M&ga),เลขจีโนมไมโทในเซต=len(M&mito),หมายเหตุ='486 นิยามเป็นสับเซตของ 1,662 โดยกฎ ฑ257')
    else: q['ทาง']='หยุด'
else: q['ทาง']='หยุด'
R['ฑ257']=q
# ---------- ฑ258 ----------
BG=H+'phase3/out/barcode_gap_16S.csv'; bg=pd.read_csv(BG); z=bg[pd.to_numeric(bg.min_inter,errors='coerce')==0]
hdr=[l[1:].strip().split('|')[0] for l in open(H+'phase3/out/16S_unaligned_trimmed.fasta',encoding='utf-8') if l.startswith('>')]
assert len(hdr)==len(bg)
n=int(z.species.nunique())
R['ฑ258']=dict(อินพุต={'barcode_gap_16S':md(BG),'หมายเหตุ':'ฑ256 ไม่ได้บันทึก md5 ไฟล์นี้ · บันทึกครั้งแรกที่นี่'},แถว=len(z),จำนวนชนิด=n,
  รหัสไม่ซ้ำ_รายงานเพิ่ม=len({hdr[int(i)] for i in z['index']}),คำทำนาย=46,ผล='สมมติฐาน 16S ยืน' if n==46 else 'สมมติฐาน 16S ตก')
json.dump(R,open(D+'ผล_ฑ257_258.json','w',encoding='utf-8'),ensure_ascii=False,indent=1)
print(json.dumps(R,ensure_ascii=False,indent=1))
