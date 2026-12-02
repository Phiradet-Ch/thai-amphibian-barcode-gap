# ตามประกาศ 8692e2a3 · ไม่แก้เล่ม
import os,json,hashlib,csv
import pandas as pd
H=os.path.expanduser('~/mnt/'); D=H+'Cowork/Claude outputs/รอบคำนวณได้_20261111/'
md=lambda p:hashlib.md5(open(p,'rb').read()).hexdigest()[:8]
assert md(D+'ประกาศ_ฑ256_TH.md')=='8692e2a3'
OUT=H+'phase2/out/'; MK=["COI","16S","12S","CYTB","ND1","ND2"]
R={'อินพุต':{}}
for f in ('records_master.csv.gz','genbank_records.csv.gz','species_bri_extended.csv'): R['อินพุต'][f]=md(OUT+f)
R['อินพุต']['genbank_browser.csv']=md(H+'phase2/data/genbank_downloads/genbank_browser.csv')
rm=pd.read_csv(OUT+'records_master.csv.gz',usecols=['record_id','accepted_name','source_db','marker','row_uid','from_mitogenome','pass_qc'])
gr=pd.read_csv(OUT+'genbank_records.csv.gz',usecols=['accession','search_name','accepted_name'])
SP=pd.read_csv(OUT+'species_bri_extended.csv',usecols=['accepted_name']).accepted_name.tolist(); N=len(SP)
tgt=rm[rm.marker.isin(MK)]
def counts(t):
    qc=set(t[t.pass_qc.astype(str).str.lower().isin(['true','1'])].accepted_name); anyt=set(t.accepted_name)
    return sum(s in qc for s in SP), sum(s not in anyt for s in SP)
# ---------- Q1 ----------
q={}
c0=counts(tgt); q['ตัวควบคุม_ไม่จำกัดชื่อ']=dict(ชนิดผ่านQC=c0[0],Absent=c0[1],ผ่าน=c0==(216,20))
gbids=set(rm[rm.source_db=='GenBank'].record_id.astype(str)); acc=set(gr.accession.astype(str))
q['ตัวควบคุม_จับคู่']=dict(แถวGenBankใน_rm=len(gbids),จับคู่ได้=len(gbids&acc),ผ่าน=gbids<=acc)
gr['ok']=gr.search_name.astype(str).str.strip()==gr.accepted_name.astype(str).str.strip()
q['genbank_records_แถวต่อเลขทะเบียน']=dict(สูงสุด=int(gr.accession.value_counts().max()),เลขที่มีหลายแถว=int((gr.accession.value_counts()>1).sum()))
okA=set(gr[gr.ok].accession.astype(str))
gb=pd.read_csv(H+'phase2/data/genbank_downloads/genbank_browser.csv',usecols=['accession','search_name','accepted_name'])
gb['ok']=gb.search_name.astype(str).str.strip()==gb.accepted_name.astype(str).str.strip()
q['browser_แถวต่อเลขทะเบียน']=dict(สูงสุด=int(gb.accession.value_counts().max()),เลขที่มีหลายแถว=int((gb.accession.value_counts()>1).sum()))
okB=set(gb[gb.ok].accession.astype(str))
res={}
if q['ตัวควบคุม_ไม่จำกัดชื่อ']['ผ่าน'] and q['ตัวควบคุม_จับคู่']['ผ่าน']:
    for tag,ok in (('ก',okA),('ข',okB)):
        t=tgt[(tgt.source_db=='BOLD')|tgt.record_id.astype(str).isin(ok)]
        a,b=counts(t); res[tag]=dict(ชนิดผ่านQC=a,ร้อยละ=round(100*a/N,1),Absent=b,ร้อยละAbsent=round(100*b/N,1),สูงเกินจริงร้อยละ=round(100*(b-20)/20,1))
    q['ผล']=res; q['ทุกทางเท่ากัน']=res['ก']==res['ข']
R['Q1']=q
# ---------- Q2 ----------
q={}; vc=gr.accession.value_counts()
q['ตัวควบคุม']=dict(เลขทะเบียนหลายแถว=int((vc>1).sum()),แถวของเลขเหล่านั้น=int(vc[vc>1].sum()),ผ่าน=(int((vc>1).sum()),int(vc[vc>1].sum()))==(1662,3576))
if q['ตัวควบคุม']['ผ่าน']:
    single=set(vc[vc==1].index.astype(str))
    g=rm[(rm.source_db=='GenBank')&rm.record_id.astype(str).isin(single)&rm.marker.notna()]
    out={}
    for tag,keepmito in (('ก',False),('ข',True)):
        x=g if keepmito else g[~g.from_mitogenome.astype(str).str.lower().isin(['true','1'])]
        k=x.groupby(['record_id','row_uid']).marker.nunique(); out[tag]=int(k[k>=2].reset_index().record_id.nunique())
    q['ผล']=out; q['ทุกทางเท่ากัน']=out['ก']==out['ข']
R['Q2']=q
# ---------- Q3 ----------
q={'ตัวควบคุม':{},'ผล':{}}; rows=[]
for m in MK:
    bg=pd.read_csv(H+f'phase3/out/barcode_gap_{m}.csv'); n=sum(1 for l in open(H+f'phase3/out/{m}_unaligned_trimmed.fasta',encoding='utf-8') if l.startswith('>'))
    q['ตัวควบคุม'][m]=dict(แถว=len(bg),ลำดับในfasta=n,ผ่าน=len(bg)==n)
    z=bg[pd.to_numeric(bg.min_inter,errors='coerce')==0]
    hdr=[l[1:].strip() for l in open(H+f'phase3/out/{m}_unaligned_trimmed.fasta',encoding='utf-8') if l.startswith('>')]
    for i,s in zip(z['index'],z.species): rows.append((m,hdr[int(i)].split('|')[0],s))
if all(v['ผ่าน'] for v in q['ตัวควบคุม'].values()):
    q['ผล']={'ก_แถวรวมทุกมาร์กเกอร์':len(rows),'ข_รหัสไม่ซ้ำ':len({r[1] for r in rows}),'ชนิด_ก':len({r[2] for r in rows}),'ชนิด_ข':len({r[2] for r in rows})}
    q['ทุกทางเท่ากัน']=q['ผล']['ก_แถวรวมทุกมาร์กเกอร์']==q['ผล']['ข_รหัสไม่ซ้ำ']
    q['รายมาร์กเกอร์']={m:sum(r[0]==m for r in rows) for m in MK}
R['Q3']=q
json.dump(R,open(D+'ผล_ฑ256.json','w',encoding='utf-8'),ensure_ascii=False,indent=1,default=str)
print(json.dumps(R,ensure_ascii=False,indent=1,default=str))
