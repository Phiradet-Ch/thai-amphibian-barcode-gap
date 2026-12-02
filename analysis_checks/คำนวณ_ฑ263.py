import os,json,hashlib
from decimal import Decimal,ROUND_HALF_UP
import pandas as pd
H=os.path.expanduser('~/mnt/'); D=H+'Cowork/Claude outputs/รอบคำนวณได้_20261111/'
md=lambda p:hashlib.md5(open(p,'rb').read()).hexdigest()[:8]
assert md(D+'ประกาศ_ฑ263_TH.md')==open(D+'MANIFEST_md5.txt').read().split('ประกาศ_ฑ263_TH.md')[0].split('\n')[-1][:8]
assert md(H+'phase3/out/barcode_gap_16S.csv')=='13cf4c94'
R={}
for m in ["COI","16S","12S","CYTB","ND1","ND2"]:
    p=H+f'phase3/out/barcode_gap_{m}.csv'; fa=H+f'phase3/out/{m}_unaligned_trimmed.fasta'
    bg=pd.read_csv(p); hdr=[l[1:].strip().split('|')[0] for l in open(fa,encoding='utf-8') if l.startswith('>')]; assert len(hdr)==len(bg)
    z=bg[pd.to_numeric(bg.min_inter,errors='coerce')==0]
    R[m]={'md5':md(p),'ลำดับ':len(bg),'ชนิด':int(bg.species.nunique()),'ลำดับระยะศูนย์':len(z),'รหัสไม่ซ้ำ':len({hdr[int(i)] for i in z['index']}),
          'ชนิดที่มี':int(z.species.nunique()),'ร้อยละ':str((Decimal(100*len(z))/Decimal(len(bg))).quantize(Decimal('0.1'),ROUND_HALF_UP))}
MK=[k for k in R]
for col in ('ลำดับ','ชนิด'):
    mx=max(R[k][col] for k in MK); top=[k for k in MK if R[k][col]==mx]
    R.setdefault('_ที่หนึ่ง',{})[col]=top
R['_16S_ที่หนึ่งโดยลำพัง']=[c for c,t in R['_ที่หนึ่ง'].items() if t==['16S']]
json.dump(R,open(D+'ผล_ฑ263.json','w',encoding='utf-8'),ensure_ascii=False,indent=1); print(json.dumps(R,ensure_ascii=False,indent=1))
