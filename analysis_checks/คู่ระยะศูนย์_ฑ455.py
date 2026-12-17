# ฑ455 · หาคู่ต่างชนิดของลำดับ 16S ที่ระยะ K2P = 0 (432 ลำดับ · ฐาน fix) + สุ่ม 40 ลำดับเป็นแบบฟอร์มให้ผู้วิจัยจัดสาเหตุ · อ่านอย่างเดียว
# K2P = 0 ⇔ ไม่มีตำแหน่งต่างกัน (P = Q = 0) บนตำแหน่งที่ทั้งคู่ไม่ใช่ช่องว่าง/กำกวม · เกณฑ์ซ้อนทับ ≥ 100 ตำแหน่ง (ค่าเริ่มต้นของ 13_identification.py)
import os, sys, hashlib, numpy as np, pandas as pd, random
H = os.path.expanduser('~/mnt/'); sys.path.insert(0, H + 'phase3')
from lib.seqtools import read_fasta, encode
B = H + 'Cowork/Claude outputs/คิว1060_20261111/รันใหม่_ฑ338/ฑ428/'
FA = B + 'in/fix/16S_unaligned_trimmed.fasta'; BG = B + 'S2_fix/out_0.01/barcode_gap_16S.csv'
md = lambda p: hashlib.md5(open(p, 'rb').read()).hexdigest()[:8]
assert md(FA) == '490c0d56' and md(BG) == '4e6d2d89'
heads, seqs = read_fasta(FA); bg = pd.read_csv(BG); assert len(heads) == len(bg)
mat = encode(seqs); sp = bg.species.values; acc = [h.split('|')[0] for h in heads]
print('encode', mat.dtype, mat.shape, 'ค่าที่พบ', np.unique(mat[:50]))
ok = mat >= 0
flag = set(np.where(pd.to_numeric(bg.min_inter, errors='coerce').values == 0)[0])
mine = {}; minov = {}
for i in range(len(mat)):
    sh = ok[i] & ok                                  # ตำแหน่งเทียบได้ร่วม
    nok = sh.sum(1); nd = ((mat[i] != mat) & sh).sum(1)
    hit = np.where((nok >= 100) & (nd == 0) & (sp != sp[i]))[0]
    if len(hit): mine[i] = hit; minov[i] = int(nok[hit].min())
assert set(mine) == flag, (len(mine), len(flag), len(set(mine) ^ flag))
print('ตรงกับ barcode_gap:', len(flag), 'ลำดับ ·', len({sp[i] for i in flag}), 'ชนิด')
pairs = {}
for i, h in mine.items():
    for j in h: pairs.setdefault(tuple(sorted((sp[i], sp[j]))), set()).update({i, j})
pr = pd.DataFrame([(a, b, len(s)) for (a, b), s in pairs.items()], columns=['ชนิด_ก', 'ชนิด_ข', 'ลำดับในคู่']).sort_values('ลำดับในคู่', ascending=False)
pr['สกุลเดียวกัน'] = [a.split()[0] == b.split()[0] for a, b in zip(pr.ชนิด_ก, pr.ชนิด_ข)]
ovv = np.array(list(minov.values()))
print('คู่ชนิด', len(pr), '· สกุลเดียวกัน', int(pr['สกุลเดียวกัน'].sum()), '· ซ้อนทับต่ำสุดต่อลำดับ: มัธยฐาน', int(np.median(ovv)), 'ต่ำสุด', int(ovv.min()), '· <200:', int((ovv < 200).sum()))
assert not os.path.exists('คู่ชนิดระยะศูนย์_16S_ฑ455.tsv'); pr.to_csv('คู่ชนิดระยะศูนย์_16S_ฑ455.tsv', sep='\t', index=False)
random.seed(455); S = sorted(random.sample(sorted(flag), 40))
rows = [{'ลำดับที่': n + 1, 'เลขทะเบียน': acc[i], 'ชื่อบนลำดับ': sp[i], 'ชนิดคู่ที่ระยะศูนย์': '; '.join(sorted({sp[j] for j in mine[i]})),
         'เลขทะเบียนคู่ (สูงสุด 5)': '; '.join(acc[j] for j in mine[i][:5]), 'ซ้อนทับต่ำสุด (ตำแหน่ง)': minov[i],
         'สาเหตุ (ติดป้ายผิด / ชื่อพ้อง / ซ้อนทับสั้น / ชนิดใกล้ชิดหรือขอบเขตไม่ชัด / introgression / ไม่แน่ใจ)': '', 'หมายเหตุ': ''} for n, i in enumerate(S)]
assert not os.path.exists('แบบฟอร์มสุ่ม40_16S_ฑ455.tsv'); pd.DataFrame(rows).to_csv('แบบฟอร์มสุ่ม40_16S_ฑ455.tsv', sep='\t', index=False)
for f in ('คู่ชนิดระยะศูนย์_16S_ฑ455.tsv', 'แบบฟอร์มสุ่ม40_16S_ฑ455.tsv'): print(f, md(f))
print(pr.head(12).to_string(index=False))
