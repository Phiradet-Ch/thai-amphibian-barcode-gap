# -*- coding: utf-8 -*-
"""ฟังก์ชันจัดการลำดับนิวคลีโอไทด์และคำนวณระยะพันธุกรรม
ใช้เฉพาะไลบรารีมาตรฐานกับ numpy"""
import re, math
import numpy as np

def clean(seq):
    """คืนลำดับตัวใหญ่ ตัวอักษรที่ไม่ใช่ ACGT หรือช่องว่าง แทนด้วย N"""
    if not isinstance(seq, str):
        return ""
    return re.sub(r"[^ACGT\-]", "N", seq.upper())

def read_fasta(path):
    heads, seqs, cur = [], [], []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur)); cur = []
                heads.append(line[1:])
            elif line:
                cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    return heads, [clean(s) for s in seqs]

def write_fasta(path, heads, seqs, width=70):
    with open(path, "w", encoding="utf-8") as f:
        for h, s in zip(heads, seqs):
            f.write(">" + h + "\n")
            for i in range(0, len(s), width):
                f.write(s[i:i+width] + "\n")

def encode(seqs):
    """แปลงลำดับที่จัดเรียงแล้วเป็นเมทริกซ์ A=0 C=1 G=2 T=3 อื่น ๆ = -1"""
    n, L = len(seqs), len(seqs[0])
    m = np.full((n, L), -1, dtype=np.int8)
    lut = {"A": 0, "C": 1, "G": 2, "T": 3}
    for i, s in enumerate(seqs):
        if len(s) != L:
            raise ValueError(f"ลำดับที่ {i} ยาว {len(s)} ไม่เท่ากับ {L} "
                             f"— ต้องจัดเรียงลำดับก่อนคำนวณระยะ")
        for j, c in enumerate(s):
            v = lut.get(c, -1)
            if v >= 0:
                m[i, j] = v
    return m

# ทรานซิชันคือ A<->G (0<->2) และ C<->T (1<->3)
_TRANSITION = {(0, 2), (2, 0), (1, 3), (3, 1)}

def pairwise_distances(mat, model="K2P", min_overlap=100):
    """คืน (เมทริกซ์ระยะ, เมทริกซ์จำนวนตำแหน่งที่เทียบได้)
       ตำแหน่งที่เทียบไม่ได้หรืออิ่มตัวคืนค่า nan

       p-distance = สัดส่วนตำแหน่งที่ต่างกัน นับเฉพาะตำแหน่งที่เทียบได้ทั้งคู่
       K2P (Kimura, 1980) แยกทรานซิชันกับทรานสเวอร์ชัน
         d = -0.5*ln((1-2P-Q) * sqrt(1-2Q))"""
    n = mat.shape[0]
    D = np.full((n, n), np.nan)
    N = np.zeros((n, n), dtype=int)
    is_tr = np.zeros((4, 4), dtype=bool)
    for a, b in _TRANSITION:
        is_tr[a, b] = True
    for i in range(n):
        D[i, i] = 0.0
        vi = mat[i]
        for j in range(i + 1, n):
            vj = mat[j]
            ok = (vi >= 0) & (vj >= 0)
            n_ok = int(ok.sum())
            N[i, j] = N[j, i] = n_ok
            if n_ok < min_overlap:
                continue
            a, b = vi[ok], vj[ok]
            diff = a != b
            n_diff = int(diff.sum())
            if model == "p":
                d = n_diff / n_ok
            else:
                n_ts = int(is_tr[a[diff], b[diff]].sum())
                n_tv = n_diff - n_ts
                P, Q = n_ts / n_ok, n_tv / n_ok
                i1, i2 = 1 - 2 * P - Q, 1 - 2 * Q
                d = np.nan if (i1 <= 0 or i2 <= 0) else \
                    -0.5 * math.log(i1 * math.sqrt(i2))
            D[i, j] = D[j, i] = d
    return D, N
