# -*- coding: utf-8 -*-
import _guard_pipeline_folder  # ฑ289 ด่านโฟลเดอร์ท่อ · รันในสำเนาเท่านั้น
"""ทดสอบตรรกะระยะพันธุกรรมและการระบุชนิด ด้วยข้อมูลที่ทราบคำตอบล่วงหน้า"""
import os, sys, math, random, subprocess, tempfile
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)
import numpy as np, pandas as pd
from lib.seqtools import encode, pairwise_distances, write_fasta, read_fasta

fails = []
def check(c, m):
    print(("  PASS " if c else "  FAIL ") + m)
    if not c: fails.append(m)

print("=== สูตรระยะพันธุกรรม ===")
base = "ACGT" * 50                      # 200 bp
one_ts = "G" + base[1:]                 # ต่าง 1 ตำแหน่ง A->G เป็นทรานซิชัน
one_tv = "C" + base[1:]                 # ต่าง 1 ตำแหน่ง A->C เป็นทรานสเวอร์ชัน
m = encode([base, one_ts, one_tv])
Dp, _ = pairwise_distances(m, "p", 50)
Dk, _ = pairwise_distances(m, "K2P", 50)
check(abs(Dp[0,1] - 1/200) < 1e-12, "p-distance ตรงกับค่าที่คำนวณมือ")
P, Q = 1/200, 0
check(abs(Dk[0,1] - (-0.5*math.log((1-2*P-Q)*math.sqrt(1-2*Q)))) < 1e-12,
      "K2P ทรานซิชันตรงกับสูตร Kimura (1980)")
P, Q = 0, 1/200
check(abs(Dk[0,2] - (-0.5*math.log((1-2*P-Q)*math.sqrt(1-2*Q)))) < 1e-12,
      "K2P ทรานสเวอร์ชันตรงกับสูตร")
# หมายเหตุ ที่ระยะต่ำมาก ค่า K2P ของทรานซิชันกับทรานสเวอร์ชันเกือบเท่ากัน
# ความต่างของสองประเภทจะเห็นชัดเมื่อระยะสูงขึ้น จึงทดสอบด้วยเงื่อนไขที่มีความหมาย
many_ts = "".join("G" if (i % 4 == 0) else c for i, c in enumerate(base))
m3 = encode([base, many_ts])
Dk3, _ = pairwise_distances(m3, "K2P", 50)
Dp3, _ = pairwise_distances(m3, "p", 50)
check(Dk3[0,1] >= Dp3[0,1],
      f"K2P ไม่ต่ำกว่า p-distance เสมอ ({Dk3[0,1]:.4f} vs {Dp3[0,1]:.4f})")
few = encode([base, one_ts])
Dk4, _ = pairwise_distances(few, "K2P", 50)
check(Dk3[0,1] > Dk4[0,1], "ยิ่งต่างกันมาก ระยะยิ่งสูงขึ้น")
check(Dk[0,0] == 0.0, "ระยะกับตัวเองเป็นศูนย์")

print("\n=== ตำแหน่งที่เทียบไม่ได้ ===")
short = "N"*150 + base[150:]            # ซ้อนทับจริงแค่ 50 ตำแหน่ง
m2 = encode([base, short])
D2, N2 = pairwise_distances(m2, "K2P", min_overlap=100)
check(np.isnan(D2[0,1]), "ซ้อนทับน้อยกว่าเกณฑ์คืนค่า nan")
check(N2[0,1] == 50, f"นับตำแหน่งที่เทียบได้ถูกต้อง (ได้ {N2[0,1]})")
D3, _ = pairwise_distances(m2, "K2P", min_overlap=10)
check(not np.isnan(D3[0,1]), "ลดเกณฑ์ซ้อนทับแล้วคำนวณได้")

print("\n=== ช่องว่างบาร์โค้ดและการระบุชนิด ===")
sys.path.insert(0, BASE)
import importlib.util
spec = importlib.util.spec_from_file_location("idmod",
        os.path.join(BASE, "13_identification.py"))
idmod = importlib.util.module_from_spec(spec)
sys.argv = ["x"]
spec.loader.exec_module(idmod)

random.seed(1)
def mutate(s, k):
    s = list(s)
    for p in random.sample(range(len(s)), k):
        s[p] = random.choice([c for c in "ACGT" if c != s[p]])
    return "".join(s)

anc = "".join(random.choice("ACGT") for _ in range(600))
# ชนิด A และ B แยกกันชัด (ต่างกันมาก) ภายในชนิดต่างกันน้อย
spA = [mutate(anc, 2) for _ in range(3)]
ancB = mutate(anc, 60)
spB = [mutate(ancB, 2) for _ in range(3)]
seqs = spA + spB
sp = ["Genus aaa"]*3 + ["Genus bbb"]*3
D, _ = pairwise_distances(encode(seqs), "K2P", 100)

gap = idmod.barcode_gap(D, sp)
check(bool(gap.has_gap.all()), "ชนิดที่แยกกันชัด ต้องมีช่องว่างบาร์โค้ดทุกลำดับ")

res = idmod.identification_test(D, sp, threshold=0.03)
check((res.BM == "correct").all(), "Best Match ระบุถูกทุกลำดับ")
check((res.BCM == "correct").all(), "Best Close Match ระบุถูกทุกลำดับ")

# เกณฑ์เข้มมากจนไม่มีอะไรใกล้พอ ต้องตอบว่าระบุไม่ได้ ไม่ใช่ระบุผิด
res2 = idmod.identification_test(D, sp, threshold=0.0001)
check((res2.BCM == "no_identification").all(),
      "เกณฑ์เข้มเกินไป ต้องตอบว่าระบุไม่ได้ ไม่ใช่ระบุผิด")
check((res2.BM == "correct").all(), "Best Match ไม่ขึ้นกับเกณฑ์")

# กรณีชนิดซ้อนทับกัน ต้องจับได้ว่าระบุผิด
spC = [mutate(anc, 2) for _ in range(3)]
seqs2 = spA + spC
sp2 = ["Genus aaa"]*3 + ["Genus ccc"]*3
D4, _ = pairwise_distances(encode(seqs2), "K2P", 100)
res3 = idmod.identification_test(D4, sp2, threshold=0.03)
check((res3.BM == "incorrect").any(),
      "ชนิดที่ลำดับซ้อนทับกัน ต้องมีการระบุผิดปรากฏ")
gap2 = idmod.barcode_gap(D4, sp2)
check(not gap2.has_gap.all(), "ชนิดที่ซ้อนทับกัน ต้องไม่มีช่องว่างบาร์โค้ดครบทุกลำดับ")

print("\n=== All Species Barcodes (ASB) ===")
# ASB ต่างจาก BM ตรงที่ต้องตรงทุกลำดับที่อยู่ในระยะเกณฑ์ ไม่ใช่แค่ตัวที่ใกล้ที่สุด
# สร้างกรณีที่ตัวใกล้ที่สุดถูก แต่มีชนิดอื่นอยู่ในระยะเกณฑ์ด้วย
anc2 = "".join(random.choice("ACGT") for _ in range(600))
near_self  = mutate(anc2, 2)      # ร่วมชนิด ใกล้มาก
other_close = mutate(anc2, 8)     # ต่างชนิด แต่ยังอยู่ในระยะเกณฑ์
seqs3 = [anc2, near_self, other_close]
sp3 = ["Genus aaa", "Genus aaa", "Genus ddd"]
D5, _ = pairwise_distances(encode(seqs3), "K2P", 100)
r_loose = idmod.identification_test(D5, sp3, threshold=0.05)   # เกณฑ์กว้าง
r_tight = idmod.identification_test(D5, sp3, threshold=0.006)  # เกณฑ์แคบ
check(r_loose.loc[0, "BM"] == "correct", "BM ดูเฉพาะตัวที่ใกล้ที่สุด จึงถูก")
check(r_loose.loc[0, "ASB"] == "ambiguous",
      f"ASB จับได้ว่ามีชนิดอื่นอยู่ในระยะเกณฑ์ (ได้ {r_loose.loc[0,'ASB']})")
check(r_tight.loc[0, "ASB"] == "correct",
      "เมื่อเกณฑ์แคบจนเหลือแต่ร่วมชนิด ASB ต้องถูก")
# ASB ต้องขึ้นกับเกณฑ์ ต่างจาก BM
check(r_loose.loc[0, "BM"] == r_tight.loc[0, "BM"], "BM ไม่ขึ้นกับเกณฑ์")
check(r_loose.loc[0, "ASB"] != r_tight.loc[0, "ASB"], "ASB ขึ้นกับเกณฑ์")
# ลำดับที่ไม่มีอะไรอยู่ในระยะเกณฑ์เลย ต้องตอบว่าระบุไม่ได้
r_none = idmod.identification_test(D5, sp3, threshold=1e-9)
check((r_none.ASB == "no_identification").all(),
      "ไม่มีลำดับใดอยู่ในระยะเกณฑ์ ASB ต้องตอบว่าระบุไม่ได้")

print("\n=== มิติที่ 7 รายชนิด (D7) ===")
d7 = idmod.d7_by_species(r_loose)
# Genus ddd มีลำดับเดียว หลังตัดตัวเองออกจากคลังไม่เหลือลำดับร่วมชนิด จึงทดสอบไม่ได้
# ต้องไม่มีค่า D7 เลย ไม่ใช่ได้ 0 (การไม่มีหลักฐานไม่ใช่หลักฐานของความล้มเหลว · ฑ179)
check(list(r_loose.testable) == [True, True, False],
      f"คอลัมน์ testable: ลำดับเดี่ยวทดสอบไม่ได้ (ได้ {list(r_loose.testable)})")
check(list(d7.species) == ["Genus aaa"],
      f"ชนิดที่ทดสอบไม่ได้ไม่มีค่า D7 ไม่ใช่ 0 (ได้ {list(d7.species)})")
check(set(d7.columns) >= {"species", "D7_discrimination", "n_seq"},
      "มีคอลัมน์ครบตามที่ระยะที่ 2 ต้องใช้")
check(d7.D7_discrimination.between(0, 1).all(), "ค่า D7 อยู่ในช่วง 0 ถึง 1")
# ชนิดที่ระบุถูกทุกลำดับต้องได้ 1.0
res_perfect = idmod.identification_test(D, sp, threshold=0.03)
d7p = idmod.d7_by_species(res_perfect)
check((d7p.D7_discrimination == 1.0).all(),
      "ชนิดที่ระบุถูกทุกลำดับต้องได้ D7 เท่ากับ 1")
# ชนิดที่ระบุผิดทุกลำดับต้องได้ 0
d7z = idmod.d7_by_species(idmod.identification_test(D4, sp2, threshold=0.03))
check((d7z.D7_discrimination == 0.0).any(),
      "ชนิดที่ระบุผิดทุกลำดับต้องได้ D7 เท่ากับ 0")
# ลำดับที่คำนวณระยะไม่ได้ ต้องไม่ถูกนับเป็นความล้มเหลว
# ใส่คอลัมน์ BM ที่ให้ผลต่างกันไว้ด้วย เพื่อให้จับได้ถ้ามีใครเปลี่ยนไปอ่านคอลัมน์ผิด
import pandas as _pd
# ตารางผลที่เขียนเอง ทดสอบการนับของ d7_by_species แยกจาก identification_test
fake = _pd.DataFrame({"species": ["A","A","A","B","B"],
                      "BCM": ["correct","incorrect","no_data","correct","correct"],
                      "BM":  ["incorrect","incorrect","incorrect","incorrect","incorrect"],
                      "testable": [True, True, False, True, True]})
d7n = idmod.d7_by_species(fake)
check(int(d7n[d7n.species=="A"].n_seq.iloc[0]) == 2,
      "ไม่นับลำดับที่ทดสอบไม่ได้เข้าตัวส่วนของ D7")
check(float(d7n[d7n.species=="A"].D7_discrimination.iloc[0]) == 0.5,
      "D7 อ่านจากคอลัมน์ BCM ไม่ใช่ BM")
try:
    idmod.d7_by_species(fake.drop(columns="testable")); _ok = False
except ValueError:
    _ok = True
check(_ok, "ไม่มีคอลัมน์ testable ต้องหยุด ไม่เดาเอง")

# นิยามตามกลไก (ข): ชนิดที่มีสองลำดับแต่ซ้อนทับกันไม่ถึง 100 bp
# ทั้งสองลำดับใช้ได้ (มีระยะกับชนิดอื่น) แต่ไม่มีระยะกับลำดับร่วมชนิด จึงทดสอบไม่ได้
_L = 600; _b = "".join(random.choice("ACGT") for _ in range(_L))
_x1 = _b[:300] + "-"*300; _x2 = "-"*300 + _b[300:]
_y1 = mutate(_b, 6); _y2 = mutate(_b, 6)
_Dm, _ = pairwise_distances(encode([_x1, _x2, _y1, _y2]), "K2P", 100)
check(np.isnan(_Dm[0, 1]), "สองลำดับร่วมชนิดที่ไม่ซ้อนทับ คำนวณระยะไม่ได้")
_rm = idmod.identification_test(_Dm, ["Genus xxx","Genus xxx","Genus yyy","Genus yyy"], 0.03)
check(list(_rm.testable) == [False, False, True, True],
      f"ลำดับที่ไม่เหลือลำดับร่วมชนิดที่คำนวณระยะได้ ทดสอบไม่ได้แม้ชนิดมีสองลำดับ (ได้ {list(_rm.testable)})")
check(list(idmod.d7_by_species(_rm).species) == ["Genus yyy"],
      "ชนิดที่ทดสอบไม่ได้ตามกลไกไม่มีค่า D7")

# ต้องนับเฉพาะ correct เท่านั้น
# no_identification คือไม่มีลำดับใดใกล้พอ และ ambiguous คือแยกชนิดไม่ขาด
# ทั้งสองกรณีไม่ใช่การจำแนกสำเร็จ ถ้านับรวมเข้าไป ชนิดที่จำแนกได้แย่
# จะได้ค่า D7 ใกล้ 1 แล้วไหลเข้าดัชนี BRI เจ็ดมิติโดยไม่มีสัญญาณเตือน
mixed = _pd.DataFrame({"species": ["A"]*3,
                       "BCM": ["correct", "no_identification", "ambiguous"],
                       "testable": [True]*3})
check(abs(idmod.d7_by_species(mixed).D7_discrimination.iloc[0] - 1/3) < 1e-12,
      "นับเฉพาะ correct เท่านั้น ระบุไม่ได้และก้ำกึ่งไม่ใช่การจำแนกสำเร็จ")

print("\n=== กรณีระยะเสมอกันพอดี ===")
# ต้องตรึงพฤติกรรมว่าช่องว่างต้องแยกจากกันจริง ไม่ใช่แค่ชนกัน
n_pos = 600
s_a1 = anc2
s_a2 = mutate(anc2, 6)
D6 = np.array([[0.0, 0.01, 0.01],
               [0.01, 0.0, 0.02],
               [0.01, 0.02, 0.0]])
sp6 = ["Genus aaa", "Genus aaa", "Genus eee"]
g6 = idmod.barcode_gap(D6, sp6)
check(bool(g6.loc[0, "gap_assessable"]), "ลำดับที่มีทั้งร่วมชนิดและต่างชนิด ประเมินได้")
check(g6.loc[0, "has_gap"] == 0.0 or g6.loc[0, "has_gap"] is False,
      "ระยะภายในชนิดเท่ากับระยะต่างชนิดพอดี ต้องถือว่าไม่มีช่องว่าง")

print("\n=== แยกกรณีประเมินไม่ได้ออกจากไม่มีช่องว่าง ===")
D7m = np.array([[0.0, 0.05], [0.05, 0.0]])
sp7 = ["Genus fff", "Genus ggg"]     # ชนิดละหนึ่งลำดับ ไม่มีร่วมชนิดเลย
g7 = idmod.barcode_gap(D7m, sp7)
check(not g7.gap_assessable.any(), "ชนิดที่มีลำดับเดียว ต้องถูกทำเครื่องหมายว่าประเมินไม่ได้")
check(g7.has_gap.isna().all(),
      "ชนิดที่ประเมินไม่ได้ ต้องเป็น NaN ไม่ใช่ False เพื่อไม่ให้นับผิดตอนอ่าน CSV")

print("\n=== กรณีระยะเท่ากับเกณฑ์พอดี ===")
# ต้องตรึงพฤติกรรมที่ขอบเขต เพราะการเปลี่ยน <= เป็น < หรือกลับกัน
# จะเปลี่ยนผลเฉพาะกรณีนี้กรณีเดียว และไม่มีทางจับได้จากข้อมูลสุ่ม
TH = 0.03
Db = np.array([[0.00, TH,   0.20],
               [TH,   0.00, 0.20],
               [0.20, 0.20, 0.00]])
spb = ["Genus aaa", "Genus hhh", "Genus iii"]
rb = idmod.identification_test(Db, spb, threshold=TH)
check(rb.loc[0, "ASB"] == "incorrect",
      f"ระยะเท่ากับเกณฑ์พอดี ต้องนับว่าอยู่ในเกณฑ์ (ได้ {rb.loc[0,'ASB']})")
check(rb.loc[0, "BCM"] == "incorrect",
      f"BCM ที่ระยะเท่ากับเกณฑ์พอดี ต้องยังระบุ ไม่ใช่ตอบว่าระบุไม่ได้ "
      f"(ได้ {rb.loc[0,'BCM']})")
# ขยับให้เกินเกณฑ์เพียงเล็กน้อย ต้องเปลี่ยนเป็นระบุไม่ได้
Dc = Db.copy(); Dc[0,1] = Dc[1,0] = TH + 1e-9
rc = idmod.identification_test(Dc, spb, threshold=TH)
check(rc.loc[0, "BCM"] == "no_identification",
      "เกินเกณฑ์แม้เพียงเล็กน้อย BCM ต้องตอบว่าระบุไม่ได้")
check(rc.loc[0, "ASB"] == "no_identification",
      "เกินเกณฑ์แม้เพียงเล็กน้อย ASB ต้องตอบว่าระบุไม่ได้")

print("\n=== 13 ตัวหารของอัตราคือลำดับที่ทดสอบได้ ===")
import subprocess as _sq, tempfile as _tq, shutil as _hq
_TQ = _tq.mkdtemp(prefix="phase3_den_")
_WQ = os.path.join(_TQ, "p")
_hq.copytree(BASE, _WQ, ignore=_hq.ignore_patterns("out", "data", "__pycache__"))
_OQ = os.path.join(_WQ, "out"); os.makedirs(_OQ, exist_ok=True)
from lib.seqtools import write_fasta as _wq
_aq = "".join(random.choice("ACGT") for _ in range(600)); _bq = mutate(_aq, 90)
# ชนิด A สามลำดับใกล้กัน ระบุถูกทั้งหมด · ชนิด B ลำดับเดียว ทดสอบไม่ได้
_hq_ = [f"Q{_i}|Genus aaa|Thailand" for _i in range(3)] + ["Q9|Genus bbb|Thailand"]
_sq_ = [mutate(_aq, 2) for _ in range(3)] + [_bq]
_wq(os.path.join(_OQ, "COI_unaligned_trimmed.fasta"), _hq_, _sq_)
_sq.run([sys.executable, os.path.join(_WQ, "13_identification.py"),
         os.path.join(_OQ, "COI_unaligned_trimmed.fasta"), "--marker", "COI"],
        capture_output=True, text=True, cwd=_WQ)
_sumq = pd.read_csv(os.path.join(_OQ, "identification_summary_COI.csv")).set_index("วิธี")
check(int(_sumq.loc["BCM", "ทดสอบไม่ได้"]) == 1, "สรุปรายงานจำนวนที่ทดสอบไม่ได้แยก")
check(float(_sumq.loc["BCM", "ร้อยละถูกต้อง"]) == 100.0,
      f"ร้อยละหารด้วยลำดับที่ทดสอบได้ ไม่ใช่ทุกลำดับ (ได้ {_sumq.loc['BCM','ร้อยละถูกต้อง']})")
check(int(_sumq.loc["BCM", ["correct","ambiguous","incorrect","no_identification","no_data"]].sum()) == 3,
      "จำนวนในแต่ละสถานะนับเฉพาะลำดับที่ทดสอบได้")
_hq.rmtree(_TQ, ignore_errors=True)

print("\n=== 13 ผลของสองชุดข้อมูลต้องไม่ทับกัน ===")
import subprocess as _sp, tempfile as _tf, shutil as _sh
_T2 = _tf.mkdtemp(prefix="phase3_lbl_")
_W2 = os.path.join(_T2, "p")
_sh.copytree(BASE, _W2, ignore=_sh.ignore_patterns("out", "data", "__pycache__"))
_O2 = os.path.join(_W2, "out"); os.makedirs(_O2, exist_ok=True)
from lib.seqtools import write_fasta as _wf
_anc = "".join(random.choice("ACGT") for _ in range(600))
for _stem in ["ND1_unaligned_trimmed", "ND1_ml300_trimmed"]:
    _h, _s = [], []
    for _i in range(3):
        _a = mutate(_anc, 40*(_i+1))
        for _j in range(3):
            _h.append(f"X{_i}{_j}|Genus sp{_i}|Thailand"); _s.append(mutate(_a, 2))
    _wf(os.path.join(_O2, _stem + ".fasta"), _h, _s)
for _stem in ["ND1_unaligned_trimmed", "ND1_ml300_trimmed"]:
    _sp.run([sys.executable, os.path.join(_W2, "13_identification.py"),
             os.path.join(_O2, _stem + ".fasta"), "--marker", "ND1"],
            capture_output=True, text=True, cwd=_W2)
_files = set(os.listdir(_O2))
check("D7_by_species_ND1.csv" in _files and "D7_by_species_ND1_ml300.csv" in _files,
      "เขียนไฟล์ D7 แยกตามชุดข้อมูล ไม่ทับกัน")
check("identification_summary_ND1.csv" in _files and
      "identification_summary_ND1_ml300.csv" in _files,
      "ตารางสรุปก็แยกตามชุดเช่นกัน")
_r = _sp.run([sys.executable, os.path.join(_W2, "13_identification.py"),
              os.path.join(_O2, "ND1_ml300_trimmed.fasta"),
              "--marker", "ND1", "--label", "custom"],
             capture_output=True, text=True, cwd=_W2)
check("D7_by_species_ND1_custom.csv" in os.listdir(_O2),
      "กำหนดป้ายกำกับเองได้ด้วย --label")
# ป้ายที่ขึ้นต้นด้วยชื่อมาร์กเกอร์อยู่แล้ว ต้องไม่เติมชื่อมาร์กเกอร์ซ้ำ
_sp.run([sys.executable, os.path.join(_W2, "13_identification.py"),
         os.path.join(_O2, "ND1_ml300_trimmed.fasta"),
         "--marker", "ND1", "--label", "ND1_strict"],
        capture_output=True, text=True, cwd=_W2)
_ls = os.listdir(_O2)
check("D7_by_species_ND1_strict.csv" in _ls,
      "ป้ายที่ขึ้นต้นด้วยชื่อมาร์กเกอร์ ไม่ถูกเติมซ้ำ")
check("D7_by_species_ND1_ND1_strict.csv" not in _ls,
      "ไม่เกิดชื่อไฟล์ซ้ำซ้อนแบบ ND1_ND1_strict")
_sh.rmtree(_T2, ignore_errors=True)

print("\n=== 14 ตรวจสอบไขว้ช่องว่างบาร์โค้ดกับ BIN ===")
import subprocess as _s3, tempfile as _t3, shutil as _h3
_T3 = _t3.mkdtemp(prefix="phase3_gb_")
_W3 = os.path.join(_T3, "p")
_h3.copytree(BASE, _W3, ignore=_h3.ignore_patterns("out", "data", "__pycache__"))
_O3 = os.path.join(_W3, "out"); _D3 = os.path.join(_W3, "data")
os.makedirs(_O3, exist_ok=True); os.makedirs(_D3, exist_ok=True)

def _mk(corr):
    """สร้างข้อมูลที่ max_intra สัมพันธ์กับ max_bins หรือไม่สัมพันธ์"""
    _sp2 = [f"Genus g{i}" for i in range(24)]
    _b = np.array([1 + (i % 8) for i in range(24)])
    _rows = []
    for _i, (_s, _nb) in enumerate(zip(_sp2, _b)):
        _mi = 0.01 * _nb if corr else 0.01 * ((7 - _i % 8) + 1)
        for _j in range(3):
            _rows.append(dict(species=_s, max_intra=_mi, min_inter=0.05,
                              gap_assessable=True, has_gap=_mi < 0.05))
    pd.DataFrame(_rows).to_csv(os.path.join(_O3, "barcode_gap_T.csv"), index=False)
    pd.DataFrame(dict(accepted_name=_sp2, max_bins=_b)).to_csv(
        os.path.join(_D3, "species_bri_extended.csv"), index=False)

def _run14():
    return _s3.run([sys.executable, os.path.join(_W3, "14_gap_vs_bin.py"),
                    "--gap", os.path.join(_O3, "barcode_gap_T.csv"),
                    "--marker", "T"], capture_output=True, text=True, cwd=_W3)

_mk(True)
_r = _run14()
check(_r.returncode == 0, "14 รันผ่าน")
check("ชี้ไปทางเดียวกันอย่างชัดเจน" in _r.stdout,
      "จับได้เมื่อสองวิธีชี้ตรงกัน")
_g = pd.read_csv(os.path.join(_O3, "gap_vs_bin_T_median.csv"))
check(len(_g) == 24, f"สรุประดับชนิดครบ (ได้ {len(_g)})")
check({"intra", "intra_max", "max_bins", "multi_bin", "no_gap"} <= set(_g.columns),
      "มีคอลัมน์ที่ใช้ทำตารางไขว้ครบ")

_mk(False)
_r2 = _run14()
check("ชี้ไปทางเดียวกันอย่างชัดเจน" not in _r2.stdout,
      "ไม่รายงานผลบวกลวงเมื่อไม่มีความสัมพันธ์")

# ความสัมพันธ์ปลอมที่ส่งผ่านจำนวนลำดับ ต้องถูกจับได้
_sp3 = [f"Genus q{i}" for i in range(40)]
_ns = np.array([3 + (i * 3) % 55 for i in range(40)])
_bn = np.maximum(1, (_ns / 10).astype(int))
_rw = []
for _s, _n, _b in zip(_sp3, _ns, _bn):
    _base = 0.02 + 0.0005 * _n          # intra ขึ้นกับจำนวนลำดับ ไม่ใช่กับ BIN
    for _j in range(_n):
        _rw.append(dict(species=_s, max_intra=_base, min_inter=0.05,
                        gap_assessable=True, has_gap=_base < 0.05))
pd.DataFrame(_rw).to_csv(os.path.join(_O3, "barcode_gap_T.csv"), index=False)
pd.DataFrame(dict(accepted_name=_sp3, max_bins=_bn)).to_csv(
    os.path.join(_D3, "species_bri_extended.csv"), index=False)
_r3 = _run14()
check("rho (partial)" in _r3.stdout, "รายงานสหสัมพันธ์แบบควบคุมจำนวนลำดับ")
check("ส่งผ่านจำนวนลำดับ" in _r3.stdout,
      "จับได้ว่าความสัมพันธ์ส่งผ่านตัวแปรที่สาม")
check("ชี้ไปทางเดียวกันอย่างชัดเจน" not in _r3.stdout,
      "ไม่สรุปว่าสองวิธีชี้ตรงกันเมื่อเป็นความสัมพันธ์ปลอม")

# รันหลายชุดเพื่อเปรียบเทียบ ต้องไม่เขียนทับกันเอง
_sh4 = os.path.join(_O3, "barcode_gap_T_clean.csv")
_sh.copyfile(os.path.join(_O3, "barcode_gap_T.csv"), _sh4)
def _r14(*extra):
    return _s3.run([sys.executable, os.path.join(_W3, "14_gap_vs_bin.py"),
                    *extra], capture_output=True, text=True, cwd=_W3)
_r14("--gap", os.path.join(_O3, "barcode_gap_T.csv"), "--marker", "T",
     "--intra-stat", "max")
_r14("--gap", os.path.join(_O3, "barcode_gap_T.csv"), "--marker", "T")
_r14("--gap", _sh4, "--marker", "T")
_r14("--gap", os.path.join(_O3, "barcode_gap_T.csv"), "--marker", "T",
     "--label", "custom")
_gf = sorted(f for f in os.listdir(_O3) if f.startswith("gap_vs_bin"))
check(len(_gf) >= 4, f"เขียนไฟล์แยกทุกชุด ไม่ทับกัน (ได้ {len(_gf)}: {_gf})")
check("gap_vs_bin_T_max.csv" in _gf and "gap_vs_bin_T_median.csv" in _gf,
      "ป้ายกำกับแยกตามสถิติที่ใช้")
check("gap_vs_bin_T_clean_median.csv" in _gf,
      "ป้ายกำกับแยกตามชุดข้อมูลที่ป้อนเข้ามา")
check("gap_vs_bin_T_custom.csv" in _gf, "กำหนดป้ายเองได้ด้วย --label")

print("\n=== 15 ตรวจหาลำดับที่วางผิดในแนวเรียง ===")
_L3 = 600
_a3 = "".join(random.choice("ACGT") for _ in range(_L3))
_h3l, _s3l = [], []
for _i in range(8):                      # ลำดับปกติของชนิดเดียวกัน
    _h3l.append(f"OK{_i}|Genus zz|Thailand"); _s3l.append(mutate(_a3, 5))
_bad = "".join(random.choice("ACGT") for _ in range(_L3))   # ลำดับที่ไม่เกี่ยวข้อง
_h3l.append("BAD1|Genus zz|Thailand"); _s3l.append(_bad)
_h3l.append("OTH1|Genus yy|Laos"); _s3l.append(mutate(_a3, 60))
from lib.seqtools import write_fasta as _wf3
_wf3(os.path.join(_O3, "T2_trimmed.fasta"), _h3l, _s3l)
_r4 = _sp.run([sys.executable, os.path.join(_W3, "15_flag_misplaced.py"),
               os.path.join(_O3, "T2_trimmed.fasta"), "--marker", "T2",
               "--write-clean"], capture_output=True, text=True, cwd=_W3)
check(_r4.returncode == 0, "15 รันผ่าน")
_mis = os.path.join(_O3, "misplaced_sequences_T2.csv")
if os.path.exists(_mis):
    _md = pd.read_csv(_mis)
    check(list(_md.accession) == ["BAD1"],
          f"ชี้ลำดับที่วางผิดได้ตรงเส้นเดียว (ได้ {list(_md.accession)})")
else:
    check(False, "ควรเขียนไฟล์ misplaced_sequences")

# ต้องแยก "ลำดับวางผิด" ออกจาก "กลุ่มแตกต่างภายในชื่อเดียวกัน" ได้
# มิฉะนั้นจะตัดหลักฐานของชนิดซ่อนเร้นทิ้ง ซึ่งเป็นสมมติฐานที่กำลังทดสอบอยู่
_L4 = 600
_an = "".join(random.choice("ACGT") for _ in range(_L4))
_h4, _s4 = [], []
for _i in range(19):
    _h4.append(f"A{_i}|Genus artifact|TH"); _s4.append(mutate(_an, 6))
_h4.append("ABAD|Genus artifact|TH")
_s4.append("".join(random.choice("ACGT") for _ in range(_L4)))
_c1, _c2 = mutate(_an, 10), mutate(_an, 260)
for _i in range(12):
    _h4.append(f"C{_i}|Genus cryptic|TH"); _s4.append(mutate(_c1, 5))
for _i in range(8):
    _h4.append(f"D{_i}|Genus cryptic|TH"); _s4.append(mutate(_c2, 5))
_wf3(os.path.join(_O3, "SPL_trimmed.fasta"), _h4, _s4)
_r5 = _sp.run([sys.executable, os.path.join(_W3, "15_flag_misplaced.py"),
               os.path.join(_O3, "SPL_trimmed.fasta"), "--marker", "SPL",
               "--write-clean"], capture_output=True, text=True, cwd=_W3)
_st5 = pd.read_csv(os.path.join(_O3, "intra_stats_SPL.csv"))
_cry = _st5[_st5.species == "Genus cryptic"]
_art = _st5[_st5.species == "Genus artifact"]
check(set(_cry[_cry.category != "ok"].category) == {"divergent_cluster"},
      "ก้อนส่วนน้อยที่คล้ายกันเอง ถูกจัดเป็นกลุ่มแตกต่าง ไม่ใช่ลำดับวางผิด")
check(list(_art[_art.category == "misplaced"].accession) == ["ABAD"],
      "ลำดับเดี่ยวที่ไม่เกาะกลุ่ม ถูกจัดเป็นลำดับวางผิด")
check(int((_st5.category == "divergent_cluster").sum()) == 8,
      f"ไม่ตัดกลุ่มแตกต่างออก (ได้ {int((_st5.category=='divergent_cluster').sum())})")
_cl5 = os.path.join(_O3, "SPL_trimmed_clean.fasta")
if os.path.exists(_cl5):
    _hc5, _ = read_fasta(_cl5)
    check(len(_hc5) == len(_h4) - 1,
          "ไฟล์ที่คัดแล้วตัดออกเฉพาะลำดับวางผิดเส้นเดียว")
    check(sum(1 for x in _hc5 if x.startswith("D")) == 8,
          "ลำดับของกลุ่มแตกต่างยังอยู่ครบในไฟล์ที่คัดแล้ว")
check(os.path.exists(os.path.join(_O3, "divergent_clusters_SPL.csv")),
      "เขียนตารางกลุ่มแตกต่างไว้เป็นข้อค้นพบ")
_st = pd.read_csv(os.path.join(_O3, "intra_stats_T2.csv"))
check({"median_intra", "max_intra", "resolved_frac"} <= set(_st.columns),
      "บันทึกสถิติรายลำดับไว้ตรวจย้อนได้")
check("ความไวต่อเกณฑ์" in _r4.stdout,
      "รายงานความไวต่อเกณฑ์ที่เลือก ไม่ใช่ค่าเดียว")
_cl = os.path.join(_O3, "T2_trimmed_clean.fasta")
check(os.path.exists(_cl), "เขียนไฟล์ที่คัดลำดับน่าสงสัยออกแล้ว")
if os.path.exists(_cl):
    _hc, _ = read_fasta(_cl)
    check(len(_hc) == len(_h3l) - 1, "คัดออกเส้นเดียว ไม่กระทบเส้นอื่น")
_h3.rmtree(_T3, ignore_errors=True)

print("\n=== 16 โครงสร้างการแบ่งก้อน ต้องไม่ขึ้นกับสเกลของระยะ ===")
_T6 = _t3.mkdtemp(prefix="phase3_cs_")
_W6 = os.path.join(_T6, "p")
_h3.copytree(BASE, _W6, ignore=_h3.ignore_patterns("out", "data", "__pycache__"))
_O6 = os.path.join(_W6, "out"); os.makedirs(_O6, exist_ok=True)
_L6 = 800
_an6 = "".join(random.choice("ACGT") for _ in range(_L6))
_h6, _s6 = [], []
for _i in range(12):                       # ก้อนเดียว ไม่มีโครงสร้าง
    _h6.append(f"S{_i}|Genus single|TH"); _s6.append(mutate(_an6, 8))
_c1, _c2 = mutate(_an6, 10), mutate(_an6, 45)      # สองก้อน ระยะน้อย
for _i in range(8):
    _h6.append(f"L{_i}|Genus lowdiv|TH"); _s6.append(mutate(_c1, 4))
for _i in range(6):
    _h6.append(f"M{_i}|Genus lowdiv|TH"); _s6.append(mutate(_c2, 4))
_d1, _d2 = mutate(_an6, 10), mutate(_an6, 220)     # สองก้อน ระยะมาก
for _i in range(8):
    _h6.append(f"H{_i}|Genus highdiv|TH"); _s6.append(mutate(_d1, 4))
for _i in range(6):
    _h6.append(f"I{_i}|Genus highdiv|TH"); _s6.append(mutate(_d2, 4))
_wf3(os.path.join(_O6, "RT_trimmed.fasta"), _h6, _s6)
_r6 = _sp.run([sys.executable, os.path.join(_W6, "16_cluster_structure.py"),
               os.path.join(_O6, "RT_trimmed.fasta"), "--marker", "RT"],
              capture_output=True, text=True, cwd=_W6)
check(_r6.returncode == 0, "16 รันผ่าน")
_cs = pd.read_csv(os.path.join(_O6, "cluster_structure_RT.csv")).set_index("species")
check(not bool(_cs.loc["Genus single", "structured"]),
      "ชนิดที่เป็นก้อนเดียว ต้องไม่ถูกจัดว่าแบ่งก้อน")
check(abs(_cs.loc["Genus single", "sep_ratio"] - 1.0) < 0.3,
      f"อัตราส่วนของก้อนเดียวต้องใกล้ 1 (ได้ {_cs.loc['Genus single','sep_ratio']:.2f})")
check(bool(_cs.loc["Genus lowdiv", "structured"]),
      "จับก้อนที่ระยะระหว่างก้อนต่ำได้ ซึ่งเกณฑ์ระยะสัมบูรณ์ 0.5 จะพลาด")
check(bool(_cs.loc["Genus highdiv", "structured"]),
      "จับก้อนที่ระยะระหว่างก้อนสูงได้เช่นกัน")
# หัวใจของวิธีนี้ คือทั้งสองแบบถูกจับได้ทั้งที่ระยะสัมบูรณ์ต่างกันหลายเท่า
_lo = _cs.loc["Genus lowdiv", "between"]
_hi = _cs.loc["Genus highdiv", "between"]
check(_hi / _lo >= 3,
      f"ระยะสัมบูรณ์ของสองกรณีต่างกันมาก ({_lo:.3f} เทียบ {_hi:.3f})")
check(bool(_cs.loc["Genus lowdiv", "structured"]) and
      bool(_cs.loc["Genus highdiv", "structured"]),
      "เกณฑ์อัตราส่วนจับได้ทั้งสองกรณี จึงเทียบข้ามมาร์กเกอร์ได้")
check("ความไวต่อเกณฑ์อัตราส่วน" in _r6.stdout,
      "รายงานความไวต่อเกณฑ์อัตราส่วน")

# ลำดับผิดปกติเส้นเดียวต้องไม่บังโครงสร้างที่แท้จริงของชนิด
# ตั้งค่าสุ่มใหม่ตรงนี้ เพื่อให้ผลคงที่ไม่ขึ้นกับลำดับการทดสอบก่อนหน้า
random.seed(101)
_an7 = "".join(random.choice("ACGT") for _ in range(_L6))
_c3, _c4 = mutate(_an7, 10), mutate(_an7, 120)
_h7, _s7 = [], []
for _i in range(30):
    _h7.append(f"P{_i}|Genus hidden|TH"); _s7.append(mutate(_c3, 5))
for _i in range(20):
    _h7.append(f"Q{_i}|Genus hidden|TH"); _s7.append(mutate(_c4, 5))
# ลำดับผิดปกติต้องยังคำนวณระยะได้ ถ้าอิ่มตัวจนเป็น nan
# split_two จะไม่เลือกมันเป็นแกนอยู่แล้ว ซึ่งเป็นคุณสมบัติที่ดีอีกอย่างของวิธีนี้
# กรณีที่ต้องทดสอบคือลำดับที่ไกลกว่าโครงสร้างจริงแต่ยังวัดได้
_h7.append("BADX|Genus hidden|TH")
_s7.append(mutate(_an7, 330))
_wf3(os.path.join(_O6, "PL_trimmed.fasta"), _h7, _s7)
def _r16(*extra):
    return _sp.run([sys.executable, os.path.join(_W6, "16_cluster_structure.py"),
                    os.path.join(_O6, "PL_trimmed.fasta"), "--marker", "PL",
                    *extra], capture_output=True, text=True, cwd=_W6)
_r16("--label", "nopeel", "--max-peel", "0")
_r16("--label", "peel3", "--max-peel", "3")
_n0 = pd.read_csv(os.path.join(_O6, "cluster_structure_PL_nopeel.csv")).iloc[0]
_n3 = pd.read_csv(os.path.join(_O6, "cluster_structure_PL_peel3.csv")).iloc[0]
check(not bool(_n0.structured),
      "ไม่ปอก: ลำดับผิดปกติเส้นเดียวชนะการแบ่ง จึงมองไม่เห็นโครงสร้าง")
check(bool(_n3.structured),
      "ปอกแล้ว: เห็นโครงสร้างที่แท้จริงของชนิด")
check(int(_n3.n_minor) >= 15,
      f"ปอกแล้วได้ก้อนเล็กขนาดจริง (ได้ {int(_n3.n_minor)})")
check(int(_n0.n_peeled) == 0 and int(_n3.n_peeled) == 1,
      f"นับจำนวนที่ปอกจริงถูกต้อง (ได้ {int(_n0.n_peeled)} และ {int(_n3.n_peeled)})")
check(os.path.exists(os.path.join(_O6, "cluster_structure_PL_nopeel.csv")) and
      os.path.exists(os.path.join(_O6, "cluster_structure_PL_peel3.csv")),
      "เขียนไฟล์แยกตามป้ายกำกับ ไม่ทับกัน")
_h3.rmtree(_T6, ignore_errors=True)

print("\n=== 17 ต้องไม่รวมค่าข้ามชุดข้อมูลเงียบ ๆ ===")
_T7 = _t3.mkdtemp(prefix="phase3_d7_")
_W7 = os.path.join(_T7, "p")
_h3.copytree(BASE, _W7, ignore=_h3.ignore_patterns("out", "data", "__pycache__"))
_O7 = os.path.join(_W7, "out"); os.makedirs(_O7, exist_ok=True)
for _tag, _v in [("16S", 0.5), ("16S_clean", 0.9), ("COI", 0.7),
                 ("12S_12S_strict", 1.0)]:
    pd.DataFrame({"species": ["Genus a"], "D7_discrimination": [_v],
                  "n_seq": [10]}).to_csv(
        os.path.join(_O7, f"D7_by_species_{_tag}.csv"), index=False)
def _r17(*extra):
    return _sp.run([sys.executable, os.path.join(_W7, "17_merge_d7.py"), *extra],
                   capture_output=True, text=True, cwd=_W7)
_ra = _r17("--exclude-label", "strict")
check(_ra.returncode != 0,
      "หยุดเมื่อมาร์กเกอร์หนึ่งมีหลายชุดข้อมูล ไม่เลือกให้เองเงียบ ๆ")
check("มีมากกว่าหนึ่งชุดข้อมูล" in _ra.stdout, "แจ้งสาเหตุที่อ่านเข้าใจ")
check("D7_by_species_16S_clean.csv" in _ra.stdout,
      "แสดงชื่อไฟล์ที่ชนกันให้เลือก")
_rb = _r17("--exclude-label", "strict", "--prefer-label", "clean")
check(_rb.returncode == 0, "ระบุ --prefer-label แล้วเดินต่อได้")
_m7 = pd.read_csv(os.path.join(_O7, "d7_by_species_merged.csv"))
check(abs(float(_m7.D7_best.iloc[0]) - 0.9) < 1e-9,
      f"ใช้ค่าจากชุดที่เลือก ไม่ใช่ค่าสูงสุดข้ามชุด (ได้ {float(_m7.D7_best.iloc[0])})")
check(int(_m7.n_markers.iloc[0]) == 2,
      "นับมาร์กเกอร์ถูกต้องหลังตัดชุดซ้ำ")
_h3.rmtree(_T7, ignore_errors=True)

print("\n=== อ่านและเขียน FASTA ===")
with tempfile.TemporaryDirectory() as td:
    p = os.path.join(td, "t.fasta")
    write_fasta(p, ["AB1|Genus aaa|Thailand", "AB2|Genus bbb|Laos"], [base, one_ts])
    h, s = read_fasta(p)
    check(h[0] == "AB1|Genus aaa|Thailand", "อ่านหัวเรื่องได้ถูกต้อง")
    check(s[0] == base, "อ่านลำดับได้ครบ")
    check(idmod.species_of(h[0]) == "Genus aaa", "แยกชื่อชนิดจากหัวเรื่องได้")

print("\n" + ("ผ่านทั้งหมด" if not fails else f"ล้มเหลว {len(fails)} รายการ"))
for f in fails: print("  -", f)
raise SystemExit(1 if fails else 0)
