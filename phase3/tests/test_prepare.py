# -*- coding: utf-8 -*-
import _guard_pipeline_folder  # ฑ289 ด่านโฟลเดอร์ท่อ · รันในสำเนาเท่านั้น
"""ทดสอบขั้นที่ 12a 12b 12c ด้วยข้อมูลจำลองที่ทราบคำตอบล่วงหน้า"""
import os, sys, random, subprocess, tempfile, shutil
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)
import numpy as np, pandas as pd
from lib.seqtools import write_fasta, read_fasta, encode

fails = []
def check(c, m):
    print(("  PASS " if c else "  FAIL ") + m)
    if not c: fails.append(m)

TD = tempfile.mkdtemp(prefix="phase3_prep_")
WORK = os.path.join(TD, "phase3")
shutil.copytree(BASE, WORK, ignore=shutil.ignore_patterns("out", "data", "__pycache__"))
OUT = os.path.join(WORK, "out"); os.makedirs(OUT, exist_ok=True)
os.makedirs(os.path.join(WORK, "data"), exist_ok=True)

def run(script, *args):
    return subprocess.run([sys.executable, os.path.join(WORK, script), *args],
                          capture_output=True, text=True, cwd=WORK)

random.seed(21)
rnd = lambda n: "".join(random.choice("ACGT") for _ in range(n))

print("=== 12a รายงานความยาว ===")
h, s = [], []
for i in range(50):
    h.append(f"N{i:03d}|Genus aaa|Thailand"); s.append(rnd(950))
for j, L in enumerate([3900, 2400]):          # ลำดับยาวผิดปกติสองเส้น
    h.append(f"L{j}|Genus bbb|Laos"); s.append(rnd(L))
write_fasta(os.path.join(OUT, "ND1_unaligned.fasta"), h, s)
r = run("12a_length_report.py")
check(r.returncode == 0, "12a รันผ่าน")
rep = pd.read_csv(os.path.join(OUT, "length_report.csv")).set_index("marker")
check(int(rep.loc["ND1", "max"]) == 3900, "รายงานความยาวสูงสุดถูกต้อง")
check(int(rep.loc["ND1", "median"]) == 950, "รายงานมัธยฐานถูกต้อง")
check(int(rep.loc["ND1", "n_over_cutoff"]) == 2,
      f"นับลำดับที่เกินเกณฑ์ได้ถูกต้อง (ได้ {int(rep.loc['ND1','n_over_cutoff'])})")
check(int(rep.loc["ND1", "suggested_cutoff"]) == int(970 * 1.2),
      "เกณฑ์ที่เสนอคำนวณจากความยาวยีนจริง")
check("12a ไม่ตัดอะไร" and len(read_fasta(os.path.join(OUT,"ND1_unaligned.fasta"))[0]) == 52,
      "12a ไม่แก้ไฟล์ต้นทาง เพียงรายงาน")

print("\n=== 12b ตัดลำดับที่ยาวผิดปกติ ===")
r = run("12b_filter_length.py")
check(r.returncode == 0, "12b รันผ่าน")
fh, fs = read_fasta(os.path.join(OUT, "ND1_filtered.fasta"))
check(len(fh) == 50, f"เหลือ 50 ลำดับ (ได้ {len(fh)})")
check(max(len(x) for x in fs) <= int(970*1.2), "ไม่มีลำดับที่ยาวเกินเกณฑ์หลงเหลือ")
rm = pd.read_csv(os.path.join(OUT, "removed_by_length.csv"))
check(len(rm) == 2 and set(rm.length) == {3900, 2400},
      "บันทึกลำดับที่ตัดออกไว้ครบเพื่อตรวจย้อน")
r2 = run("12b_filter_length.py", "--cutoff", "ND1=5000")
fh2, _ = read_fasta(os.path.join(OUT, "ND1_filtered.fasta"))
check(len(fh2) == 52, "กำหนดเกณฑ์เองได้ ตั้งกว้างแล้วไม่ตัดอะไร")

print("\n=== 12c ตัดแต่งแนวเรียงและตรวจการซ้อนทับ ===")
L = 1000
core = [random.choice("ACGT") for _ in range(L)]
h2, s2 = [], []
for i in range(20):                    # ครอบคลุมทั้งช่วง
    h2.append(f"F{i:03d}|Genus fff|Thailand")
    s2.append("".join(core))
for i in range(10):                    # ครอบคลุมเฉพาะช่วงต้น
    seq = ["-"]*L
    for j in range(300): seq[j] = core[j]
    h2.append(f"P{i:03d}|Genus ppp|Laos"); s2.append("".join(seq))
write_fasta(os.path.join(OUT, "TT_aligned.fasta"), h2, s2)
r = run("12c_trim_alignment.py", "--min-col-occupancy", "0.5",
        "--min-seq-coverage", "0.5")
check(r.returncode == 0, "12c รันผ่าน")
ts = pd.read_csv(os.path.join(OUT, "trim_summary.csv")).set_index("marker")
check(int(ts.loc["TT", "n_seq_after"]) == 20,
      f"ตัดลำดับที่ครอบคลุมสั้นออก เหลือ 20 (ได้ {int(ts.loc['TT','n_seq_after'])})")
check(int(ts.loc["TT", "aln_len_after"]) == L,
      "คอลัมน์ที่ทุกลำดับหลักมีข้อมูล ต้องถูกเก็บไว้ครบ")
check(ts.loc["TT", "pct_pairs_below_min_after"] <= ts.loc["TT", "pct_pairs_below_min_before"],
      "การซ้อนทับต้องดีขึ้นหรือเท่าเดิมหลังตัดแต่ง")
th, tsq = read_fasta(os.path.join(OUT, "TT_trimmed.fasta"))
check(len({x.split("|")[1] for x in th}) == 1,
      "ชนิดที่มีแต่ลำดับครอบคลุมสั้น ถูกตัดออกและรายงานไว้")
check(all(len(x) == int(ts.loc["TT","aln_len_after"]) for x in tsq),
      "ทุกลำดับในไฟล์ผลลัพธ์ยาวเท่ากัน")

print("\n=== 10 การจับคู่ช่วงยีนด้วยกุญแจที่ถูกต้อง ===")
import gzip
D = os.path.join(WORK, "data")
random.seed(31)
FULL = rnd(3864); MITO = rnd(16700)
rows, sqs = [], []
def add_rec(rid, gba, sp, mk, mito, seq):
    uid = len(rows)
    rows.append(dict(row_uid=uid, record_id=rid, gb_acc=gba, accepted_name=sp,
                     marker=mk, pass_qc=True, from_mitogenome=mito,
                     country="Thailand"))
    sqs.append(dict(row_uid=uid, sequence=seq))
# เรคคอร์ด BOLD ที่ record_id เป็น processid ส่วน gb_acc เป็นเลข RefSeq
for mk in ["12S", "COI"]:
    add_rec("GBMTG429-16", "NC_005794", "Genus bold", mk, False, MITO)
# เรคคอร์ดที่ติดธง from_mitogenome และมีช่วงยีนให้
add_rec("KY000002", "KY000002", "Genus mito", "12S", True, MITO)
# เรคคอร์ดปกติ
for i in range(4):
    add_rec(f"N{i}", f"N{i}", f"Genus sp{i%2}", "12S", False, rnd(900))
pd.DataFrame(rows).to_csv(os.path.join(D, "records_master.csv.gz"),
                          index=False, compression="gzip")
pd.DataFrame(sqs).to_csv(os.path.join(D, "sequences.csv.gz"),
                         index=False, compression="gzip")
pd.DataFrame([{"accession": a, "marker": m, "sequence": rnd(900)}
              for a, m in [("NC_005794","12S"), ("NC_005794","COI"),
                           ("KY000002","12S"), ("NOT_USED","COI")]])   .to_csv(os.path.join(D, "gene_regions.csv"), index=False)

r = run("10_export_fasta.py")
check(r.returncode == 0, "10 รันผ่านเมื่อมี gene_regions.csv")
out10 = r.stdout
from lib.seqtools import read_fasta as _rf
h12, s12 = _rf(os.path.join(OUT, "12S_unaligned.fasta"))
# ข้อ 2 ค้นด้วย gb_acc ไม่ใช่ record_id
check(max(len(x) for x in s12) <= 900,
      f"เรคคอร์ด BOLD ถูกแทนด้วยช่วงยีน ไม่ใช่ลำดับเต็ม (ยาวสุด {max(len(x) for x in s12)})")
# ข้อ 4 ตัวกรอง from_mitogenome ทำงานหลังการแทนช่วงยีน
check(any("KY000002" in x for x in h12),
      "เรคคอร์ดที่ติดธง from_mitogenome แต่มีช่วงยีน ต้องไม่ถูกตัดทิ้ง")
# ข้อ 3 รายงานช่วงยีนที่ไม่ถูกใช้
check("ไม่ถูกใช้" in out10, "รายงานจำนวนช่วงยีนที่ไม่ถูกใช้")
check(os.path.exists(os.path.join(OUT, "gene_regions_unused.csv")),
      "เขียนรายการช่วงยีนที่ไม่ถูกใช้ไว้ตรวจ")
un = pd.read_csv(os.path.join(OUT, "gene_regions_unused.csv"))
check(list(un.accession) == ["NOT_USED"],
      f"ระบุได้ถูกว่าช่วงใดไม่ถูกใช้ (ได้ {list(un.accession)})")
summ = pd.read_csv(os.path.join(OUT, "fasta_export_summary.csv")).set_index("marker")
check(int(summ.loc["12S", "used_gene_region"]) == 2,
      f"นับจำนวนที่ใช้ช่วงยีนถูกต้อง (ได้ {int(summ.loc['12S','used_gene_region'])})")

print("\n=== 12a เขียนรายชื่อด้วย gb_acc ===")
r = run("12a_length_report.py")
check(r.returncode == 0, "12a รันผ่าน")
lst = open(os.path.join(OUT, "multi_marker_accessions.txt"),
           encoding="utf-8").read().split()
check("NC_005794" in lst,
      "เขียนเลข accession ของ GenBank ลงรายชื่อ")
check("GBMTG429-16" not in lst,
      "ไม่เขียน processid ของ BOLD ซึ่ง NCBI หาไม่เจอ")

print("\n=== 12a จับเรคคอร์ดยาวผิดปกติที่ติดมาร์กเกอร์เดียว ===")
rows2, sqs2 = [], []
def add2(rid, sp, mk, seq):
    uid = len(rows2)
    rows2.append(dict(row_uid=uid, record_id=rid, gb_acc=rid, accepted_name=sp,
                      marker=mk, pass_qc=True, from_mitogenome=False,
                      country="Thailand"))
    sqs2.append(dict(row_uid=uid, sequence=seq))
add2("AB511292", "Amolops larutensis", "CYTB", rnd(13975))   # ยาวเกิน 3 เท่า
add2("NORMAL1", "Genus norm", "CYTB", rnd(1100))             # ปกติ
for f in os.listdir(os.path.join(WORK, "data")):
    os.remove(os.path.join(WORK, "data", f))
for f in os.listdir(OUT):
    os.remove(os.path.join(OUT, f))
pd.DataFrame(rows2).to_csv(os.path.join(WORK, "data", "records_master.csv.gz"),
                           index=False, compression="gzip")
pd.DataFrame(sqs2).to_csv(os.path.join(WORK, "data", "sequences.csv.gz"),
                          index=False, compression="gzip")
run("10_export_fasta.py")
r = run("12a_length_report.py")
check(r.returncode == 0, "12a รันผ่านกับเรคคอร์ดมาร์กเกอร์เดียว")
pth = os.path.join(OUT, "long_single_marker_accessions.txt")
check(os.path.exists(pth), "เขียนรายชื่อเรคคอร์ดยาวที่ติดมาร์กเกอร์เดียว")
if os.path.exists(pth):
    lst2 = open(pth, encoding="utf-8").read().split()
    check("AB511292" in lst2, "จับ AB511292 ที่ยาว 13,975 bp ได้")
    check("NORMAL1" not in lst2, "ไม่จับเรคคอร์ดที่ยาวปกติ")

print("\n=== 10 ปรับความยาวขั้นต่ำสำหรับวิเคราะห์ความไว ===")
rows3, sqs3 = [], []
for i in range(4):
    uid = len(rows3)
    rows3.append(dict(row_uid=uid, record_id=f"S{i}", gb_acc=f"S{i}",
                      accepted_name=f"Genus s{i}", marker="ND1", pass_qc=True,
                      from_mitogenome=False, country="Thailand"))
    sqs3.append(dict(row_uid=uid, sequence=rnd(320)))    # สั้นกว่าเกณฑ์ 400
for f in os.listdir(os.path.join(WORK, "data")):
    os.remove(os.path.join(WORK, "data", f))
pd.DataFrame(rows3).to_csv(os.path.join(WORK, "data", "records_master.csv.gz"),
                           index=False, compression="gzip")
pd.DataFrame(sqs3).to_csv(os.path.join(WORK, "data", "sequences.csv.gz"),
                          index=False, compression="gzip")
r = run("10_export_fasta.py")
check("ไม่มีลำดับที่ใช้ได้" in r.stdout or not os.path.exists(
      os.path.join(OUT, "ND1_unaligned.fasta")) or
      len(read_fasta(os.path.join(OUT, "ND1_unaligned.fasta"))[0]) == 0,
      "เกณฑ์ 400 ตัดลำดับ 320 bp ออกทั้งหมด")
r = run("10_export_fasta.py", "--min-len", "ND1=300", "--suffix", "_ml300")
p300 = os.path.join(OUT, "ND1_ml300.fasta")
check(os.path.exists(p300), "เขียนไฟล์แยกตามคำต่อท้ายที่กำหนด")
if os.path.exists(p300):
    check(len(read_fasta(p300)[0]) == 4,
          "ลดเกณฑ์แล้วได้ลำดับกลับมาครบ")
check(not os.path.exists(os.path.join(OUT, "ND1_unaligned.fasta")) or len(read_fasta(os.path.join(OUT, "ND1_unaligned.fasta"))[0]) == 0, "ไฟล์ของเกณฑ์เดิมไม่ถูกทับ")

print("\n=== 10 รวมไฟล์ช่วงยีนหลายรอบ ไม่ให้รอบใหม่ลบรอบเก่า ===")
D2 = os.path.join(WORK, "data")
for f in os.listdir(D2): os.remove(os.path.join(D2, f))
for f in os.listdir(OUT): os.remove(os.path.join(OUT, f))
rows4, sqs4 = [], []
def add4(rid, sp, mk, seq):
    uid = len(rows4)
    rows4.append(dict(row_uid=uid, record_id=rid, gb_acc=rid, accepted_name=sp,
                      marker=mk, pass_qc=True, from_mitogenome=False,
                      country="Thailand"))
    sqs4.append(dict(row_uid=uid, sequence=seq))
add4("R1", "Genus one", "12S", rnd(3000))
add4("R2", "Genus two", "12S", rnd(3000))
pd.DataFrame(rows4).to_csv(os.path.join(D2, "records_master.csv.gz"),
                           index=False, compression="gzip")
pd.DataFrame(sqs4).to_csv(os.path.join(D2, "sequences.csv.gz"),
                          index=False, compression="gzip")
# ไฟล์รอบแรกมี R1 ไฟล์รอบสองมี R2 แยกกันคนละไฟล์
pd.DataFrame([{"accession":"R1","marker":"12S","sequence":rnd(900)}]).to_csv(
    os.path.join(D2, "gene_regions.csv"), index=False)
pd.DataFrame([{"accession":"R2","marker":"12S","sequence":rnd(900)}]).to_csv(
    os.path.join(D2, "gene_regions_round2.csv"), index=False)
r = run("10_export_fasta.py")
check(r.returncode == 0, "10 รันผ่านเมื่อมีไฟล์ช่วงยีนสองไฟล์")
check("2 ไฟล์" in r.stdout, "รายงานว่าอ่านช่วงยีนจากสองไฟล์")
summ4 = pd.read_csv(os.path.join(OUT, "fasta_export_summary.csv")).set_index("marker")
check(int(summ4.loc["12S", "used_gene_region"]) == 2,
      f"ใช้ช่วงยีนจากทั้งสองไฟล์ (ได้ {int(summ4.loc['12S','used_gene_region'])})")
h4, s4 = read_fasta(os.path.join(OUT, "12S_unaligned.fasta"))
check(max(len(x) for x in s4) == 900,
      "ไม่มีลำดับเต็มความยาวหลงเหลือ แปลว่าไม่มีช่วงยีนหาย")

print("\n=== 11 มองเห็นไฟล์ FASTA ทุกชุด ไม่เฉพาะ _unaligned ===")
import glob as _glob
src11 = open(os.path.join(WORK, "11_align.py"), encoding="utf-8").read()
check("_unaligned.fasta\"))" not in src11.split("files = ")[1][:200],
      "ไม่ค้นเฉพาะ _unaligned.fasta อีกต่อไป")
check('_aligned.fasta", "_trimmed.fasta"' in src11,
      "ข้ามไฟล์ที่จัดเรียงหรือตัดแต่งแล้ว")

print("\n=== 12c แยกชื่อมาร์กเกอร์จากชื่อไฟล์ที่มีป้ายกำกับ ===")
L2 = 800
core2 = [random.choice("ACGT") for _ in range(L2)]
for stem in ["ND1_unaligned", "ND1_ml300"]:
    hh, ss = [], []
    for i in range(6):
        hh.append(f"X{i}|Genus zz{i%2}|Thailand"); ss.append("".join(core2))
    write_fasta(os.path.join(OUT, f"{stem}_aligned.fasta"), hh, ss)
r = run("12c_trim_alignment.py")
check(r.returncode == 0, "12c รันผ่านกับไฟล์สองชุด")
ts2 = pd.read_csv(os.path.join(OUT, "trim_summary.csv"))
check(set(ts2.marker) == {"ND1"},
      f"แยกชื่อมาร์กเกอร์ได้ถูกจากทั้งสองชุด (ได้ {set(ts2.marker)})")
check(set(ts2.dataset) == {"ND1_unaligned", "ND1_ml300"},
      "บันทึกชื่อชุดข้อมูลแยกจากชื่อมาร์กเกอร์")
check(os.path.exists(os.path.join(OUT, "ND1_ml300_trimmed.fasta")),
      "เขียนไฟล์ผลลัพธ์แยกตามชุด ไม่ทับกัน")

shutil.rmtree(TD, ignore_errors=True)
print("\n" + ("ผ่านทั้งหมด" if not fails else f"ล้มเหลว {len(fails)} รายการ"))
for f in fails: print("  -", f)
raise SystemExit(1 if fails else 0)
