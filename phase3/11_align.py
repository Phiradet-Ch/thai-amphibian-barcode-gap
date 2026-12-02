# -*- coding: utf-8 -*-
"""ขั้นที่ 11 — จัดเรียงลำดับ

**หมายเหตุการแก้ไข 5 ตุลาคม พ.ศ. 2569**

เดิมสคริปต์นี้รู้จักเฉพาะ MAFFT และถ้าไม่พบ MAFFT จะพิมพ์วิธีติดตั้งแล้วหยุด
md5 ของฉบับเดิมคือ 31f21a8a1e7e7879cfb7bf562fbdedb0 เก็บไว้ที่
สำรองก่อนแก้_20261005/11_align_31f21a8a.py

แนวเรียงที่ใช้ในวิทยานิพนธ์ **มิได้สร้างด้วยสคริปต์ฉบับเดิม** แต่สร้างด้วยคำสั่ง
เฉพาะกิจที่ไม่ได้เก็บไว้ การแก้ครั้งนี้เพิ่มสองอย่าง คือการบันทึกเลขรุ่นของโปรแกรม
ลงไฟล์ และเส้นทาง FAMSA ผ่าน pyfamsa เพื่อให้ชุดสคริปต์ทำสิ่งที่ทำจริงได้

**พารามิเตอร์ที่ผลิตไฟล์แนวเรียงของวิทยานิพนธ์ซ้ำได้ตรงทุกไบต์**

    pyfamsa 0.7.0 · guide_tree="upgma" · เขียนผลด้วย write_fasta width=70

ทดสอบเมื่อ 5 ตุลาคม พ.ศ. 2569 กับ ND1_unaligned · ND1_ml300 · ND2_unaligned ·
CYTB_unaligned ตรงทุกไฟล์ จำนวนเธรดไม่มีผลต่อผลลัพธ์
รายละเอียดอยู่ที่ ทดสอบทำซ้ำจัดเรียง_20261005/ผลการทดสอบ_TH.md

**ค่าปริยายของ pyfamsa ใช้ต้นไม้นำทางแบบอื่น และให้แนวเรียงที่ต่างออกไป**
ผู้ที่แก้ค่า GUIDE_TREE ด้านล่าง จะได้ผลที่ไม่ตรงกับตัวเลขในวิทยานิพนธ์อีกต่อไป

**ห้ามเขียนในบทที่ 3 ว่าชุดสคริปต์ทำขั้นนี้ได้มาตั้งแต่ต้น** เส้นทาง FAMSA
เพิ่มเข้ามาหลังจากที่ผลถูกผลิตและรายงานไปแล้ว
"""
import os, sys, glob, shutil, subprocess, hashlib, datetime, argparse

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "out")
sys.path.insert(0, BASE)
from lib.seqtools import read_fasta, write_fasta

GUIDE_TREE = "upgma"       # อย่าเปลี่ยนโดยไม่อ่านหมายเหตุหัวไฟล์
PROV = os.path.join(OUT, "align_provenance.txt")


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def prov(line):
    """เขียนต่อท้ายเสมอ ไม่เขียนทับ เพื่อให้เห็นการรันทุกครั้ง"""
    with open(PROV, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def record_header(engine, version, detail, files):
    prov(f"=== {datetime.datetime.now().isoformat(timespec='seconds')}")
    prov(f"engine       : {engine}")
    prov(f"version      : {version}")
    prov(f"detail       : {detail}")
    for p in files:
        prov(f"input  md5   : {md5(p)}  {os.path.basename(p)}")


def mafft_version(path):
    """คืนเลขรุ่น หรือคำว่า ตรวจไม่ได้ — ห้ามคืนค่าว่าง
    เพราะช่องว่างอ่านได้สองแบบ คือยังไม่ทำ กับทำแล้วไม่ได้ผล"""
    try:
        r = subprocess.run([path, "--version"], capture_output=True,
                           text=True, timeout=30)
        out = (r.stdout + r.stderr).strip().splitlines()
        return out[0] if out else "ตรวจไม่ได้ (ไม่มีผลลัพธ์)"
    except Exception as e:
        return f"ตรวจไม่ได้ ({type(e).__name__})"


def align_famsa(files, threads):
    import pyfamsa
    from pyfamsa import Aligner, Sequence
    record_header("FAMSA (pyfamsa)", pyfamsa.__version__,
                  f"guide_tree={GUIDE_TREE} threads={threads} writer=write_fasta(width=70)",
                  files)
    print(f"ใช้ FAMSA ผ่าน pyfamsa รุ่น {pyfamsa.__version__} "
          f"ต้นไม้นำทาง {GUIDE_TREE}\n")
    n = 0
    for f in files:
        stem = os.path.basename(f)[:-len(".fasta")]
        out = os.path.join(OUT, f"{stem}_aligned.fasta")
        if os.path.exists(out):
            print(f"  {stem:<18} มีไฟล์จัดเรียงแล้ว ข้าม")
            continue
        print(f"  {stem:<18} กำลังจัดเรียง...", flush=True)
        heads, seqs = read_fasta(f)
        msa = Aligner(threads=threads, guide_tree=GUIDE_TREE).align(
            [Sequence(h.encode(), s.encode()) for h, s in zip(heads, seqs)])
        d = {s.id.decode(): s.sequence.decode() for s in msa}
        write_fasta(out, heads, [d[h] for h in heads])
        prov(f"output md5   : {md5(out)}  {os.path.basename(out)}")
        print(f"    เขียน {os.path.basename(out)}")
        n += 1
    if n == 0:
        prov("output md5   : ไม่ได้เขียนไฟล์ใด ทุกไฟล์มีแนวเรียงอยู่แล้ว")


def align_mafft(files, mafft, threads):
    record_header("MAFFT", mafft_version(mafft),
                  f"--auto --thread {threads} path={mafft}", files)
    print(f"พบ MAFFT ที่ {mafft}\n")
    n = 0
    for f in files:
        stem = os.path.basename(f)[:-len(".fasta")]
        out = os.path.join(OUT, f"{stem}_aligned.fasta")
        if os.path.exists(out):
            print(f"  {stem:<18} มีไฟล์จัดเรียงแล้ว ข้าม")
            continue
        print(f"  {stem:<18} กำลังจัดเรียง...", flush=True)
        with open(out, "w") as fo:
            r = subprocess.run([mafft, "--auto", "--quiet",
                                "--thread", str(threads), f],
                               stdout=fo, stderr=subprocess.PIPE, text=True)
        if r.returncode != 0:
            os.remove(out)
            print(f"    ล้มเหลว: {r.stderr[-300:]}")
            prov(f"output md5   : ล้มเหลว  {os.path.basename(out)}")
        else:
            prov(f"output md5   : {md5(out)}  {os.path.basename(out)}")
            print(f"    เขียน {os.path.basename(out)}")
            n += 1
    if n == 0:
        prov("output md5   : ไม่ได้เขียนไฟล์ใด ทุกไฟล์มีแนวเรียงอยู่แล้ว")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", choices=["famsa", "mafft"], default="famsa",
                    help="ค่าปริยายคือ famsa ซึ่งเป็นโปรแกรมที่ใช้ในวิทยานิพนธ์")
    ap.add_argument("--threads", type=int, default=1,
                    help="จำนวนเธรด ค่าปริยาย 1 ซึ่งทดสอบแล้วว่าไม่กระทบผลลัพธ์")
    a = ap.parse_args()

    # รับไฟล์ FASTA ทุกไฟล์ที่ยังไม่ได้จัดเรียง ไม่จำกัดเฉพาะ _unaligned
    # เพราะการวิเคราะห์ความไวจะสร้างไฟล์ชื่ออื่น เช่น ND1_ml300.fasta
    # ถ้าค้นเฉพาะ _unaligned ไฟล์ชุดนั้นจะถูกมองข้ามเงียบ ๆ
    files = sorted(f for f in glob.glob(os.path.join(OUT, "*.fasta"))
                   if not f.endswith(("_aligned.fasta", "_trimmed.fasta")))
    if not files:
        raise SystemExit("!! ไม่พบไฟล์ *_unaligned.fasta ใน out/ — รัน 10_export_fasta.py ก่อน")

    if a.engine == "famsa":
        try:
            import pyfamsa  # noqa: F401
        except ImportError:
            print("!! ไม่พบไลบรารี pyfamsa ในเครื่องนี้\n")
            print("วิธีติดตั้ง  pip install pyfamsa\n")
            print("หรือใช้ MAFFT แทนด้วย  python3 11_align.py --engine mafft")
            print("**แต่ MAFFT จะให้แนวเรียงที่ไม่ตรงกับที่ใช้ในวิทยานิพนธ์**\n")
            raise SystemExit(1)
        align_famsa(files, a.threads)
    else:
        mafft = shutil.which("mafft")
        if not mafft:
            print("!! ไม่พบโปรแกรม MAFFT ในเครื่องนี้\n")
            print("วิธีติดตั้ง")
            print("  Ubuntu/Debian : sudo apt install mafft")
            print("  macOS         : brew install mafft")
            print("  Windows       : ดาวน์โหลดจากเว็บไซต์ MAFFT\n")
            print("ไฟล์ที่ต้องจัดเรียง")
            for f in files:
                print("  ", os.path.basename(f))
            raise SystemExit(1)
        print("** MAFFT จะให้แนวเรียงที่ไม่ตรงกับที่ใช้ในวิทยานิพนธ์ **\n")
        align_mafft(files, mafft, a.threads)

    print(f"\nบันทึกร่องรอยไว้ที่ out/{os.path.basename(PROV)}")
    print("\nขั้นถัดไป")
    for f in files:
        stem = os.path.basename(f)[:-len(".fasta")]
        mk = stem.split("_")[0]
        print(f"  python3 13_identification.py out/{stem}_trimmed.fasta --marker {mk}")


if __name__ == "__main__":
    main()
