# -*- coding: utf-8 -*-
"""เครื่องมือฉุกเฉิน — ตัดลำดับนิวคลีโอไทด์ออกจากไฟล์ XML ขนาดใหญ่

ใช้เมื่อดาวน์โหลดมาแล้วไฟล์ใหญ่เกินจะประมวลผลได้
อ่านแบบสตรีม จึงใช้หน่วยความจำน้อยแม้ไฟล์ขนาดหลาย GB
ผลลัพธ์คือไฟล์ใหม่ที่มี metadata ครบแต่ไม่มีลำดับ ขนาดเล็กลงราว 10-50 เท่า

วิธีใช้:
    python3 tools/strip_sequences.py <ไฟล์เข้า.xml> <ไฟล์ออก.xml> [maxlen]

maxlen = ตัดเรคคอร์ดที่ยาวเกินกี่ bp ทิ้งไปเลย (ค่าเริ่มต้น 20000)

ข้อเสีย: เมื่อไม่มีลำดับ จะคำนวณสัดส่วนเบสกำกวมและตรวจ stop codon ไม่ได้
        มิติที่ 5 จะประเมินได้เฉพาะจากความยาว ให้ระบุข้อจำกัดนี้ในวิทยานิพนธ์
"""
import sys, re, os

def main():
    if len(sys.argv) < 3:
        print(__doc__); sys.exit(1)
    src, dst = sys.argv[1], sys.argv[2]
    maxlen = int(sys.argv[3]) if len(sys.argv) > 3 else 20000

    kept = dropped = 0
    buf, in_rec = [], False
    with open(src, "r", encoding="utf-8", errors="replace") as fi, \
         open(dst, "w", encoding="utf-8") as fo:
        fo.write('<?xml version="1.0"?>\n<GBSet>\n')
        for line in fi:
            if "<GBSeq>" in line:
                in_rec, buf = True, [line]
                continue
            if not in_rec:
                continue
            buf.append(line)
            if "</GBSeq>" in line:
                rec = "".join(buf)
                in_rec, buf = False, []
                m = re.search(r"<GBSeq_length>(\d+)</GBSeq_length>", rec)
                ln = int(m.group(1)) if m else 0
                if ln > maxlen:
                    dropped += 1
                    continue
                rec = re.sub(r"<GBSeq_sequence>.*?</GBSeq_sequence>", "",
                             rec, flags=re.S)
                rec = re.sub(r"<GBSeq_contig>.*?</GBSeq_contig>", "",
                             rec, flags=re.S)
                fo.write(rec)
                kept += 1
                if kept % 5000 == 0:
                    print(f"  ...{kept} เรคคอร์ด", flush=True)
        fo.write("</GBSet>\n")

    a = os.path.getsize(src) / 1e6
    b = os.path.getsize(dst) / 1e6
    print(f"เก็บไว้ {kept} | ตัดทิ้ง (ยาวเกิน {maxlen} bp) {dropped}")
    print(f"ขนาด {a:,.0f} MB -> {b:,.0f} MB  (เล็กลง {a/b if b else 0:.0f} เท่า)")

if __name__ == "__main__":
    main()
