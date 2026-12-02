# -*- coding: utf-8 -*-
"""ฟังก์ชันช่วยที่ใช้ร่วมกันทุกขั้นตอน — ใช้เฉพาะไลบรารีมาตรฐานกับ pandas"""
import os, re, json, time, gzip, unicodedata, csv

# ---------------------------------------------------------------------
# จำแนก marker จากข้อความ definition / gene / product
# ลำดับการตัดสิน: mitogenome > nuclear/genomic > marker > unclassified
# ---------------------------------------------------------------------
MARKER_PATTERNS = {
    "COI":  r"(cytochrome\s+c?\s*oxidase\s+(subunit\s+)?(i|1)\b)|(\bco[i1]\b)|"
            r"(\bcox\s*1\b)|(\bcoxi\b)|(\bmt-?co1\b)|(\bcoi-5p\b)",
    "16S":  r"(\b16s\b)|(large\s+subunit\s+ribosomal\s+rna)|(\bl-?rrna\b)|(\brnr2\b)",
    "12S":  r"(\b12s\b)|(\brnr1\b)|(\bs-?rrna\b)|((?<!18s )small\s+subunit\s+ribosomal\s+rna)",
    "CYTB": r"(cytochrome\s+b\b)|(\bcyt\s*b\b)|(\bcytb\b)|(\bmt-?cyb\b)|(\bcob\b)",
    "ND1":  r"(nadh\s+dehydrogenase\s+subunit\s+1\b)|(\bnd1\b)|(\bnad1\b)",
    "ND2":  r"(nadh\s+dehydrogenase\s+subunit\s+2\b)|(\bnd2\b)|(\bnad2\b)",
}
PAT_MITO_DEF  = r"(complete\s+genome)|(mitochondrion,?\s+complete)|(complete\s+mitochondrial\s+genome)|(mitogenome)"
PAT_MITO_HINT = r"(mitochondri)|(\bmtdna\b)"
PAT_NUC_ONLY  = r"(\b18s\b)|(\b28s\b)|(chromosome)|(genomic\s+scaffold)|(whole\s+genome\s+shotgun)"

# ---------------------------------------------------------------------
# หมวดสำหรับ "รายงาน" เท่านั้น ไม่ใช่มาร์กเกอร์เป้าหมายของงานนี้
# มีไว้เพื่อให้ตารางแยกประเภทในบทที่ 4 อธิบายได้ว่าข้อมูลที่มีอยู่คืออะไร
# แทนที่จะกองรวมกันเป็น UNCLASSIFIED ก้อนเดียว
# หมวดเหล่านี้ไม่ถูกนับในตัวชี้วัดความครอบคลุมใด ๆ
# ---------------------------------------------------------------------
REPORT_CATEGORIES = {
    "MITO_OTHER_GENE": r"(nadh\s+dehydrogenase\s+subunit\s+(3|4l|4|5|6)\b)|"
                       r"(\bnd(3|4l|4|5|6)\b)|(\bnad(3|4l|4|5|6)\b)|"
                       r"(cytochrome\s+c?\s*oxidase\s+(subunit\s+)?(ii|iii|2|3)\b)|"
                       r"(\bco(ii|iii|2|3)\b)|(\bcox\s*(2|3)\b)|"
                       r"(atp\s*synthase\s+f0\s+subunit)|(\batp(6|8)\b)|"
                       r"(\btrna-\w+)",
    "CONTROL_REGION":  r"(\bd-?loop\b)|(control\s+region)",
    "UCE":             r"(ultraconserved)|(\buce[-_ ]?\d+)|(anonymous\s+locus)",
    "NUCLEAR_MARKER":  r"(\brag[-_ ]?(1|2)\b)|(recombina(tion|se)[-\s]*activating)|"
                       r"(\bpomc\b)|(proopiomelanocortin)|(\btyr\b)|(tyrosinase)|"
                       r"(\bbdnf\b)|(brain-derived)|(\brhod\b)|(rhodopsin)|"
                       r"(\bncx1\b)|(\bsia\b)|(\bcxcr4\b)|(\bslc8a3\b)|"
                       r"(\bsox9\b)|(\bntf3\b)|(neurotrophin)|(\bc-?myc\b)|"
                       r"(\bsall1\b)|(\bdisp2\b)|(\bdsel\b)|(\bsiah1\b)|"
                       r"(\bankrd50\b)|(histone\s+h3)|(\bh3a?\b\s+gene)",
}

def classify_marker(text, length_bp=None):
    """คืน list ของ marker ที่พบ (หนึ่งเรคคอร์ดอาจมีหลาย marker)"""
    t = (text or "").lower()
    hit = lambda p: re.search(p, t) is not None
    is_mito_len = length_bp is not None and 14000 <= length_bp <= 30000
    if hit(r"mitogenome") or (hit(PAT_MITO_DEF) and hit(PAT_MITO_HINT)) \
       or (is_mito_len and hit(PAT_MITO_HINT)):
        return ["MITOGENOME"]
    if hit(PAT_NUC_ONLY) and not hit(PAT_MITO_DEF):
        return ["NUCLEAR_OR_GENOMIC"]
    found = sorted(m for m, p in MARKER_PATTERNS.items() if hit(p))
    if found:
        return found
    # ลำดับที่ระบุว่าเป็นจีโนมไมโทคอนเดรียบางส่วน โดยไม่บอกว่ามียีนใดบ้าง
    # แยกเป็นหมวดของตัวเอง ไม่ทิ้งรวมกับ UNCLASSIFIED เพราะลำดับกลุ่มนี้
    # มีโอกาสสูงที่จะมีมาร์กเกอร์เป้าหมายอยู่ภายใน แต่เราไม่มีข้อมูลพอจะระบุว่าตัวใด
    if hit(PAT_MITO_HINT) and re.search(r"partial\s+(genome|sequence|cds)", t) \
       and not any(re.search(p, t) for p in REPORT_CATEGORIES.values()):
        return ["MITO_PARTIAL"]
    # หมวดรายงาน — ไม่ใช่มาร์กเกอร์เป้าหมาย แต่ระบุได้ว่าคืออะไร
    for name, pat in REPORT_CATEGORIES.items():
        if re.search(pat, t):
            return [name]
    return ["UNCLASSIFIED"]

# ---------------------------------------------------------------------
# ข้อมูลภูมิศาสตร์และตัวอย่างอ้างอิง
# ---------------------------------------------------------------------
def is_thailand(country_text):
    if not country_text: return False
    return re.search(r"thailand|\bthai\b|^tha$", str(country_text).lower()) is not None

BAD_VOUCHER = {"", "na", "n/a", "none", "unknown", "-", "no voucher",
               "not available", "null", "unvouchered"}
# วลีที่บ่งว่าเรคคอร์ดไม่มีตัวอย่างอ้างอิงจริง แม้ช่องนั้นจะมีข้อความอยู่
# ตรวจแบบมีคำนี้อยู่ในข้อความ มิใช่ต้องตรงทั้งสตริง
NO_VOUCHER_PHRASES = (
    "mined from genbank",
    "no voucher",
    "not applicable",
    "unvouchered",
)

def has_real_voucher(v):
    """คืนจริงเมื่อข้อความนั้นน่าจะเป็นเลขทะเบียนตัวอย่างจริง

    เงื่อนไขความยาวอย่างเดียวไม่พอ เพราะชื่อสถาบันย่อมยาวเกินสามตัวอักษรเสมอ
    และเคยทำให้เรคคอร์ดที่ระบุว่าไม่มีตัวอย่างถูกนับว่ามีตัวอย่าง
    """
    if not v: return False
    s = str(v).strip()
    low = s.lower()
    if low in BAD_VOUCHER or len(s) < 3:
        return False
    if any(p in low for p in NO_VOUCHER_PHRASES):
        return False
    return True

def parse_latlon(x):
    """แปลง '13.75 N 100.50 E' เป็น (lat, lon)"""
    if not x: return (None, None)
    m = re.match(r"^\s*([0-9.]+)\s*([NS])\s+([0-9.]+)\s*([EW])\s*$", str(x))
    if not m: return (None, None)
    lat = float(m.group(1)) * (-1 if m.group(2) == "S" else 1)
    lon = float(m.group(3)) * (-1 if m.group(4) == "W" else 1)
    return (lat, lon)

# ---------------------------------------------------------------------
# ชื่อวิทยาศาสตร์
# ---------------------------------------------------------------------
def normalise_taxon(x):
    """คืน (binomial, flag) โดย flag = determinate | cf | aff | sp | no_name"""
    if not x: return (None, "no_name")
    raw = unicodedata.normalize("NFC", str(x)).replace("\u00a0", " ").strip()
    low = raw.lower()
    if re.search(r"\bcf\.?\s", low):          flag = "cf"
    elif re.search(r"\baff\.?\s", low):       flag = "aff"
    elif re.search(r"\bsp\.?($|\s|\d)", low): flag = "sp"
    else:                                     flag = "determinate"
    s = re.sub(r"\b(cf|aff)\.?\s+", "", raw)
    s = re.sub(r"\s*\(.*?\)\s*", " ", s)
    s = re.sub(r"\s+", " ", s).strip()
    parts = s.split()
    binom = " ".join(parts[:2]) if len(parts) >= 2 else s
    return (binom, flag)

# ---------------------------------------------------------------------
# ตรวจ stop codon ในกรอบการอ่าน (คัดกรอง NUMT / pseudogene)
# รหัสพันธุกรรมไมโทคอนเดรียของสัตว์มีกระดูกสันหลัง (NCBI table 2)
# ---------------------------------------------------------------------
# ---------------------------------------------------------------------
# ตรวจ stop codon กลางลำดับ เพื่อเป็น "สัญญาณเตือน" ว่าอาจเป็น NUMT
#
# ใช้เฉพาะ TAA และ TAG เท่านั้น ไม่นับ AGA/AGG
# แม้ตารางรหัสไมโทคอนเดรียของสัตว์มีกระดูกสันหลังจะระบุ AGA/AGG เป็น stop
# แต่ในทางปฏิบัติ ยีนที่มีสัดส่วน A กับ T สูงอย่าง ND1 และ ND2 มีโคดอนสองตัวนี้
# อยู่ภายในลำดับเป็นปกติ ถ้านับเป็น stop จะติดธงผิดเกือบทุกลำดับ
#
# และวัดด้วย "ช่วงที่ไม่มี stop ยาวที่สุด" แทนการดูว่ามี stop หรือไม่
# เพราะเรคคอร์ด ND1/ND2 จำนวนมากถูกฝากมาพร้อม tRNA ขนาบข้าง
# ซึ่งเป็นบริเวณที่ไม่แปลรหัส จึงมี stop เป็นธรรมดาและไม่ได้แปลว่าลำดับผิด
# ---------------------------------------------------------------------
VERT_MITO_STOPS = {"TAA", "TAG"}
MIN_ORF_FRACTION = 0.70      # ช่วงสะอาดต้องยาวอย่างน้อยเท่านี้ของลำดับ
_COMP = str.maketrans("ACGTN", "TGCAN")

def _revcomp(s):
    return s.translate(_COMP)[::-1]

def longest_orf_fraction(seq):
    """คืนสัดส่วนของช่วงที่ไม่มี stop codon ที่ยาวที่สุด เทียบกับความยาวลำดับ
       ตรวจครบหกกรอบ (สามกรอบไปหน้า สามกรอบย้อนกลับ)"""
    if not seq: return None
    s = re.sub(r"[^ACGTacgt]", "N", str(seq)).upper()
    n_real = len(re.sub("N", "", s))
    if n_real < 60: return None
    best = 0
    for strand in (s, _revcomp(s)):
        for frame in (0, 1, 2):
            run = 0
            for i in range(frame, len(strand) - 2, 3):
                c = strand[i:i+3]
                if "N" in c:
                    run += 1                 # ตัดสินไม่ได้ ถือว่าไม่ขาดช่วง
                elif c in VERT_MITO_STOPS:
                    best = max(best, run); run = 0
                else:
                    run += 1
            best = max(best, run)
    return min(1.0, best * 3 / max(len(s), 1))

def has_internal_stop(seq):
    """True ถ้าไม่มีกรอบใดที่มีช่วงสะอาดยาวพอ (สัญญาณว่าอาจเป็น NUMT)
       False ถ้าพบช่วงสะอาดยาวพอ | None ถ้าตรวจไม่ได้

    หมายเหตุ ผลจากฟังก์ชันนี้ใช้เป็น "ธงเตือนให้ตรวจ" เท่านั้น
    ไม่ได้ใช้ตัดเรคคอร์ดออกจากเกณฑ์คุณภาพ เพราะแยกไม่ได้ระหว่าง NUMT จริง
    กับลำดับที่ฝากมาพร้อมบริเวณที่ไม่แปลรหัส"""
    f = longest_orf_fraction(seq)
    if f is None: return None
    return f < MIN_ORF_FRACTION

# ---------------------------------------------------------------------
# cache รายชื่อ
# ---------------------------------------------------------------------
def cache_path(directory, key):
    safe = re.sub(r"[^A-Za-z0-9]+", "_", str(key))[:120]
    return os.path.join(directory, safe + ".json.gz")

def cache_get(directory, key):
    p = cache_path(directory, key)
    if not os.path.exists(p): return None
    try:
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return None

def cache_put(directory, key, obj):
    p = cache_path(directory, key)
    tmp = p + ".tmp"
    with gzip.open(tmp, "wt", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False)
    os.replace(tmp, p)   # เขียนแบบอะตอมมิก กันไฟล์เสียหากถูกขัดจังหวะ

# ---------------------------------------------------------------------
# ลองใหม่แบบ exponential backoff
# ---------------------------------------------------------------------
def with_retry(fn, tries=4, base=1.0, label=""):
    last = None
    for i in range(tries):
        try:
            return fn()
        except Exception as e:
            last = e
            wait = base * (2 ** i)
            print(f"   ! {label} ล้มเหลว ({i+1}/{tries}) รอ {wait:.0f} วิ : "
                  f"{type(e).__name__}: {str(e)[:120]}", flush=True)
            time.sleep(wait)
    print(f"   !! {label} ล้มเหลวทุกครั้ง : {last}", flush=True)
    return None

# ---------------------------------------------------------------------
# log
# ---------------------------------------------------------------------
def log_row(path, row):
    exists = os.path.exists(path)
    with open(path, "a", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(row.keys()))
        if not exists: w.writeheader()
        w.writerow(row)

def load_search_names(checklist_csv, test_mode=False, test_n=5):
    """อ่าน checklist แล้วคืน (dataframe, list ของ (accepted_name, search_name))"""
    import pandas as pd
    df = pd.read_csv(checklist_csv)
    missing = {"accepted_name", "synonyms"} - set(df.columns)
    if missing:
        raise SystemExit(f"checklist ขาดคอลัมน์: {missing}")
    if test_mode:
        df = df.head(test_n).copy()
    pairs, seen = [], {}
    for _, r in df.iterrows():
        acc = str(r["accepted_name"]).strip()
        syns = [] if pd.isna(r["synonyms"]) else \
               [s.strip() for s in str(r["synonyms"]).split(";") if s.strip()]
        for nm in [acc] + syns:
            if nm in seen:
                if seen[nm] != acc:
                    print(f"   ! ชื่อ '{nm}' ผูกกับทั้ง {seen[nm]} และ {acc} — "
                          f"ใช้ {seen[nm]}", flush=True)
                continue
            seen[nm] = acc
            pairs.append((acc, nm))
    return df, pairs


# ---------------------------------------------------------------------
# จับคู่ชื่อจากฐานข้อมูลกลับเป็นชื่อใน checklist
# NCBI คืนเรคคอร์ดภายใต้ชื่อปัจจุบันของ NCBI เอง ซึ่งอาจไม่ตรงกับทั้งชื่อหลัก
# และชื่อพ้องใน checklist ของเรา เช่น ต่างกันที่เพศของคำระบุชนิด
# (nasuta / nasutus) หรือมีการพิมพ์ตกหล่นในต้นทาง (nicobariensi / nicobariensis)
# ---------------------------------------------------------------------
def epithet_stem(epithet):
    """ตัดคำลงท้ายที่บอกเพศออก เพื่อให้ nasuta กับ nasutus ตรงกัน"""
    return re.sub(r"(us|um|a|is|e|os|on|ii|i)$", "", str(epithet).lower())

def build_name_index(checklist_df):
    """คืน (exact, fuzzy) โดย fuzzy คีย์เป็น (genus, epithet_stem)
       fuzzy เก็บเป็น set ของชื่อที่ยอมรับ เพื่อปฏิเสธกรณีกำกวม

    สร้างดัชนีสองรอบ โดย **ชื่อหลักมีลำดับความสำคัญเหนือชื่อพ้องเสมอ**
    จำเป็นเพราะชื่อหลักของชนิดหนึ่งอาจไปปรากฏเป็นชื่อพ้องของอีกชนิดหนึ่ง
    ถ้าสร้างรอบเดียวแล้วใครมาก่อนได้ก่อน ชื่อหลักอาจถูกจับคู่ผิดไปเป็นชนิดอื่น
    เช่น Kalophrynus pleurostigma ซึ่งเป็นชื่อหลัก เคยถูกจับคู่ไปเป็น
    Kalophrynus interlineatus เพราะชื่อนี้อยู่ในรายการชื่อพ้องของอีกชนิด
    """
    exact, fuzzy = {}, {}

    def add(name, acc, is_accepted):
        if not name: return
        k = name.lower()
        if is_accepted or k not in exact:
            exact[k] = acc
        b, _ = normalise_taxon(name)
        if b:
            kb = b.lower()
            if is_accepted or kb not in exact:
                exact[kb] = acc
            parts = b.split()
            if len(parts) >= 2:
                fuzzy.setdefault((parts[0].lower(), epithet_stem(parts[1])),
                                 set()).add(acc)

    # รอบที่ 1 ชื่อหลักทั้งหมด
    for _, r in checklist_df.iterrows():
        add(str(r["accepted_name"]).strip(), str(r["accepted_name"]).strip(), True)
    # รอบที่ 2 ชื่อพ้อง (ไม่ทับชื่อหลักที่ลงไว้แล้ว)
    for _, r in checklist_df.iterrows():
        acc = str(r["accepted_name"]).strip()
        syn = r.get("synonyms")
        if isinstance(syn, str):
            for x in [y.strip() for y in syn.split(";") if y.strip()]:
                add(x, acc, False)
    return exact, fuzzy

def match_taxon(organism, exact, fuzzy, overrides=None):
    """คืน (accepted_name | None, วิธีที่จับคู่ได้)"""
    if not organism: return (None, "no_name")
    o = str(organism).strip()
    if overrides and o.lower() in overrides:
        v = overrides[o.lower()]
        return (None, "excluded") if v == "EXCLUDE" else (v, "override")
    if o.lower() in exact:
        return (exact[o.lower()], "exact")
    b, flag = normalise_taxon(o)
    if flag in ("sp", "cf", "aff"):
        return (None, "indeterminate")
    if b and b.lower() in exact:
        return (exact[b.lower()], "binomial")
    if b:
        parts = b.split()
        if len(parts) >= 2:
            hits = fuzzy.get((parts[0].lower(), epithet_stem(parts[1])))
            if hits and len(hits) == 1:
                return (next(iter(hits)), "epithet_variant")
            if hits:
                return (None, "ambiguous")
    return (None, "not_in_checklist")
