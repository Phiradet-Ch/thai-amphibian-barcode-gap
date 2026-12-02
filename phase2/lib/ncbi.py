# -*- coding: utf-8 -*-
"""ติดต่อ NCBI E-utilities ด้วยไลบรารีมาตรฐานเท่านั้น (ไม่ต้องติดตั้ง biopython)"""
import time, urllib.request, urllib.parse, urllib.error
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def _get(endpoint, params, timeout=90):
    url = EUTILS + endpoint + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()

def _post(endpoint, params, timeout=180):
    """ใช้ POST เมื่อพารามิเตอร์ยาว (เช่น รายการ id จำนวนมาก)"""
    url = EUTILS + endpoint
    data = urllib.parse.urlencode(params).encode()
    req = urllib.request.Request(url, data=data,
                                 headers={"User-Agent": "python-urllib"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()

def base_params(cfg):
    p = {"tool": cfg.NCBI_TOOL, "email": cfg.NCBI_EMAIL}
    if cfg.NCBI_API_KEY:
        p["api_key"] = cfg.NCBI_API_KEY
    return p

def esearch(cfg, term, db="nuccore"):
    """คืน (count, webenv, query_key)"""
    p = base_params(cfg)
    p.update({"db": db, "term": term, "usehistory": "y", "retmax": 0})
    raw = _get("esearch.fcgi", p)
    root = ET.fromstring(raw)
    err = root.find("ERROR")
    if err is not None:
        raise RuntimeError(f"esearch error: {err.text}")
    count = int(root.findtext("Count", "0"))
    return count, root.findtext("WebEnv"), root.findtext("QueryKey")

def efetch_gb_xml(cfg, webenv, query_key, retstart, retmax, db="nuccore"):
    p = base_params(cfg)
    p.update({"db": db, "WebEnv": webenv, "query_key": query_key,
              "rettype": "gb", "retmode": "xml",
              "retstart": retstart, "retmax": retmax})
    return _post("efetch.fcgi", p)

# ---------------------------------------------------------------------
# แปลง GBSet XML เป็น list ของ dict
# ---------------------------------------------------------------------
def parse_gbset(xml_bytes):
    root = ET.fromstring(xml_bytes)
    out = []
    for s in root.iter("GBSeq"):
        def g(tag):
            v = s.findtext(tag)
            return v.strip() if v else None

        # qualifiers ของ feature 'source'
        quals = {}
        for feat in s.iter("GBFeature"):
            if feat.findtext("GBFeature_key") != "source":
                continue
            for q in feat.iter("GBQualifier"):
                name = q.findtext("GBQualifier_name")
                val  = q.findtext("GBQualifier_value")
                if name and val and name not in quals:
                    quals[name] = val.strip()

        # NCBI เปลี่ยน /country เป็น /geo_loc_name ในปี ค.ศ. 2024
        # เรคคอร์ดเก่ายังใช้ชื่อเดิม จึงต้องอ่านทั้งสองฟิลด์
        country = quals.get("geo_loc_name") or quals.get("country")
        voucher = (quals.get("specimen_voucher") or
                   quals.get("culture_collection") or
                   quals.get("bio_material"))

        pubmed, journals = None, []
        for ref in s.iter("GBReference"):
            pm = ref.findtext("GBReference_pubmed")
            if pm and not pubmed: pubmed = pm.strip()
            j = ref.findtext("GBReference_journal")
            if j: journals.append(j.strip().lower())
        unpublished = bool(journals) and all(
            ("unpublished" in j or "direct submission" in j) for j in journals)

        seq = g("GBSeq_sequence")
        length = g("GBSeq_length")
        out.append({
            "accession":     g("GBSeq_primary-accession"),
            "version":       g("GBSeq_accession-version"),
            "definition":    g("GBSeq_definition"),
            "organism_raw":  g("GBSeq_organism"),
            "length_bp":     int(length) if length and length.isdigit() else None,
            "create_date":   g("GBSeq_create-date"),
            "update_date":   g("GBSeq_update-date"),
            "country_raw":   country,
            "lat_lon_raw":   quals.get("lat_lon"),
            "voucher_raw":   voucher,
            "isolate":       quals.get("isolate") or quals.get("strain"),
            "collection_dt": quals.get("collection_date"),
            "pubmed_id":     pubmed,
            "is_unpublished": unpublished,
            "sequence":      seq,
        })
    return out


# =====================================================================
# ตัวอ่านไฟล์ GenBank flat file (.gb / .gbk)
# ใช้เมื่อดาวน์โหลดจากเว็บ NCBI แล้วเลือก Format เป็น GenBank แทน XML
# =====================================================================
import re as _re

def _flat_blocks(text):
    """แยกไฟล์เป็นเรคคอร์ดทีละอันด้วยเส้นคั่น //"""
    buf = []
    for line in text.splitlines():
        if line.startswith("//"):
            if buf:
                yield "\n".join(buf)
            buf = []
        else:
            buf.append(line)
    if buf and any(l.startswith("LOCUS") for l in buf):
        yield "\n".join(buf)

def _flat_section(block, key):
    """ดึงเนื้อหาของหัวข้อระดับบนสุด เช่น DEFINITION, SOURCE, VERSION"""
    out, grabbing = [], False
    for line in block.splitlines():
        if line.startswith(key + " ") or line == key:
            grabbing = True
            out.append(line[len(key):].strip())
        elif grabbing:
            if line[:1].strip():        # ขึ้นหัวข้อใหม่
                break
            out.append(line.strip())
    return " ".join(x for x in out if x).strip() or None

def parse_gbflat(text):
    """แปลง GenBank flat file เป็นโครงสร้างเดียวกับ parse_gbset"""
    recs = []
    for block in _flat_blocks(text):
        if not block.lstrip().startswith("LOCUS"):
            continue
        locus = block.splitlines()[0]
        m = _re.match(r"LOCUS\s+(\S+)\s+(\d+)\s+bp", locus)
        length = int(m.group(2)) if m else None

        version = _flat_section(block, "VERSION")
        acc = _flat_section(block, "ACCESSION")
        accession = (acc.split()[0] if acc else
                     (version.split()[0].split(".")[0] if version else
                      (m.group(1) if m else None)))

        definition = _flat_section(block, "DEFINITION")
        if definition: definition = definition.rstrip(".")
        organism = None
        mo = _re.search(r"^\s{2}ORGANISM\s+(.+)$", block, _re.M)
        if mo: organism = mo.group(1).strip()

        # qualifiers ของ feature source
        quals = {}
        fm = _re.search(r"^FEATURES.*?$(.*?)^(ORIGIN|CONTIG|//)", block,
                        _re.M | _re.S)
        if fm:
            feat_text = fm.group(1)
            sm = _re.search(r"^\s{5}source\s+\S+\s*$(.*?)(?=^\s{5}\S|\Z)",
                            feat_text, _re.M | _re.S)
            if sm:
                joined, cur = [], None
                for line in sm.group(1).splitlines():
                    st = line.strip()
                    if st.startswith("/"):
                        if cur: joined.append(cur)
                        cur = st
                    elif cur is not None:
                        cur += ("" if cur.endswith("-") else " ") + st
                if cur: joined.append(cur)
                for q in joined:
                    qm = _re.match(r'/([^=]+)="?(.*?)"?$', q)
                    if qm and qm.group(1) not in quals:
                        quals[qm.group(1)] = qm.group(2).strip()

        # ลำดับนิวคลีโอไทด์
        seq = None
        om = _re.search(r"^ORIGIN.*?$(.*)", block, _re.M | _re.S)
        if om:
            seq = _re.sub(r"[^acgtnACGTN]", "", om.group(1)) or None

        journals = [j.strip().lower() for j in
                    _re.findall(r"^\s{2}JOURNAL\s+(.+)$", block, _re.M)]
        pm = _re.search(r"^\s{3}PUBMED\s+(\d+)", block, _re.M)

        recs.append({
            "accession": accession,
            "version": version.split()[0] if version else None,
            "definition": definition,
            "organism_raw": organism,
            "length_bp": length,
            "create_date": (locus.split()[-1] if len(locus.split()) > 3 else None),
            "update_date": None,
            "country_raw": quals.get("geo_loc_name") or quals.get("country"),
            "lat_lon_raw": quals.get("lat_lon"),
            "voucher_raw": (quals.get("specimen_voucher") or
                            quals.get("culture_collection") or
                            quals.get("bio_material")),
            "isolate": quals.get("isolate") or quals.get("strain"),
            "collection_dt": quals.get("collection_date"),
            "pubmed_id": pm.group(1) if pm else None,
            "is_unpublished": bool(journals) and all(
                ("unpublished" in j or "direct submission" in j) for j in journals),
            "sequence": seq,
        })
    return recs

def parse_any(text_or_bytes):
    """เดารูปแบบให้อัตโนมัติ: GBSet XML หรือ GenBank flat file"""
    if isinstance(text_or_bytes, bytes):
        try:
            text = text_or_bytes.decode("utf-8")
        except UnicodeDecodeError:
            text = text_or_bytes.decode("latin-1")
    else:
        text = text_or_bytes
    head = text.lstrip()[:400]
    if head.startswith("<?xml") or "<GBSet" in head or "<GBSeq" in head:
        return parse_gbset(text.encode("utf-8"))
    if head.startswith("LOCUS"):
        return parse_gbflat(text)
    raise ValueError("ไม่รู้จักรูปแบบไฟล์ — ต้องเป็น GBSet XML หรือ GenBank flat file")
