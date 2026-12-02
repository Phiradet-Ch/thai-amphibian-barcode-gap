# T435 (ฑ435) step 2 · declaration 54717c58 · Python standard library only
# Runs NCBI E-utilities esearch for every row of plan_T435.tsv, then esummary for every taxid found.
# Saves every raw response. Any failure = stop at once, no retry.
import csv, datetime, hashlib, json, os, platform, sys, time, urllib.error, urllib.parse, urllib.request

PLAN_MD5 = '72d2c5b080c56e63353921d2938007e7'
BASE = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
TOOL = 'thai_amphibian_barcode_gap'
GAP = 0.5  # seconds between requests (declaration: >= 0.4)
here = os.path.dirname(os.path.abspath(__file__))
PLAN = os.path.join(here, 'plan_T435.tsv')
OUT = os.path.join(here, 'ncbi13_T435')
log = None

def utc():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.%fZ')

def say(msg):
    print(msg)
    if log:
        log.write(utc() + '  ' + msg + '\n'); log.flush()

def stop(msg):
    say('STOP: ' + msg)
    say('Do not run again. Send the folder ncbi13_T435 as it is.')
    sys.exit(1)

def md5(b):
    return hashlib.md5(b).hexdigest()

if md5(open(PLAN, 'rb').read()) != PLAN_MD5:
    print('STOP: plan_T435.tsv md5 does not match. Nothing was sent.'); sys.exit(1)
if os.path.exists(OUT):
    print('STOP: folder ncbi13_T435 already exists. Nothing was sent.'); sys.exit(1)
os.makedirs(OUT)
log = open(os.path.join(OUT, 'run.log'), 'w', encoding='utf-8')
with open(os.path.join(OUT, 'environment.txt'), 'w', encoding='utf-8') as f:
    f.write('start_utc\t%s\npython\t%s\nplatform\t%s\nscript_md5\t%s\nplan_md5\t%s\n' % (
        utc(), sys.version.replace('\n', ' '), platform.platform(),
        md5(open(os.path.abspath(__file__), 'rb').read()), PLAN_MD5))
req_tsv = open(os.path.join(OUT, 'requests.tsv'), 'w', encoding='utf-8', newline='')
W = csv.writer(req_tsv, delimiter='\t', lineterminator='\n')
W.writerow(['seq', 'kind', 'plan_row', 'term_or_taxid', 'utc_sent', 'utc_received', 'http_status', 'url', 'file', 'file_md5'])
seq = 0

def get(kind, plan_row, key, params):
    global seq
    seq += 1
    params = dict(params, tool=TOOL, retmode='json')
    url = BASE + kind + '.fcgi?' + urllib.parse.urlencode(params)
    name = '%03d_%s.json' % (seq, kind if kind == 'esummary' else 'esearch_row%02d' % plan_row)
    sent = utc(); status = None; body = b''
    try:
        rq = urllib.request.Request(url, headers={'User-Agent': TOOL + '/1.0 (python-urllib)'})
        with urllib.request.urlopen(rq, timeout=60) as r:
            status = r.status; body = r.read()
    except urllib.error.HTTPError as e:
        status = e.code
        try: body = e.read()
        except Exception: body = b''
    except Exception as e:
        W.writerow([seq, kind, plan_row, key, sent, utc(), 'NONE', url, '', '']); req_tsv.flush()
        stop('request %d failed: %s: %s' % (seq, type(e).__name__, e))
    got = utc()
    open(os.path.join(OUT, name), 'wb').write(body)
    W.writerow([seq, kind, plan_row, key, sent, got, status, url, name, md5(body)]); req_tsv.flush()
    if status != 200:
        stop('request %d returned HTTP %s' % (seq, status))
    try:
        data = json.loads(body.decode('utf-8'))
    except Exception:
        stop('request %d: response is not JSON' % seq)
    time.sleep(GAP)
    return data

rows = list(csv.DictReader(open(PLAN, encoding='utf-8'), delimiter='\t'))
say('plan rows: %d' % len(rows))
taxids = []
for r in rows:
    d = get('esearch', int(r['row']), r['term'], {'db': 'taxonomy', 'term': r['term'], 'retmax': 100})
    res = d.get('esearchresult')
    if not isinstance(res, dict) or 'idlist' not in res:
        stop('row %s: no esearchresult/idlist in response' % r['row'])
    if 'ERROR' in res:
        stop('row %s: NCBI returned ERROR: %s' % (r['row'], res['ERROR']))
    if int(res.get('count', 0)) > len(res['idlist']):
        stop('row %s: count %s > ids returned %d' % (r['row'], res.get('count'), len(res['idlist'])))
    for t in res['idlist']:
        if t not in taxids: taxids.append(t)
    say('row %s [%s] %s -> %s' % (r['row'], r['form'], r['name'], ','.join(res['idlist']) or '0 taxid'))
for t in sorted(taxids, key=int):
    d = get('esummary', 0, t, {'db': 'taxonomy', 'id': t})
    if 'result' not in d or t not in d['result']:
        stop('esummary %s: taxid missing from result' % t)
    say('taxid %s = %s' % (t, d['result'][t].get('scientificname', '?')))
say('DONE: %d requests · %d esearch · %d unique taxid' % (seq, len(rows), len(taxids)))
req_tsv.close(); log.close()
