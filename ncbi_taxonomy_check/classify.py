"""Classify each checked name from the raw NCBI responses in ncbi13_T435/.

Rules (written before the check was run):
  no record             - neither query (with or without the subgenus) returns a TaxID
  bound to searched     - every TaxID returned is also returned by a name already searched
                          for the same valid species
  bound to unsearched   - at least one TaxID is not -> records could have been missed

Every raw file is checked against the MD5 recorded in requests.tsv before use.
Usage:  python3 classify.py      Writes: results.tsv and prints counts for each name set.
"""
import csv, hashlib, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__)); RAW = os.path.join(HERE, 'ncbi13_T435')
md5 = lambda p: hashlib.md5(open(p, 'rb').read()).hexdigest()
plan = {int(r['row']): r for r in csv.DictReader(open(os.path.join(HERE, 'plan_T435.tsv'), encoding='utf-8'), delimiter='\t')}
names = list(csv.DictReader(open(os.path.join(HERE, 'check_names.tsv'), encoding='utf-8'), delimiter='\t'))
ids, sci = {}, {}
for q in csv.DictReader(open(os.path.join(RAW, 'requests.tsv'), encoding='utf-8'), delimiter='\t'):
    p = os.path.join(RAW, q['file'])
    if q['http_status'] != '200' or md5(p) != q['file_md5']: sys.exit('raw file does not match requests.tsv: ' + q['file'])
    d = json.load(open(p, encoding='utf-8'))
    if q['kind'] == 'esearch':
        ids[int(q['plan_row'])] = set(d['esearchresult']['idlist'])
    else:
        sci[q['term_or_taxid']] = d['result'][q['term_or_taxid']].get('scientificname', '')
searched = {}
for k, r in plan.items():
    if r['form'] == 'ค': searched.setdefault(r['species'], set()).update(ids[k])
out = []
for n in names:
    t = n['name']
    a = [k for k, r in plan.items() if r['form'] == 'ก' and r['target'] == t][0]
    b = [k for k, r in plan.items() if r['form'] == 'ข' and r['target'] == t][0]
    u = ids[a] | ids[b]; sp = plan[a]['species']
    cls = 'no record' if not u else ('bound to searched' if u <= searched.get(sp, set()) else 'bound to unsearched')
    out.append([t, sp, cls, '; '.join(f'{i} {sci[i]}' for i in sorted(u)), n['in_check_set_75_10'], n['in_record_set_66_11']])
with open(os.path.join(HERE, 'results.tsv'), 'w', encoding='utf-8', newline='') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['name', 'valid_species', 'result', 'taxids_returned', 'in_check_set_75_10', 'in_record_set_66_11'])
    w.writerows(out)
for label, col in (('all 13', None), ('check set (75/10, used in the article)', 4), ('earlier record (66/11)', 5)):
    sub = [r for r in out if col is None or r[col] == 'yes']
    print(f'{label}: {len(sub)} names |', ' | '.join(f'{c} {sum(r[2] == c for r in sub)}' for c in ('no record', 'bound to searched', 'bound to unsearched')))
