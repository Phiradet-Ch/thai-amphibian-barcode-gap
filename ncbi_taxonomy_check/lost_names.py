"""Names lost from the GenBank query set by the subgenus filter, and the check set.

Reproduces the numbers in section 2.4 of the article:
  1,151 unique names -> 337 with a subgenus in parentheses -> 262 of these, once the
  parenthesis is removed, equal one of the 814 search names actually used -> 75 lost names.
  Of the 75, a name is in the check set when its last word (specific epithet, or
  subspecific epithet for a trinomial) is not the last word of any of the 814 search names.

Usage:  python3 lost_names.py      (run from this folder; standard library only)
Writes: lost_names.csv
"""
import csv, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
CHECKLIST = os.path.join(HERE, '..', 'phase2', 'data', 'thai_amphibians_extended.csv')
SEARCHED = os.path.join(HERE, '..', 'phase2', 'data', 'genbank_downloads', 'counts_per_name.csv')

strip = lambda x: re.sub(r'\s*\([^)]*\)\s*', ' ', x).strip()
rows = list(csv.DictReader(open(CHECKLIST, encoding='utf-8-sig')))
names = {}
for r in rows:
    names[r['accepted_name']] = r['accepted_name']
    for s in r['synonyms'].split(';'):
        if s.strip():
            names.setdefault(s.strip(), r['accepted_name'])
searched = {r['search_name'] for r in csv.DictReader(open(SEARCHED, encoding='utf-8-sig'))}
sub = sorted(n for n in names if '(' in n)
lost = [n for n in sub if strip(n) not in searched]
last_words = {n.split()[-1] for n in searched}
check = [n for n in lost if n.split()[-1] not in last_words]
print('unique names', len(names), '| with subgenus', len(sub), '| match a search name after removing it',
      len(sub) - len(lost), '| lost', len(lost), '| check set', len(check), '| search names', len(searched))
with open(os.path.join(HERE, 'lost_names.csv'), 'w', encoding='utf-8', newline='') as f:
    w = csv.writer(f, lineterminator='\n')
    w.writerow(['name_in_species_list', 'valid_name', 'without_subgenus', 'in_check_set'])
    for n in lost:
        w.writerow([n, names[n], strip(n), 'yes' if n in check else 'no'])
if (len(names), len(sub), len(lost), len(check)) != (1151, 337, 75, 10):
    sys.exit('Numbers differ from the article (1151 / 337 / 75 / 10).')
