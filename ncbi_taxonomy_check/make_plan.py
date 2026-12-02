"""Build the query plan for the NCBI Taxonomy check (plan_T435.tsv).

For each name in check_names.tsv the plan has two queries: (a) the name as written in the
species list, with the subgenus in parentheses, and (b) the name with the parenthesis removed.
It then adds every name already searched for the valid species the name belongs to (the valid
name and its synonyms that are among the 814 GenBank search names). Duplicate terms are dropped.

Usage:  python3 make_plan.py OUTPUT.tsv
The released plan_T435.tsv was produced by the authors' version of this step; running this
script reproduces it byte for byte (compare the MD5 in MD5SUMS.txt).
"""
import csv, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
CHECKLIST = os.path.join(HERE, '..', 'phase2', 'data', 'thai_amphibians_extended.csv')
SEARCHED = os.path.join(HERE, '..', 'phase2', 'data', 'genbank_downloads', 'counts_per_name.csv')
out = sys.argv[1]
targets = [r['name'] for r in csv.DictReader(open(os.path.join(HERE, 'check_names.tsv'), encoding='utf-8'), delimiter='\t')]
ck = list(csv.DictReader(open(CHECKLIST, encoding='utf-8-sig')))
q814 = [r['search_name'] for r in csv.DictReader(open(SEARCHED, encoding='utf-8-sig'))]
strip = lambda x: re.sub(r'\s*\([^)]*\)\s*', ' ', x).strip()
syns = lambda r: [x.strip() for x in r['synonyms'].split(';') if x.strip()]
rows, seen = [], set()
def add(form, target, species, name):
    if name not in seen:
        seen.add(name); rows.append([form, target, species, name, f'"{name}"[All Names]'])
owner = {}
for n in targets:
    own = [r for r in ck if r['accepted_name'] == n or n in syns(r)]
    if len(own) != 1: sys.exit(f'{n}: belongs to {len(own)} species')
    owner[n] = own[0]
for n in targets: add('ก', n, owner[n]['accepted_name'], n)
for n in targets: add('ข', n, owner[n]['accepted_name'], strip(n))
for n in targets:
    r = owner[n]
    for x in [r['accepted_name']] + syns(r):
        if x in q814: add('ค', '', r['accepted_name'], x)
with open(out, 'w', encoding='utf-8', newline='') as f:
    w = csv.writer(f, delimiter='\t', lineterminator='\n')
    w.writerow(['row', 'form', 'target', 'species', 'name', 'term'])
    for i, r in enumerate(rows, 1): w.writerow([i] + r)
print(len(rows), 'rows written to', out, '(form ก = with subgenus, ข = without, ค = already searched)')
