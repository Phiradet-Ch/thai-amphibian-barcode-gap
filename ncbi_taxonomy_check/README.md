# NCBI Taxonomy check of names lost to the subgenus filter

Supports sections 2.4 and 3.5 of the article.

The GenBank retrieval tool removed names written with a subgenus in parentheses before querying (337 of 1,151 unique names). For 262 of them the name without the parenthesis was searched anyway, which leaves **75 lost names**. Of these, **10** have a last word (specific epithet, or subspecific epithet for a trinomial) that is not the last word of any of the 814 search names, so the taxon they stand for may never have been queried. These 10 were checked against NCBI Taxonomy on **2 December 2026**.

| Step | File | Run with |
|---|---|---|
| 75 lost names and the check set | `lost_names.py` → `lost_names.csv` | `python3 lost_names.py` |
| Query plan (86 queries) | `make_plan.py` → `plan_T435.tsv` | `python3 make_plan.py OUT.tsv` (reproduces the released plan byte for byte) |
| Queries to NCBI E-utilities | `ncbi_check_T435.py` (or `run_T435.bat` on Windows) → `ncbi13_T435/` | needs internet; refuses to run if `ncbi13_T435/` already exists |
| Classification | `classify.py` → `results.tsv` | `python3 classify.py` |

All scripts use the Python standard library only.

`ncbi13_T435/` holds every raw response exactly as received (98 requests: 86 `esearch` on the taxonomy database, then one `esummary` per TaxID found), with `requests.tsv` recording for each request the UTC time sent and received, the full URL, the literal search term, the HTTP status and the MD5 of the saved file. `environment.txt` records the Python version and platform.

## Result

| Name set | no record | bound to a searched taxon | bound to an unsearched taxon |
|---|---|---|---|
| Check set used in the article (10 names) | 7 | 3 | 0 |

No checked name was bound to a taxon that was not searched, so no records were lost through these names. The result reflects NCBI Taxonomy on the date of the check, which is later than the GenBank retrieval (21 August 2026).

`check_names.tsv` also lists three names from an earlier, record-based definition of the check set (66 lost / 11 checked) that could not be reproduced from code; they were checked as well so that either definition could be answered. `classify.py` prints the counts for all three name sets.
