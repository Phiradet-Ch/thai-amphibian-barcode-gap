# Query design and DNA barcoding gap analysis: Thai amphibians (code, species list and accession list)

Code, species list, accession list of the final dataset and automated tests for:

> Chuabsak, P., & Noikotr, K. (in prep.). Query design and data screening before DNA barcoding gap statistics: four sources of error in a national amphibian dataset. *Ramkhamhaeng International Journal of Science and Technology (RIST)*.

Department of Biology, Faculty of Science, Ramkhamhaeng University, Bangkok, Thailand.

## Contents

```
phase2/                 retrieval, merging, quality control and metrics
  data/thai_amphibians_extended.csv   species list: 236 valid names with synonyms
  data/name_overrides.csv             manual name decisions applied when importing records
  data/final_dataset_accessions.csv   accession list of the final dataset used in the article (32,701 records)
  00_preflight.py … 04_metrics.py     retrieval and processing steps, run in numeric order
  18_test_h3_h4.py, 19_*.py           hypothesis tests
  GENBANK_DOWNLOADER*.html            browser tool used to download GenBank records
  config.py                           settings (markers, length thresholds, NCBI settings)
  lib/  tools/  tests/
phase3/                 sequence export, alignment, trimming, identification, distance analyses
  10_export_fasta.py … 17_merge_d7.py
  GENE_EXTRACTOR.html                 browser tool to extract gene coordinates from multi-gene records
  lib/  tests/
  data/genbank_downloads/counts_per_name.csv   the 814 GenBank search names and records found per name
ncbi_taxonomy_check/    NCBI Taxonomy check of names lost to the subgenus filter, with raw responses (v1.1)
analysis_checks/        scripts that recomputed specific numbers reported in the article (see below)
MD5SUMS.txt             MD5 checksum of every file in this release
```

## Data sources

- Species list: Amphibian Species of the World (Frost, 2026), 236 valid names and their synonyms.
- GenBank (NCBI), retrieved 21 August 2026. BOLD Systems, retrieved 24 August 2026.

Downloaded sequence records are **not** included. They can be re-downloaded with the retrieval steps in `phase2`. Database contents change over time, so a new download will not match the article exactly. `phase2/data/final_dataset_accessions.csv` lists every record in the final dataset of the article: 32,033 GenBank accessions and 668 BOLD specimen–marker entries (32,701 in total; 34,615 rows, one row per record and marker). Columns: source_db, record_id, gb_acc (GenBank accession attached to a BOLD record, if any), accepted_name, marker, pass_qc.

## Requirements

Python 3.10 with NumPy 2.2.6, pandas 2.3.3 and pyfamsa 0.7.0 (see `requirements.txt`). The analyses in the article were run with NumPy's AVX512 instructions disabled:

```
export NPY_DISABLE_CPU_FEATURES="AVX512F AVX512CD AVX512VL AVX512BW AVX512DQ AVX512VNNI AVX512_SKX AVX512_CLX"
```

Before retrieving from NCBI, set `NCBI_EMAIL` in `phase2/config.py`. `NCBI_API_KEY` is read from an environment variable and is optional.

## Tests

Tests use small built-in example data and do not need a network connection. Each test script has a guard that refuses to run inside the folder used for real production runs, so copy this release to a separate folder before running the tests:

```
python3 phase3/tests/test_phase3.py
python3 phase3/tests/test_prepare.py
python3 phase2/tests/test_pipeline.py    # also runs the other phase2 tests; needs Node.js for the browser-tool tests
```

## analysis_checks

These scripts recomputed specific numbers for the article from the pipeline outputs: the effect of searching with valid names only (`คำนวณ_ฑ256.py`), records without gene coordinates (`คำนวณ_ฑ257_258.py`), and further checks (`คำนวณ_ฑ263.py`). Two scripts were added in v1.2: `เทียบชื่อถูกต้อง_ฑ454.py` (GenBank results for the valid names of the 9 species that lose all target-marker data without synonyms; Table 3 of the article) and `คู่ระยะศูนย์_ฑ455.py` (heterospecific 16S rRNA pairs at K2P = 0 with at least 100 compared sites; section 3.4). They are included unchanged for transparency. They expect the authors' working folder layout and check internal record files that are not part of this release, so they do not run as-is.

## Changes in v1.2

The numbers in the article were computed with the following changes, which are not in v1.1:

- `phase2/01b_import_genbank.py` and `phase2/02b_import_bold.py`: name matching now uses `build_name_index` from `lib/util.py` (the same matcher as `01c_import_browser.py`), so a valid name wins over a synonym when the two collide. Example: BOLD record GBMTG2582-16, labelled *Tylototriton verrucosus*, is now assigned to *T. verrucosus* instead of *T. shanjing*.
- `phase2/data/name_overrides.csv` is now included (it was missing from v1.1). It adds one decision: records returned by the search name *Rana gracilis* (a synonym of two species in the list) whose organism is *Hydrophylax gracilis* (not in the list) are excluded (29 records).
- Added `phase2/data/final_dataset_accessions.csv` (see Data sources).
- Added two scripts to `analysis_checks/` (see analysis_checks).
- Tests: all Python and JavaScript tests pass with v1.2 (run 17 December 2026): phase2 Python 204 checks in 5 files, phase2 JavaScript 26 checks in 2 files, phase3 Python 142 checks in 2 files. (`test_pipeline.py` also prints one summary line for each of the other test files; those summary lines are not counted here.)
- No other script changed.

## Changes in v1.1

- Added `ncbi_taxonomy_check/` (sections 2.4 and 3.5 of the article): scripts, query plan and every raw NCBI response from the check run on 2 December 2026. See the README in that folder.
- Added `phase2/data/genbank_downloads/counts_per_name.csv`, needed to reproduce the lost-name count.
- No other file changed.

## Licence

Code: MIT License (see `LICENSE`). Species list (`phase2/data/thai_amphibians_extended.csv`): CC BY 4.0; please also cite Amphibian Species of the World.

## Citation

See `CITATION.cff`. Repository: https://github.com/Phiradet-Ch/thai-amphibian-barcode-gap · DOI: see the Zenodo record of this version (v1.0: https://doi.org/10.5281/zenodo.24739936)
