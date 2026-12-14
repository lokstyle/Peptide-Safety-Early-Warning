# Peptide Safety Early Warning

CS 441 Fall 2026 final project, Lokesh Ravi (lokeshr2).

Predicts which side effects of newer peptides (BPC 157, TB 500, melanotan, GHK Cu, ipamorelin, and FDA approved peptides like teriparatide and tesamorelin) will be confirmed later, using only information available before a cutoff date.

## How to run

```bash
pip install pandas numpy scikit-learn lightgbm matplotlib
cd src
python fetch_pubmed.py                         # PubMed abstracts for each peptide
OPENFDA_KEY=<your key> python fetch_faers.py   # FAERS counts per time window (free key at open.fda.gov)
python build_dataset.py                        # features and labels, one row per fold/peptide/symptom
python train_eval.py                           # validation, test, ablation, bootstrap, figures -> results/
```

## Files

| Path | What it is |
|---|---|
| `src/config.py` | Peptide list and spellings, time windows, and the confirmation rule (fixed before training) |
| `src/symptoms.py` | 61 symptom lexicon mapped to MedDRA preferred terms |
| `src/fetch_pubmed.py` | Downloads PubMed records (title, abstract, publication type, MeSH, Entrez date) |
| `src/fetch_faers.py` | Downloads FAERS reaction counts from openFDA, all reports and patient filed reports |
| `src/build_dataset.py` | Builds features (pre cutoff only) and labels (post cutoff only) |
| `src/train_eval.py` | Baselines, logistic regression, gradient boosting, ablations, significance tests, figures |
| `data/processed/pairs.csv` | Final dataset, one row per fold x peptide x symptom |
| `data/processed/extraction_check_heldout.csv` | Hand checked symptom extraction sample |
| `results/` | Tables and figures used in the report |

## Data card

**Sources.** PubMed (NCBI E-utilities), FDA Adverse Event Reporting System via openFDA (drug/event endpoint). Both public. No personal information is stored; FAERS records are already deidentified and only aggregate counts are kept.

**Time design.** Two folds. Train fold uses data before 2023-01-01 as input and outcomes from 2023-01-01 to 2024-06-30 as labels. Test fold uses data before 2024-07-01 as input and outcomes from 2024-07-01 to 2025-12-31 as labels. PubMed timing uses the Entrez date (when the article entered PubMed). FAERS timing uses the FDA receive date.

**Confirmation rule (label).** A peptide and symptom pair is confirmed in a fold if, inside the label window, there is at least one new PubMed case report mentioning both, or the FAERS reports for that pair meet the Evans signal criteria (at least 3 reports and a proportional reporting ratio of at least 2). The rule is defined in `src/config.py` and `src/build_dataset.py` and was fixed before any model was trained.

**Patient signal.** FAERS reports where the reporter is a consumer (primarysource.qualification = 5), used in place of forum posts.

**Known limits.** FAERS has duplicate and stimulated reports and depends on product names typed by reporters, which undercounts unapproved peptides. The symptom lexicon has about 77% precision on a hand checked held out sample. Labels for unapproved peptides are weaker because there is no official label to check.

## AI use

Code and report drafting were done with help from Claude (Anthropic). All data comes from the public sources above and all numbers in the report are produced by this code.
