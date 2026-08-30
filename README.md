# Dual-axis inflammatory-nutritional phenotyping in sepsis

This repository is the **concise public reproducibility package** for the
INFLA-NUTRI-burden 3.0 study submitted to *Critical Care Medicine*. It is not
the full internal data-engineering workspace. It reproduces the published,
locked score calculation and creates publication-oriented validation summaries
from a harmonized, deidentified, analysis-ready cohort file.

## What is included

- the locked five-indicator formula: NLR, SIRI, LAR, BAR and NPAR;
- development-cohort means, population SDs, domain weights and score cut points;
- phenotype assignment and transparent quality-control summaries;
- a compact score-space figure template;
- a small **synthetic** example dataset that contains no study participant data.

## What is deliberately not included

- MIMIC, eICU, NWICU, or local-hospital patient-level data;
- credentialed-database extraction SQL, protected local data dictionaries, and
  site-specific identifiers;
- internal audit scripts, legacy versions, and manuscript-production wrappers;
- any code that could reveal local file paths or protected institutional data.

Investigators must obtain the public databases through their respective
credentialed access processes and obtain local ethics/data-governance approval
before applying this code to local data.

## Quick start

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate
# macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt

python scripts/run_pipeline.py \
  --input data/example_input_synthetic.csv \
  --output outputs/example_run

python scripts/plot_score_space.py \
  --input outputs/example_run/scored_cohort.csv \
  --output outputs/example_run/score_space.png
```

The resulting values from the synthetic example are only a functional test;
they are not study results.

## Required input schema

The input must be one harmonized CSV row per ICU stay and include:

| Column | Meaning |
|---|---|
| `stay_id` | unique, deidentified ICU-stay identifier |
| `cohort` | `Development`, `eICU+NWICU`, or `Jiangsu` (or an informative alternative) |
| `NLR` | neutrophil-to-lymphocyte ratio |
| `SIRI` | systemic inflammation response index |
| `LAR` | lactate-to-albumin ratio |
| `BAR` | blood urea nitrogen-to-albumin ratio |
| `NPAR` | neutrophil percentage-to-albumin ratio |

All five core indicators must be present and nonmissing. The input must already
reflect the study-defined first-48-hour data window and unit harmonization.
Optional outcome/covariate fields can be retained in the same file for
downstream survival, calibration, or regression analyses.

## Locked score definition

For feature *j*, the development-locked standardized value is:

`z_j = (x_j - development_mean_j) / development_SD_j`

`INFLA-score = 0.534056 × z_NLR + 0.465944 × z_SIRI`

`NUTRI-score = -0.794820 × z_LAR - 0.185183 × z_BAR + 0.019997 × z_NPAR`

`NUTRI-burden = -NUTRI-score`

Phenotypes use the development-only locked cut points:

- low inflammation/high nutrition (LI-HN): INFLA < -0.200425 and NUTRI >= -0.354120;
- low inflammation/low nutrition (LI-LN): INFLA < -0.200425 and NUTRI < -0.354120;
- high inflammation/high nutrition (HI-HN): INFLA >= -0.200425 and NUTRI >= -0.354120;
- high inflammation/low nutrition (HI-LN): INFLA >= -0.200425 and NUTRI < -0.354120.

The formula was derived in the pooled MIMIC-III/MIMIC-IV development cohort
(`n=6,558`) and must be applied **without refitting** to validation cohorts.
All numeric constants are stored in `config/locked_formula.json`.

## Reproducibility scope

This package purposefully demonstrates the study's publicly reportable core
calculation. It does not claim to reproduce database-access workflows or every
secondary/sensitivity analysis. For validation, apply the exact locked
configuration to an independently prepared cohort, inspect
`phenotype_summary_by_cohort.csv`, and report any distributional or
calibration shift rather than silently re-estimating the formula.

## Before public release

Replace the bracketed placeholders in `CITATION.cff`, select a repository
license appropriate for the final author group, and add the manuscript DOI
once available.
