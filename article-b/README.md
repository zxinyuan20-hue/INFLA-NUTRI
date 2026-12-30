# Discharge definitions and discrimination in sepsis

**How discharge definitions change the incremental discrimination of age and physiology in sepsis**

This directory contains the reproducibility materials for the discharge endpoint study (Article B, version 1.0.0). The surrounding repository contains a separate study. Use only this directory, its licence and its dependencies to run Article B.

## What the comparison measures

Changing the endpoint from recorded hospital death to death or discharge against medical advice changes which pairs enter an area under the ROC curve (AUC). Compare scores on the same visits and apply the same outcome assignment to both scores. The change in the AUC difference can be separated into three contributions. Discharge against medical advice does not establish death after discharge.

The main table contains 198 paired comparisons and changes, plus 99 decomposition terms. The 14-estimate family is exploratory and reuses the evaluation visits. Keep its simultaneous intervals separate from the broader family. Conditional expectations, attainable extremes over assignments and resampling intervals answer different questions.

## Get started

Use Python 3.11 in an isolated environment. The commands below start in the article-b directory. The standalone audit tool uses only the Python standard library.

~~~sh
python -m pip install -r requirements.txt
python aggregate_results/05_verify_aggregates.py
cd audit_tool
python 02_tests.py
python 01_audit.py --run demo --k 4 --bootstrap 2000 --seed 417209
cd ../refit_pipeline
python 02_verify.py full_example
python 01_run.py --run quick --draws 40 --conditional 30
python 02_verify.py outputs/quick
~~~

The demo report appears in audit_tool/outputs/demo/report.md. Use a new run name for each repetition. The quick run checks execution with few draws. The bundled full example uses 3,000 paired resamples and 2,000 conditional resamples.

## What is included

| Directory | Use |
| --- | --- |
| [aggregate_results](aggregate_results/) | Inspect the [297 estimates](aggregate_results/paired_estimates_297.csv), source tables and curves. Check the decomposition and selected sensitivity results against stored summaries. |
| [audit_tool](audit_tool/) | Audit fixed scores, enumerate assignments on small synthetic data and adapt the [reporting template](audit_tool/report_template.md). |
| [refit_pipeline](refit_pipeline/) | Fit the paired models and construct conditional curves on invented inputs, or on separately authorised prepared data following the dictionary. |
| [simulation_verification](simulation_verification/) | Recreate six summary files for enumeration, linear programming, sign checks and 160 simulation settings. Run the three scripts in a working copy because they write to the supplied output directory. |

Figure 1 uses disposition counts and pair weights. Figures 2 and 3 use the nested comparisons and decomposition terms. Figure 4 uses the conditional curves and attainable ranges. We share conditional estimates at all 537 counts and unrestricted extrema at 27 selected counts. Adjacent extrema on the complete grid could reveal individual rank differences. The synthetic demonstration includes the full grid. Supplementary Figures S1–S4 use the rule, paired, cross-source and extended simulation summaries respectively. The supplementary methods describe the analysis. This repository contains the underlying tables and analytical code. It does not distribute the manuscript or typeset figures.

## Data access and scope

The example rows are synthetic. This release contains group summaries and no individual clinical records, linkage keys or unrounded clinical model coefficient file. The model coefficients in full_example are fitted to fictional inputs. The refit pipeline starts from prepared tables. Reproducing the clinical fits requires independent data access, local preprocessing and authorisation for the Jiangsu records. Earlier sensitivity analyses are available as summaries. The original sampling process cannot be recovered from these files.

Follow each database's access requirements for [MIMIC-IV 2.2](https://physionet.org/content/mimiciv/2.2/), [NWICU 0.1.0](https://physionet.org/content/nwicu-northwestern-icu/0.1.0/) and [SICdb 1.0.8](https://physionet.org/content/sicdb/1.0.8/). Keep clinical inputs and resulting restricted files outside the repository.

## Integrity and reuse

Use the exact Git commit when reporting the version. Run `sha256sum -c SHA256SUMS` from this directory before running the examples. The [MIT licence](LICENSE) covers the software and its documentation in this directory. It grants no rights to the underlying clinical datasets. The paired rank-contrast calculation draws on [Gao and Sun](https://doi.org/10.1016/j.spl.2026.111046).
