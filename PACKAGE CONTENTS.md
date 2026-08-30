# Public package contents

| Path | Purpose |
|---|---|
| `config/locked_formula.json` | Development-locked five-indicator constants, weights, and phenotype cut points. |
| `src/core.py` | Input validation, score calculation, phenotype assignment, and QC summaries. |
| `scripts/run_pipeline.py` | One-command scoring entry point for a harmonized CSV. |
| `scripts/plot_score_space.py` | Compact reproducibility figure template. |
| `data/example_input_synthetic.csv` | Synthetic interface test only; not a study dataset. |
| `README.md` | Public-facing setup, scope, formula, and data-governance instructions. |

Excluded by design: raw data, site-specific extraction code, hospital paths,
internal audit products, intermediate outputs, and historical scripts.
