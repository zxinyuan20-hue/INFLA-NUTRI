# Data policy and input template

Do not place patient-level public-database exports or local hospital data in
this repository. The included `example_input_synthetic.csv` is simulated and
exists only to test the pipeline interface.

For a real analysis, create a deidentified analysis-ready CSV outside the
repository, verify units and first-48-hour definitions, and supply its path to
`scripts/run_pipeline.py`.
