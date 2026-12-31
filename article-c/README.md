# Specimen selection and laboratory lookback in ICU cohorts

**How specimen selection and laboratory lookback windows jointly shape ICU cohort membership and observed hospital mortality**

Article C · v1.0.0 · Python 3.11

Two ICU studies can use the same exclusion list and still select different people. Suppose a prescription has a screening swab first and an eligible urine specimen second. Removing swabs before selecting a specimen retains the urine specimen. Removing the swab after selection leaves that prescription without a pair. A later prescription can still qualify. Accepting a prior albumin result can then bring different stays into each cohort.

This directory contains the principal analysis and two offline exercises. **Every number in the supplied CSV comes from invented records.** Run only the files here. The parent repository, its citation file and its other directories describe a separate study.

## Run without clinical data

From the article-c directory, use a fresh Python 3.11 environment. The first exercise needs only the standard library.

~~~sh
python 23_example.py
~~~

This small exercise uses six invented histories and checks 4,095 ordered lists. It also checks that replacing excluded candidates one at a time reproduces removal before selection.

For the full exercise, install the pinned packages and run the following commands in order.

~~~sh
python -m pip install -r requirements.txt
python 05_examples.py
python 02_grid.py
python 03_check.py
python 04_reference.py
~~~

The default run uses [synthetic.py](synthetic.py). It never connects to PostgreSQL. The generator creates 640 fictional people and 1,672 timed specimen candidates, including ties, repeat stays and missing linkage. The exercise starts at the interface between SQL and Python.

- **05_examples.py** independently checks which specimens the Python selector retains, recomputes two changes in mortality and their difference, and tests six invented text fragments.
- **02_grid.py** writes seven synthetic summaries under `outputs/synthetic/tables/`. The run also creates a log. Choose a new output directory for a repeat run.
- **03_check.py** checks the selection counts, the decomposition and the two simultaneous interval families across 36 specifications and 24 paired comparisons.
- **04_reference.py** compares the seven mortality terms, standard errors, percentile limits and applicable component estimates with [synthetic_reference.csv](synthetic_reference.csv). Table and figure labels in that file identify the corresponding calculation. The values are synthetic.

For example, the large synthetic run gives a mortality contrast of approximately −0.6775 percentage points. The small six-history illustration uses a different population and gives −15 percentage points. Neither value estimates mortality in a clinical population.

## What readers can reproduce

[Methods, inputs and output definitions](METHODS.md) maps the code to the study. The principal MIMIC-IV query and Python analysis are included for authorized local reanalysis. The auxiliary text rule is supplied for inspection. Clinical data, note text, clinical summaries, figure inputs, note retrieval queries and site-specific coverage pipelines are excluded. The original versions of two local derived tables could not be established. Running the exercise checks the implementation and does not establish equivalence to any clinical database installation.

## Data access and integrity

Use the original access routes for [MIMIC-IV 2.2](https://physionet.org/content/mimiciv/2.2/) and, separately, [MIMIC-IV-Note 2.2](https://physionet.org/content/mimic-iv-note/2.2/). The principal grid requires no notes. Only use protected sources in an authorized environment. Keep all local outputs private because summaries and differences between summaries can disclose small counts.

Verify a fresh download from this directory with `sha256sum -c SHA256SUMS` where available. Cite this study title, version, the article-c path and the exact Git commit. No rights to third-party clinical data are conveyed. Do not apply the parent project's metadata or a sibling project's license to this directory.
