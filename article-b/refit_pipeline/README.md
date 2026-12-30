# Two-sample model refitting and conditional discharge curves

Run this analysis offline on the invented example or on an authorised, prepared table using the same data contract. Python 3.11 and four packages are required. See requirements.txt for the versions used in the demonstration. All input rows in this example are fictional.

## Quick run

Open a terminal in the refit_pipeline directory. Use a Python environment with the indicated dependencies.

```text
python 01_run.py --run quick --draws 40 --conditional 30
python 02_verify.py outputs/quick
```

The small run tests execution. For the full demonstration, use

```text
python 01_run.py --run example
python 02_verify.py
```

The defaults are 3,000 development and evaluation resamples with seed 20261229 and 2,000 conditional resamples with seed 20261231. One computational thread is used. The supplied full_example folder contains the default demonstration results. Check them directly with `python 02_verify.py full_example`. The verifier is designed for the synthetic example. It checks logistic score equations, directly enumerates case/control comparisons for all 198 point estimates and checks contribution sums, curves and simultaneous intervals. An optional `python 03_synthetic.py` writes the input again to outputs/synthetic.csv using seed 54071.

## Use a prepared table

```text
python 01_run.py --input prepared.csv --run analysis
```

Use a fresh alphanumeric run name. The program writes under outputs in the current folder. Supply a CSV with the exact columns and order in dictionary.csv and synthetic.csv. Use one row per eligible development or evaluation observation. Establish independent sources, index selection, sex coding, measurement windows, inclusion and exclusion, and cohort-specific outcome mapping before export. Define periods before analysis. In the motivating design, early and late correspond to 2017–2021 and 2022–2025. Development uses first-day summaries. Evaluation uses day-one systolic pressure and the platelet minimum on the calendar day of admission. Apply the source-specific lactate convention and document its scale. Use the original within-source ordering for reproducible resampling. No identifiers, dates, site labels or free text are needed.

The program starts at the analytic table. It performs no clinical extraction, follow-up, imputation, record linkage or selection of first stays. Retain the original observation unit and review repeat admissions, cluster dependence, sparse outcomes and applicable data-sharing limits. Aggregate outputs can contain small cells. Keep restricted analyses in an authorised local environment.

## Models

The development binary field is the training outcome. The evaluation binary field is the distinct historical label H. Evaluation labels D and C are respectively death and the union of death and the eligible departure category A. R comprises remaining dispositions. Labels are never used to update the model in evaluation.

All logistic models include an intercept and the male indicator. Demographic adds age in decades. Physiology adds minimum systolic pressure in units of 10 mmHg and the natural log of the platelet minimum. Combined includes age and both physiological measurements. Fit all three on the core development rows. Refit those three and add Physiology+L and Combined+L on the subset with lactate. The two extended models include the natural log of lactate. This gives eight fitted equations. Coefficients are initialised by fitting the supplied records from zero and reused as starting values for the replicate fits. No restricted coefficients are needed. Use the linear predictor for ranking, higher values indicating greater risk. Midranks give ties half credit.

## Joint resampling

Each replicate samples the entire development source with replacement and independently samples the entire evaluation source with replacement. Development multiplicities weight the logistic fits. Core and lactate models share the development draw. All subsets inherit the same evaluation draw. The early and late panels reuse the pooled lactate model fits. They are not independent validation samples. The program stops if a required category disappears or an equation cannot be fitted. A sparse or separated sample calls for a new statistical design. Do not silently discard failed replicates.

Three core pairs and ten pairs each for the lactate, early and late panels give 33 comparisons. In a pair the first named score minus the second is the gap. The six quantities per pair are the gaps under D, C and H, followed by C minus D, H minus D and H minus C. They form a 198-member family. The two-endpoint sensitivity family contains D, C and C minus D, giving 99 terms.

For disposition counts d, a and r let f = a/(a+r) and h = a/(a+d). Let x, y and z be between-score concordance differences for D versus R, D versus A and A versus R. The three contributions to the change C minus D are (f−h)x, −fy and hz. The program checks their sum in every replicate and the original sample. These 99 additional quantities form their own family. A 297-member sensitivity family pools the six contrasts and three components across all 33 pairs.

The simultaneous multiplier is the 95th percentile of the replicate maximum absolute deviation from the original estimate divided by the coordinate-specific bootstrap standard deviation. Each limit is the original estimate plus or minus this multiplier times that standard deviation. Standard deviations at most 10⁻¹² contribute zero to the maximum. Inspect such degeneracy before interpreting any result. Separate pointwise percentile intervals use the 2.5th and 97.5th percentiles. Families are conditional on which analyses were included. These intervals do not correct for earlier model searches or clustering.

## Conditional analysis

A separate experiment uses the three refitted core models. It samples development rows afresh with multinomial counts and evaluation observations within D, U, I and R at the original sizes. The two strata U and I partition A. For each additional event count k from 0 to a, the feasible count q from U ranges from max(0, k−nI) to min(k, nU). For global candidate-minus-reference midrank differences g, let B be their sum over D and let mU and mI be the means in U and I. The expected gap under uniform sampling within strata is

```text
[B + q mU + (k−q) mI] / [(d+k)(N−d−k)].
```

The low_U and high_U curves refer to the two feasible U counts. Their numeric order can change. The composition difference is high_U minus low_U. The uniform curve uses the overall mean among A. The 12 curves share a simultaneous multiplier across all k and the three pairs. The attainable limits at each k use the k smallest and largest eligible g values on the original sample. They describe possible shared assignments, not sampling uncertainty. See [Gao and Sun, Statistics & Probability Letters 243, 111046](https://doi.org/10.1016/j.spl.2026.111046).

The selected scenarios use mid = floor(a/2), small = min(50,nU,nI) and the count nI. The original group contrast compares all U with all I. The count contrast compares uniform selection at nU and nI. Their difference is the residual associated with composition relative to that reference. Separate multipliers cover nine scenarios for the physiology versus demographic comparison and all 27 scenarios. The study counts give mid = 268, small = 50 and nI = 119. The invented demonstration has different sizes. Unknown outcomes after discharge remain unobserved.

## Output map

| Output | Interpretation |
|---|---|
| counts.csv, coefficients.csv | Evaluation counts and eight fitted equations |
| gaps.csv | 198 contrasts, pointwise intervals, simultaneous limits for the 198 and 297 families |
| components.csv | 99 contributions, pointwise intervals, simultaneous limits for the 99 contributions and 297 combined quantities |
| death_composite_only.csv | Separate simultaneous limits for the 99 D and C quantities |
| refit.json | Joint resampling settings and multipliers. Original denotes the 198 contrasts. |
| curves.csv | Four conditional curves per core pair with pointwise and full curve simultaneous limits |
| attainable.csv | Finite-sample assignment extrema |
| first_pair_scenarios.csv, selected_scenarios.csv | Simultaneous inference within the families of 9 and 27 |
| curve_info.json, run.log | Conditional settings, critical values, stratum counts and completion checks |

Numerical libraries, score rounding and row order can affect near ties or individual resamples. This example demonstrates the algorithm. Reproduction of any clinical estimates requires access to the corresponding prepared data.
