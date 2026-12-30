# A practical audit of outcome definitions and paired discrimination

This companion compares two or more fixed prediction scores under alternative hospital dispositions. It uses Python 3.10 or later with the standard library. Open a terminal in a writable copy of the audit_tool directory.

## Start with 24 invented records

Run the complete example with one command.

```text
python 01_audit.py --run demo --k 4 --bootstrap 2000 --seed 417209
```

Read `outputs/demo/report.md`. The bundled `outputs/example/report.md` is the completed example with the same settings. The example intentionally gives two endpoints the same number of events but different event identities. This illustrates why investigators should inspect the cross-tabulation before comparing scores.

Run `python 02_tests.py` to verify the implementation by direct pair enumeration and exhaustive assignment on small synthetic datasets. See `verification.txt` for the expected checks. A run name names a new folder under `outputs` in the current working directory. Use a different name for each run. Omitting options runs the example in `outputs/run` without resampling.

## Prepare a local comparison

1. Specify the unit of observation, the endpoint of interest and the rationale for alternatives. Fix the comparison family before examining results where possible. Decide which scores are nested. Specify any handling of exclusions and repeated records.
2. Create one UTF-8 CSV row per eligible record. Align all predictions to the same records and preserve score precision. Remove identifiers, dates and free text. The program checks fields and numerical completeness. The investigator verifies the ordering, definitions, missingness and independence of observations.
3. Put columns in order of score comparison. For any two scores, the later column is the candidate and the earlier is the reference. Supply at least two score columns. Higher values must correspond to higher risk. A fixed linear predictor or its monotone transformation is suitable if precision preserves ties.
4. Use the terminal in this directory. Keep restricted inputs and outputs in an authorised local environment.

```text
python 01_audit.py --input local.csv --run study --k 4
```

Choose a feasible count for your own sample. Omitting `--k` uses the integer part of half the number of A records. This default is an illustration with no clinical interpretation.

| Column | Values |
|---|---|
| disposition | D for recorded in-hospital death, A for departure against medical advice, R for remaining dispositions. All three groups must occur. |
| historical | Optional. A separately recorded 0 or 1 for every row. It need not match a specific disposition rule. |
| stratum | Optional. Supply U or I for every A record and leave blank elsewhere. Both strata must occur. In the example, U denotes unresolved and I improved at unit exit. Specify independently defined strata and their timing in any application. |
| score_baseline, score_marker, score_joint | Example names. Use the prefix score_ followed by 1 to 40 ASCII letters, digits or underscores, starting with a letter. Scores must be finite. |

The historical and stratum columns can be omitted independently. Unexpected columns, blank numeric entries, unrecognised labels and ragged rows stop the run. A constant score gives an AUC of 0.5. A constant historical outcome gives NA for any AUC or gap that needs both historical classes. A comparative endpoint cannot establish the true vital status of a patient after departure.

## Read the estimates

For one score, concordance for any ordered group pair is the proportion in which the first record has a higher score than the second, counting a tie as one half. Define D, A and R counts as d, a and r. Define f = a/(a+r) and h = a/(a+d).

For each candidate minus reference comparison, let x, y and z denote differences in concordance for D versus R, D versus A, and A versus R. Each pair of records spans the indicated groups. The same records, scores and assignments are used for both models.

| Rule | Paired AUC difference |
|---|---|
| D versus A and R | G_D = (1−f)x + fy |
| D versus R after omitting A | G_O = x |
| D and A versus R | G_C = (1−h)x + hz |

The change has two equivalent breakdowns.

- First remove A from controls, then return A as events. The two steps are G_O − G_D and G_C − G_O. Omitting A changes the sample.
- Reweight D versus R, remove D versus A and add A versus R. The contributions are (f−h)x, −fy and hz. They sum to G_C − G_D.

For nested models the gap represents incremental discrimination. Testing a change in the gap and demonstrating opposite model orderings require different evidence. AUC alone does not determine calibration, clinical utility or transportability.

## How to explore the identity of the additional events

All D records remain events and all R records remain controls. Exactly k records in A are assigned to the event group for both scores. Let N = d+a+r. For each record let g be its ascending midrank for the candidate minus the corresponding midrank for the reference. Let B be the sum of g over D. For a chosen set S of k records the paired difference is

```text
[B + sum of g over S] / [(d+k)(N-d-k)].
```

The k smallest or largest eligible rank contrasts give the attainable limits for that pair. The uniform reference replaces the selected sum with k times the mean of g over A. These score-pair limits are evaluated separately. The same assignment may not attain the extremes for different pairs.

When A is partitioned into U and I, exactly q of the k additional events can come from U, where max(0, k−n_I) ≤ q ≤ min(k, n_U). The mean selected sum under uniform sampling without replacement within each group equals q times the mean of g in U plus (k−q) times the mean in I. Select the required smallest or largest global contrasts within the two groups to obtain the limits conditional on the quota. The expected differences at the smallest and largest q need not increase with q. No assumption of patient survival is involved. These are sensitivity scenarios on observed records, not sampling intervals.

The count-constrained calculation uses the paired rank-contrast result of [Gao Z, Sun W. Sharp bounds for paired comparisons of discrimination under arbitrary label nonresponse. Statistics & Probability Letters. 2027;243:111046](https://doi.org/10.1016/j.spl.2026.111046). For the concordance interpretation see [Hanley JA, McNeil BJ. Radiology. 1982;143:29–36](https://doi.org/10.1148/radiology.143.1.7063747).

## Uncertainty and scope

An optional paired bootstrap samples each of D, A and R with replacement at the observed size. Every model and endpoint uses the same draw. This treats observations within groups as independent and conditions on the three counts and on fixed scores. It returns pointwise percentile 95% intervals using linearly interpolated empirical quantiles. Historical contrasts, subgroup quotas, count limits and group frequencies receive no intervals in this tool. No adjustment is made for selection, multiple comparisons or clustering. Sparse or constant groups can give unstable or degenerate intervals.

The companion illustrates application to fixed predictions. Reproducing the study’s development and evaluation bootstrap requires development data, model refitting and simultaneous inference. The clinical study also examined fixed subgroup counts under a separate refitting design. The optional bootstrap here does not reproduce either analysis. Record the seed and Python version when repeating the example.

## Output files

| File | Purpose |
|---|---|
| field.csv | Counts by disposition and any historical cross-tabulation |
| scores.csv | Absolute AUCs, three group concordances and changes |
| pairs.csv | Paired differences and both decompositions. H_minus_D and H_minus_C compare the historical result with the death and composite results. |
| counts.csv | Limits and uniform expectation at every k. With strata, E_q_min and E_q_max are expectations at the minimum and maximum number of U records. |
| quotas.csv | If stratified, conditional expectations and achievable limits for each feasible q at the chosen k |
| bootstrap.csv | Optional fixed-score pointwise intervals for nine quantities per pair |
| report.md | Narrative and tables. Use report_template.md for the clinical interpretation and study-specific reporting. |
| 01_audit.log | Record and score counts, settings, Python version and check status |

The program uses local files only. It writes aggregate results, including tails of rank distributions. Counts, small cells and adjacent bounds can reveal information in small samples. Check data-use terms and disclosure risk before sharing any local results. The distributed example contains only synthetic values.
