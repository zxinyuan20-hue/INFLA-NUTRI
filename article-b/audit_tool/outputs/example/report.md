# Audit of disposition definitions and incremental discrimination

**Synthetic demonstration.** The bundled file contains 24 invented records. There is one observation per record and no missing score. Arbitrary values mimic a baseline score, a marker score and a combined score. The exercise asks how the comparison changes when an additional disposition becomes an event. No patient was observed or followed, no model was fitted, and these values do not describe a clinical population.

## Included records

D denotes in-hospital death, A denotes departure against medical advice, and R covers remaining dispositions. H, if supplied, is a separate binary field.

| Category | Records | H positive | H negative |
|---|---|---|---|
| D | 5 | 5 | 0 |
| A | 8 | 7 | 1 |
| R | 11 | 1 | 10 |

## Scores and contrasts

The death endpoint compares D with A and R. The composite compares D and A with R. Omitting A compares D with R on fewer records. Scores increase with risk. Each tie receives half credit. NA indicates that a field has only one class.

| Score | Death | Omit A | Composite | Historical | Change |
|---|---|---|---|---|---|
| baseline | 0.8579 | 0.8091 | 0.5210 | 0.6434 | -0.3369 |
| marker | 0.6579 | 0.7727 | 0.7832 | 0.8287 | 0.1253 |
| joint | 0.8421 | 0.9000 | 0.7587 | 0.8881 | -0.0834 |

Every gap subtracts the reference AUC from the candidate AUC on the same records. Change subtracts the death result from the composite result. A nested contrast measures the discrimination gained from additional predictors.

| Candidate | Reference | Death | Omit A | Composite | Historical | Change |
|---|---|---|---|---|---|---|
| marker | baseline | -0.2000 | -0.0364 | 0.2622 | 0.1853 | 0.4622 |
| joint | baseline | -0.0158 | 0.0909 | 0.2378 | 0.2448 | 0.2536 |
| joint | marker | 0.1842 | 0.1273 | -0.0245 | 0.0594 | -0.2087 |

The first two numeric columns sum to the change. They describe removing A from controls and returning A as events. The final three columns sum to the same change via the three types of case and control pairs. Values are rounded for display.

| Candidate | Reference | Remove A | Add A | Reweight DR | Remove DA | Add AR |
|---|---|---|---|---|---|---|
| marker | baseline | 0.1636 | 0.2986 | 0.0071 | 0.1789 | 0.2762 |
| joint | baseline | 0.1067 | 0.1469 | -0.0177 | 0.0684 | 0.2028 |
| joint | marker | -0.0569 | -0.1517 | -0.0247 | -0.1105 | -0.0734 |

## Sensitivity to membership

Exactly 4 records in A count as additional events for both scores. The limits are attainable in this sample. The mean assumes uniform selection without replacement.

| Candidate | Reference | k | Lower | Uniform mean | Upper |
|---|---|---|---|---|---|
| marker | baseline | 4 | -0.1333 | 0.0685 | 0.2704 |
| joint | baseline | 4 | -0.0148 | 0.1204 | 0.2556 |
| joint | marker | 4 | -0.0185 | 0.0519 | 0.1222 |

U and I partition A before endpoint assignment. Within each group, all subsets satisfying the stated quota have equal weight in the mean. Below are the two ends of the feasible range of U counts at the same k. The quota file gives every feasible allocation.

| Candidate | Reference | U | I | Lower | Group mean | Upper |
|---|---|---|---|---|---|---|
| marker | baseline | 1 | 3 | -0.1333 | -0.0837 | -0.0074 |
| marker | baseline | 4 | 0 | 0.1444 | 0.2207 | 0.2704 |
| joint | baseline | 1 | 3 | -0.0148 | 0.0030 | 0.0556 |
| joint | baseline | 4 | 0 | 0.1852 | 0.2378 | 0.2556 |
| joint | marker | 1 | 3 | 0.0630 | 0.0867 | 0.1185 |
| joint | marker | 4 | 0 | -0.0148 | 0.0170 | 0.0407 |

## Uncertainty

Fixed scores, 2000 paired bootstrap samples, seed 417209. Each replicate samples records independently with replacement within D, A and R, preserving the three counts. The table gives pointwise percentile 95% intervals for changes. No multiplicity or cluster adjustment was used. Model fitting and estimation of group frequencies are outside this calculation.

| Candidate | Reference | Change | Lower | Upper |
|---|---|---|---|---|
| marker | baseline | 0.4622 | 0.1577 | 0.7696 |
| joint | baseline | 0.2536 | 0.0257 | 0.5275 |
| joint | marker | -0.2087 | -0.3946 | -0.0601 |

## Interpretation and reporting

H and the composite each identify 13 synthetic events. One A record is negative in H and one R record is positive. The marker versus baseline gap is +0.1853 with H and +0.2622 with the composite. Equal event totals can conceal different assignments.

The marker versus baseline gap changes by +0.4622 between death and the composite. The new A versus R comparisons contribute +0.2762, the largest component. If the joint score is viewed as an extension of baseline, its AUC increment is -0.0158 for death and +0.2378 for the composite. These are artificial discrimination examples. The recorded A group has no inferred vital status after departure.

Four of the eight departures count as additional events by design. U and I represent hypothetical unresolved and improved status at unit exit. The mean marker versus baseline gap moves from -0.0837 with one U and three I to +0.2207 with four U and no I. The quotas illustrate the limits of feasible group compositions in this example.

A change in the AUC gap need not imply opposite rankings. Assignment limits condition on the observed scores. They convey no sampling probability and cannot identify deaths after departure. Evaluate incremental discrimination separately from calibration and clinical utility.

See README.md for equations and references. The run log records the Python version and resampling settings.
