# Analysis guide

## What changes between pathways

At each antibiotic prescription start, **F** first excludes specimens with the specified labels and then picks the highest-ranked remaining specimen. **P** first selects the highest-ranked specimen and discards an excluded selection without replacement at that start. Both allow other prescription starts. The qualifying SOFA window is checked after specimen selection. An unqualified selected specimen does not trigger a new search within that start.

The reference rule favors preceding specimens, ordered by collection date, time and specimen identifier. It uses matching hospital admissions and allows a missing specimen admission identifier if the collection falls in the episode. Each pathway keeps the first qualifying stay per person before applying the 24-hour landmark. Failure at the landmark does not promote a later stay.

First-day albumin requires positive item 50862 with collection during the first 24 hours of ICU care. The expanded analysis also accepts collection during the preceding 24 hours if the result was stored at or after collection and before ICU admission. The additional stays are compared by stay identifier. A person can have different stays selected under F and P.

## Map from code to outputs

| Output in tables/ | Interpretation |
| --- | --- |
| grid36.csv | Three exclusion lists × three admission linkage rules × four rankings. For each, mortality change under F minus mortality change under P gives J. |
| role_transitions.csv | Membership of reference F-only additions under alternative definitions and Jaccard similarities of the added sets. |
| grid_subsets.csv | Counts in unions and intersections as specifications vary. |
| dictionary_change.csv | Changes in J for the two single-label exclusions versus excluding both labels under each of 12 specifications. |
| paired.csv | First-day to expanded mortality changes and the two contrasts J and G using a compact joint vector. Use for point-estimate checks. |
| reference_bootstrap.csv | Patient-level intervals for J, the difference in added proportions G and its composition and within-group components. |
| reference_mortality.csv | The seven reference terms associated with Table 2, Figure 1 and Supplementary Table S3. Use this draw ordering for the mortality intervals. |

All rate differences are fractions. Multiply by 100 for percentage points. For an added group of size m with e deaths, first-day mortality p and expanded count N, its contribution is (e − mp)/N. Compute each contribution separately under F and P and subtract P from F. The F-only, shared and P-only terms sum to J. The cardiac-marker and urine term is nested within F-only and must not be added a second time.

The patient union is resampled jointly. Eleven count pairs per person represent first-day F and P, followed by three strata in each of the shared, F-only and P-only groups. The strata are marker plus urine, marker plus another specimen and no marker. The shared group uses the F specimen. Counts for both pathways stay together. The program compresses equal vectors and samples their frequencies. Two equivalent vector orderings can give slightly different Monte Carlo limits.

| Calculation | Reproducibility settings |
| --- | --- |
| Candidate generator | Seed 902741, independent of any clinical file |
| Mortality reference | Seed 281203, 10,000 patient bootstrap draws |
| Composition of G | Seed 281418, 10,000 draws |
| Two simultaneous families | Seed 281204, 50,000 correlated Gaussian draws per family |

## Authorized local analysis only

The SQL requires PostgreSQL with the appropriate [MIMIC-IV](https://physionet.org/content/mimiciv/2.2/) release. Read [02_grid.sql](02_grid.sql) for exact fields, join conditions and window boundaries. The queries use:

- mimiciv_icu.icustays
- mimiciv_hosp.admissions, patients, prescriptions, microbiologyevents, labevents and procedures_icd
- mimiciv_derived.antibiotic with antibiotic and route columns
- mimiciv_derived.sofa with stay_id, endtime and sofa_24hours columns

The last two relations are local derivations. Installing the raw data alone does not supply them. The study used a local drug and route dictionary and rolling SOFA. The original build revisions are unknown. Review schema names, derived tables and timestamp conventions before comparison. The query sets the session time zone to Asia/Shanghai to match the original analysis. Complete records are processed in memory.

Use a read-only account and a protected libpq configuration outside the repository. The default database name is mimiciv and can be set with PGDATABASE. Clinical mode requires an explicit flag and a new private destination outside any Git checkout. Replace PRIVATE_RUN_PATH below with that destination.

~~~sh
python 02_grid.py --clinical --output PRIVATE_RUN_PATH
python 03_check.py --output PRIVATE_RUN_PATH
python 04_reference.py --output PRIVATE_RUN_PATH
~~~

The last command checks internal identities only. To compare with a separately authorized local reference, add `--compare PATH_TO_AUTHORIZED_CSV`. Do not compare a clinical run with the synthetic reference. Never commit a clinical output directory. Verify applicable data agreements and disclosure permissions for both individual cells and counts obtainable by subtraction.

## Scope of the clinical text rule

[clinical_text_rule.py](clinical_text_rule.py) supplies the section, wording and negation rules used in a secondary documentation check. Its timeaudit function returns flags in memory. No notes or note retrieval code are provided. The examples exercise software behavior only. A textual mention does not establish the timing of infection or the reason for prescribing an antibiotic.
