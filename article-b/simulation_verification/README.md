# Synthetic checks of paired discrimination

This code supplements the discharge endpoint application. It evaluates common label assignments using the paired rank contrast approach described by Gao and Sun (https://doi.org/10.1016/j.spl.2026.111046). It contains no medical records. The analyses illustrate assumptions and check the implementation.

Use Python 3.11 in a new environment and install the versions in requirements.txt. From this directory run these commands in order.

    python scripts/38_simulation.py
    python scripts/44_extension.py
    python scripts/45_count.py

The first script performs exhaustive checks and evaluates 96 settings with continuous or rounded Gaussian scores. The second evaluates 64 non-Gaussian settings and verifies optimisation by linear programming. The third checks strict signs over count intervals. Seeds 261215 through 261219 are set in the scripts.

Original scenario summaries are under outputs/simulation. Run in a separate copy if you wish to preserve them. A run also creates replicate-level simulated results and logs. Shared width is the largest feasible AUC gap minus the smallest. Separate optimisation relaxes the common-label requirement. None of these widths is a sampling interval. See the supplementary methods for the design and interpretation. In extended.csv, effect=0 means no additional candidate shift and effect=1 adds 0.35 and 0.20 for the fixed and eligible event groups, respectively. Either setting can include opposing subgroup shifts.
