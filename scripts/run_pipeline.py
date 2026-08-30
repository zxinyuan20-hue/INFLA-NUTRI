"""Apply the locked formula to a harmonized cohort CSV and export scoring QC."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

REPOSITORY = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY))
from src.core import load_formula, phenotype_summary, score_cohort  # noqa: E402


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Path to a harmonized analysis-ready CSV.")
    parser.add_argument("--output", required=True, help="Directory for scored data and QC summaries.")
    parser.add_argument(
        "--formula",
        default=REPOSITORY / "config" / "locked_formula.json",
        help="Locked formula JSON; defaults to the study configuration.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    formula = load_formula(args.formula)
    raw = pd.read_csv(args.input)
    scored = score_cohort(raw, formula)
    phenotype_counts, score_qc = phenotype_summary(scored)
    scored.to_csv(output / "scored_cohort.csv", index=False)
    phenotype_counts.to_csv(output / "phenotype_summary_by_cohort.csv", index=False)
    score_qc.to_csv(output / "score_qc_by_cohort.csv", index=False)
    print(f"Scored {len(scored):,} ICU stays across {scored['cohort'].nunique()} cohort(s).")


if __name__ == "__main__":
    main()
