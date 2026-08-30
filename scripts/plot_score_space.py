"""Create a compact score-space figure from a file produced by run_pipeline.py."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


COLORS = {"LI-HN": "#7AA974", "LI-LN": "#8BA9D6", "HI-HN": "#E5C454", "HI-LN": "#C9825A"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="scored_cohort.csv created by run_pipeline.py")
    parser.add_argument("--output", required=True, help="Output PNG or TIFF path")
    parser.add_argument(
        "--formula",
        default=Path(__file__).resolve().parents[1] / "config" / "locked_formula.json",
        help="Locked formula JSON used for the cut-point lines.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    data = pd.read_csv(args.input)
    formula = json.loads(Path(args.formula).read_text(encoding="utf-8"))
    figure, axis = plt.subplots(figsize=(7.2, 5.4), constrained_layout=True)
    for phenotype, subset in data.groupby("phenotype", sort=False):
        axis.scatter(
            subset["INFLA-score"], subset["NUTRI-score"], s=16, alpha=0.58,
            color=COLORS.get(phenotype, "#808080"), label=phenotype, edgecolors="none",
        )
    axis.axvline(formula["cutpoints"]["INFLA-score"], color="#4A4A4A", lw=0.8, ls="--")
    axis.axhline(formula["cutpoints"]["NUTRI-score"], color="#4A4A4A", lw=0.8, ls="--")
    axis.set(xlabel="INFLA-score", ylabel="NUTRI-score")
    axis.legend(title="Locked phenotype", frameon=False, ncol=2, loc="best")
    axis.spines[["top", "right"]].set_visible(False)
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.output, dpi=600, bbox_inches="tight")


if __name__ == "__main__":
    main()
