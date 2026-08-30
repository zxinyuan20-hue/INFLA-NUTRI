"""Locked five-indicator score calculation for the public reproducibility package."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


REQUIRED_COLUMNS = ("stay_id", "cohort", "NLR", "SIRI", "LAR", "BAR", "NPAR")
PHENOTYPE_ORDER = ("LI-HN", "LI-LN", "HI-HN", "HI-LN")


def load_formula(config_path: str | Path) -> dict:
    """Load the version-locked, development-derived formula configuration."""
    with Path(config_path).open(encoding="utf-8") as handle:
        return json.load(handle)


def validate_input(data: pd.DataFrame, formula: dict) -> None:
    """Fail early if the harmonized analysis-ready input is unsuitable for scoring."""
    required = list(REQUIRED_COLUMNS)
    missing = [column for column in required if column not in data.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")
    if data["stay_id"].isna().any() or data["stay_id"].duplicated().any():
        raise ValueError("stay_id must be present and unique.")
    indicators = formula["required_indicators"]
    numeric = data[indicators].apply(pd.to_numeric, errors="coerce")
    if numeric.isna().any().any():
        counts = numeric.isna().sum()
        raise ValueError(f"Core indicators must be complete; missing counts: {counts[counts > 0].to_dict()}")
    if not np.isfinite(numeric.to_numpy()).all():
        raise ValueError("Core indicators must be finite numeric values.")


def score_cohort(data: pd.DataFrame, formula: dict) -> pd.DataFrame:
    """Apply development-locked standardization, domain scores, and phenotype cut points."""
    validate_input(data, formula)
    scored = data.copy()
    parameters = formula["standardization"]["parameters"]
    for indicator in formula["required_indicators"]:
        value = pd.to_numeric(scored[indicator], errors="raise")
        mean = parameters[indicator]["development_mean"]
        sd = parameters[indicator]["development_sd_ddof0"]
        scored[f"z_{indicator}"] = (value - mean) / sd

    for score_name in ("INFLA-score", "NUTRI-score"):
        weights = formula["scores"][score_name]["weights"]
        scored[score_name] = sum(scored[f"z_{indicator}"] * weight for indicator, weight in weights.items())

    cut = formula["cutpoints"]
    high_inflammation = scored["INFLA-score"] >= cut["INFLA-score"]
    high_nutrition = scored["NUTRI-score"] >= cut["NUTRI-score"]
    scored["INFLA-high"] = high_inflammation.astype(int)
    scored["NUTRI-high"] = high_nutrition.astype(int)
    scored["NUTRI-burden"] = -scored["NUTRI-score"]
    scored["phenotype"] = np.select(
        [~high_inflammation & high_nutrition, ~high_inflammation & ~high_nutrition,
         high_inflammation & high_nutrition, high_inflammation & ~high_nutrition],
        PHENOTYPE_ORDER,
        default=None,
    )
    scored["formula_version"] = formula["study_version"]
    return scored


def phenotype_summary(scored: pd.DataFrame) -> pd.DataFrame:
    """Create a transparent cohort-level score and phenotype quality-control summary."""
    counts = (
        scored.groupby(["cohort", "phenotype"], observed=False)
        .size()
        .rename("n")
        .reset_index()
    )
    totals = counts.groupby("cohort", as_index=False)["n"].sum().rename(columns={"n": "cohort_n"})
    counts = counts.merge(totals, on="cohort", validate="many_to_one")
    counts["proportion"] = counts["n"] / counts["cohort_n"]
    score_summary = (
        scored.groupby("cohort", as_index=False)
        .agg(
            cohort_n=("stay_id", "size"),
            inflammation_median=("INFLA-score", "median"),
            nutri_median=("NUTRI-score", "median"),
            nutri_burden_median=("NUTRI-burden", "median"),
        )
    )
    return counts, score_summary
