"""Check the bundled synthetic example using explicit case-control comparisons."""

from pathlib import Path
import sys, json
from importlib import import_module
from itertools import combinations
import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
a = import_module("01_run")
example = Path(__file__).with_name("synthetic.csv")


def table(name):
    return pd.read_csv(out / (name + ".csv"))


def check(*args):
    if not np.allclose(*args, rtol=0, atol=1e-10):
        raise ArithmeticError("Verification failure")


def direct(s, y):
    diff = s[y, None] - s[None, ~y]
    return np.mean((diff > 0) + 0.5 * (diff == 0))


def main():
    m, j, mf, jf = a.data(example)
    g = table("gaps")
    p = table("components")
    beta = table("coefficients")
    if len(g) != 198 or len(p) != 99 or len(table("death_composite_only")) != 99:
        raise ValueError("Wrong output size")
    if (
        len(table("selected_scenarios")) != 27
        or len(table("first_pair_scenarios")) != 9
    ):
        raise ValueError("Wrong scenario counts")
    checks = 0
    for name, sample in [
        ("core", j),
        ("pooled", j[jf]),
        ("early", j[jf & j.period.eq("early")]),
        ("late", j[jf & j.period.eq("late")]),
    ]:
        group = "core" if name == "core" else "full"
        x = a.matrix(sample)
        train = m if group == "core" else m[mf]
        scores = {}
        for model, cols in list(a.M.items())[: 3 if group == "core" else 5]:
            b = beta[
                (beta["sample"] == group) & (beta.model == model)
            ].coefficient.to_numpy()
            X = a.matrix(train)[:, cols]
            check(X.T @ (train.binary.to_numpy() - a.expit(X @ b)) / len(X), 0)
            s = x[:, cols] @ b
            scores[model] = np.array(
                [direct(s, sample[t].to_numpy(bool)) for t in ("D", "C", "H")]
            )
        for ref, test in combinations(scores, 2):
            label = test + " vs " + ref
            d, c, h = scores[test] - scores[ref]
            sub = g[(g.panel == name) & (g.pair == label)]
            check(sub.estimate, [d, c, h, c - d, h - d, h - c])
            check(p[(p.panel == name) & (p.pair == label)].estimate.sum(), c - d)
            checks += 6
            if name == "core":
                b = table("attainable")
                limits = b[b.pair == label]
                curves = table("curves")
                z = curves[curves.pair == label].pivot(
                    index="k", columns="quantity", values="estimate"
                )
                check(z.high_U - z.low_U, z.composition_difference)
                check(z.uniform.iloc[[0, -1]], [d, c])
                check(limits.minimum.iloc[[0, -1]], [d, c])
                check(limits.maximum.iloc[[0, -1]], [d, c])
                for quantity in ["low_U", "uniform", "high_U"]:
                    if not np.all(
                        (z[quantity].values >= limits.minimum.values - 1e-10)
                        & (z[quantity].values <= limits.maximum.values + 1e-10)
                    ):
                        raise ValueError("Invalid expectation")
    for dt in [g, p]:
        if not np.isfinite(
            dt[["simlow", "simhigh", "all297low", "all297high"]].values
        ).all():
            raise ValueError("Invalid intervals")
        if not (
            (dt.all297low <= dt.simlow + 1e-11) & (dt.all297high >= dt.simhigh - 1e-11)
        ).all():
            raise ValueError("Inconsistent simultaneous intervals")
    print(
        "PASS eight fits,",
        checks,
        "direct pair estimates, 99 contributions, curve identities and interval checks.",
    )


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("outputs/example")
    main()
