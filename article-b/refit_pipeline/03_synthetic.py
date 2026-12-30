"""Recreate the invented table using Python 3.11 and no external data."""

from random import Random
import csv, sys
from pathlib import Path
from math import exp


def generate(name):
    rng = Random(54071)
    with Path(name).open("x", encoding="utf-8", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(
            "role age male sbp plt lac binary period disposition stratum".split()
        )
        for role, n in [("development", 640), ("evaluation", 448)]:
            for i in range(n):
                male = rng.randrange(2)
                age = rng.randint(23, 87)
                sbp = rng.randint(67, 142)
                plt = rng.randint(28, 335)
                lac = round(rng.uniform(0.6, 6), 2)
                if rng.random() < 0.22:
                    lac = ""
                lp = (
                    -1.5
                    + 0.033 * (age - 50)
                    - 0.02 * (sbp - 100)
                    - 0.004 * (plt - 150)
                    + 0.18 * ((lac or 3) - 3)
                )
                death = rng.random() < 1 / (1 + exp(-lp))
                if role == "development":
                    w.writerow([role, age, male, sbp, plt, lac, int(death), "", "", ""])
                else:
                    label = (
                        "D"
                        if death
                        else (
                            "A" if rng.random() < (0.42 if sbp < 100 else 0.22) else "R"
                        )
                    )
                    sub = (
                        ("U" if rng.random() < (0.83 if plt < 160 else 0.47) else "I")
                        if label == "A"
                        else ""
                    )
                    flag = int(
                        label == "D"
                        or (label == "A" and rng.random() < 0.88)
                        or rng.random() < 0.05
                    )
                    w.writerow(
                        [
                            role,
                            age,
                            male,
                            sbp,
                            plt,
                            lac,
                            flag,
                            "early" if i % 2 else "late",
                            label,
                            sub,
                        ]
                    )


if __name__ == "__main__":
    path = Path("outputs")
    path.mkdir(exist_ok=True)
    generate(path / "synthetic.csv")
