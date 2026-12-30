"""Audit hospital dispositions and fixed paired scores using Python 3.10+.
Run 'python 01_audit.py' from an extracted copy. See README.md for the data contract.
This script uses the standard library and writes aggregate summaries only.
"""
import argparse
from hashlib import sha256
from bisect import bisect_left, bisect_right
from collections import Counter
import csv
from dataclasses import dataclass
from itertools import accumulate, combinations
from math import floor, isclose, isfinite
from pathlib import Path
from random import Random
import re
import sys

HERE = Path(__file__).resolve().parent
DEFAULT_SEED = 417209
DISPOSITIONS = ("D", "A", "R")
TOL = 1e-11


@dataclass
class Dataset:
    disposition: list
    scores: dict
    historical: list | None = None
    stratum: list | None = None

    def validate(self):
        n = len(self.disposition)
        if set(self.disposition) != set(DISPOSITIONS):
            raise ValueError("Use only D, A and R. Each category must be present.")
        if len(self.scores) < 2:
            raise ValueError("Supply at least two scores.")
        for name, x in self.scores.items():
            if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,39}", name):
                raise ValueError("Use simple, nonidentifying score names.")
            if len(x) != n or not all(map(isfinite, x)):
                raise ValueError("Scores must be complete, finite and aligned.")
        if self.historical is not None:
            if len(self.historical) != n or not set(self.historical) <= {0, 1}:
                raise ValueError("The optional historical field must be complete and binary.")
        if self.stratum is not None:
            valid = all(
                t in ("U", "I") if s == "A" else t == ""
                for s, t in zip(self.disposition, self.stratum)
            )
            if not valid or len(self.stratum) != n or not {"U", "I"} <= set(self.stratum):
                raise ValueError("Use both U and I within A and leave stratum empty elsewhere.")
        return self


def read_csv(filename):
    with open(filename, encoding="utf-8-sig", newline="") as src:
        rows = csv.reader(src, strict=True)
        heads = next(rows, [])
        if len(set(heads)) != len(heads) or "disposition" not in heads:
            raise ValueError("Use unique headers including disposition.")
        names = [s for s in heads if s.startswith("score_")]
        if set(heads) - set(names) - {"disposition", "stratum", "historical"}:
            raise ValueError("Unexpected column. Remove identifiers and other variables.")
        values = {s: [] for s in heads}
        for row in rows:
            if len(row) != len(heads):
                raise ValueError("Every data row must have the header width.")
            for key, val in zip(heads, row):
                values[key].append(val.strip())
    try:
        scores = {s[6:]: list(map(float, values[s])) for s in names}
    except (ValueError, OverflowError):
        raise ValueError("Check all score values for nonnumeric entries.") from None
    h = values.get("historical")
    if h is not None:
        if set(h) - {"0", "1"}:
            raise ValueError("Use 0 or 1 for every historical field.")
        h = list(map(int, h))
    return Dataset(values["disposition"], scores, h, values.get("stratum")).validate()


def audit_field(data):
    rows = []
    for key in DISPOSITIONS:
        ix = [i for i, z in enumerate(data.disposition) if z == key]
        row = dict(disposition=key, n=len(ix))
        if data.historical is not None:
            positives = sum(data.historical[i] for i in ix)
            row.update(H_positive=positives, H_negative=len(ix)-positives)
        rows.append(row)
    return rows


def concordance(cases, controls):
    """Compare every case against every control. Midpoint ties receive half credit."""
    if not cases or not controls:
        return None
    ref = sorted(controls)
    wins2 = sum(bisect_left(ref, x) + bisect_right(ref, x) for x in cases)
    return wins2 / (2 * len(cases) * len(ref))


def check(x, y):
    if not isclose(x, y, rel_tol=0, abs_tol=TOL):
        raise ArithmeticError("An arithmetic consistency check failed.")


def evaluate(data, index=None):
    """For bootstrap duplicates, index is a shared list for all scores and endpoints."""
    z = data.disposition
    if index is None:
        index = list(range(len(z)))
    groups = [[i for i in index if z[i] == g] for g in DISPOSITIONS]
    d, a, r = map(len, groups)
    f, h = a / (a+r), a / (a+d)
    stats = {}
    for name, s in data.scores.items():
        D, A, R = [[s[i] for i in g] for g in groups]
        x, y, w = concordance(D, R), concordance(D, A), concordance(A, R)
        death = concordance(D, A+R)
        composite = concordance(D+A, R)
        check(death, (1-f)*x + f*y)
        check(composite, (1-h)*x + h*w)
        row = dict(death=death, omit=x, composite=composite, DR=x, DA=y, AR=w)
        if data.historical is not None:
            row["historical"] = concordance(*[
                [s[i] for i in index if data.historical[i] == value] for value in (1, 0)
            ])
            v = row["historical"]
            row["H_minus_D"] = None if v is None else v-death
            row["H_minus_C"] = None if v is None else v-composite
        row["change"] = composite-death
        stats[name] = row

    pairs = []
    for ref, test in combinations(stats, 2):
        p, q = stats[test], stats[ref]
        t = {key: None if p[key] is None else p[key]-q[key] for key in p}
        x, y, w = t["DR"], t["DA"], t["AR"]
        check(t["change"], t["composite"]-t["death"])
        check(t["change"], (f-h)*x-f*y+h*w)
        pairs.append(dict(candidate=test, reference=ref, **t,
                          remove_from_controls=x-t["death"], add_as_events=t["composite"]-x,
                          reweight_DR=(f-h)*x, remove_DA=-f*y, add_AR=h*w))
    return [dict(model=k, **v) for k, v in stats.items()], pairs


def ranks2(values):
    """Twice the ascending, one-based midranks, including any ties."""
    ordered = sorted(values)
    return [bisect_left(ordered, x) + 1 + bisect_right(ordered, x) for x in values]


def curve(data, selected):
    """Shared assignment across both scores for each pair. Rankings stay fixed."""
    z = data.disposition
    n = len(z)
    d, a = z.count("D"), z.count("A")
    if not isinstance(selected, int) or not 0 <= selected <= a:
        raise ValueError("Choose an integer k between zero and the number of A records.")
    ranks = {name: ranks2(s) for name, s in data.scores.items()}
    curves, quotas = [], []
    for ref, test in combinations(ranks, 2):
        pair = dict(candidate=test, reference=ref)
        g = [p-q for p, q in zip(ranks[test], ranks[ref])]
        base = sum(v for v, label in zip(g, z) if label == "D")
        eligible = sorted(v for v, label in zip(g, z) if label == "A")
        prefix = list(accumulate(eligible, initial=0))
        if data.stratum is not None:
            u, i = [sorted(x for x, t in zip(g, data.stratum) if t == group)
                    for group in ("U", "I")]
            pu, pi = [list(accumulate(s, initial=0)) for s in (u, i)]
        for k in range(a+1):
            den = 2 * (d+k) * (n-d-k)
            row = dict(**pair, k=k, lower=(base+prefix[k])/den,
                       upper=(base+prefix[-1]-prefix[a-k])/den,
                       uniform=(base+k*prefix[-1]/a)/den)
            if data.stratum is not None:
                start, end = max(0, k-len(i)), min(k, len(u))
                def expected(q):
                    return (base+q*pu[-1]/len(u)+(k-q)*pi[-1]/len(i))/den
                row.update(q_min=start, q_max=end, E_q_min=expected(start), E_q_max=expected(end))
                check(expected(k*len(u)/a), row["uniform"])
                if k == selected:
                    for q in range(start, end+1):
                        m = k-q
                        low = (base+pu[q]+pi[m])/den
                        high = (base+pu[-1]-pu[len(u)-q]+pi[-1]-pi[len(i)-m])/den
                        if not low-TOL <= expected(q) <= high+TOL:
                            raise ArithmeticError("Stratum expectation outside attainable bounds.")
                        quotas.append(dict(**pair, k=k, q_U=q, n_I=m, expected=expected(q),
                                           lower=low, upper=high))
            curves.append(row)
    return curves, quotas


def quantile(values, p):
    x = (len(values)-1)*p
    i = floor(x)
    return values[i] + (x-i)*(values[min(i+1, len(values)-1)]-values[i])


def bootstrap(data, repeats, seed):
    """Paired resampling within D, A and R, fixed scores and disposition counts."""
    if repeats == 0:
        return []
    rng = Random(seed)
    groups = [[i for i, v in enumerate(data.disposition) if v == g] for g in DISPOSITIONS]
    fixed = Dataset(data.disposition, data.scores)
    _, original = evaluate(fixed)
    targets = ("death", "omit", "composite", "change", "remove_from_controls",
               "add_as_events", "reweight_DR", "remove_DA", "add_AR")
    draws = {(i, name): [] for i in range(len(original)) for name in targets}
    for _ in range(repeats):
        index = [v for group in groups for v in rng.choices(group, k=len(group))]
        _, rows = evaluate(fixed, index)
        for (i, key), col in draws.items():
            col.append(rows[i][key])
    out = []
    for (i, key), col in draws.items():
        p = original[i]
        col.sort()
        out.append(dict(candidate=p["candidate"], reference=p["reference"], measure=key,
                        estimate=p[key], point_low=quantile(col, .025), point_high=quantile(col, .975)))
    return out


def table(rows, columns):
    lines = ["| " + " | ".join(columns) + " |", "|" + "---|"*len(columns)]
    for row in rows:
        def cell(v):
            if v is None:
                return "NA"
            if isinstance(v, float):
                return f"{v:.4f}"
            return str(v)
        lines.append("| " + " | ".join(cell(row[k]) for k in columns.values()) + " |")
    return "\n".join(lines)


def report(fields, aucs, pairs, curves, quotas, intervals, k, repeats, seed, synthetic):
    intro = ("**Synthetic demonstration.** The bundled file contains 24 invented records. "
             "There is one observation per record and no missing score. Arbitrary values "
             "mimic a baseline score, a marker score and a combined score. "
             "The exercise asks how the comparison changes when an additional disposition "
             "becomes an event. No patient was observed or followed, no model was fitted, "
             "and these values do not describe a clinical population."
             if synthetic else
             "**Numerical summary for local review.** Complete the clinical context and "
             "selection rationale with report_template.md before sharing.")
    groups = {"Category": "disposition", "Records": "n"}
    models = {"Score": "model", "Death": "death", "Omit A": "omit", "Composite": "composite"}
    pair_names = {"Candidate": "candidate", "Reference": "reference"}
    effects = {**pair_names, "Death": "death", "Omit A": "omit", "Composite": "composite"}
    if "H_positive" in fields[0]:
        groups.update({"H positive": "H_positive", "H negative": "H_negative"})
        models["Historical"] = effects["Historical"] = "historical"
    models["Change"] = effects["Change"] = "change"
    parts = {**pair_names, "Remove A": "remove_from_controls", "Add A": "add_as_events",
             "Reweight DR": "reweight_DR", "Remove DA": "remove_DA", "Add AR": "add_AR"}
    chosen = [r for r in curves if r["k"] == k]
    labels = {**pair_names, "k": "k", "Lower": "lower", "Uniform mean": "uniform", "Upper": "upper"}
    lines = ["# Audit of disposition definitions and incremental discrimination", intro,
             "## Included records",
             "D denotes in-hospital death, A denotes departure against medical advice, "
             "and R covers remaining dispositions. H, if supplied, is a separate binary field.",
             table(fields, groups),
             "## Scores and contrasts",
             "The death endpoint compares D with A and R. The composite compares D and A with R. "
             "Omitting A compares D with R on fewer records. Scores increase with risk. "
             "Each tie receives half credit. NA indicates that a field has only one class.",
             table(aucs, models),
             "Every gap subtracts the reference AUC from the candidate AUC on the same records. "
             "Change subtracts the death result from the composite result. A nested contrast "
             "measures the discrimination gained from additional predictors.",
             table(pairs, effects),
             "The first two numeric columns sum to the change. They describe removing A from controls "
             "and returning A as events. The final three columns sum to the same change via "
             "the three types of case and control pairs. Values are rounded for display.",
             table(pairs, parts),
             "## Sensitivity to membership",
             f"Exactly {k} records in A count as additional events for both scores. "
             "The limits are attainable in this sample. The mean assumes uniform selection "
             "without replacement.",
             table(chosen, labels)]
    if quotas:
        lines += ["U and I partition A before endpoint assignment. Within each group, "
                  "all subsets satisfying the stated quota have equal weight in the mean. "
                  "Below are the two ends of the feasible range of U counts at the same k. "
                  "The quota file gives every feasible allocation.",
                  table([v for v in quotas if v["q_U"] in (chosen[0]["q_min"], chosen[0]["q_max"])],
                        {**pair_names, "U": "q_U", "I": "n_I", "Lower": "lower",
                         "Group mean": "expected", "Upper": "upper"})]
    lines += ["## Uncertainty"]
    if intervals:
        lines += [f"Fixed scores, {repeats} paired bootstrap samples, seed {seed}. Each replicate "
                  "samples records independently with replacement within D, A and R, preserving "
                  "the three counts. The table gives pointwise percentile 95% intervals for changes. "
                  "No multiplicity or cluster adjustment was used. Model fitting and estimation "
                  "of group frequencies are outside this calculation.",
                  table([r for r in intervals if r["measure"] == "change"],
                        {**pair_names, "Change": "estimate", "Lower": "point_low", "Upper": "point_high"})]
    else:
        lines.append("No sampling intervals were requested.")
    lines += ["## Interpretation and reporting"]
    if synthetic:
        lines += ["H and the composite each identify 13 synthetic events. One A record is negative "
                  "in H and one R record is positive. The marker versus baseline gap is +0.1853 "
                  "with H and +0.2622 with the composite. Equal event totals can conceal different assignments.",
                  "The marker versus baseline gap changes by +0.4622 between death and the composite. "
                  "The new A versus R comparisons contribute +0.2762, the largest component. "
                  "If the joint score is viewed as an extension of baseline, its AUC increment "
                  "is -0.0158 for death and +0.2378 for the composite. These are artificial "
                  "discrimination examples. The recorded A group has no inferred vital status after departure."]
        if k == 4:
            lines += ["Four of the eight departures count as additional events by design. "
                      "U and I represent hypothetical unresolved and improved status at unit exit. "
                      "The mean marker versus baseline gap moves from -0.0837 with one U and "
                      "three I to +0.2207 with four U and no I. The quotas illustrate the limits "
                      "of feasible group compositions in this example."]
    lines += ["A change in the AUC gap need not imply opposite rankings. Assignment limits "
              "condition on the observed scores. They convey no sampling probability and cannot "
              "identify deaths after departure. Evaluate incremental discrimination separately "
              "from calibration and clinical utility.",
              "See README.md for equations and references. The run log records the Python version "
              "and resampling settings."]
    return "\n\n".join(lines) + "\n"


def export(folder, name, rows):
    if rows:
        with (folder / (name + ".csv")).open("x", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for row in rows:
                writer.writerow({k: "NA" if v is None else v for k, v in row.items()})


def run(data, folder, selected, repeats=0, seed=DEFAULT_SEED, synthetic=False):
    data.validate()
    if repeats < 0:
        raise ValueError("The number of replicates cannot be negative.")
    if folder.exists():
        raise ValueError("Output already exists. Choose a new run name.")
    fields = audit_field(data)
    aucs, pairs = evaluate(data)
    curves, quotas = curve(data, selected)
    for p in pairs:
        subset = [v for v in curves if v["reference"] == p["reference"] and v["candidate"] == p["candidate"]]
        for key in ("lower", "uniform", "upper"):
            check(subset[0][key], p["death"])
            check(subset[-1][key], p["composite"])
    intervals = bootstrap(data, repeats, seed)
    text = report(fields, aucs, pairs, curves, quotas, intervals, selected, repeats, seed, synthetic)
    folder.mkdir(parents=True)
    for name, rows in (("field", fields), ("scores", aucs), ("pairs", pairs), ("counts", curves),
                       ("quotas", quotas), ("bootstrap", intervals)):
        export(folder, name, rows)
    (folder / "report.md").write_bytes(text.encode("utf-8"))
    log = [f"Python {sys.version.split()[0]}", f"Records {len(data.disposition)}",
           f"Scores {len(data.scores)}", f"Pairs {len(pairs)}", f"Selected k {selected}",
           f"Fixed-score bootstrap replicates {repeats}", f"Seed {seed}", "Arithmetic checks passed"]
    (folder / "01_audit.log").write_bytes(("\n".join(log) + "\n").encode("utf-8"))


def main():
    parser = argparse.ArgumentParser(description="Audit fixed scores under shared outcome definitions.")
    parser.add_argument("--input", type=Path, default=HERE / "synthetic.csv")
    parser.add_argument("--k", type=int, help="Additional events for the group quota table. Default is floor(A/2).")
    parser.add_argument("--bootstrap", type=int, default=0, help="Optional fixed-score bootstrap replicates.")
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--run", default="run", help="New subdirectory in outputs under the working directory.")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,47}", args.run):
        parser.error("Run name must contain only simple letters, digits, underscores or hyphens.")
    try:
        data = read_csv(args.input)
        folder = Path("outputs") / args.run
        k = data.disposition.count("A") // 2 if args.k is None else args.k
        raw = args.input.read_text(encoding="utf-8-sig").strip().encode("utf-8")
        synthetic = sha256(raw).hexdigest() == "edd73523b53be006ef6f3f80204dc27b18858b7d9729600e0fe60bc2505d9188"
        run(data, folder, k, args.bootstrap, args.seed, synthetic)
        print("Saved aggregate results in", folder)
    except (OSError, csv.Error, UnicodeError):
        parser.error("Check the UTF-8 CSV and access to the input and output folders.")
    except ValueError as e:
        parser.error(str(e))


if __name__ == "__main__":
    main()
