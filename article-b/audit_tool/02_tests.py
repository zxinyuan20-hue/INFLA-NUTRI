"""Offline verification against explicit event/control pairs and exhaustive assignments.
Run 'python 02_tests.py' in the extracted folder. The test prints aggregate checks only.
"""
import csv
from importlib import import_module
from itertools import combinations
from math import comb
from pathlib import Path
from random import Random
from statistics import mean
import sys

sys.dont_write_bytecode = True
m = import_module("01_audit")
root = Path(__file__).resolve().parent
TOL = 1e-12
errors = []


def require(ok):
    if not ok:
        raise AssertionError("Test failed.")


def verify(actual, expected):
    delta = abs(actual-expected)
    errors.append(delta)
    if delta > TOL:
        raise AssertionError(f"Expected {expected}, found {actual}.")


def direct(s, cases, controls):
    sc = sum(int(s[i] > s[j]) + 0.5 * int(s[i] == s[j]) for i in cases for j in controls)
    return sc / (len(cases)*len(controls))


def check_dataset(data):
    z, scores = data.disposition, data.scores
    D, A, R = [{i for i, v in enumerate(z) if v == g} for g in "DAR"]
    all_rows = D | A | R
    U = {i for i in A if data.stratum[i] == "U"}
    stats, pairs = m.evaluate(data)
    by_name = {r["model"]: r for r in stats}
    endpoints = {"death": (D, A|R), "omit": (D, R), "composite": (D|A, R),
                 "DR": (D, R), "DA": (D, A), "AR": (A, R)}
    if len(set(data.historical)) == 2:
        H = {i for i in all_rows if data.historical[i]}
        endpoints["historical"] = (H, all_rows-H)
    for name, s in scores.items():
        for endpoint, groups in endpoints.items():
            verify(by_name[name][endpoint], direct(s, *groups))
    for p in pairs:
        ref, test = scores[p["reference"]], scores[p["candidate"]]
        for endpoint, groups in endpoints.items():
            verify(p[endpoint], direct(test, *groups)-direct(ref, *groups))
        verify(p["remove_from_controls"], p["omit"]-p["death"])
        verify(p["add_as_events"], p["composite"]-p["omit"])
        verify(p["change"], p["reweight_DR"]+p["remove_DA"]+p["add_AR"])
        verify(p["change"], p["remove_from_controls"]+p["add_as_events"])
        verify(p["reweight_DR"], p["DR"]*(len(D)/(len(D)+len(A))-len(R)/(len(R)+len(A))))
        verify(p["remove_DA"], -p["DA"]*len(A)/(len(A)+len(R)))
        verify(p["add_AR"], p["AR"]*len(A)/(len(A)+len(D)))
    counts = [0, 0, 0]
    for k in range(len(A)+1):
        rows, quotas = m.curve(data, k)
        for row in (r for r in rows if r["k"] == k):
            t, r = row["candidate"], row["reference"]
            by_quota, gaps = {}, []
            for S in combinations(sorted(A), k):
                cases = D | set(S)
                g = direct(scores[t], cases, all_rows-cases)-direct(scores[r], cases, all_rows-cases)
                gaps.append(g)
                by_quota.setdefault(len(U.intersection(S)), []).append(g)
            require(len(gaps) == comb(len(A), k))
            verify(row["lower"], min(gaps))
            verify(row["upper"], max(gaps))
            verify(row["uniform"], mean(gaps))
            verify(row["E_q_min"], mean(by_quota[min(by_quota)]))
            verify(row["E_q_max"], mean(by_quota[max(by_quota)]))
            matches = [v for v in quotas if v["candidate"] == t and v["reference"] == r]
            require({v["q_U"] for v in matches} == set(by_quota))
            for v in matches:
                group = by_quota[v["q_U"]]
                verify(v["lower"], min(group))
                verify(v["upper"], max(group))
                verify(v["expected"], mean(group))
            counts[0] += 1
            counts[1] += len(gaps)
            counts[2] += len(matches)
    return counts


def check_edges(data):
    s = data.scores["baseline"]
    val = m.Dataset(data.disposition, {"same": s, "copy": s, "flat": [1]*len(s)}).validate()
    stats, p = m.evaluate(val)
    verify(stats[-1]["death"], .5)
    verify(stats[-1]["composite"], .5)
    verify(p[0]["change"], 0)
    bounds, quotas = m.curve(val, 0)
    require(len(quotas) == 0 and "historical" not in stats[0])
    for r in bounds:
        if r["candidate"] == "copy":
            verify(r["lower"], 0)
            verify(r["upper"], 0)
    null = m.Dataset(data.disposition, val.scores, [1]*len(s)).validate()
    require(m.evaluate(null)[0][0]["historical"] is None)
    t = m.bootstrap(data, 40, 31)
    require(t == m.bootstrap(data, 40, 31) and t != m.bootstrap(data, 40, 32))
    require(len(t) == 27 and all(row["point_low"] <= row["point_high"] for row in t))
    for bad in (m.Dataset(["D", "R"], {"x": [1,2], "y": [3,4]}),
                m.Dataset(["D", "A", "R"], {"x": [1,2,3], "y": [1,2,float("nan")]}),
                m.Dataset(data.disposition, val.scores, [2]*len(s)),
                m.Dataset(data.disposition, val.scores, stratum=["U"]*len(s)),
                m.Dataset(data.disposition, {"x": s})):
        try:
            bad.validate()
        except ValueError:
            continue
        raise AssertionError("Invalid input was accepted.")
    for k in (-1, 9):
        try:
            m.curve(data, k)
        except ValueError:
            continue
        raise AssertionError("Invalid count was accepted.")


def main():
    example = m.read_csv(root / "synthetic.csv")
    require(len(example.disposition) == 24 and len(example.scores) == 3)
    require([r["H_positive"] for r in m.audit_field(example)] == [5, 7, 1])
    check_edges(example)
    totals = check_dataset(example)
    rng = Random(32171)
    for iteration in range(60):
        d, a, r = rng.randrange(1, 6), 2+iteration%6, rng.randrange(1, 6)
        z = list("D"*d+"A"*a+"R"*r)
        rng.shuffle(z)
        n = len(z)
        first = [rng.randrange(5) for i in z]
        second = [rng.randrange(6) for i in z]
        if iteration % 5 == 0:
            second = first[:]
        third = [-v for v in first] if iteration%3 else [2]*n
        scores = dict(one=first, two=second, three=third)
        u = set(rng.sample([i for i, v in enumerate(z) if v == "A"], rng.randrange(1,a)))
        groups = ["U" if i in u else "I" if v == "A" else "" for i,v in enumerate(z)]
        data = m.Dataset(z, scores, [rng.randrange(2) for i in z], groups).validate()
        totals = [x+y for x,y in zip(totals, check_dataset(data))]
    print("PASS 61 synthetic datasets, three score pairs per dataset")
    print("Pair and count combinations", totals[0])
    print("Pair-specific assignments enumerated", totals[1])
    print("Pair-specific quotas checked", totals[2])
    print("Maximum absolute error", format(max(errors), ".3g"))
    print("PASS optional fields, deterministic resampling and rejection of invalid inputs")


if __name__ == "__main__":
    main()
