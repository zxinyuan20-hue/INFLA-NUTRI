"""Two-sample refits on a preselected long table. Usage and variable definitions in README.md."""

from pathlib import Path
import argparse, csv, json, logging, sys
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
M = {
    "Demographic": [0, 1, 2],
    "Physiology": [0, 1, 3, 4],
    "Combined": [0, 1, 2, 3, 4],
    "Physiology+L": [0, 1, 3, 4, 5],
    "Combined+L": [0, 1, 2, 3, 4, 5],
}
FIELDS = "role age male sbp plt lac binary period disposition stratum".split()


def require(test, msg):
    if not test:
        raise ValueError(msg)


def data(path):
    with open(path, encoding="utf-8-sig", newline="") as src:
        rows = csv.reader(src, strict=True)
        require(
            next(rows, []) == FIELDS,
            "Use the exact column names and order in the example.",
        )
        values = list(rows)
        require(all(len(row) == len(FIELDS) for row in values), "Malformed row.")
    x = pd.DataFrame(values, columns=FIELDS)
    require(
        set(x.role) == {"development", "evaluation"},
        "Two independent source samples required.",
    )
    for name in ["age", "sbp", "plt", "male", "binary", "lac"]:
        num = pd.to_numeric(x[name], errors="coerce").astype(float)
        require(
            (np.isfinite(num) | ((name == "lac") & x[name].eq(""))).all(),
            "Invalid numeric field.",
        )
        x[name] = num
    require(
        x.age.ge(18).all()
        and x.sbp.between(30, 250).all()
        and x.plt.between(1, 2000).all(),
        "Preselect eligible adult records.",
    )
    require(
        x.male.isin([0, 1]).all() and x.binary.isin([0, 1]).all(), "Check 0/1 fields."
    )
    require(
        (x.lac.isna() | x.lac.between(0.1, 40)).all(), "Check lactate or leave blank."
    )
    m = x[x.role == "development"].copy()
    j = x[x.role == "evaluation"].copy()
    require(
        (m[["period", "disposition", "stratum"]] == "").all().all(),
        "Development descriptors must be blank.",
    )
    require(
        set(j.disposition) == {"D", "A", "R"} and set(j.period) == {"early", "late"},
        "Check disposition and period.",
    )
    j["D"] = j.disposition.eq("D")
    j["A"] = j.disposition.eq("A")
    j["C"] = j.D | j.A
    j["H"] = j.binary
    require(
        set(j.loc[j.A, "stratum"]) == {"U", "I"}
        and j.loc[~j.A, "stratum"].eq("").all(),
        "Supply U/I for all and only A records.",
    )
    m["legacy"] = m.binary
    return m, j, m.lac.notna().to_numpy(), j.lac.notna().to_numpy()


def build(m, j, mf):
    X = matrix(m)
    Z = matrix(j)
    y = m.legacy.to_numpy(float)
    fits = []
    coeff = []
    names = ["intercept", "male", "age10", "sbp10", "log_plt", "log_lac"]
    for nm, mask in [("core", np.ones(len(m), bool)), ("full", mf)]:
        fit = []
        for model, cols in list(M.items())[: 3 if nm == "core" else 5]:
            xx = np.ascontiguousarray(X[mask][:, cols])
            yy = y[mask]
            require(
                len(set(yy)) == 2 and np.linalg.matrix_rank(xx) == len(cols),
                "Insufficient training support.",
            )
            beta = refit(xx, yy, np.ones(len(yy)), np.zeros(len(cols)))
            for i, b in zip(cols, beta):
                coeff.append(dict(sample=nm, model=model, term=names[i], coefficient=b))
            fit.append((xx, yy, np.ascontiguousarray(Z[:, cols]), beta))
        fits.append(fit)
    c.store("coefficients", coeff)
    return fits


def store(name, rows):
    pd.DataFrame(rows).to_csv(c.E / (name + ".csv"), index=False, encoding="utf-8")


def dump(f, obj):
    f.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def log(*parts):
    logging.info(" ".join(map(str, parts)))


def critical(z):
    return float(np.quantile(z, 0.95))


def main():
    global c
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=HERE / "synthetic.csv")
    parser.add_argument("--run", default="refit")
    parser.add_argument("--draws", type=int, default=3000)
    parser.add_argument("--conditional", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20261229)
    args = parser.parse_args()
    require(sys.flags.optimize == 0, "Run with Python checks enabled.")
    require(
        args.run.isalnum()
        and min(args.draws, args.conditional) >= 2
        and args.seed >= 0,
        "Use an alphanumeric run name, at least two draws and nonnegative seed.",
    )
    e = Path("outputs") / args.run
    require(not e.exists(), "Choose a fresh run name.")
    m, j, mf, jf = data(args.input)
    e.mkdir(parents=True)
    logging.basicConfig(
        filename=e / "run.log", level=logging.INFO, format="%(message)s"
    )
    c = SimpleNamespace(
        E=e,
        B=args.draws,
        K=args.conditional,
        seed=args.seed,
        M=M,
        dump=dump,
        store=store,
        log=log,
    )
    c.log("Rows", len(m), len(j), "Lactate", mf.sum(), jf.sum(), "Seed", args.seed)
    c.store(
        "counts",
        [
            dict(
                panel=nm,
                N=len(v),
                D=int(v.D.sum()),
                A=int(v.A.sum()),
                R=int((~v.C).sum()),
                H=int(v.H.sum()),
            )
            for nm, v in [
                ("core", j),
                ("pooled", j[jf]),
                ("early", j[jf & j.period.eq("early")]),
                ("late", j[jf & j.period.eq("late")]),
            ]
        ],
    )
    fit = build(m, j, mf)
    joint(m, j, mf, jf, fit)
    conditional(m, j, fit[0])
    c.log("All checks passed")
    print("Aggregate output saved to", e)


def matrix(x):
    return np.column_stack(
        [
            np.ones(len(x)),
            x.male,
            x.age.astype(float) / 10,
            x.sbp / 10,
            np.log(x.plt),
            np.log(x.lac.where(x.lac.between(0.1, 40), 1.0)),
        ]
    ).astype(float)


def refit(X, y, w, b):
    for i in range(22):
        p = expit(X @ b)
        step = np.linalg.solve(
            X.T @ ((w * p * (1 - p))[:, None] * X), X.T @ (w * (y - p))
        )
        b = b + step
        if np.max(np.abs(step)) < 1e-10:
            return b
    raise ValueError(
        "Logistic fit did not converge after 22 updates. Check support and separation."
    )


def auc(s, y):
    k = y.sum(0)
    require(
        np.all((k > 0) & (k < len(s))),
        "A category was absent in a resample. Inspect sparse panels.",
    )
    return (y.T @ rankdata(s, axis=0) - k[:, None] * (k[:, None] + 1) / 2) / (
        k * (len(s) - k)
    )[:, None]


def joint(m, j, mf, jf, fits):
    events = j[["D", "C", "H"]].to_numpy(float)
    early = j.period.eq("early").to_numpy()
    rng = np.random.default_rng(c.seed)
    labels = []
    bs = []
    for rep in range(c.B + 1):
        # Shared core draws, with nested subset membership carried through.
        w = (
            np.bincount(rng.integers(len(m), size=len(m)), minlength=len(m))
            if rep
            else np.ones(len(m))
        )
        ix = rng.integers(len(j), size=len(j)) if rep else np.arange(len(j))
        z = []
        for flag, fit in enumerate(fits):
            indices = ix[jf[ix]] if flag else ix
            weight = w[mf] if flag else w
            scores = []
            for xm, y, xj, beta in fit:
                bb = refit(xm, y, weight, beta)
                if not rep:
                    assert abs(beta - bb).max() < 1e-6
                scores.append(xj @ bb)
            score = np.array(scores).T
            # Both periods reuse the same model fits and the resampled complete subset.
            for nm, idx in (
                [
                    ("pooled", indices),
                    ("early", indices[early[indices]]),
                    ("late", indices[~early[indices]]),
                ]
                if flag
                else [("core", indices)]
            ):
                p = score[idx]
                ev = events[idx]
                f = auc(p, ev)
                D = ev[:, 0].astype(bool)
                A = (ev[:, 1] - ev[:, 0]).astype(bool)
                R = ev[:, 1] == 0

                def pair(a, b):
                    return auc(p[a | b], a[a | b].astype(float)[:, None])[0]

                require(
                    D.any() and A.any() and R.any(),
                    "An evaluation category is absent in a draw.",
                )
                u = A.sum() / (A.sum() + R.sum())
                v = A.sum() / (A.sum() + D.sum())
                dec = np.array([(u - v) * pair(D, R), -u * pair(D, A), v * pair(A, R)])
                i, h = np.triu_indices(len(fit), 1)
                if not rep:
                    labels.extend(
                        [
                            (nm, list(c.M)[b] + " vs " + list(c.M)[a])
                            for a, b in zip(i, h)
                        ]
                    )
                d, k, t = f[:, h] - f[:, i]
                parts = dec[:, h] - dec[:, i]
                assert np.max(abs(k - d - parts.sum(0))) < 1e-12
                z.append(np.array([d, k, t, k - d, t - d, t - k, *parts]).T)
        bs.append(np.concatenate(z))
        if not rep:
            assert len(labels) == 33
        if rep % 500 == 0:
            c.log("joint", rep)
    a = np.array(bs)
    se = a[1:].std(0, ddof=1)
    stats = {}
    for n in sorted({min(x, c.B) for x in (1000, 2000, c.B)}):
        sd = a[1 : n + 1].std(0, ddof=1)
        z = np.divide(
            abs(a[1 : n + 1] - a[0]),
            sd,
            out=np.zeros_like(a[1 : n + 1]),
            where=sd > 1e-12,
        )
        cp, ci, cg = [
            float(np.quantile(x.max((1, 2)), 0.95))
            for x in (z[:, :, :6], z[:, :, 6:], z)
        ]
        dc = critical(z[:, :, [0, 1, 3]].max((1, 2)))
        stats[n] = dict(original=cp, parts=ci, combined=cg, death_composite=dc)
    lo, hi = np.quantile(a[1:], [0.025, 0.975], axis=0)
    out = []
    con = []
    for i, (nm, pair) in enumerate(labels):
        for k, t in enumerate(
            [
                "death",
                "composite",
                "historical",
                "composite_death",
                "historical_death",
                "historical_composite",
                "reweight_DR",
                "remove_DA",
                "add_AR",
            ]
        ):
            m0 = a[0, i, k]
            s = se[i, k]
            q = cp if k < 6 else ci
            row = dict(
                panel=nm,
                pair=pair,
                component=t,
                estimate=m0,
                pointlow=lo[i, k],
                pointhigh=hi[i, k],
                simlow=m0 - s * q,
                simhigh=m0 + s * q,
                all297low=m0 - s * cg,
                all297high=m0 + s * cg,
            )
            (out if k >= 6 else con).append(row)
    c.store("components", out)
    c.store("gaps", con)
    c.store(
        "death_composite_only",
        [
            dict(
                panel=nm,
                pair=pair,
                quantity=term,
                estimate=a[0, i, jj],
                simlow=a[0, i, jj] - dc * se[i, jj],
                simhigh=a[0, i, jj] + dc * se[i, jj],
            )
            for i, (nm, pair) in enumerate(labels)
            for jj, term in [(0, "death"), (1, "composite"), (3, "composite_death")]
        ],
    )
    c.dump(
        c.E / "refit.json",
        dict(
            draws=c.B,
            seed=c.seed,
            zero_se_terms=int((se <= 1e-12).sum()),
            identity_checks=len(labels) * len(a),
            critical=stats,
        ),
    )
    c.log("PASS", stats[c.B])


names = list(M)[:3]


def ci(data, crit):
    sd = data[1:].std(axis=0, ddof=1)
    return data[0] - crit * sd, data[0] + crit * sd


def max_stat(data):
    sd = data[1:].std(axis=0, ddof=1)
    z = data[1:] - data[0]
    z = np.divide(z, sd, out=np.zeros_like(z), where=sd > 1e-12)
    return np.abs(z).reshape(len(z), -1).max(axis=1)


def conditional(m, j, fit):
    idx = [
        np.where(t)[0]
        for t in (j.D, j.A & j.stratum.eq("U"), j.A & j.stratum.eq("I"), ~j.C)
    ]
    d, u, i0, nr = map(len, idx)
    A = u + i0
    k = np.arange(A + 1)
    q1 = np.maximum(0, k - i0)
    q2 = np.minimum(u, k)
    den = (d + k) * (len(j) - d - k)
    pairs = [names[h] + " vs " + names[i] for i, h in zip(*np.triu_indices(3, 1))]
    rng = np.random.default_rng(c.seed + 2)
    res = []
    limits = []
    for rep in range(c.K + 1):
        # Independently draw development records and four fixed-size evaluation strata.
        w = (
            rng.multinomial(len(m), np.full(len(m), 1 / len(m)))
            if rep
            else np.ones(len(m))
        )
        ix = np.concatenate([rng.choice(t, len(t)) if rep else t for t in idx])
        s = np.column_stack([xj[ix] @ refit(xm, y, w, beta) for xm, y, xj, beta in fit])
        r = rankdata(s, axis=0)
        i, h = np.triu_indices(3, 1)
        g = r[:, h] - r[:, i]
        res.append([g[:d].sum(0), g[d : d + u].mean(0), g[d + u : d + A].mean(0)])
        if rep == 0:
            for t in g.T:
                sg = np.sort(t[d : d + A])
                limits.append(
                    [(t[:d].sum() + np.r_[0, x.cumsum()]) / den for x in [sg, sg[::-1]]]
                )
        if not rep % 500:
            c.log("conditional", rep)
    # rows are resamples, then model pairs, then all k.
    base, gu, gi = [v[..., None] for v in np.moveaxis(np.array(res), 1, 0)]
    low = (base + gu * q1 + gi * (k - q1)) / den
    high = (base + gu * q2 + gi * (k - q2)) / den
    un = (base + (gu * u + gi * i0) / A * k) / den
    span = (q2 - q1) * (gu - gi) / den
    assert np.max(abs(span - (high - low))) < 1e-12
    for i, (mn, mx) in enumerate(limits):
        for curve in (low, high, un):
            assert np.all(mn <= curve[0, i] + 1e-12) and np.all(
                curve[0, i] <= mx + 1e-12
            )

    mid = A // 2
    small = min(50, u, i0)
    original = high[:, :, u] - low[:, :, i0]
    count = un[:, :, u] - un[:, :, i0]
    nine = np.stack(
        [
            un[:, :, mid],
            low[:, :, mid],
            high[:, :, mid],
            span[:, :, mid],
            span[:, :, small],
            span[:, :, i0],
            original,
            count,
            original - count,
        ],
        axis=-1,
    )
    selected = [
        "mid_uniform",
        "mid_min_U",
        "mid_max_U",
        "mid_difference",
        "small_difference",
        "I_count_difference",
        "original_group_contrast",
        "uniform_count_contrast",
        "residual_composition",
    ]
    crit = critical(max_stat(nine[:, 0]))
    l9, h9 = ci(nine[:, 0], crit)
    c.store(
        "first_pair_scenarios",
        [
            dict(
                pair=pairs[0],
                contrast=t,
                estimate=nine[0, 0, b],
                simlow=l9[b],
                simhigh=h9[b],
            )
            for b, t in enumerate(selected)
        ],
    )
    curves = dict(low_U=low, uniform=un, high_U=high, composition_difference=span)
    maxerr = np.stack([max_stat(y) for y in curves.values()]).max(0)
    mult = float(np.quantile(maxerr, 0.95))
    allrows = []
    for label, y in curves.items():
        l, h = ci(y, mult)
        pl, ph = np.quantile(y[1:], [0.025, 0.975], axis=0)
        for i, name in enumerate(pairs):
            allrows.append(
                pd.DataFrame(
                    dict(
                        pair=name,
                        quantity=label,
                        k=k,
                        min_U=q1,
                        max_U=q2,
                        estimate=y[0, i],
                        simlow=l[i],
                        simhigh=h[i],
                        pointlow=pl[i],
                        pointhigh=ph[i],
                    )
                )
            )
    c.store("curves", pd.concat(allrows))
    c.store(
        "attainable",
        pd.concat(
            [
                pd.DataFrame(
                    dict(pair=name, k=k, minimum=limits[i][0], maximum=limits[i][1])
                )
                for i, name in enumerate(pairs)
            ]
        ),
    )
    jointcrit = float(np.quantile(max_stat(nine), 0.95))
    l, h = ci(nine, jointcrit)
    c.store(
        "selected_scenarios",
        [
            dict(
                pair=name,
                contrast=t,
                estimate=nine[0, i, b],
                simlow=l[i, b],
                simhigh=h[i, b],
            )
            for i, name in enumerate(pairs)
            for b, t in enumerate(selected)
        ],
    )
    c.dump(
        c.E / "curve_info.json",
        dict(
            B=c.K,
            seed=c.seed + 2,
            conditional_strata=[d, u, i0, nr],
            mid=mid,
            small=small,
            curves=12,
            structural_zero_endpoints=6,
            crit=mult,
            crit_selected_27=jointcrit,
            crit_original_9=crit,
            critical_by_B={
                m: float(np.quantile(maxerr[:m], 0.95))
                for m in sorted({min(c.K, t) for t in (1000, 1500, c.K)})
            },
        ),
    )
    c.log("PASS", mult, jointcrit)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        try:
            main()
        except (
            ValueError,
            ArithmeticError,
            np.linalg.LinAlgError,
            csv.Error,
            OSError,
        ) as error:
            if isinstance(error, (OSError, csv.Error, UnicodeError)):
                sys.exit("Input or output error. Check file access and CSV encoding.")
            sys.exit("Run stopped. " + str(error))
