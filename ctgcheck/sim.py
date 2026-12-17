"""calibration: how large a gap do legitimate analyses produce

each scenario simulates two-arm trials, takes estimate and CI from one standard method
and p from another standard method, rounds as a registry entry would, runs the checker
usage: python -m ctgcheck.sim out/calibration.csv
"""
import sys
import warnings

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import survdiff

from .check import check, parse_num

Q = stats.norm.isf(0.025)


def fmt(x, dec):
    return parse_num(f"{x:.{dec}f}")


def fmt_p(p, dec=3):
    floor = 10.0 ** -dec
    return parse_num(f"<{floor:.{dec}f}" if p < floor else f"{p:.{dec}f}")


def two_by_two(rng):
    n1, n2 = rng.integers(15, 300, 2)
    p1 = rng.uniform(0.08, 0.7)
    p2 = np.clip(p1 + rng.normal(0, 0.12), 0.03, 0.95)
    a, c = rng.binomial(n1, p1), rng.binomial(n2, p2)
    return a, n1 - a, c, n2 - c


def sc_or(rng, test):
    a, b, c, d = two_by_two(rng)
    if min(a, b, c, d) == 0:
        return None
    lor, se = np.log(a * d / (b * c)), np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    tab = [[a, b], [c, d]]
    if test == "wald":
        p = 2 * stats.norm.sf(abs(lor / se))
    elif test == "chisq":
        p = stats.chi2_contingency(tab, correction=False)[1]
    elif test == "yates":
        p = stats.chi2_contingency(tab, correction=True)[1]
    else:
        p = stats.fisher_exact(tab)[1]
    e, lo, hi = np.exp([lor, lor - Q * se, lor + Q * se])
    return fmt(e, 2), fmt(lo, 2), fmt(hi, 2), fmt_p(p), True, a + b + c + d


def sc_rd(rng, test):
    a, b, c, d = two_by_two(rng)
    if min(a, b, c, d) == 0:
        return None
    n1, n2 = a + b, c + d
    p1, p2 = a / n1, c / n2
    rd, se = 100 * (p1 - p2), 100 * np.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
    tab = [[a, b], [c, d]]
    p = stats.chi2_contingency(tab, correction=False)[1] if test == "chisq" else stats.fisher_exact(tab)[1]
    return fmt(rd, 1), fmt(rd - Q * se, 1), fmt(rd + Q * se, 1), fmt_p(p), False, n1 + n2


def sc_rr(rng):
    a, b, c, d = two_by_two(rng)
    if min(a, b, c, d) == 0:
        return None
    n1, n2 = a + b, c + d
    lrr, se = np.log((a / n1) / (c / n2)), np.sqrt(1 / a - 1 / n1 + 1 / c - 1 / n2)
    p = stats.chi2_contingency([[a, b], [c, d]], correction=False)[1]
    e, lo, hi = np.exp([lrr, lrr - Q * se, lrr + Q * se])
    return fmt(e, 2), fmt(lo, 2), fmt(hi, 2), fmt_p(p), True, n1 + n2


def sc_md(rng, test, dist="normal"):
    n1, n2 = rng.integers(4, 80, 2)
    shift = rng.normal(0, 0.5)
    if dist == "normal":
        x, y = rng.normal(shift, 1, n1) * 10, rng.normal(0, 1, n2) * 10
    else:
        x, y = rng.lognormal(shift, 1, n1) * 10, rng.lognormal(0, 1, n2) * 10
    df = n1 + n2 - 2
    md = x.mean() - y.mean()
    se = np.sqrt(((n1 - 1) * x.var(ddof=1) + (n2 - 1) * y.var(ddof=1)) / df * (1 / n1 + 1 / n2))
    tq = stats.t.isf(0.025, df)
    if test == "t":
        p = 2 * stats.t.sf(abs(md / se), df)
    elif test == "welch":
        p = stats.ttest_ind(x, y, equal_var=False).pvalue
    else:
        p = stats.mannwhitneyu(x, y).pvalue
    return fmt(md, 1), fmt(md - tq * se, 1), fmt(md + tq * se, 1), fmt_p(p), False, n1 + n2


def sc_cox(rng):
    n = int(rng.integers(20, 300))
    g = np.repeat([0, 1], n)
    hr = np.exp(rng.normal(0, 0.35))
    t = rng.exponential(1 / np.where(g == 1, hr, 1.0))
    cens = rng.exponential(rng.uniform(0.7, 4), 2 * n)
    time, ev = np.minimum(t, cens), (t <= cens).astype(int)
    if ev[g == 0].sum() < 3 or ev[g == 1].sum() < 3:
        return None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = PHReg(time, g[:, None].astype(float), status=ev, ties="efron").fit()
        p = survdiff(time, ev, g)[1]
    b, se = fit.params[0], fit.bse[0]
    e, lo, hi = np.exp([b, b - Q * se, b + Q * se])
    return fmt(e, 2), fmt(lo, 2), fmt(hi, 2), fmt_p(p), True, 2 * n


SCENARIOS = {
    "OR Wald CI, Wald p": (lambda r: sc_or(r, "wald"), 20000),
    "OR Wald CI, chi-square p": (lambda r: sc_or(r, "chisq"), 20000),
    "OR Wald CI, Yates chi-square p": (lambda r: sc_or(r, "yates"), 20000),
    "OR Wald CI, Fisher exact p": (lambda r: sc_or(r, "fisher"), 20000),
    "RR Wald CI, chi-square p": (sc_rr, 20000),
    "RD Wald CI, chi-square p": (lambda r: sc_rd(r, "chisq"), 20000),
    "RD Wald CI, Fisher exact p": (lambda r: sc_rd(r, "fisher"), 20000),
    "MD t CI, t-test p": (lambda r: sc_md(r, "t"), 20000),
    "MD pooled t CI, Welch p": (lambda r: sc_md(r, "welch"), 20000),
    "MD t CI, Wilcoxon p (normal data)": (lambda r: sc_md(r, "wilcoxon"), 20000),
    "MD t CI, Wilcoxon p (lognormal data)": (lambda r: sc_md(r, "wilcoxon", "lognormal"), 20000),
    "HR Cox Wald CI, log-rank p": (sc_cox, 4000),
}


def run(seed=20261217):
    rng = np.random.default_rng(seed)
    out = []
    for name, (fn, reps) in SCENARIOS.items():
        gaps, gz, dec = [], [], []
        while len(gaps) < reps:
            s = fn(rng)
            if s is None:
                continue
            est, lo, hi, p, log, n = s
            if est is None or (log and min(est.lo, lo.lo) <= 0):
                continue
            r = check(est, lo, hi, p, log=log, n_total=int(n), n_groups=2)
            if r["gap_best"] is None:
                continue
            gaps.append(r["gap_best"]); gz.append(r["gap_z"])
            dec.append(r["decision"] in ("ci_sig_p_not", "p_sig_ci_not"))
        g, z = np.array(gaps), np.array(gz)
        out.append({"scenario": name, "reps": reps,
                    "pct_gap_z_only>0": 100 * (z > 0).mean(),
                    "pct_gap>0": 100 * (g > 0).mean(), "pct_gap>0.25": 100 * (g > 0.25).mean(),
                    "pct_gap>0.5": 100 * (g > 0.5).mean(), "pct_gap>1": 100 * (g > 1).mean(), "pct_gap>2": 100 * (g > 2).mean(),
                    "max_gap": g.max(), "pct_decision_discordant": 100 * np.mean(dec)})
        print(out[-1], flush=True)
    return pd.DataFrame(out)


if __name__ == "__main__":
    run().round(3).to_csv(sys.argv[1] if len(sys.argv) > 1 else "out/calibration.csv", index=False)
