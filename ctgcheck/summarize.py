"""tables and key numbers from audit results

usage: python -m ctgcheck.summarize data/results.csv.gz out
"""
import json
import sys

import numpy as np
import pandas as pd

from .check import Num, check, parse_num

T = 1.0  # flag threshold in z units, set from calibration
THRESHOLDS = (0.05, 0.025, 0.01, 0.1, 0.001)


def headline(df):
    """analyses where p and CI should describe the same test"""
    c = df[df.status == "checked"]
    keep = (c.mclass != "rank") & (c.pclass != "MedD") & ~c.ni_text & ~c.adj_text
    return c[keep].copy()


def add_tier(c):
    alt_ok = c.gap_alt.fillna(np.inf) <= T
    c["tier"] = np.select(
        [c.gap_best == 0, c.gap_best <= T, alt_ok], ["concordant", "small_gap", "scale_label"], "flagged")
    return c


def diagnose(r):
    """most specific mechanical explanation for one flagged analysis"""
    est, lo, hi, p = (parse_num(x) for x in (r.paramValue, r.ciLowerLimit, r.ciUpperLimit, r.pValue))
    log = r.pclass in ("HR", "OR", "RR", "GMR")
    n = int(r.n_total) if pd.notna(r.n_total) else None
    if not log:
        for which in ("lo", "hi", "est"):
            v = {"est": est, "lo": lo, "hi": hi}
            x = v[which]
            v[which] = Num(-x.value, x.half, x.cmp)
            r2 = check(v["est"], v["lo"], v["hi"], p, level=r.ciPctValue, n_total=n, n_groups=int(r.n_groups) or 1)
            if r2["order"] == "ok" and r2["symmetric"] and r2["gap_best"] is not None and r2["gap_best"] <= T / 2:
                return "sign_slip"
    if any(abs(p.value - abs(x.value)) < 1e-12 for x in (est, lo, hi)):
        return "p_repeats_estimate_or_limit"
    alpha = 1 - r.ciPctValue / 100
    if any(abs(p.value - t) < 1e-9 for t in THRESHOLDS + (alpha, alpha / 2)):
        return "threshold_like_p"
    if r.transform_text:
        return "transformation_mentioned"
    return "no_mechanical_explanation"


def rate_table(c, by, flag="flag", n_boot=2000, seed=1):
    """flag rate per level with trial-cluster bootstrap interval"""
    rng = np.random.default_rng(seed)
    rows = []
    for level, g in c.groupby(by, dropna=False):
        t = g.groupby("nct")[flag].agg(["sum", "count"]).to_numpy()
        idx = rng.integers(0, len(t), (n_boot, len(t)))
        boot = t[idx, 0].sum(1) / t[idx, 1].sum(1)
        rows.append({by: level, "trials": len(t), "analyses": len(g), "flagged": int(g[flag].sum()),
                     "pct": 100 * g[flag].mean(), "ci_lo": 100 * np.quantile(boot, 0.025),
                     "ci_hi": 100 * np.quantile(boot, 0.975),
                     "trials_flagged": int((t[:, 0] > 0).sum()), "pct_trials": 100 * (t[:, 0] > 0).mean()})
    return pd.DataFrame(rows)


def trial_model(c):
    """trial-level logistic model: any flag on sponsor, posting year, number of analyses checked"""
    import statsmodels.formula.api as smf
    t = c.groupby("nct").agg(any_flag=("flag", "max"), n=("flag", "size"), year=("year", "first"),
                             sponsor=("sponsor", "first")).dropna()
    t["any_flag"] = t.any_flag.astype(int)
    t["log2_n"] = np.log2(t.n)
    t["year5"] = (t.year - 2018) / 5
    m = smf.logit("any_flag ~ C(sponsor, Treatment('Industry')) + year5 + log2_n", t).fit(disp=0)
    ci = m.conf_int()
    return {k: {"or": float(np.exp(m.params[k])), "lo": float(np.exp(ci.loc[k, 0])),
                "hi": float(np.exp(ci.loc[k, 1])), "p": float(m.pvalues[k])} for k in m.params.index[1:]}


def summarize(path, out_dir):
    df = pd.read_csv(path, low_memory=False)
    c = add_tier(headline(df))
    c["flag"] = c.tier == "flagged"
    c["year"] = pd.to_numeric(c.results_posted.str[:4], errors="coerce")
    c["period"] = pd.cut(c.year, [0, 2012, 2015, 2018, 2021, 2024, 2100],
                         labels=["2008-12", "2013-15", "2016-18", "2019-21", "2022-24", "2025-26"])
    c["sponsor"] = c.sponsor_class.map({"INDUSTRY": "Industry", "NIH": "US federal", "FED": "US federal",
                                         "OTHER": "Academic and other"}).fillna("Network and remaining")
    c["phase"] = c.phases.fillna("Not applicable").replace({"NA": "Not applicable"})
    c["outcome"] = c.outcome_type.where(c.outcome_type.isin(["PRIMARY", "SECONDARY"]), "OTHER")
    c["all"] = "all"
    f = c[c.flag].copy()
    f["diagnosis"] = [diagnose(r) for r in f.itertuples(index=False)]
    c["diagnosis"] = f.diagnosis
    c["threshold_like"] = [
        (p := parse_num(x)) is not None and any(abs(p.value - t) < 1e-9 for t in THRESHOLDS + (1 - lv / 100,))
        for x, lv in zip(c.pValue, c.ciPctValue)]

    tabs = {k: rate_table(c, k) for k in ("all", "sponsor", "phase", "period", "pclass", "mclass", "outcome")}
    for k, t in tabs.items():
        t.round(3).to_csv(f"{out_dir}/rate_by_{k}.csv", index=False)
    f.sort_values("gap_best", ascending=False).to_csv(f"{out_dir}/flagged_analyses.csv", index=False)
    c.to_csv(f"{out_dir}/headline_set.csv.gz", index=False)

    chk = df[df.status == "checked"]
    hr = chk[chk.pclass == "HR"]
    per_trial = f.groupby("nct").size().sort_values(ascending=False)
    key = {
        "studies_with_results": 81514,
        "studies_with_any_analysis": int(df.nct.nunique()),
        "analyses_total": int(len(df)),
        "status_counts": df.status.value_counts().to_dict(),
        "checked": int(len(chk)), "checked_trials": int(chk.nct.nunique()),
        "excluded_from_headline": {
            "rank_or_median": int(((chk.mclass == "rank") | (chk.pclass == "MedD")).sum()),
            "noninferiority_text": int(chk.ni_text.sum()), "multiplicity_text": int(chk.adj_text.sum())},
        "headline": int(len(c)), "headline_trials": int(c.nct.nunique()),
        "tiers": c.tier.value_counts().to_dict(),
        "flagged": int(c.flag.sum()), "flagged_trials": int(f.nct.nunique()),
        "flag_pct": float(tabs["all"].pct[0]), "flag_ci": [float(tabs["all"].ci_lo[0]), float(tabs["all"].ci_hi[0])],
        "trial_pct": float(tabs["all"].pct_trials[0]),
        "flagged_primary": int((f.outcome == "PRIMARY").sum()),
        "flagged_primary_trials": int(f[f.outcome == "PRIMARY"].nct.nunique()),
        "flagged_decision": f.decision.fillna("boundary").value_counts().to_dict(),
        "flagged_gap_gt2": int((f.gap_best > 2).sum()),
        "diagnosis": f.diagnosis.value_counts().to_dict(),
        "threshold_like_share_all": float(c.threshold_like.mean()),
        "threshold_like_share_flagged": float(c[c.flag].threshold_like.mean()),
        "flag_rate_threshold_like": float(c[c.threshold_like].flag.mean()),
        "flag_rate_not_threshold_like": float(c[~c.threshold_like].flag.mean()),
        "sensitivity_pct": {
            "gap_best>0.5": float(100 * ((c.gap_best > 0.5) & ~(c.gap_alt.fillna(np.inf) <= 0.5)).mean()),
            "gap_best>1": float(100 * c.flag.mean()),
            "gap_best>2": float(100 * ((c.gap_best > 2) & ~(c.gap_alt.fillna(np.inf) <= 2)).mean()),
            "two_sided_normal_only>1": float(100 * (c.gap_z > 1).mean())},
        "reading_used": c.best.value_counts().to_dict(),
        "top10_trials_share_of_flags": float(per_trial.head(10).sum() / len(f)),
        "median_flags_per_flagged_trial": float(per_trial.median()),
        "hr_checked": int(len(hr)), "hr_log_asymmetric": int((hr.symmetric == False).sum()),  # noqa: E712
        "trial_model_odds_ratios": trial_model(c),
        "analyses_per_trial": c.groupby("sponsor").apply(lambda g: len(g) / g.nct.nunique()).to_dict(),
        "structural": df[df.status == "structural"].order.value_counts().to_dict(),
        "rank_set": {"n": int(((chk.mclass == "rank") | (chk.pclass == "MedD")).sum()),
                     "pct_gap>1": float(100 * (chk[(chk.mclass == "rank") | (chk.pclass == "MedD")].gap_best > 1).mean())},
    }
    with open(f"{out_dir}/key_numbers.json", "w") as fh:
        json.dump(key, fh, indent=1)
    print(json.dumps(key, indent=1))
    for k, t in tabs.items():
        print("\n", t.round(2).to_string(index=False))
    return c, f, tabs, key


if __name__ == "__main__":
    summarize(sys.argv[1], sys.argv[2])
