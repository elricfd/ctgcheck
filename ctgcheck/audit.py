"""run the consistency check over every posted analysis

usage: python -m ctgcheck.audit data/analyses.csv.gz data/results.csv.gz
"""
import re
import sys

import pandas as pd

from .check import Num, check, parse_num

# order matters, first match wins
PARAM_CLASSES = [
    ("log_ratio", r"ratio.*\blog\b|\blog\b.*ratio", False),
    ("HR", r"hazard\s*ratio|^hr$", True),
    ("OR", r"odds\s*ratio|^or$", True),
    ("RR", r"risk\s*ratio|relative\s*risk|rate\s*ratio|^rr$", True),
    ("GMR", r"geometric.*ratio|ratio.*geometric|^gmr$", True),
    ("other_ratio", r"ratio", None),
    ("MedD", r"median.*diff|diff.*median|hodges", False),
    ("RD", r"risk\s*diff|diff\w*\s*(in|of)\s*(the\s*)?(proportion|percent|rate|response|risk)|"
           r"(proportion|percent\w*|rate|risk)\s*diff|^rd$", False),
    ("MD", r"mean.*diff|diff.*mean|lsm\w*\s*diff|diff\w*\s*(in|of)\s*lsm", False),
    ("Diff_unspecified", r"diff", False),
    ("Slope", r"^slope$", False),
]
PARAM_CLASSES = [(n, re.compile(rx, re.I), log) for n, rx, log in PARAM_CLASSES]

METHOD_CLASSES = [
    ("logrank", r"log[\s-]*rank"),
    ("rank", r"wilcoxon|mann[\s-]*whitney|\brank|van elteren|kruskal|hodges|\bsign\b|signed|"
             r"non[\s-]*parametric|permutation"),
    ("ancova", r"ancova|analysis of covariance"),
    ("mixed", r"mixed|mmrm|repeated|\bgee\b|generalized estimating"),
    ("cox", r"\bcox\b|proportional hazard"),
    ("logistic", r"logistic"),
    ("cmh", r"cochran|mantel|\bcmh\b"),
    ("fisher", r"fisher"),
    ("chisq", r"chi[\s-]*sq|\bchi\b"),
    ("ttest", r"\bt[\s-]*test|student"),
    ("anova", r"anova|analysis of variance"),
    ("linreg", r"regression|linear model|\bglm\b"),
]
METHOD_CLASSES = [(n, re.compile(rx, re.I)) for n, rx in METHOD_CLASSES]

ADJ = re.compile(r"multiplicity|bonferroni|hochberg|holm|dunnett|adjusted p|adjusted for multiple|"
                 r"gatekeep|hierarchical|tukey|sidak|\bfdr\b|false discovery", re.I)
TRANSFORM = re.compile(r"transform", re.I)
ONE_SIDED = re.compile(r"one[\s-]*sided|1[\s-]*sided|one[\s-]*tailed|1[\s-]*tailed", re.I)
NI_TEXT = re.compile(r"non[\s-]*inferior|noninferior|equivalen|margin", re.I)
SUPERIORITY = {"SUPERIORITY", "SUPERIORITY_OR_OTHER", "SUPERIORITY_OR_OTHER_LEGACY", "OTHER"}


def param_class(s):
    if not isinstance(s, str):
        return None, None
    for name, rx, log in PARAM_CLASSES:
        if rx.search(s.strip()):
            return name, log
    return None, None


def method_class(s):
    if not isinstance(s, str):
        return "none"
    for name, rx in METHOD_CLASSES:
        if rx.search(s):
            return name
    return "other"


def audit_row(r):
    out = {"pclass": None, "mclass": method_class(r.statisticalMethod), "status": None}
    text = " ".join(str(x) for x in (r.pValueComment, r.statisticalComment, r.statisticalMethod,
                                     r.estimateComment, r.groupDescription) if isinstance(x, str))
    out["adj_text"] = bool(ADJ.search(text))
    out["one_sided_text"] = bool(ONE_SIDED.search(text))
    out["ni_text"] = bool(NI_TEXT.search(text))
    out["transform_text"] = bool(TRANSFORM.search(text))
    est, lo, hi, p = (parse_num(x) for x in (r.paramValue, r.ciLowerLimit, r.ciUpperLimit, r.pValue))
    if None in (est, lo, hi, p):
        out["status"] = "unparsed" if not any(pd.isna(x) for x in (
            r.paramValue, r.ciLowerLimit, r.ciUpperLimit, r.pValue)) else "incomplete"
        return out
    pclass, log = param_class(r.paramType)
    out["pclass"] = pclass
    if pclass is None or log is None:
        out["status"] = "param_not_classified"
        return out
    if r.ciNumSides != "TWO_SIDED":
        out["status"] = "ci_not_two_sided"
        return out
    level = r.ciPctValue
    if not (50 <= level < 100):
        out["status"] = "ci_level_odd"
        return out
    if r.nonInferiorityType not in SUPERIORITY:
        out["status"] = "noninferiority_or_equivalence"
        return out
    if r.n_groups > 2:
        out["status"] = "more_than_two_groups"
        return out
    n = int(r.n_total) if pd.notna(r.n_total) else None
    k = int(r.n_groups) or 1
    out.update(check(est, lo, hi, p, level=level, log=log, n_total=n, n_groups=k))
    out["status"] = "checked" if out["order"] == "ok" and out["gap_z"] is not None else "structural"
    # same numbers read on another scale: label says difference but values are a ratio, and so on
    out["gap_alt"], out["alt_scale"] = None, None
    if out["status"] == "checked" and out["gap_best"] > 0:
        alts = [("ratio_null_1", True, 1.0), ("linear_null_0", False, 1.0), ("ratio_null_100", True, 0.01)]
        for name, alog, sc in alts:
            if alog == log and sc == 1.0:
                continue
            e2, l2, h2 = (Num(x.value * sc, x.half * sc, x.cmp) for x in (est, lo, hi))
            r2 = check(e2, l2, h2, p, level=level, log=alog, n_total=n, n_groups=k)
            if r2["order"] == "ok" and r2["gap_best"] is not None and (
                    out["gap_alt"] is None or r2["gap_best"] < out["gap_alt"]):
                out["gap_alt"], out["alt_scale"] = r2["gap_best"], name
    return out


def audit(in_path, out_path):
    df = pd.read_csv(in_path, low_memory=False)
    res = pd.DataFrame([audit_row(r) for r in df.itertuples(index=False)])
    full = pd.concat([df, res], axis=1)
    full.to_csv(out_path, index=False)
    print(full.status.value_counts(dropna=False).to_string())
    return full


if __name__ == "__main__":
    audit(sys.argv[1], sys.argv[2])
