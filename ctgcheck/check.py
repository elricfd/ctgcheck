"""rounding-aware consistency check between a reported p-value and its own estimate and CI

every reported number is treated as an interval (what it could have been before rounding)
the CI gives a range for the implied |z|, the p-value gives a range for the reported |z|
gap = distance between those ranges in z units, 0 when they overlap
"""
import math
import re
from dataclasses import dataclass

from scipy.stats import norm, t as tdist

Z_CAP = 4.0  # p below ~6e-5 is treated as one bin

NUM = re.compile(r"^\s*(?:p\s*)?(<=|>=|[<>≤≥=])?\s*([-+]?(?:\d+\.?\d*|\.\d+))(?:[eE]([-+]?\d+))?\s*$")

RATIO = {"Hazard Ratio (HR)", "Odds Ratio (OR)", "Risk Ratio (RR)"}
LINEAR = {
    "Mean Difference (Final Values)", "Mean Difference (Net)", "Risk Difference (RD)",
    "Median Difference (Final Values)", "Median Difference (Net)", "Slope",
    "Hazard Ratio, log", "Odds Ratio, log", "Risk Ratio, log",
}


@dataclass
class Num:
    value: float
    half: float  # half a unit in last reported place
    cmp: str  # "", "<", ">"

    @property
    def lo(self):
        return self.value - self.half

    @property
    def hi(self):
        return self.value + self.half


def parse_num(s):
    """reported string to Num, None when unparseable"""
    if s is None or isinstance(s, float):
        return None
    s = str(s).strip().replace("−", "-").replace("–", "-")
    if "," in s and "." not in s:
        head, _, tail = s.rpartition(",")
        if len(tail) == 3 and head.lstrip("-+<>=p ").strip("0") != "":
            return None  # 1,234 could be thousands or decimal comma
        s = head + "." + tail
    m = NUM.match(s)
    if not m:
        return None
    cmp, mant, exp = m.groups()
    exp = int(exp) if exp else 0
    dec = len(mant.split(".")[1]) if "." in mant else 0
    cmp = {"≤": "<", "<=": "<", "≥": ">", ">=": ">", "=": "", None: ""}.get(cmp, cmp)
    return Num(float(mant) * 10.0 ** exp, 0.5 * 10.0 ** (exp - dec), cmp)


def p_interval(p):
    """reported p as (lo, hi), upper end widened one full unit to cover truncation"""
    if p.cmp == "<":
        return 0.0, min(1.0, p.value)
    if p.cmp == ">":
        return max(0.0, p.value), 1.0
    return max(0.0, p.lo), min(1.0, p.value + 2 * p.half)


def _absz_from_p(p_lo, p_hi):
    """|z| range for a two-sided p range, capped"""
    def z(p):
        return math.inf if p <= 0 else float(norm.isf(min(p, 1.0) / 2))
    return min(z(p_hi), Z_CAP), min(z(p_lo), Z_CAP)


def _log(x):
    return math.log(x) if x > 0 else -math.inf


def implied_absz(est, lo, hi, level=95.0, log=False, df=None):
    """range of |test statistic| implied by estimate and two-sided CI on z scale

    uses both full width and distance from estimate to limit facing null,
    so asymmetric intervals get the more lenient range
    with df, CI is read as t based and statistic is mapped to equivalent z
    returns None when the numbers cannot form an interval
    """
    f = _log if log else (lambda x: x)
    e = (f(est.lo), f(est.hi))
    l = (f(lo.lo), f(lo.hi))
    u = (f(hi.lo), f(hi.hi))
    if not all(map(math.isfinite, e + u)) or not math.isfinite(l[1]):
        return None
    alpha = 1 - level / 100.0
    q = float(tdist.isf(alpha / 2, df)) if df else float(norm.isf(alpha / 2))
    cands = []
    w = (u[0] - l[1], u[1] - l[0])  # full width range
    if w[1] <= 0:
        return None
    a_lo = 0.0 if e[0] <= 0 <= e[1] else min(abs(e[0]), abs(e[1]))
    a_hi = max(abs(e[0]), abs(e[1]))
    cands.append((a_lo * 2 * q / w[1], a_hi * 2 * q / w[0] if w[0] > 0 else math.inf))
    mid = 0.5 * (e[0] + e[1])
    d = (e[0] - l[1], e[1] - l[0]) if mid > 0 else (u[0] - e[1], u[1] - e[0])  # toward null
    if d[1] > 0:
        cands.append((a_lo * q / d[1], a_hi * q / d[0] if d[0] > 0 else math.inf))
    s_lo, s_hi = min(c[0] for c in cands), max(c[1] for c in cands)
    if df:  # t statistic to z with same two-sided p
        s_lo = float(norm.isf(tdist.sf(s_lo, df)))
        s_hi = float(norm.isf(tdist.sf(s_hi, df))) if math.isfinite(s_hi) else math.inf
    return min(s_lo, Z_CAP), min(s_hi, Z_CAP)


def _gap(a, b):
    return max(0.0, a[0] - b[1], b[0] - a[1])


def check(est, lo, hi, p, level=95.0, log=False, n_total=None, n_groups=2):
    """compare reported p with CI, all arguments Num except level, log, n_total

    returns dict
      gap_z      distance in z units under two-sided normal reading
      gap_best   smallest distance over normal, t(n_total - n_groups), one-sided readings
      best       which reading gave gap_best
      decision   True when CI and p disagree about significance at CI's own alpha
                 beyond what rounding allows
      order, symmetric  structural checks, None when not assessable
    """
    out = {"gap_z": None, "gap_best": None, "best": None, "decision": None,
           "order": None, "symmetric": None, "z_implied_lo": None, "z_implied_hi": None}
    if log and (est.hi <= 0 or lo.hi <= 0 or hi.hi <= 0):
        out["order"] = "nonpositive_ratio"
        return out
    if lo.value > hi.value:
        out["order"] = "limits_reversed"
        return out
    if est.hi < lo.lo or est.lo > hi.hi:
        out["order"] = "estimate_outside_ci"
        return out
    out["order"] = "ok"
    f = _log if log else (lambda x: x)
    up = (f(hi.lo) - f(est.hi), f(hi.hi) - f(est.lo))
    dn = (f(est.lo) - f(lo.hi), f(est.hi) - f(lo.lo))
    if all(map(math.isfinite, up + dn)):
        # symmetric when some pre-rounding values make arms equal, lenient factor 1.25
        out["symmetric"] = not (up[0] > 1.25 * dn[1] or dn[0] > 1.25 * up[1])
    zi = implied_absz(est, lo, hi, level, log)
    if zi is None:
        return out
    out["z_implied_lo"], out["z_implied_hi"] = zi
    pi = p_interval(p)
    if pi[0] > 1 or pi[1] < 0 or p.value > 1 or p.value < 0:
        out["order"] = "p_out_of_range"
        return out
    readings = {"z2": _gap(zi, _absz_from_p(*pi))}
    df = n_total - n_groups if n_total and n_total - n_groups >= 1 else None
    if df:
        zt = implied_absz(est, lo, hi, level, log, df)
        readings["t2"] = _gap(zt, _absz_from_p(*pi))
    else:
        zt = None
    # one-sided p in favourable direction is half two-sided, unfavourable is 1 - half
    for name, zz in (("z1", zi), ("t1", zt)):
        if zz is None:
            continue
        gaps = []
        if pi[0] < 0.5:
            gaps.append(_gap(zz, _absz_from_p(2 * pi[0], min(1.0, 2 * pi[1]))))
        if pi[1] > 0.5:
            gaps.append(_gap(zz, _absz_from_p(max(0.0, 2 * (1 - pi[1])), min(1.0, 2 * (1 - pi[0])))))
        readings[name] = min(gaps)
    out["gap_z"] = readings["z2"]
    out["best"] = min(readings, key=readings.get)
    out["gap_best"] = readings[out["best"]]
    # significance decision at CI's own level
    alpha = 1 - level / 100.0
    null = 0.0
    excl = f(lo.lo) > null or f(hi.hi) < null  # excludes null whatever rounding did
    incl = f(lo.hi) < null < f(hi.lo)  # includes null whatever rounding did
    if excl and pi[0] > alpha:
        out["decision"] = "ci_sig_p_not"
    elif incl and pi[1] < alpha:
        out["decision"] = "p_sig_ci_not"
    elif excl or incl:
        out["decision"] = "agree"
    return out
