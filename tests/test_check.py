import math

import pytest

from ctgcheck.audit import method_class, param_class
from ctgcheck.check import check, p_interval, parse_num

N = parse_num


@pytest.mark.parametrize("s,value,half,cmp", [
    ("0.84", 0.84, 0.005, ""), ("<0.001", 0.001, 0.0005, "<"), ("< .0001", 0.0001, 0.00005, "<"),
    ("=.481", 0.481, 0.0005, ""), ("p<0.05", 0.05, 0.005, "<"), ("1.2e-5", 1.2e-5, 0.5e-6, ""),
    ("-3", -3.0, 0.5, ""), ("0,05", 0.05, 0.005, ""), ("≤0.01", 0.01, 0.005, "<"),
])
def test_parse_num(s, value, half, cmp):
    n = N(s)
    assert n.value == pytest.approx(value) and n.half == pytest.approx(half) and n.cmp == cmp


@pytest.mark.parametrize("s", ["NA", "NS", "", "1,234", "0.05*", None, float("nan")])
def test_parse_num_rejects(s):
    assert N(s) is None


def test_p_interval_covers_truncation():
    assert p_interval(N("0.04")) == pytest.approx((0.035, 0.05))
    assert p_interval(N("<0.001")) == (0.0, 0.001)


def test_consistent_hazard_ratio():
    # log(0.75)/se with se from the interval gives z 2.26, p 0.024
    r = check(N("0.75"), N("0.58"), N("0.96"), N("0.024"), log=True)
    assert r["gap_best"] == 0 and r["decision"] == "agree" and r["symmetric"]


def test_registry_example_flagged():
    # NCT02308748: difference -20.5 (-25.5, -15.5) is 8 standard errors from zero, posted p 0.025
    r = check(N("-20.5"), N("-25.5"), N("-15.5"), N("0.025"), n_total=38)
    assert r["gap_best"] > 1.5 and r["decision"] == "agree"


def test_wrong_direction_one_sided_reading_is_accepted():
    # NCT02469064: HR 0.82 (0.55, 1.20) with p 0.84, two-sided p is 0.32 and 1 - 0.32/2 is 0.84
    r = check(N("0.82"), N("0.55"), N("1.20"), N("0.84"), log=True, n_total=100)
    assert r["gap_z"] > 0.5 and r["gap_best"] == 0 and r["best"] == "z1"


def test_decision_discordance_both_directions():
    assert check(N("0.60"), N("0.45"), N("0.80"), N("0.21"), log=True)["decision"] == "ci_sig_p_not"
    assert check(N("1.1"), N("-2.0"), N("4.2"), N("0.001"))["decision"] == "p_sig_ci_not"


def test_rounding_at_boundary_is_not_flagged():
    # upper limit 1.00 may be 0.996 before rounding, p 0.05 may be 0.046
    r = check(N("0.80"), N("0.64"), N("1.00"), N("0.05"), log=True)
    assert r["decision"] is None and r["gap_best"] == 0


def test_small_sample_t_reading():
    # n 3 per arm, t(4) critical 2.776: diff 6.00 se 2.00 gives CI (0.45, 11.55), p 0.040
    r = check(N("6.00"), N("0.45"), N("11.55"), N("0.040"), n_total=6, n_groups=2)
    assert r["gap_z"] > 0 and r["gap_best"] == 0 and r["best"] == "t2"


def test_one_sided_reading():
    # two-sided p from interval is 0.060, posted value is one-sided 0.030
    r = check(N("0.80"), N("0.634"), N("1.010"), N("0.030"), log=True)
    assert r["gap_z"] > 0 and r["gap_best"] == 0 and r["best"] == "z1"


def test_one_sided_reading_does_not_excuse_null_estimate():
    # estimate at null with p 0.20 matches no reading
    r = check(N("0.00"), N("-1.96"), N("1.96"), N("0.20"))
    assert r["gap_best"] > 0.5


def test_structural():
    assert check(N("1.5"), N("2.0"), N("3.0"), N("0.5"))["order"] == "estimate_outside_ci"
    assert check(N("1.5"), N("3.0"), N("1.0"), N("0.5"))["order"] == "limits_reversed"
    assert check(N("0.8"), N("-0.2"), N("1.4"), N("0.5"), log=True)["order"] == "nonpositive_ratio"
    assert check(N("0.8"), N("0.2"), N("1.4"), N("1.5"))["order"] == "p_out_of_range"


def test_log_asymmetry_detected():
    assert check(N("0.50"), N("0.45"), N("2.00"), N("0.5"), log=True)["symmetric"] is False


def test_tiny_p_values_share_one_bin():
    r = check(N("10.0"), N("8.0"), N("12.0"), N("<0.0001"))
    assert r["gap_best"] == 0 and math.isfinite(r["z_implied_hi"])


def test_classifiers():
    assert param_class("Hazard Ratio (HR)") == ("HR", True)
    assert param_class("Odds Ratio, log") == ("log_ratio", False)
    assert param_class("LS Mean Difference") == ("MD", False)
    assert param_class("Difference in proportions") == ("RD", False)
    assert param_class("LS Mean")[0] is None
    assert method_class("Regression, Cox") == "cox" and method_class("Log Rank") == "logrank"
    assert method_class(None) == "none"
    assert method_class("Wilcoxon (Mann-Whitney)") == "rank"
    assert method_class("Stratified Rank ANCOVA") == "rank"
    assert method_class("Fisher Exact") == "fisher" and method_class("exact test") == "other"
