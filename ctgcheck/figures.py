"""monochrome figures for the report

usage: python -m ctgcheck.figures out
"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm
from scipy.stats import binomtest, norm

from .check import Z_CAP, parse_num

INK, MUTED, GRID = "#111111", "#6b6b6b", "#e2e2e2"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": INK, "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "figure.dpi": 200, "savefig.bbox": "tight", "savefig.facecolor": "white",
})


def reported_z(s):
    p = parse_num(s)
    return min(float(norm.isf(min(max(p.value, 1e-12), 1.0) / 2)), Z_CAP)


def fig_z(c, out):
    x = 0.5 * (c.z_implied_lo + c.z_implied_hi)
    y = c.pValue.map(reported_z)
    fig, ax = plt.subplots(figsize=(4.6, 4.6))
    ax.hist2d(x, y, bins=80, range=[[0, Z_CAP], [0, Z_CAP]], cmap="Greys", norm=LogNorm(vmin=1), rasterized=True)
    ax.plot([0, Z_CAP], [0, Z_CAP], color=INK, lw=0.6)
    for d in (-1, 1):
        ax.plot([0, Z_CAP], [d, Z_CAP + d], color=INK, lw=0.6, ls=(0, (4, 3)))
    ax.set(xlim=(0, Z_CAP), ylim=(0, Z_CAP), aspect="equal",
           xlabel="|z| implied by estimate and confidence interval", ylabel="|z| implied by posted p-value")
    ax.annotate("p posted as 0.05 or <0.05", xy=(0.55, 1.96), xytext=(0.15, 2.75), fontsize=8, color=INK,
                arrowprops={"arrowstyle": "-", "lw": 0.6, "color": INK})
    ax.annotate("flag boundary,\none z-unit off", xy=(2.55, 1.55), xytext=(2.75, 0.55), fontsize=8, color=INK,
                arrowprops={"arrowstyle": "-", "lw": 0.6, "color": INK})
    ax.set_title(f"{len(c):,} posted analyses, darker cells hold more (log scale)", fontsize=9, loc="left", color=INK)
    fig.savefig(f"{out}/fig1_reported_vs_implied.png")
    plt.close(fig)


def dots(ax, labels, pct, lo, hi, notes):
    y = np.arange(len(labels))[::-1]
    ax.hlines(y, lo, hi, color=INK, lw=1)
    ax.plot(pct, y, "o", color=INK, ms=5)
    ax.set_yticks(y, labels)
    ax.set_ylim(-0.6, len(labels) - 0.4)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    for yi, h, n in zip(y, hi, notes):
        ax.text(h + 0.12, yi, n, va="center", fontsize=7.5, color=MUTED)


def fig_rates(out):
    panels = [("sponsor", "Lead sponsor"), ("period", "Results first posted"), ("outcome", "Outcome type"),
              ("pclass", "Estimate type")]
    names = {"MD": "Mean difference", "RD": "Risk difference", "OR": "Odds ratio", "HR": "Hazard ratio",
             "RR": "Risk or rate ratio", "Diff_unspecified": "Difference, other", "PRIMARY": "Primary",
             "SECONDARY": "Secondary", "OTHER": "Other"}
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 5.2), sharex=True)
    for ax, (key, title) in zip(axes.flat, panels):
        t = pd.read_csv(f"{out}/rate_by_{key}.csv")
        t = t[t.trials >= 400] if key == "pclass" else t
        t = t.sort_values("pct_trials", ascending=False) if key in ("sponsor", "pclass") else t
        ci = [binomtest(int(k), int(n)).proportion_ci(method="wilson") for k, n in zip(t.trials_flagged, t.trials)]
        dots(ax, [names.get(v, v) for v in t[key]], t.pct_trials, [100 * c.low for c in ci],
             [100 * c.high for c in ci], [f"{k} of {n:,}" for k, n in zip(t.trials_flagged, t.trials)])
        ax.set_title(title, fontsize=9, loc="left", color=INK)
    axes[0, 0].set_xlim(0, 6.5)
    fig.supxlabel("% of trials with at least one flagged analysis (95% Wilson interval)", fontsize=9, color=INK)
    fig.tight_layout()
    fig.savefig(f"{out}/fig2_trial_rates.png")
    plt.close(fig)


def fig_diag(f, out):
    names = {"no_mechanical_explanation": "No mechanical explanation found",
             "threshold_like_p": "p equals a significance threshold (0.05, <0.05, alpha)",
             "sign_slip": "One limit or the estimate has the wrong sign",
             "p_repeats_estimate_or_limit": "p repeats the estimate or a limit",
             "transformation_mentioned": "Record mentions a transformation"}
    v = f.diagnosis.value_counts()
    fig, ax = plt.subplots(figsize=(6.4, 2.2))
    y = np.arange(len(v))[::-1]
    ax.barh(y, v.values, height=0.55, color=INK)
    ax.set_yticks(y, [names[k] for k in v.index])
    for yi, n in zip(y, v.values):
        ax.text(n + 5, yi, f"{n}  ({100 * n / len(f):.0f}%)", va="center", fontsize=8, color=INK)
    ax.set_xlim(0, v.max() * 1.22)
    ax.set_xlabel(f"flagged analyses (total {len(f)})")
    ax.tick_params(length=0)
    ax.spines["left"].set_visible(False)
    fig.savefig(f"{out}/fig3_diagnosis.png")
    plt.close(fig)


def fig_calibration(out, observed):
    t = pd.read_csv(f"{out}/calibration.csv").sort_values("pct_gap>1")
    fig, ax = plt.subplots(figsize=(6.8, 3.4))
    y = np.arange(len(t))
    ax.hlines(y, 0, t["pct_gap>1"], color=INK, lw=1)
    ax.plot(t["pct_gap>1"], y, "o", color=INK, ms=5)
    ax.set_yticks(y, t.scenario)
    for yi, v in zip(y, t["pct_gap>1"]):
        ax.text(v + 0.12, yi, f"{v:.2f}%", va="center", fontsize=8, color=INK)
    ax.axvline(observed, color=INK, lw=0.6, ls=(0, (4, 3)))
    ax.annotate(f"registry, headline set: {observed:.2f}%", xy=(observed, 5.5), xytext=(1.4, 5.5), fontsize=8,
                color=INK, va="center", arrowprops={"arrowstyle": "-", "lw": 0.6, "color": INK})
    ax.set_xlabel("% of simulated correct analyses with gap above one z-unit")
    ax.set_xlim(0, max(t["pct_gap>1"].max() * 1.2, 1))
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    fig.savefig(f"{out}/fig4_calibration.png")
    plt.close(fig)


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "out"
    c = pd.read_csv(f"{out}/headline_set.csv.gz", low_memory=False)
    f = pd.read_csv(f"{out}/flagged_analyses.csv", low_memory=False)
    fig_z(c, out)
    fig_rates(out)
    fig_diag(f, out)
    fig_calibration(out, 100 * c.flag.mean())
