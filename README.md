# Do p-values posted on ClinicalTrials.gov agree with their own confidence intervals?

Registry snapshot of 17 December 2026. Code in `ctgcheck/`, outputs in `out/`.

## Result

Of 9,283 trials with at least one checkable analysis, 204 (2.2%, 95% interval 1.9 to 2.5) post a p-value that is more than one z-unit away from the value implied by the estimate and confidence interval in the same record. That is 589 of 113,844 analyses (0.52%, trial-cluster bootstrap interval 0.32 to 0.77).

In a hand review of 40 flagged trials drawn after the rules were frozen, 34 had no legitimate reading in the registry text, 3 were uncertain and 3 were legitimate or explained by the record. That puts the share of trials with a confirmed discordant analysis near 1.9%.

Other findings:

- Academic and other non-industry sponsors: 3.9% of trials flagged, against 1.7% for industry. Odds ratio 3.1 (2.3 to 4.2) after adjusting for posting year and number of analyses per trial.
- No change over time. Odds ratio per five years of posting date 1.03 (0.87 to 1.21).
- In 356 of the 589 flagged analyses the interval and the p-value disagree about significance at the interval's own level.
- 86 trials have a flagged analysis on a primary outcome.
- 29% of flagged analyses (169 of 589) carry a p-value equal to a significance threshold, usually <0.05, 0.025 or 0.05, often beside an interval many standard errors from zero or centred on it. The threshold appears to have been typed where the p-value belongs.
- A further 559 analyses in 177 trials are consistent only when the numbers are read on a scale other than the one the record declares (a ratio stored as a "mean difference", a percent ratio, a ratio stored as "log"). These are label errors and are not counted in the 589.
- Across all 210,837 analyses that post an estimate with both limits, none has the estimate outside its interval by more than rounding and one has reversed limits, so the registry's entry checks catch those. Nothing ties the p-value to the interval.

The audit detects disagreement inside a record. It does not say which number is wrong, and it has not compared any record with its journal article.

## Why this had not been done

Georgescu and Wren (Bioinformatics 2018, [PMC5946902](https://pmc.ncbi.nlm.nih.gov/articles/PMC5946902)) recomputed p-values from ratio intervals text-mined from 486,000 values in MEDLINE abstracts. statcheck does the same for test statistics in APA-formatted articles. Adda, Decker and Ottaviani (PNAS 2020) analysed the distribution of registry p-values without recomputing them. A search of GitHub and the literature on 17 December 2026 found no recomputation audit of the registry's own posted analyses. Details in [candidates.md](candidates.md).

## Data

ClinicalTrials.gov API v2, every study with posted results, fields restricted to sponsor, phase, dates, outcome measures and their analyses.

| Step | Analyses | Trials |
|---|---:|---:|
| Studies with posted results | | 81,514 |
| With at least one posted statistical analysis | 332,255 | 27,250 |
| Missing estimate, interval or p-value | 178,044 | |
| Estimate type is not a recognisable two-group contrast | 11,042 | |
| Interval one-sided or sides not stated | 8,974 | |
| Typed as non-inferiority or equivalence | 4,301 | |
| More than two groups in the comparison | 982 | |
| Interval level outside 50 to 100 | 94 | |
| Structurally unusable (241 negative values under a ratio label, 75 p-values outside 0 to 1, 1 reversed limits, 36 ratios posted as 0) | 353 | |
| **Checked** | **128,465** | **10,023** |
| Rank-based method or median difference | 3,093 | |
| Text mentions a non-inferiority margin | 565 | |
| Text mentions multiplicity adjustment | 11,334 | |
| **Headline set** | **113,844** | **9,283** |

The last three exclusions overlap. They remove analyses where the p-value and the interval are expected to answer different questions.

## Method

An estimate with a two-sided interval fixes the standard error, so it fixes the test statistic. The p-value fixes it a second time. Both are converted to |z| and compared.

1. **Rounding.** Each posted number is an interval: half a unit in the last place either side for estimates and limits, and from half a unit below to a full unit above for p-values, which covers truncation. "<0.001" is the interval 0 to 0.001. The implied |z| is therefore a range, and so is the reported |z|. The gap is the distance between the two ranges, zero when they overlap. Values of |z| above 4 are treated as equal.
2. **Asymmetric intervals.** The implied statistic is computed from the full interval width and also from the distance between the estimate and the limit facing the null. The wider resulting range is used.
3. **Readings.** The gap is computed under four readings and the smallest is kept: normal two-sided, t two-sided with N minus groups degrees of freedom, and one-sided versions of each in either direction.
4. **Scale.** Ratios are checked on the log scale against 1, differences against 0. When the gap exceeds the threshold, the same numbers are re-read as a ratio against 1, a ratio against 100 and a difference against 0. A record that is consistent on another scale is classed as a label problem.
5. **Flag.** Gap above 1 z-unit under every reading and every scale.

The threshold came from simulation, described next. Flagged analyses were then sorted by mechanical tests: does flipping one sign restore a symmetric, consistent interval, does the p-value repeat the estimate or a limit, does it equal a significance threshold.

## Validation

### Unit tests

29 tests in `tests/test_check.py` on hand-computed cases: parsing, rounding at the significance boundary, the t reading at 4 degrees of freedom, one-sided readings, structural errors, method and estimate classifiers.

### Calibration by simulation

Twelve scenarios simulate two-arm trials, take the interval from one standard method and the p-value from another, round as a registry entry would, and run the checker. Arm sizes run from 15 to 299 for binary outcomes, 4 to 79 for continuous ones and 20 to 299 for survival times, a deliberately harsh mix.

| Interval and p-value source | Runs | Gap > 0.5 | Gap > 1 | Gap > 2 | Largest gap |
|---|---:|---:|---:|---:|---:|
| Odds ratio Wald, Wald p | 20,000 | 0% | 0% | 0% | 0 |
| Odds ratio Wald, chi-square p | 20,000 | 0% | 0% | 0% | 0.50 |
| Odds ratio Wald, Yates chi-square p | 20,000 | 0.05% | 0% | 0% | 0.70 |
| Odds ratio Wald, Fisher exact p | 20,000 | 0.04% | 0% | 0% | 0.63 |
| Risk ratio Wald, chi-square p | 20,000 | 0.31% | 0.03% | 0% | 1.66 |
| Risk difference Wald, chi-square p | 20,000 | 1.57% | 0.26% | 0% | 1.62 |
| Risk difference Wald, Fisher exact p | 20,000 | 2.04% | 0.32% | 0% | 1.72 |
| Mean difference t interval, t-test p | 20,000 | 0% | 0% | 0% | 0 |
| Mean difference pooled t interval, Welch p | 20,000 | 1.68% | 0.26% | 0% | 1.90 |
| Mean difference t interval, Wilcoxon p, normal data | 20,000 | 0.99% | 0.04% | 0% | 1.36 |
| Mean difference t interval, Wilcoxon p, lognormal data | 20,000 | 21.2% | 5.35% | 0.27% | 3.12 |
| Hazard ratio Cox Wald, log-rank p | 4,000 | 0% | 0% | 0% | 0.03 |

When interval and p-value come from the same model the gap is always zero, so the rounding logic does not produce false flags. Legitimate mixed pairings exceed 1 z-unit in at most 0.32% of runs, apart from rank tests on skewed data. That is why the threshold is 1 and why rank-based analyses are outside the headline set. In the registry, 5.1% of the 3,093 rank-based analyses exceed the threshold, which matches the simulated 5.3% and suggests most of those are legitimate.

The worst simulated rates (0.26 to 0.32%) are not far below the registry's 0.52%, so the rate alone would not establish that the flags are errors. The hand review does that.

![Calibration](out/fig4_calibration.png)

### Hand review

One analysis was drawn at random from each flagged trial, then 40 trials at random. The sample was drawn after the rules were final and a first exploratory sample had been discarded. The reviewer read the posted numbers and all free-text fields of each record. Labels are in `out/review_labels.csv`.

| Label | Trials |
|---|---:|
| Discordant, no legitimate reading in the record | 34 |
| Uncertain | 3 |
| Legitimate or explained by the record | 3 |

34 of 40 is 85% (Wilson interval 71 to 93). The three legitimate cases were a vaccine immunobridging test against a margin typed as superiority, a comment stating that the p-value belongs to a different questionnaire item, and an 18-participant exact test beside a normal-approximation interval. The estimate is trial-weighted. It was made by one reviewer, unblinded, from registry text alone.

## Results in detail

![Reported against implied test statistic](out/fig1_reported_vs_implied.png)

Most analyses sit on the diagonal. The horizontal band at 1.96 is the set of p-values posted as 0.05 or <0.05 whatever the interval says. Bands at 3.29 and 3.89 are "<0.001" and "<0.0001", which are consistent with any larger statistic and are not flagged. The two faint curves off the diagonal near the origin are one-sided p-values, which the checker accepts.

**Tiers, headline set**

| Tier | Analyses | Share |
|---|---:|---:|
| Ranges overlap | 99,349 | 87.3% |
| Gap up to 1 | 13,347 | 11.7% |
| Consistent only on another scale | 559 | 0.49% |
| Flagged | 589 | 0.52% |

**Concentration.** 144 of the 204 flagged trials have one flagged analysis. Ten trials hold 51% of all flags; the largest have 93, 79, 30 and 29. Without those four the analysis-level rate is 0.32%. The trial-level rate is the stable number.

**Who and when** (share of trials with at least one flagged analysis)

![Trial-level rates](out/fig2_trial_rates.png)

Industry trials post 14.6 checkable analyses each against 6.5 for academic sponsors, so they have more chances to be flagged and are still flagged less often. Mean and risk differences are flagged about four times as often as hazard and odds ratios.

**What the flagged records look like**

![Diagnosis](out/fig3_diagnosis.png)

Threshold-like p-values make up 13% of the headline set and 29% of the flags, and their flag rate is 1.12% against 0.43% for other p-values. The figure shows 162 of those 169 flags; the other 7 are counted under a wrong sign or a repeated number.

Examples, values as posted:

| Trial | Outcome type | Estimate (interval) | p | What is off |
|---|---|---|---|---|
| NCT04578886 | Primary | Mean difference 3.4 (2.3 to 4.4) | 0.22 | Interval is 6 standard errors from zero |
| NCT00529373 | Secondary | LS mean difference -44.67 (-52.62 to -36.72) | 0.050 | Interval is 11 standard errors from zero |
| NCT05120193 | Secondary | Mean difference -25.1 (-33.0 to -17.3) | 0.025 | p equals the one-sided alpha |
| NCT02868034 | 30 analyses | for example -0.02 (-1.07 to 1.02) | 0.025 | All 56 analyses in the record have p 0.025 |
| NCT01995838 | Secondary | LS mean difference -29.34 (-40.75 to 17.93) | <0.0001 | Upper limit has lost its minus sign |
| NCT00860470 | Secondary | Risk ratio 0.87 (0.81 to 0.93) | 0.87 | p repeats the estimate |
| NCT04520607 | Secondary | Mean difference -4.86 (-9.36 to -0.35) | 0.35 | p repeats the upper limit |
| NCT05237466 | Other | Slope .17 (-1.96 to 1.96) | .08 | Limits are the normal critical values |
| NCT02566993 | Secondary | Hazard ratio 0.831 (0.693 to 0.996) | 0.3257 | Interval implies p near 0.045 |
| NCT03982368 | 93 analyses | for example LS mean difference 17.3 (12.4 to 22.2) | 0.662 | Estimates look like arm means, p-values like tests of the difference |

The full list with identifiers, gaps and diagnoses is `out/flagged_analyses.csv`.

**Sensitivity**

| Variant | Flagged analyses |
|---|---:|
| Threshold 0.5 | 1.11% |
| Threshold 1 (headline) | 0.52% |
| Threshold 2 | 0.12% |
| Threshold 1, two-sided normal reading only | 1.51% |
| Threshold 1, analyses with at least 40 participants, trial level | 2.0% of 8,409 trials |

**Hazard ratio symmetry.** 28 of 9,147 hazard ratio intervals (0.3%) are not symmetric on the log scale after allowing for rounding.

## Limits

- 54% of posted analyses lack an estimate, an interval or a p-value and cannot be checked.
- The rules favour the record: four readings, three scales, generous rounding, and exclusion of anything that mentions multiplicity or a margin. Errors smaller than one z-unit pass. The false-negative rate was not measured.
- Estimate types and methods are classified by regular expressions over free text. 11,042 analyses fell outside the classifier.
- The degrees of freedom for the t reading use the participants in the outcome's first denominator row, which can overstate the analysis population in subgroup outcomes.
- The precision estimate rests on 40 records read by one reviewer with no access to protocols or publications.
- A discordant registry record may be correct in the journal article, and the reverse.
- The sponsor comparison is observational. Academic and industry trials differ in size, design and who enters the data.

## Reproduce

Commands are for Windows PowerShell, run from the project folder. On Linux or macOS use `.venv/bin/python` in place of `.venv\Scripts\python`.

```powershell
python -m venv .venv; .venv\Scripts\python -m pip install -r requirements.txt
```

```powershell
.venv\Scripts\python -m ctgcheck.fetch data/raw
```

```powershell
.venv\Scripts\python -m ctgcheck.parse data/raw data/analyses.csv.gz
```

```powershell
.venv\Scripts\python -m ctgcheck.audit data/analyses.csv.gz data/results.csv.gz
```

```powershell
.venv\Scripts\python -m ctgcheck.sim out/calibration.csv
```

```powershell
.venv\Scripts\python -m ctgcheck.summarize data/results.csv.gz out
```

```powershell
.venv\Scripts\python -m ctgcheck.figures out
```

```powershell
.venv\Scripts\python -m pytest -q tests
```

The download takes about 3 minutes (82 requests), the audit 1 to 2 minutes, the simulation about 10. A later download will differ because the registry changes daily; the snapshot used here is in `data/raw`.

| File | Contents |
|---|---|
| `ctgcheck/check.py` | the checker: number parsing, rounding intervals, readings, structural checks |
| `ctgcheck/audit.py` | classifiers, exclusions, alternative-scale readings |
| `ctgcheck/sim.py` | calibration simulation |
| `ctgcheck/summarize.py` | tiers, diagnoses, rate tables, trial-level model |
| `ctgcheck/figures.py` | four figures |
| `out/flagged_analyses.csv` | 589 flagged analyses |
| `out/headline_set.csv.gz` | all 113,844 headline analyses with gaps and tiers |
| `out/review_labels.csv` | 40 hand-review labels with notes |
| `out/key_numbers.json` | counts, tiers, diagnoses, sensitivity variants and the trial-level model |
| `out/rate_by_*.csv` | flag rates overall and by sponsor, phase, period, outcome type, estimate type and method |
| `out/calibration.csv` | the simulation table |

skipped: comparison of flagged records with their publications, add when a second reviewer is available.
