# Biostatistics project candidates

Searched 17 December 2026. Each row says what exists and what is missing. Entries marked "checked" were verified directly; the rest are search results that were not re-verified.

## Shortlist

| # | Project | Closest existing work | What is missing | Status |
|---|---|---|---|---|
| 1 | Registry-wide audit: do p-values posted on ClinicalTrials.gov agree with their own estimates and confidence intervals? | Georgescu and Wren 2018 recomputed p-values from ratio CIs in 486,000 MEDLINE abstracts (checked, [PMC5946902](https://pmc.ncbi.nlm.nih.gov/articles/PMC5946902)). statcheck covers APA-formatted journal text. Adda, Decker and Ottaviani 2020 studied the distribution of registry p-values without recomputing them ([PMC7306753](https://pmc.ncbi.nlm.nih.gov/articles/PMC7306753)). `gh search repos` for four phrasings returned no repository doing this. | The registry itself. It has structured fields for estimate, CI, level, sides, p and method, so no text mining is needed, and it allows breakdowns by sponsor, phase and year that abstracts cannot give. | Open. **Chosen and done, see [README.md](README.md).** |
| 2 | Python library for win statistics (win ratio, win odds, net benefit, stratified, with CIs) | R has WINS, BuyseTest, hce. PyPI has no `winratio`, `win-ratio`, `pywinratio` or `buysetest` (checked, all 404). One GitHub repo, `marcozer/pywinratio`, 0 stars, last push 2026-11-09, not released (checked). | A released package validated against R WINS and BuyseTest on shared datasets, with censoring-aware variance. | Mostly open |
| 3 | Covariate-adjusted restricted mean survival time and pseudo-observation regression in Python | lifelines has unadjusted RMST only (from its changelog). A SurPyval pull request adds pseudo-observation regression, merge state unknown. | The equivalent of R `survRM2` adjusted analysis and `pseudo`. | Open or close to it |
| 4 | Pure-Python Fine-Gray regression and Gray's test | `cmprsk` on PyPI wraps R through rpy2, last release 2023-08. lifelines, scikit-survival and statsmodels have none (code search). Two zero-star command-line repos appeared 12-13 December 2026, unreviewed. | A tested library checked against R `cmprsk` output. This is a revise-and-harden project. | Partly filled |
| 5 | Python library for rebuilding patient-level data from published Kaplan-Meier curves (Guyot 2012) | R has IPDfromKM and reconstructKM. Python has a Streamlit app with the algorithm inside (KMDigitize, 1 star) and a zero-star command-line tool. | An importable, tested package. | Partly filled |

Unverified lead, not counted: a web search reported R `epitools` archived from CRAN on 2026-11-30, with a note that some dates in the results looked inconsistent. Check the CRAN page before building on it.

## Why number 1

- Data are public, structured and complete: one API, 81,514 studies with results, no scraping.
- The question has a numerical answer that nobody has published for this source.
- It needs no R, which this machine lacks, and no patient-level data.
- Candidates 2 to 5 are software ports. Their value depends on adoption and on validation against R, which could not be run here.

## Candidate 1 expanded

**Question.** Among analyses posted on ClinicalTrials.gov that report an effect estimate, a two-sided confidence interval and a p-value for the same comparison, how often is the p-value incompatible with the interval, and where do the incompatible records concentrate?

**Unit and estimand.** Unit is one posted statistical analysis. Primary estimand is the share of trials with at least one flagged analysis, because flags cluster heavily within trials. Secondary is the share of analyses.

**Core idea.** An estimate and its CI fix the standard error, so they fix the test statistic. The p-value fixes it again. Convert both to |z| and measure the distance. Every posted number is rounded, so each is treated as an interval and the distance is zero whenever the intervals overlap.

**Things that make a naive check wrong, and the response.**

| Problem | Response |
|---|---|
| Rounding and truncation of posted numbers | interval arithmetic on every number |
| CI from t distribution in small samples | second reading with t on N minus groups degrees of freedom |
| One-sided p beside a two-sided CI | third reading with halved p, in either direction |
| p from one method, CI from another (Fisher with Wald, log-rank with Cox) | simulate such pairings, set the flag threshold above what they produce |
| Rank tests beside mean-difference intervals | excluded from the headline, reported separately |
| Non-inferiority and equivalence tests | excluded: p tests a margin, not zero |
| Multiplicity-adjusted p | excluded when the record says so |
| Mislabelled scale (ratio stored as "difference", percent ratios, log ratios) | re-read on other scales, report as label problem instead of numeric discordance |
| Many analyses per trial | trial-level rate, cluster bootstrap for analysis-level rate |

**Validation plan.** Unit tests on hand-computed cases. Simulation of correct analyses to measure the false-flag rate. Hand review of a random sample of flagged records, drawn after the rules were frozen.

**Known limits before starting.** The check finds discordance inside a record. It cannot say which number is wrong, and it cannot see analyses that omit the CI or the p-value. A record can be discordant in the registry and correct in the journal article.

**Deliverables.** Code, tests, the flagged list with registry identifiers, tables, four figures, a report.
