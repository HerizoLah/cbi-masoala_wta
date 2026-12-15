# Local compensation benchmarks to incite households to commit to forest conservation commitment around Masoala National Park (Madagascar)

R code and processed, anonymised data for the analysis of household willingness to accept (WTA) monthly compensation for a conditional commitment to stop damaging and clearing the forest in and around Masoala National Park (Mahalevona valley, six villages, 408 analysed households). WTA was elicited with a double-bounded dichotomous choice question, followed by an open-ended question and a question on confidence in the answers.

This archive accompanies the manuscript EC-2026-0217 (Environmental Conservation) and its Appendix S1.

## Structure

```
Scripts/
  Scripts.Rproj            sets the working directory to Scripts/
  01_descriptives.R ... 10_valuation_refusals.R
  data/processed/          analysis datasets and codebook
  results/                 created by the scripts (tables, models, figures)
```

## How to run

1. Open `Scripts.Rproj` in RStudio (all paths are relative to `Scripts/`).
2. All analyses start from the archived dataset `data/processed/df_10-11-2026.xlsx` (or `.csv`).
3. Run `02_analysis.R` before `03_figures.R`.
4. All other scripts (01 and 04 to 10) can be run in any order.

## Script to output mapping

| Script | Manuscript and Appendix S1 outputs | Files written |
|---|---|---|
| `01_descriptives.R` | Table S1 Panel A (village n, head age, education, household size, village Turnbull estimates), Panel B (land by village), Panel C (household characteristics and income); income figures and forest shares in Supplementary Method 7 | `results/table_s1_panel*.csv`, `income_summary.csv` |
| `02_analysis.R` | Table 1 (double-bounded median interval, restricted mean, truncation point, 3.6% mass above it); interval regression (main text, Table S7 "both answers") | `results/turnbull_*.csv`, `res_turnbull.rds`, `model_interval.rds`, `coef_table.*`, `model_fit.csv` |
| `03_figures.R` | Figure 1, Figure 2 | `results/figures/figure1_turnbull_survival.png`, `figure2_wta_regression.png` |
| `04_sensitivity_first_response_bivariate.R` | Table S3 (bid schedule and acceptance); first-answer Turnbull median interval (Table 1, Table S5 Turnbull column); bootstrap shares in Supplementary Method 6; Table S6 (bivariate probit, LR tests) | `results/table1_recomputed.csv` (now Table S3), `turnbull_single_bounded*.csv`, `sensitivity_followup_summary.csv` |
| `05_table_s3_budgets.R` | Table 1 MGA and annual values; Table S8 double-bounded rows (per person values, budgets, acceptance); per-person values in the main text | `results/table_s3_unrounded.csv` (now Table S8), `table_s3_divisor4_unrounded.csv` |
| `06_income_specification.R` | Supplementary Method 7 (income components entered separately, LR test of equal coefficients) | `results/income_specifications_full.csv` |
| `07_confidence_analysis.R` | Supplementary Method 9 and Table S9; restricted mean with lower endpoint and midpoint conventions (Supplementary Method 5) | `results/confidence_distribution.csv`, `open_ended_wta_by_confidence.csv`, `turnbull_sensitivity_confidence.csv` |
| `08_education_isced.R` | ISCED 2011 attainment (Table S1 Panel C, main text); comparison with DHS by gender | `results/education_*.csv` |
| `09_first_response.R` | Table S5 (acceptance and exact 95% CI); Table S7 "first answers only"; Table S8 first-answer rows | `results/first_answer_*.csv`, `model_interval_first_answer.rds` |
| `10_valuation_refusals.R` | Reasons for declining and comparison of decliners (Supplementary Method 4, main text limitations) | `results/refusal_reasons.csv`, `refusal_comparison.csv`, `refusal_by_village.csv` |

Note: some script comments use the table numbers of the first submission (Table 1 and Table 3). Current numbering: the bid table is Table S3 and the budget table is Table S8.

## Data

- `df_10-11-2026.xlsx` / `.csv`: analysis dataset (408 households), used by scripts 01 to 09. The two files have the same content.
- `codebook_income.csv`: definitions of the income variables, with the variable each one replaces from the previous version.
- `valuation_participation.csv`: 448 interviewed households (village, participation status, exclusion reason, head gender, age, education, household size, reasons for declining), used by script 10. It was built by the authors from the raw survey file, which contains names and contact details and is not shared; the code that builds it is therefore not archived. The sample flow in Table S4 (470 households approached, 22 declined the interview, 448 interviewed, 32 declined the valuation question, 8 excluded during cleaning, 408 analysed) comes from the same step.

Main variables in `df_10-11-2026`: `first_bid`, `second_bid` (US$ per household per month, MGA / 4,329); `response_1`, `response_2` (1 = accepts); `wta_oe` (open-ended WTA); `WTA_CONFIDENCE`; `FKT` (village, reference Ankovana); `agri_income_usd`, `forest_income_usd`, `total_income_usd` and their log(1 + x) versions; household, household head and land variables (hectares; `Tanety_Surf` = upland fields).

Households are identified by a code only. The raw survey data are not shared because they contain names, contact details and other information that could identify participants.

## Software

R 4.4.3. Packages (versions from `results/sessionInfo_*.txt`):

| Package | Version |
|---|---|
| readxl | 1.4.5 |
| dplyr | 1.2.1 |
| forcats | 1.0.1 |
| interval | 1.1-1.0 |
| survival | 3.8-3 |
| broom | 1.0.13 |
| ggplot2 | 4.0.3 |
| pbivnorm | 0.6.0 |

Random seeds are set in scripts 04 (bootstrap), 07 and 10 (simulated p-values).

Ethnicity, native status and livelihood shares in Table S1, and the pilot survey in Table S2, come from survey variables that are not in the archived dataset.

## Changes in version 2.1.0

- Follow-up bid corrected for households that rejected an initial offer of MGA 125,000 (MGA 250,000 offered).
- Income variables corrected. In the previous version, income was stored as log(1 + x) for agricultural income (A) and forest income (F), and total income as the sum of the two logs, log[(1 + A)(1 + F)], which is not log(1 + total income). In version 2.1.0, A and F were converted back to US$ (`agri_income_usd`, `forest_income_usd`), total income is A + F (`total_income_usd`), and the model uses `log_total_income` = log(1 + A + F). The forest income share F / (A + F) was added. See `codebook_income.csv`.
- Village name corrected to Tanambao, the name used locally (the previous version used Antanambao).
- New analyses: first-answer estimates and bivariate probit (04, 09), budgets (05), income specifications (06), confidence and open-ended answers (07), ISCED education (08), refusals to answer the valuation question (10), descriptive statistics for Table S1 (01).
- The data preparation step from the previous dataset version is not archived; the archive starts from the corrected dataset.

## License

MIT (see `LICENSE`).
