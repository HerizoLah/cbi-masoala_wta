# 09_first_response.R
# WTA from the first answer only (single-bounded), as a complement to the
# double-bounded estimates of 02_analysis.R:
#   1. acceptance of each initial bid, with exact 95% confidence intervals
#   2. single-bounded log-normal model without covariates (median WTA)
#   3. single-bounded interval regression with the covariates of 02_analysis.R
#   4. side-by-side comparison with the double-bounded regression
#   5. per-person values and budgets for the first-answer median interval
#
# The single-bounded Turnbull estimate and the bivariate probit are in
# 04_sensitivity_first_response_bivariate.R.
#
# First answer only: "yes" means WTA <= bid1 (left-censored at bid1),
# "no" means WTA > bid1 (right-censored at bid1). With a log-normal WTA this
# is a probit on log(bid1), estimated here with survreg so that the
# coefficients are on log WTA, as in 02_analysis.R. Effects are shown as
# 100 * (exp(b) - 1), and for income per 10% increase, 100 * (1.1^b - 1).
#
# Run from the Scripts/ folder.

library(readxl)
library(survival)
library(broom)
library(dplyr)

df <- read_excel("data/processed/df_10-11-2026.xlsx")
stopifnot(all(df$response_1 %in% 0:1), all(df$response_2 %in% 0:1))
cat("Households analysed:", nrow(df), "\n")

hh_size_mean <- mean(df$HH_Size)     # divisor for per-person values
residents    <- 16600                # residents of the Mahalevona valley

# 1. Acceptance of each initial bid ----
acc_tab <- df %>%
  group_by(bid = first_bid) %>%
  summarise(n = n(), yes = sum(response_1), .groups = "drop") %>%
  arrange(bid) %>%
  rowwise() %>%
  mutate(accept_pct = 100 * yes / n,
         ci_low  = 100 * binom.test(yes, n)$conf.int[1],
         ci_high = 100 * binom.test(yes, n)$conf.int[2]) %>%
  ungroup()
print(acc_tab %>% mutate(across(c(bid, accept_pct, ci_low, ci_high), ~ round(.x, 1))))

# 2. Bounds for the first answer ----
df <- df %>%
  mutate(lower_sb = ifelse(response_1 == 1, NA_real_, first_bid),
         upper_sb = ifelse(response_1 == 1, first_bid, NA_real_),
         # double-bounded bounds, as in 02_analysis.R
         lower_db = case_when(response_1 == 1 & response_2 == 1 ~ NA_real_,
                              response_1 == 1 & response_2 == 0 ~ second_bid,
                              response_1 == 0 & response_2 == 1 ~ first_bid,
                              response_1 == 0 & response_2 == 0 ~ second_bid),
         upper_db = case_when(response_1 == 1 & response_2 == 1 ~ second_bid,
                              response_1 == 1 & response_2 == 0 ~ first_bid,
                              response_1 == 0 & response_2 == 1 ~ second_bid,
                              response_1 == 0 & response_2 == 0 ~ NA_real_))

# 3. Single-bounded model without covariates: median WTA ----
m0_sb <- survreg(Surv(lower_sb, upper_sb, type = "interval2") ~ 1,
                 data = df, dist = "lognormal")
m0_db <- survreg(Surv(lower_db, upper_db, type = "interval2") ~ 1,
                 data = df, dist = "lognormal")
med_ci <- function(m) {
  b <- coef(m)[1]; se <- sqrt(vcov(m)[1, 1])
  exp(b + c(median = 0, lo95 = -1.96, hi95 = 1.96) * se)
}
medians <- rbind(single_bounded = c(med_ci(m0_sb), scale = m0_sb$scale),
                 double_bounded = c(med_ci(m0_db), scale = m0_db$scale))
cat("\nMedian WTA from log-normal models without covariates (US$/household/month):\n")
print(round(medians, 2))

# 4. Regressions with the covariates of 02_analysis.R ----
rhs <- ~ log_total_income + Head_Age + Head_Education + Food_Security + HH_Size +
  Rice_Consumption + FKT + Marital_Status + Head_Gender +
  Tanety_Surf + Forest_Surf + IrrRice_Surf + Pasture_surface +
  Pasture_Surf + Fallow_surf

m_sb <- survreg(update(rhs, Surv(lower_sb, upper_sb, type = "interval2") ~ .),
                data = df, dist = "lognormal")
m_db <- survreg(update(rhs, Surv(lower_db, upper_db, type = "interval2") ~ .),
                data = df, dist = "lognormal")
cat("\n--- Single-bounded interval regression ---\n")
print(summary(m_sb))

pct_tab <- function(m, tag) {
  tidy(m, conf.int = TRUE) %>%
    filter(term != "(Intercept)", term != "Log(scale)") %>%
    mutate(inc = term == "log_total_income",
           pct    = 100 * ifelse(inc, 1.1^estimate  - 1, exp(estimate)  - 1),
           pct_lo = 100 * ifelse(inc, 1.1^conf.low  - 1, exp(conf.low)  - 1),
           pct_hi = 100 * ifelse(inc, 1.1^conf.high - 1, exp(conf.high) - 1)) %>%
    select(term, pct, pct_lo, pct_hi, p.value) %>%
    rename_with(~ paste0(.x, "_", tag), -term)
}
compare_tab <- full_join(pct_tab(m_db, "db"), pct_tab(m_sb, "sb"), by = "term")
cat("\nPercent change in median WTA: double-bounded (db) vs first answer only (sb)\n")
print(compare_tab %>% mutate(across(where(is.numeric), ~ round(.x, 3))), width = 200)

fit_stats <- data.frame(
  model  = c("single_bounded", "double_bounded"),
  n      = c(nrow(df), nrow(df)),
  loglik = c(m_sb$loglik[2], m_db$loglik[2]),
  LR_chisq = c(2 * diff(m_sb$loglik), 2 * diff(m_db$loglik)),
  LR_df  = c(length(coef(m_sb)) - 1, length(coef(m_db)) - 1),
  scale  = c(m_sb$scale, m_db$scale)
) %>% mutate(LR_p = pchisq(LR_chisq, LR_df, lower.tail = FALSE))
print(fit_stats)

# 5. Per-person values and budgets, first-answer median interval ----
sb_median_interval <- c(lower = 11.550, upper = 17.325)   # from 04, Part A
budget_tab <- data.frame(
  benchmark    = c("median_interval_lower", "median_interval_upper"),
  household    = sb_median_interval,
  per_person   = sb_median_interval / hh_size_mean,
  budget_month = sb_median_interval / hh_size_mean * residents
) %>% mutate(budget_year = 12 * budget_month)
print(budget_tab %>% mutate(across(where(is.numeric), ~ round(.x, 1))))

# 6. Save outputs ----
if (!dir.exists("results")) dir.create("results", recursive = TRUE)
write.csv(acc_tab,     "results/first_answer_acceptance.csv", row.names = FALSE)
write.csv(medians,     "results/first_answer_medians.csv")
write.csv(compare_tab, "results/first_answer_regression_comparison.csv", row.names = FALSE)
write.csv(fit_stats,   "results/first_answer_model_fit.csv", row.names = FALSE)
write.csv(budget_tab,  "results/first_answer_budgets.csv", row.names = FALSE)
saveRDS(m_sb,          "results/model_interval_first_answer.rds")
writeLines(capture.output(sessionInfo()), "results/sessionInfo_09.txt")
cat("\nOutputs saved in results/\n")
