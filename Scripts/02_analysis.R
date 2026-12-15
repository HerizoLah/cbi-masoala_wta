# 02_analysis.R
# WTA estimates from the double-bounded answers (df_10-11-2026):
#   - Turnbull estimate: median interval and restricted mean
#   - interval-censored log-normal regression
#
# Income enters as log(1 + total income); its effect is shown for a 10%
# increase, 100 * (1.1^b - 1). Other effects: 100 * (exp(b) - 1).
# Open bounds are coded 0 / Inf for icfit and NA for survreg.
# tau (truncation point of the restricted mean) = highest bid offered.
#
# Run from the Scripts/ folder.
# Outputs are saved in results/ and used by 03_figures.R.

library(readxl)
library(interval)
library(survival)
library(broom)
library(dplyr)
library(forcats)

df <- read_excel("data/processed/df_10-11-2026.xlsx")

# 1. Interval bounds (1 = accepts, i.e. WTA <= bid) ----
stopifnot(all(df$response_1 %in% 0:1), all(df$response_2 %in% 0:1))
stopifnot(all(df$second_bid[df$response_1 == 1] < df$first_bid[df$response_1 == 1]))
stopifnot(all(df$second_bid[df$response_1 == 0] > df$first_bid[df$response_1 == 0]))

df <- df %>%
  mutate(
    # Turnbull coding: open bounds as 0 and Inf
    lower_tb = case_when(response_1 == 1 & response_2 == 1 ~ 0,
                         response_1 == 1 & response_2 == 0 ~ second_bid,
                         response_1 == 0 & response_2 == 1 ~ first_bid,
                         response_1 == 0 & response_2 == 0 ~ second_bid),
    upper_tb = case_when(response_1 == 1 & response_2 == 1 ~ second_bid,
                         response_1 == 1 & response_2 == 0 ~ first_bid,
                         response_1 == 0 & response_2 == 1 ~ second_bid,
                         response_1 == 0 & response_2 == 0 ~ Inf),
    # survreg coding: open bounds as NA
    lower_sr = ifelse(lower_tb == 0, NA_real_, lower_tb),
    upper_sr = ifelse(is.infinite(upper_tb), NA_real_, upper_tb)
  )

cat("Households analysed:", nrow(df), "\n")

# 2. Turnbull estimate ----
res_turnbull <- icfit(df$lower_tb, df$upper_tb)

turnbull_tab <- data.frame(
  L    = res_turnbull$intmap[1, ],
  R    = res_turnbull$intmap[2, ],
  mass = res_turnbull$pf
) %>%
  mutate(cdf  = cumsum(mass),
         surv = 1 - cdf)          # share rejecting an offer equal to R
print(turnbull_tab %>% mutate(across(c(L, R), ~ round(.x, 1)),          # US$
                               across(c(mass, cdf, surv), ~ round(.x, 4))))

# Median interval: Turnbull interval in which the CDF reaches 0.5
k_med   <- which(turnbull_tab$cdf >= 0.5)[1]
med_low <- turnbull_tab$L[k_med]
med_up  <- turnbull_tab$R[k_med]

# Restricted mean up to the highest bid offered, with each interval's mass
# placed at its upper endpoint (area under the survival step function)
tau <- max(c(df$first_bid, df$second_bid))
rmean_upper <- function(R, p, tau) {
  keep  <- is.finite(R) & R < tau
  knots <- c(0, R[keep], tau)
  S_seg <- 1 - c(0, cumsum(p[keep]))
  sum(S_seg * diff(knots))
}
rmean <- rmean_upper(turnbull_tab$R, turnbull_tab$mass, tau)
mass_above_tau <- sum(turnbull_tab$mass[turnbull_tab$L >= tau])

turnbull_key <- data.frame(
  statistic = c("median_lower", "median_upper", "tau",
                "restricted_mean", "mass_above_tau"),
  value     = c(med_low, med_up, tau, rmean, mass_above_tau)
)
# Printed with US$ to one decimal and mass above tau as %; saved unrounded
print(transform(turnbull_key, value = ifelse(statistic == "mass_above_tau",
                                             round(100 * value, 1),
                                             round(value, 1))))

# 3. Interval regression (main specification) ----
model_interval <- survreg(
  Surv(lower_sr, upper_sr, type = "interval2") ~
    log_total_income + Head_Age + Head_Education + Food_Security + HH_Size +
    Rice_Consumption + FKT + Marital_Status + Head_Gender +
    Tanety_Surf + Forest_Surf + IrrRice_Surf + Pasture_surface +
    Pasture_Surf + Fallow_surf,
  data = df, dist = "lognormal"
)
print(summary(model_interval))

fit_stats <- data.frame(
  statistic = c("n", "loglik", "loglik_intercept_only", "LR_chisq", "LR_df",
                "LR_p", "AIC", "scale"),
  value = c(nrow(df),
            model_interval$loglik[2], model_interval$loglik[1],
            2 * diff(model_interval$loglik),
            length(coef(model_interval)) - 1,
            pchisq(2 * diff(model_interval$loglik),
                   length(coef(model_interval)) - 1, lower.tail = FALSE),
            AIC(model_interval), model_interval$scale)
)
print(fit_stats)

# 4. Coefficient table (Figure 2 and appendix table) ----
label_map <- c(
  "log_total_income"       = "Total income, per 10% increase",
  "Head_Age"               = "Age of household head, per year",
  "Head_Education"         = "Education of household head, per year of schooling",
  "Head_GenderWoman"       = "Household head is a woman (ref. man)",
  "Marital_StatusMarried"  = "Married (ref. cohabiting)",
  "Marital_StatusDivorced" = "Divorced (ref. cohabiting)",
  "Marital_StatusWidowed"  = "Widowed (ref. cohabiting)",
  "Marital_StatusSingle"   = "Single (ref. cohabiting)",
  "HH_Size"                = "Household size, per person",
  "Food_Security"          = "Food security, per month",
  "Rice_Consumption"       = "Daily rice consumption, per unit",
  "Tanety_Surf"            = "Upland fields",
  "IrrRice_Surf"           = "Irrigated rice paddies",
  "Forest_Surf"            = "Forest land",
  "Pasture_surface"        = "Pasture with cloves",
  "Pasture_Surf"           = "Pasture without cloves",
  "Fallow_surf"            = "Fallow land",
  "FKTAntanambao"          = "Antanambao",
  "FKTFizono"              = "Fizono",
  "FKTMahalevona Nord"     = "Mahalevona Nord",
  "FKTMahalevona Sud"      = "Mahalevona Sud",
  "FKTMasindrano"          = "Masindrano"
)

category_levels <- c("Socio-economic", "Household head",
                     "Land owned, per hectare", "Village (ref. Ankovana)")

coef_tab <- tidy(model_interval, conf.int = TRUE) %>%
  filter(term != "(Intercept)", term != "Log(scale)") %>%
  mutate(
    is_income = term == "log_total_income",
    pct    = 100 * ifelse(is_income, 1.1^estimate  - 1, exp(estimate)  - 1),
    pct_lo = 100 * ifelse(is_income, 1.1^conf.low  - 1, exp(conf.low)  - 1),
    pct_hi = 100 * ifelse(is_income, 1.1^conf.high - 1, exp(conf.high) - 1),
    sig = case_when(p.value < 0.001 ~ "***",
                    p.value < 0.01  ~ "**",
                    p.value < 0.05  ~ "*",
                    TRUE            ~ ""),
    category = case_when(
      grepl("^FKT", term) ~ "Village (ref. Ankovana)",
      grepl("^Head_|^Marital_Status", term) ~ "Household head",
      grepl("surf|surface", term, ignore.case = TRUE) ~ "Land owned, per hectare",
      TRUE ~ "Socio-economic"),
    category = factor(category, levels = category_levels),
    label = recode(term, !!!label_map, .default = term)
  ) %>%
  arrange(category, pct) %>%
  mutate(label = fct_inorder(label))

stopifnot(all(coef_tab$term %in% names(label_map)))   # every term has a label

# 5. Save outputs ----
if (!dir.exists("results")) dir.create("results", recursive = TRUE)

saveRDS(res_turnbull,   "results/res_turnbull.rds")
write.csv(turnbull_tab, "results/turnbull_intervals.csv", row.names = FALSE)
write.csv(turnbull_key, "results/turnbull_key_results.csv", row.names = FALSE)

saveRDS(model_interval, "results/model_interval.rds")
saveRDS(coef_tab,       "results/coef_table.rds")     # keeps label order
write.csv(coef_tab,     "results/coef_table.csv", row.names = FALSE)
write.csv(fit_stats,    "results/model_fit.csv", row.names = FALSE)

writeLines(capture.output(sessionInfo()), "results/sessionInfo_02.txt")
cat("\nOutputs saved in results/\n")
