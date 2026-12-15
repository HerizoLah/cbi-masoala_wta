# 06_income_specification.R
# Does the income result depend on how income enters the WTA model?
# Same model as 02_analysis.R, with three versions of the income term:
#   S0 combined:   log(1 + A) + log(1 + F) as one variable
#   S1 components: log(1 + A) and log(1 + F) as two variables
#   S2 total:      log(1 + A + F)  (main model, as in 02_analysis.R)
# A = agricultural income, F = forest income (US$ per household per year).
# S0 is S1 with equal coefficients for A and F; the LR test checks this.
# Income effects: 100 * (1.1^b - 1), i.e. a 10% increase in (1 + income).
# Other effects: 100 * (exp(b) - 1).
# Run from the Scripts/ folder.

library(readxl)
library(survival)
library(dplyr)

df <- read_excel("data/processed/df_10-11-2026.xlsx")

# 1. Data for the models ----
df <- df %>%
  mutate(
    # Interval-censored WTA (NA = open bound, as required by survreg)
    lower = case_when(response_1 == 1 & response_2 == 1 ~ NA_real_,
                      response_1 == 1 & response_2 == 0 ~ second_bid,
                      response_1 == 0 & response_2 == 1 ~ first_bid,
                      response_1 == 0 & response_2 == 0 ~ second_bid),
    upper = case_when(response_1 == 1 & response_2 == 1 ~ second_bid,
                      response_1 == 1 & response_2 == 0 ~ first_bid,
                      response_1 == 0 & response_2 == 1 ~ second_bid,
                      response_1 == 0 & response_2 == 0 ~ NA_real_),
    # Combined income variable, used only in model S0
    log_prod = log_agri_income + log_forest_income
  )

# 2. Models ----
covs <- "Head_Age + Head_Education + Food_Security + HH_Size +
         Rice_Consumption + FKT + Marital_Status + Head_Gender +
         Tanety_Surf + Forest_Surf + IrrRice_Surf + Pasture_surface +
         Pasture_Surf + Fallow_surf"

fit <- function(income_terms) {
  f <- as.formula(paste("Surv(lower, upper, type = 'interval2') ~",
                        income_terms, "+", covs))
  survreg(f, data = df, dist = "lognormal")
}

m0 <- fit("log_prod")                              # S0 combined
m1 <- fit("log_agri_income + log_forest_income")   # S1 components
m2 <- fit("log_total_income")                      # S2 total (main)

# 3. Test and fit ----
lr <- 2 * (as.numeric(logLik(m1)) - as.numeric(logLik(m0)))
cat("LR test, equal coefficients for agricultural and forest income",
    "(S0 vs S1): LR =", round(lr, 3), ", df = 1, p =",
    signif(pchisq(lr, 1, lower.tail = FALSE), 3), "\n")
cat("AIC  S0:", round(AIC(m0), 1), " S1:", round(AIC(m1), 1),
    " S2:", round(AIC(m2), 1), "\n\n")

# 4. Coefficient tables ----
income_terms <- c("log_prod", "log_agri_income", "log_forest_income",
                  "log_total_income")

coef_table <- function(m, spec) {
  s  <- summary(m)$table
  s  <- s[!rownames(s) %in% c("(Intercept)", "Log(scale)"), , drop = FALSE]
  b  <- s[, "Value"]; se <- s[, "Std. Error"]
  lo <- b - 1.96 * se; hi <- b + 1.96 * se
  is_inc <- rownames(s) %in% income_terms
  pct <- function(x) ifelse(is_inc, 100 * (1.1^x - 1), 100 * (exp(x) - 1))
  data.frame(spec = spec, term = rownames(s),
             estimate = b, se = se, p = s[, "p"],
             pct = pct(b), pct_lo = pct(lo), pct_hi = pct(hi),
             effect = ifelse(is_inc, "% per 10% income increase", "% per unit"),
             row.names = NULL)
}

tab <- bind_rows(coef_table(m0, "S0 combined"),
                 coef_table(m1, "S1 components"),
                 coef_table(m2, "S2 total"))

if (!dir.exists("results")) dir.create("results", recursive = TRUE)
write.csv(tab, "results/income_specifications_full.csv", row.names = FALSE)

# Key terms across the three models
key <- tab %>%
  filter(term %in% c(income_terms, "FKTMasindrano", "FKTMahalevona Sud",
                     "FKTAntanambao", "Tanety_Surf")) %>%
  mutate(across(c(pct, pct_lo, pct_hi), ~ round(.x, 1)), p = signif(p, 2)) %>%
  select(spec, term, pct, pct_lo, pct_hi, p, effect)
print(key, row.names = FALSE)
summary(m2)
