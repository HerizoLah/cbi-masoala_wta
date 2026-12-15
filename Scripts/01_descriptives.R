# 01_descriptives.R
# Descriptive statistics of the 408 analysed households (Appendix S1 Table S1):
#   Panel A: village sample size, head age, education, household size, and
#            village Turnbull median interval and restricted mean
#   Panel B: land owned per household by land type and village
#   Panel C: household characteristics, proxy income and forest income share
#            (also Supplementary Method 7)
# Ethnicity, native status and livelihood shares in Panels A and C come from
# survey variables that are not in the archived dataset.
#
# Input:  data/processed/df_10-11-2026.xlsx
# Output: results/table_s1_panelA_village.csv, results/table_s1_panelB_land.csv,
#         results/table_s1_panelC_households.csv, results/income_summary.csv
#
# Run from the Scripts/ folder.

library(readxl)
library(dplyr)
library(interval)

df <- read_excel("data/processed/df_10-11-2026.xlsx")
stopifnot(nrow(df) == 408)

# Panel A: village profile and village Turnbull estimates ----
# Same bounds, median and restricted mean as 02_analysis.R. tau is the
# highest bid offered in the full sample (US$ 104.0) for every village.
tau <- max(c(df$first_bid, df$second_bid))

df <- df %>%
  mutate(
    lower_tb = case_when(response_1 == 1 & response_2 == 1 ~ 0,
                         response_1 == 1 & response_2 == 0 ~ second_bid,
                         response_1 == 0 & response_2 == 1 ~ first_bid,
                         response_1 == 0 & response_2 == 0 ~ second_bid),
    upper_tb = case_when(response_1 == 1 & response_2 == 1 ~ second_bid,
                         response_1 == 1 & response_2 == 0 ~ first_bid,
                         response_1 == 0 & response_2 == 1 ~ second_bid,
                         response_1 == 0 & response_2 == 0 ~ Inf)
  )

rmean_upper <- function(R, p, tau) {
  keep  <- is.finite(R) & R < tau
  knots <- c(0, R[keep], tau)
  S_seg <- 1 - c(0, cumsum(p[keep]))
  sum(S_seg * diff(knots))
}

turnbull_summary <- function(L, R) {
  fit <- icfit(L, R)
  Lj  <- fit$intmap[1, ]
  Rj  <- fit$intmap[2, ]
  cdf <- cumsum(fit$pf)
  k   <- which(cdf >= 0.5)[1]
  data.frame(median_lower = Lj[k], median_upper = Rj[k],
             restricted_mean = rmean_upper(Rj, fit$pf, tau))
}

panel_a <- df %>%
  group_by(village = FKT) %>%
  group_modify(~ cbind(
    data.frame(n              = nrow(.x),
               head_age       = mean(.x$Head_Age),
               head_education = mean(.x$Head_Education),
               hh_size        = mean(.x$HH_Size)),
    turnbull_summary(.x$lower_tb, .x$upper_tb))) %>%
  ungroup()

cat("Panel A, village profile and Turnbull estimates (US$/household/month):\n")
print(as.data.frame(mutate(panel_a, across(where(is.numeric), ~ round(.x, 1)))))

# Panel B: land owned per household (hectares) ----
# Means over all households, including those that do not hold the land type,
# and share of households holding it (%).
land_vars <- c("Upland fields"          = "Tanety_Surf",
               "Irrigated rice paddies" = "IrrRice_Surf",
               "Pasture with cloves"    = "Pasture_surface",
               "Pasture without cloves" = "Pasture_Surf",
               "Forest land"            = "Forest_Surf",
               "Fallow land"            = "Fallow_surf")

land_summary <- function(d, label) {
  data.frame(village   = label,
             land_type = names(land_vars),
             mean_ha   = sapply(land_vars, function(v) mean(d[[v]])),
             pct_holding = sapply(land_vars, function(v) 100 * mean(d[[v]] > 0)),
             row.names = NULL)
}

panel_b <- bind_rows(
  lapply(sort(unique(df$FKT)), function(v) land_summary(df[df$FKT == v, ], v)),
  land_summary(df, "All villages")
)

cat("\nPanel B, land owned per household, mean ha (% holding):\n")
print(reshape(panel_b %>%
                mutate(cell = sprintf("%.2f (%.1f%%)", mean_ha, pct_holding)) %>%
                select(village, land_type, cell),
              idvar = "village", timevar = "land_type", direction = "wide"),
      row.names = FALSE)

# Panel C: household characteristics ----
pct_n <- function(x) {
  t <- table(x)
  paste(sprintf("%s %.1f%% (n = %d)", names(t), 100 * as.numeric(t) / length(x),
                as.integer(t)), collapse = "; ")
}
num_summary <- function(x, digits = 2) {
  sprintf("Min = %s, Q1 = %s, Median = %s, Mean = %s (SD = %s), Max = %s",
          round(min(x), digits), round(quantile(x, 0.25, names = FALSE), digits),
          round(median(x), digits), round(mean(x), digits),
          round(sd(x), digits), round(max(x), digits))
}

panel_c <- data.frame(
  variable = c("Sample size", "Head of household (gender)",
               "Gender of the respondent", "Marital status",
               "Household size", "Household size (adults)",
               "Household size (children)", "Food security (months)",
               "Proxy annual income (US$)", "Agricultural income (US$)",
               "Forest income (US$)",
               "Forest income share, household mean (%)",
               "Forest income share of total sample income (%)"),
  value = c(
    sprintf("%d households", nrow(df)),
    pct_n(df$Head_Gender),
    pct_n(df$Interviewee_Gender),
    pct_n(df$Marital_Status),
    num_summary(df$HH_Size),
    num_summary(df$Adult_Count),
    num_summary(df$Children_Count),
    num_summary(df$Food_Security, 1),
    num_summary(df$total_income_usd, 1),
    num_summary(df$agri_income_usd, 1),
    num_summary(df$forest_income_usd, 1),
    sprintf("%.1f (SD = %.1f)", 100 * mean(df$forest_income_share),
            100 * sd(df$forest_income_share)),
    sprintf("%.1f", 100 * mean(df$forest_income_usd) / mean(df$total_income_usd))
  )
)
cat("\nPanel C, household characteristics:\n")
print(panel_c, right = FALSE, row.names = FALSE)
cat("Education (ISCED 2011): see 08_education_isced.R\n")

# Income and forest share (Supplementary Method 7) ----
# forest_income_share is 0 for households without forest income; all
# households have positive total income, so it is never NA here.
stopifnot(all(df$total_income_usd > 0), !any(is.na(df$forest_income_share)))
income_summary <- data.frame(
  statistic = c("households_zero_agri_income", "households_zero_forest_income",
                "min_total_income_usd",
                "forest_share_household_mean_pct", "forest_share_household_sd_pct",
                "forest_share_of_total_sample_income_pct"),
  value = c(sum(df$agri_income_usd < 0.005), sum(df$forest_income_usd < 0.005),
            min(df$total_income_usd),
            100 * mean(df$forest_income_share), 100 * sd(df$forest_income_share),
            100 * mean(df$forest_income_usd) / mean(df$total_income_usd))
)
cat("\nIncome (Supplementary Method 7):\n")
print(transform(income_summary, value = round(value, 1)), row.names = FALSE)

# Save outputs (unrounded) ----
if (!dir.exists("results")) dir.create("results", recursive = TRUE)
write.csv(panel_a, "results/table_s1_panelA_village.csv", row.names = FALSE)
write.csv(panel_b, "results/table_s1_panelB_land.csv", row.names = FALSE)
write.csv(panel_c, "results/table_s1_panelC_households.csv", row.names = FALSE)
write.csv(income_summary, "results/income_summary.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/sessionInfo_01.txt")
cat("\nOutputs saved in results/\n")
