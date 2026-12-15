# 05_table_s8_budgets.R
# Benchmarks, per-person values, budgets and acceptance rates (Appendix S1
# Table S8; MGA and annual values in Table 1), computed from unrounded
# values and rounded only at the end.
#
#   - amounts in US$ per household per month (MGA / 4329)
#   - per person = household benchmark / mean household size (an accounting
#     conversion, not a prediction of individual acceptance)
#   - budget = per-person value x population
#   - acceptance at x = estimated share of households with WTA <= x (Turnbull
#     CDF). Turnbull gives the mass in each interval but not where it lies
#     inside it, so two versions are computed:
#       right:  mass counted once x reaches the upper end of the interval
#               (same convention as the restricted mean in 02_analysis.R)
#       interp: mass spread evenly within the interval

library(readxl)
library(interval)

# 0. Inputs ----
df <- read_excel("data/processed/df_10-11-2026.xlsx")

population <- 16600      # residents of the Mahalevona valley
fx         <- 4329       # MGA per US$
tau        <- max(c(df$first_bid, df$second_bid))   # highest bid offered (US$)
divisor_old <- 4         # rounded household size, for comparison

# 1. Double-bounded intervals (yes = accepts, i.e. WTA <= bid) ----
b1 <- df$first_bid; r1 <- df$response_1
b2 <- df$second_bid; r2 <- df$response_2

lower <- ifelse(r1 == 1 & r2 == 1, 0,
         ifelse(r1 == 1 & r2 == 0, b2,
         ifelse(r1 == 0 & r2 == 1, b1, b2)))
upper <- ifelse(r1 == 1 & r2 == 1, b2,
         ifelse(r1 == 1 & r2 == 0, b1,
         ifelse(r1 == 0 & r2 == 1, b2, Inf)))

# 2. Turnbull estimate ----
fit <- icfit(lower, upper)
L <- fit$intmap[1, ]
R <- fit$intmap[2, ]
p <- fit$pf
cdf <- cumsum(p)

print(data.frame(L = round(L, 1), R = round(R, 1), mass = round(p, 4),
                 cdf = round(cdf, 4)))

# Median interval: first Turnbull interval where the CDF reaches 0.5
k_med   <- which(cdf >= 0.5)[1]
med_low <- L[k_med]
med_up  <- R[k_med]

# Restricted mean, upper-endpoint convention (as in 02_analysis.R)
rmean_upper <- function(R, p, tau) {
  keep  <- is.finite(R) & R < tau
  knots <- c(0, R[keep], tau)
  S_seg <- 1 - c(0, cumsum(p[keep]))
  sum(S_seg * diff(knots))
}
rmean <- rmean_upper(R, p, tau)
cat("Share of mass above tau:", round(sum(p[L >= tau]), 4), "\n")

# 3. Acceptance at a given amount ----
eps <- 1e-8
accept_right <- function(x) sum(p[R <= x + eps])
accept_interp <- function(x) {
  inside <- L < x - eps & R > x + eps & is.finite(R)
  accept_right(x) + sum(p[inside] * (x - L[inside]) / (R[inside] - L[inside]))
}

# 4. Household size ----
hh_size <- mean(df$HH_Size, na.rm = TRUE)
cat("Mean household size:", round(hh_size, 4),
    "| implied households:", round(population / hh_size), "\n\n")

# 5. Table: benchmarks, per-person values, budgets, acceptance ----
bench <- c("Median, lower endpoint" = med_low,
           "Median, upper endpoint" = med_up,
           "Restricted mean"        = rmean)

make_table <- function(divisor) {
  pp <- bench / divisor
  data.frame(
    benchmark          = names(bench),
    hh_month_usd       = unname(bench),
    hh_month_mga       = unname(bench) * fx,
    hh_year_usd        = unname(bench) * 12,
    hh_year_mga        = unname(bench) * 12 * fx,
    divisor            = divisor,
    pp_month_usd       = unname(pp),
    pp_year_usd        = unname(pp) * 12,
    budget_month_usd   = unname(pp) * population,
    budget_year_usd    = unname(pp) * population * 12,
    accept_right       = sapply(bench, accept_right),
    accept_interp      = sapply(bench, accept_interp),
    row.names = NULL
  )
}

tab_new <- make_table(hh_size)       # main: unrounded mean household size
tab_old <- make_table(divisor_old)   # rounded household size, for comparison

# Unrounded values, saved for traceability
if (!dir.exists("results")) dir.create("results", recursive = TRUE)
write.csv(tab_new, "results/table_s8_budgets.csv", row.names = FALSE)
write.csv(tab_old, "results/table_s8_budgets_divisor4.csv", row.names = FALSE)

# Rounded for reporting (rounding applied once, at the end):
# US$ (including budgets) to one decimal, MGA to the nearest thousand
report <- function(t) {
  data.frame(
    benchmark        = t$benchmark,
    hh_month_usd     = round(t$hh_month_usd, 1),
    hh_month_kMGA    = round(t$hh_month_mga / 1000),
    hh_year_usd      = round(t$hh_year_usd, 1),
    hh_year_kMGA     = round(t$hh_year_mga / 1000),
    pp_month_usd     = round(t$pp_month_usd, 1),
    budget_month_usd = round(t$budget_month_usd, 1),
    budget_year_usd  = round(t$budget_year_usd, 1),
    accept_right_pct = round(100 * t$accept_right, 1),
    accept_interp_pct = round(100 * t$accept_interp, 1)
  )
}

cat("=== Table S8, divisor = mean household size (",
    round(hh_size, 2), ") ===\n", sep = "")
print(report(tab_new))
cat("\n=== Same, divisor = 4 (rounded household size) ===\n")
print(report(tab_old))

cat("\nBudget change from divisor 4 to", round(hh_size, 2), ":",
    round(100 * (divisor_old / hh_size - 1), 1), "%\n")
