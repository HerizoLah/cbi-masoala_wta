# 04_sensitivity_first_response_bivariate.R
# How much the WTA estimates depend on the follow-up question.
#   Part A: single-bounded Turnbull estimate (first answer only), bootstrap CIs
#   Part B: bivariate probit on log WTA (Cameron & Quiggin 1994), with separate
#           mean and scale for each question and a free correlation rho,
#           compared with restricted models by LR tests
# "yes" = the household accepts the amount, i.e. WTA <= bid.

library(dplyr)
library(survival)
library(pbivnorm)   # vectorised bivariate normal CDF

set.seed(20261109)

library(readxl)
df <- read_excel("data/processed/df_10-11-2026.xlsx")

col_bid1  <- "first_bid"    # initial bid (US$)
col_resp1 <- "response_1"   # response to initial bid (1 = yes/accept, 0 = no)
col_bid2  <- "second_bid"   # follow-up bid actually offered (US$)
col_resp2 <- "response_2"   # response to follow-up bid (1 = yes, 0 = no)
bids_in_mga <- FALSE        # bids are already in US$ (MGA / 4329)
fx <- 4329                  # MGA per US$ (only used if bids_in_mga = TRUE)
n_boot <- 2000

d <- df %>%
  transmute(
    bid1  = .data[[col_bid1]],
    resp1 = as.integer(.data[[col_resp1]]),
    bid2  = .data[[col_bid2]],
    resp2 = as.integer(.data[[col_resp2]])
  ) %>%
  filter(!is.na(bid1), !is.na(resp1), !is.na(bid2), !is.na(resp2))

# Sanity checks: follow-up must be lower after "yes", higher after "no"
stopifnot(all(d$resp1 %in% 0:1), all(d$resp2 %in% 0:1))
stopifnot(all(d$bid2[d$resp1 == 1] < d$bid1[d$resp1 == 1]))
stopifnot(all(d$bid2[d$resp1 == 0] > d$bid1[d$resp1 == 0]))
cat("Analysed households:", nrow(d), "\n\n")

# Bid schedule and acceptance (Appendix S1 Table S3)
bid_table <- d %>%
  group_by(bid1 = round(bid1, 1)) %>%
  summarise(
    n            = n(),
    acc_initial  = round(100 * mean(resp1), 1),
    bid_low      = paste(unique(round(bid2[resp1 == 1], 1)), collapse = "/"),
    acc_low_yes  = round(100 * mean(resp2[resp1 == 1]), 1),
    bid_high     = paste(unique(round(bid2[resp1 == 0], 1)), collapse = "/"),
    acc_high_no  = round(100 * mean(resp2[resp1 == 0]), 1),
    .groups = "drop"
  )
print(bid_table)

# Part A: single-bounded Turnbull (first answer only) ----
# With one response per person the data are "current status" data, and the
# Turnbull NPMLE of F(b) = P(WTA <= b) is the weighted isotonic regression
# (pool adjacent violators) of the acceptance rates on the bid levels.

turnbull_sb <- function(bid, resp) {
  tab <- data.frame(bid = bid, resp = resp) %>%
    group_by(bid) %>%
    summarise(n = n(), yes = sum(resp), .groups = "drop") %>%
    arrange(bid)
  # weighted PAVA: F must be non-decreasing in the bid
  blocks <- lapply(seq_len(nrow(tab)), function(i)
    list(idx = i, n = tab$n[i], yes = tab$yes[i]))
  i <- 1
  while (i < length(blocks)) {
    p_i  <- blocks[[i]]$yes / blocks[[i]]$n
    p_i1 <- blocks[[i + 1]]$yes / blocks[[i + 1]]$n
    if (p_i > p_i1) {
      blocks[[i]] <- list(idx = c(blocks[[i]]$idx, blocks[[i + 1]]$idx),
                          n   = blocks[[i]]$n + blocks[[i + 1]]$n,
                          yes = blocks[[i]]$yes + blocks[[i + 1]]$yes)
      blocks[[i + 1]] <- NULL
      if (i > 1) i <- i - 1
    } else {
      i <- i + 1
    }
  }
  tab$F_raw <- tab$yes / tab$n
  tab$F_iso <- NA_real_
  for (b in blocks) tab$F_iso[b$idx] <- b$yes / b$n
  tab
}

# Median interval: F crosses 0.5 between the last bid with F < 0.5 and the
# first bid with F >= 0.5 (open below the lowest bid, open above the highest)
median_interval_sb <- function(tab) {
  k <- which(tab$F_iso >= 0.5)[1]
  if (is.na(k)) return(c(lower = max(tab$bid), upper = Inf))
  lower <- if (k == 1) 0 else tab$bid[k - 1]
  c(lower = lower, upper = tab$bid[k])
}

# Restricted mean up to the highest initial bid (not US$103.95 as in the
# double-bounded estimate), with lower-endpoint, upper-endpoint and midpoint
# conventions within each Turnbull interval
restricted_means_sb <- function(tab) {
  cuts <- c(0, tab$bid)
  F    <- c(0, tab$F_iso)
  mass <- diff(F)                       # probability in (cuts[j], cuts[j+1]]
  lo   <- cuts[-length(cuts)]
  up   <- cuts[-1]
  tau  <- max(tab$bid)
  tail <- 1 - max(F)                    # mass above tau, set to tau
  c(lower_endpoint = sum(mass * lo) + tail * tau,
    midpoint       = sum(mass * (lo + up) / 2) + tail * tau,
    upper_endpoint = sum(mass * up) + tail * tau,
    tau            = tau)
}

sb_tab <- turnbull_sb(d$bid1, d$resp1)
sb_med <- median_interval_sb(sb_tab)
sb_rm  <- restricted_means_sb(sb_tab)

cat("\n--- Single-bounded Turnbull (first response only) ---\n")
print(sb_tab)
cat("Median WTA interval (US$/household/month):",
    sprintf("%.1f - %.1f", sb_med["lower"], sb_med["upper"]), "\n")
print(round(sb_rm, 1))

# Optional cross-check with the interval package used in 02_analysis.R
if (requireNamespace("interval", quietly = TRUE)) {
  L_sb <- ifelse(d$resp1 == 1, 0, d$bid1)
  R_sb <- ifelse(d$resp1 == 1, d$bid1, Inf)
  fit_sb <- interval::icfit(L_sb, R_sb)
  cat("\nCross-check with interval::icfit (single-bounded):\n")
  print(summary(fit_sb))
}

# Bootstrap: resample households, re-estimate F at each bid and the median
# interval. Reports percentile CIs for F(bid) and how often each median
# interval is selected.
boot_F   <- matrix(NA_real_, n_boot, nrow(sb_tab), dimnames = list(NULL, sb_tab$bid))
boot_med <- character(n_boot)
for (b in seq_len(n_boot)) {
  idx <- sample.int(nrow(d), replace = TRUE)
  tb  <- turnbull_sb(d$bid1[idx], d$resp1[idx])
  boot_F[b, match(tb$bid, sb_tab$bid)] <- tb$F_iso
  m   <- median_interval_sb(tb)
  boot_med[b] <- sprintf("%.1f - %.1f", m["lower"], m["upper"])
}
F_ci <- data.frame(
  bid   = sb_tab$bid,
  F_iso = sb_tab$F_iso,
  lo95  = apply(boot_F, 2, quantile, 0.025, na.rm = TRUE),
  hi95  = apply(boot_F, 2, quantile, 0.975, na.rm = TRUE),
  row.names = NULL
)
cat("\nBootstrap 95% CI for P(WTA <= bid), first response only:\n")
print(cbind(bid = round(F_ci$bid, 1), round(F_ci[-1], 3)))
cat("\nBootstrap distribution of the single-bounded median interval:\n")
print(round(100 * prop.table(table(boot_med)), 1))

# Part B: bivariate probit on log WTA ----
# log WTA_j = mu_j + sigma_j * z_j,  (z_1, z_2) ~ BVN(0, 0, 1, 1, rho)
# P(yes_j) = P(WTA_j <= bid_j) = Phi((log bid_j - mu_j) / sigma_j)
# Joint probability for responses q_j = 2*resp_j - 1:
#   Phi2(q1 * a1, q2 * a2, q1 * q2 * rho),  a_j = (log bid_j - mu_j) / sigma_j
# Median WTA_j = exp(mu_j)

lb1 <- log(d$bid1); lb2 <- log(d$bid2)
q1  <- 2 * d$resp1 - 1; q2 <- 2 * d$resp2 - 1

negll_biv <- function(par, model = c("full", "same_mu_sigma")) {
  model <- match.arg(model)
  if (model == "full") {
    mu1 <- par[1]; mu2 <- par[2]
    s1 <- exp(par[3]); s2 <- exp(par[4]); rho <- tanh(par[5])
  } else {                         # same distribution, rho free
    mu1 <- mu2 <- par[1]; s1 <- s2 <- exp(par[2]); rho <- tanh(par[3])
  }
  a1 <- (lb1 - mu1) / s1
  a2 <- (lb2 - mu2) / s2
  p  <- pbivnorm(q1 * a1, q2 * a2, q1 * q2 * rho)
  -sum(log(pmax(p, 1e-300)))
}

# Starting values from single-question probits
st1 <- unname(coef(glm(d$resp1 ~ lb1, family = binomial(link = "probit"))))
st2 <- unname(coef(glm(d$resp2 ~ lb2, family = binomial(link = "probit"))))
start_full <- c(mu1 = -st1[1] / st1[2], mu2 = -st2[1] / st2[2],
                ls1 = log(1 / st1[2]),  ls2 = log(1 / abs(st2[2])),
                arho = 0.5)

fit_full <- optim(start_full, negll_biv, model = "full",
                  method = "BFGS", hessian = TRUE,
                  control = list(maxit = 2000, reltol = 1e-12))
fit_same <- optim(start_full[c("mu1", "ls1", "arho")], negll_biv,
                  model = "same_mu_sigma", method = "BFGS", hessian = TRUE,
                  control = list(maxit = 2000, reltol = 1e-12))

# Standard double-bounded (interval-data) log-normal model, i.e. the same
# WTA drives both answers (rho = 1, mu1 = mu2, sigma1 = sigma2)
d <- d %>% mutate(
  lower = case_when(resp1 == 1 & resp2 == 1 ~ NA_real_,   # WTA <= bid2
                    resp1 == 1 & resp2 == 0 ~ bid2,       # bid2 < WTA <= bid1
                    resp1 == 0 & resp2 == 1 ~ bid1,       # bid1 < WTA <= bid2
                    resp1 == 0 & resp2 == 0 ~ bid2),      # WTA > bid2
  upper = case_when(resp1 == 1 & resp2 == 1 ~ bid2,
                    resp1 == 1 & resp2 == 0 ~ bid1,
                    resp1 == 0 & resp2 == 1 ~ bid2,
                    resp1 == 0 & resp2 == 0 ~ NA_real_)
)
fit_db <- survreg(Surv(lower, upper, type = "interval2") ~ 1,
                  data = d, dist = "lognormal")

# Delta-method CI for a median exp(mu)
med_ci <- function(mu, se) exp(mu + c(est = 0, lo95 = -1.96, hi95 = 1.96) * se)

V_full  <- solve(fit_full$hessian)
se_full <- sqrt(diag(V_full))
rho_hat <- tanh(fit_full$par["arho"])
rho_ci  <- tanh(fit_full$par["arho"] + c(-1.96, 1.96) * se_full["arho"])

cat("\n--- Bivariate probit (log WTA) ---\n")
cat("Convergence codes (0 = OK): full", fit_full$convergence,
    "| same mu/sigma", fit_same$convergence, "\n")
cat("Median WTA, initial question  :",
    round(med_ci(fit_full$par["mu1"], se_full["mu1"]), 1), "\n")
cat("Median WTA, follow-up question:",
    round(med_ci(fit_full$par["mu2"], se_full["mu2"]), 1), "\n")
cat("sigma1, sigma2:", round(exp(fit_full$par[c("ls1", "ls2")]), 3), "\n")
cat("rho:", round(rho_hat, 3), " 95% CI", round(rho_ci, 3), "\n")

se_same <- sqrt(diag(solve(fit_same$hessian)))
cat("Same distribution, rho free: median",
    round(med_ci(fit_same$par["mu1"], se_same["mu1"]), 1),
    " rho", round(tanh(fit_same$par["arho"]), 3), "\n")

se_db <- sqrt(vcov(fit_db)[1, 1])
cat("Double-bounded interval model (rho = 1): median",
    round(med_ci(coef(fit_db)[1], se_db), 1), "\n")

# Likelihood ratio tests
ll_full <- -fit_full$value
ll_same <- -fit_same$value
ll_db   <- as.numeric(logLik(fit_db))
lr <- function(ll_u, ll_r, df) {
  stat <- 2 * (ll_u - ll_r)
  c(LR = stat, df = df, p = pchisq(stat, df, lower.tail = FALSE))
}
cat("\nLR test, mu1 = mu2 and sigma1 = sigma2 (rho free):\n")
print(round(lr(ll_full, ll_same, 2), 4))
cat("LR test, full model vs double-bounded interval model\n",
    "(rho = 1 lies on the boundary, so the chi-square p-value is approximate):\n")
print(round(lr(ll_full, ll_db, 3), 4))

# Save outputs ----
if (!dir.exists("results")) dir.create("results", recursive = TRUE)
write.csv(bid_table, "results/table_s3_bid_acceptance.csv", row.names = FALSE)
write.csv(sb_tab, "results/turnbull_single_bounded.csv", row.names = FALSE)
write.csv(F_ci,   "results/turnbull_single_bounded_bootCI.csv", row.names = FALSE)
write.csv(
  data.frame(
    model  = c("Single-bounded Turnbull (median interval)",
               "Bivariate probit, initial question",
               "Bivariate probit, follow-up question",
               "Bivariate probit, same distribution",
               "Double-bounded interval log-normal"),
    lower_or_est = c(sb_med["lower"],
                     exp(fit_full$par["mu1"]), exp(fit_full$par["mu2"]),
                     exp(fit_same$par["mu1"]), exp(coef(fit_db)[1])),
    upper_or_NA  = c(sb_med["upper"], NA, NA, NA, NA),
    rho          = c(NA, rho_hat, rho_hat, tanh(fit_same$par["arho"]), 1),
    logLik       = c(NA, ll_full, ll_full, ll_same, ll_db)
  ),
  "results/sensitivity_followup_summary.csv", row.names = FALSE
)
writeLines(capture.output(sessionInfo()), "results/sessionInfo_04.txt")
