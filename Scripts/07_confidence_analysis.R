# 07_confidence_analysis.R
# Checks based on the confidence question and the open-ended WTA:
#   1. confidence by village and by response pattern
#   2. open-ended WTA: summary, focal values, agreement with the DBDC interval
#   3. Turnbull estimates by confidence:
#        a) all households
#        b) "very confident" households only
#        c) uncertain acceptances recoded as rejections
# "yes" = the household accepts the amount, i.e. WTA <= bid.
# All amounts in US$ per household per month.

library(readxl)
library(dplyr)

df <- read_excel("data/processed/df_10-11-2026.xlsx")

set.seed(20261110)   # for the simulated Fisher p-values

tau <- round(max(c(df$first_bid, df$second_bid)), 6)   # highest bid offered,
                                                        # truncation point of restricted mean

d <- df %>%
  transmute(
    Id_HH, FKT,
    bid1  = round(first_bid, 6),
    resp1 = as.integer(response_1),
    bid2  = round(second_bid, 6),
    resp2 = as.integer(response_2),
    wta_oe = round(wta_oe, 6),
    confidence = factor(
      case_when(
        grepl("very", WTA_CONFIDENCE, ignore.case = TRUE)       ~ "Very confident",
        grepl("moderately", WTA_CONFIDENCE, ignore.case = TRUE) ~ "Moderately confident",
        grepl("not", WTA_CONFIDENCE, ignore.case = TRUE)        ~ "Not confident enough"
      ),
      levels = c("Very confident", "Moderately confident", "Not confident enough")
    ),
    pattern = paste0(ifelse(resp1 == 1, "yes", "no"), "-",
                     ifelse(resp2 == 1, "yes", "no"))
  )
stopifnot(!any(is.na(d$confidence)))

# DBDC interval (L, R] for each household
dbdc_bounds <- function(bid1, resp1, bid2, resp2) {
  L <- case_when(resp1 == 1 & resp2 == 1 ~ 0,
                 resp1 == 1 & resp2 == 0 ~ bid2,
                 resp1 == 0 & resp2 == 1 ~ bid1,
                 resp1 == 0 & resp2 == 0 ~ bid2)
  R <- case_when(resp1 == 1 & resp2 == 1 ~ bid2,
                 resp1 == 1 & resp2 == 0 ~ bid1,
                 resp1 == 0 & resp2 == 1 ~ bid2,
                 resp1 == 0 & resp2 == 0 ~ Inf)
  data.frame(L = L, R = R)
}
d <- bind_cols(d, dbdc_bounds(d$bid1, d$resp1, d$bid2, d$resp2))

# 1. Distribution of confidence ----
cat("--- Confidence in the WTA answers ---\n")
conf_tab <- d %>% count(confidence) %>% mutate(pct = round(100 * n / sum(n), 1))
print(conf_tab)

cat("\nBy village (row %):\n")
conf_village <- table(d$FKT, d$confidence)
print(round(100 * prop.table(conf_village, 1), 1))
# few uncertain answers: use Fisher's exact test (simulated p-value)
print(fisher.test(conf_village, simulate.p.value = TRUE, B = 1e5))

cat("\nBy response pattern (row %):\n")
conf_pattern <- table(d$pattern, d$confidence)
print(conf_pattern)
print(round(100 * prop.table(conf_pattern, 1), 1))
print(fisher.test(conf_pattern, simulate.p.value = TRUE, B = 1e5))

# 2. Open-ended WTA ----
bid_values <- sort(unique(round(c(d$bid1, d$bid2), 2)))

d <- d %>% mutate(
  oe_is_bid   = round(wta_oe, 2) %in% bid_values,
  oe_in_dbdc  = wta_oe > L & wta_oe <= R,
  oe_position = case_when(wta_oe <= L ~ "below DBDC interval",
                          wta_oe >  R ~ "above DBDC interval",
                          TRUE        ~ "within DBDC interval")
)

cat("\n--- Open-ended WTA (US$/household/month) ---\n")
oe_summary <- d %>%
  group_by(confidence) %>%
  summarise(n = n(),
            mean = mean(wta_oe), median = median(wta_oe),
            q25 = quantile(wta_oe, 0.25), q75 = quantile(wta_oe, 0.75),
            pct_equal_to_a_bid = 100 * mean(oe_is_bid),
            pct_within_dbdc    = 100 * mean(oe_in_dbdc),
            .groups = "drop") %>%
  bind_rows(
    d %>% summarise(confidence = "All", n = n(),
                    mean = mean(wta_oe), median = median(wta_oe),
                    q25 = quantile(wta_oe, 0.25), q75 = quantile(wta_oe, 0.75),
                    pct_equal_to_a_bid = 100 * mean(oe_is_bid),
                    pct_within_dbdc    = 100 * mean(oe_in_dbdc))
  )
print(oe_summary %>% mutate(across(where(is.numeric), ~ round(.x, 1))))

cat("\nDifference in open-ended WTA across confidence groups (Kruskal-Wallis):\n")
print(kruskal.test(wta_oe ~ confidence, data = d))

cat("\nPosition of the open-ended answer relative to the DBDC interval:\n")
print(table(d$oe_position, d$confidence))

cat("\nMost frequent open-ended values:\n")
print(head(sort(table(round(d$wta_oe, 1)), decreasing = TRUE), 10))

# 3. Sensitivity of the Turnbull estimates to confidence ----
# Turnbull (1976) self-consistency algorithm for (L, R] interval data.
# Gives the same NPMLE as interval::icfit, used in 02_analysis.R.
turnbull_em <- function(L, R, tol = 1e-10, maxit = 10000) {
  # innermost intervals: a left endpoint immediately followed by a right endpoint
  ends <- rbind(data.frame(v = L, type = "L"), data.frame(v = R, type = "R"))
  ends <- ends[order(ends$v, ends$type == "L"), ]          # ties: R before L
  k    <- which(ends$type[-nrow(ends)] == "L" & ends$type[-1] == "R")
  q    <- data.frame(lo = ends$v[k], hi = ends$v[k + 1])
  q    <- unique(q)
  A    <- outer(L, q$lo, "<=") & outer(R, q$hi, ">=")      # interval i covers j
  p    <- rep(1 / nrow(q), nrow(q))
  for (it in seq_len(maxit)) {
    w     <- sweep(A, 2, p, "*")
    w     <- w / rowSums(w)
    p_new <- colMeans(w)
    if (max(abs(p_new - p)) < tol) { p <- p_new; break }
    p <- p_new
  }
  q$prob <- p
  q[q$prob > 1e-6, ]
}

summarise_turnbull <- function(tb) {
  cdf   <- cumsum(tb$prob)
  k     <- which(cdf >= 0.5)[1]
  hi_t  <- pmin(tb$hi, tau)          # mass above tau is set to tau
  lo_t  <- pmin(tb$lo, tau)
  c(median_lower   = tb$lo[k],
    median_upper   = tb$hi[k],
    rmean_lower    = sum(tb$prob * lo_t),
    rmean_midpoint = sum(tb$prob * (lo_t + hi_t) / 2),
    rmean_upper    = sum(tb$prob * hi_t),
    share_above_tau = sum(tb$prob[tb$lo >= tau]))
}

# a) all households
tb_all <- turnbull_em(d$L, d$R)

# b) very confident only
d_vc  <- d %>% filter(confidence == "Very confident")
tb_vc <- turnbull_em(d_vc$L, d_vc$R)

# c) recode acceptances from less than very confident households as rejections
#    (analogous to treating uncertain "yes" answers as "no" in WTP studies;
#    here it can only raise WTA, so it gives an upper-side sensitivity).
#    The follow-up bid is kept as actually offered, so a recoded first "yes"
#    is treated as a rejection of bid1 and of the lower bid2.
d_rc <- d %>%
  mutate(uncertain = confidence != "Very confident",
         resp1_rc  = ifelse(uncertain, 0L, resp1),
         resp2_rc  = ifelse(uncertain, 0L, resp2))
b_rc <- with(d_rc, {
  # after recoding, an uncertain household rejected everything it was offered:
  # WTA > max(bid1, bid2)
  L <- ifelse(uncertain, pmax(bid1, bid2), d$L)
  R <- ifelse(uncertain, Inf,              d$R)
  data.frame(L, R)
})
tb_rc <- turnbull_em(b_rc$L, b_rc$R)

sens <- rbind(
  "All households"                  = summarise_turnbull(tb_all),
  "Very confident only"             = summarise_turnbull(tb_vc),
  "Uncertain acceptances recoded"   = summarise_turnbull(tb_rc)
)
sens <- cbind(n = c(nrow(d), nrow(d_vc), nrow(d_rc)), sens)
cat("\n--- Turnbull sensitivity to confidence (US$/household/month) ---\n")
sens_print <- round(sens, 1)                                   # US$, one decimal
sens_print[, "share_above_tau"] <- round(100 * sens[, "share_above_tau"], 1)  # as %
print(sens_print)

cat("\nTurnbull intervals, all households (should match 02_analysis.R):\n")
print(transform(tb_all, lo = round(lo, 1), hi = round(hi, 1), prob = round(prob, 4)))

# Optional cross-check with the interval package
if (requireNamespace("interval", quietly = TRUE)) {
  cat("\nCross-check with interval::icfit (all households):\n")
  print(summary(interval::icfit(d$L, d$R)))
}

# Save outputs ----
if (!dir.exists("results")) dir.create("results", recursive = TRUE)
write.csv(conf_tab,   "results/confidence_distribution.csv", row.names = FALSE)
write.csv(oe_summary, "results/open_ended_wta_by_confidence.csv", row.names = FALSE)
write.csv(data.frame(sample = rownames(sens), sens, row.names = NULL),
          "results/turnbull_sensitivity_confidence.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/sessionInfo_07.txt")
