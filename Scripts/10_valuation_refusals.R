# 10_valuation_refusals.R
# Households that declined the valuation question: reasons, and comparison
# with households that accepted it (all 416) and with the 408 analysed households.
#
# Input:  data/processed/valuation_participation.csv (built by the authors from the non-public raw survey file)
# Output: results/refusal_reasons.csv, results/refusal_comparison.csv,
#         results/refusal_by_village.csv

library(dplyr)

d <- read.csv("data/processed/valuation_participation.csv")
set.seed(20261126)   # for the simulated chi-square p-value

declined <- d %>% filter(participation == "Declined valuation question")
groups <- list(
  "Accepted (all)" = d %>% filter(participation != "Declined valuation question"),
  "Analysed"       = d %>% filter(participation == "Accepted, analysed")
)
cat("Declined:", nrow(declined), "| accepted:", nrow(groups[[1]]),
    "| analysed:", nrow(groups[[2]]), "\n\n")

# 1. Reasons for declining (several reasons possible) ----
reason_cols <- grep("^reason_", names(declined), value = TRUE)
reasons <- data.frame(reason = reason_cols,
                      n = colSums(declined[, reason_cols] == TRUE, na.rm = TRUE),
                      row.names = NULL)
cat("Reasons (households giving a reason, then each reason):\n")
print(reasons)
cat("Households giving more than one reason:",
    sum(rowSums(declined[, c("reason_future_generations", "reason_fear_uncertainty",
                             "reason_custom", "reason_distrust_payment")]) > 1), "\n\n")

# 2. Declined vs accepted / analysed ----
compare <- function(dec, acc, label) {
  fw <- c(sum(dec$head_gender == "Woman"), sum(acc$head_gender == "Woman"))
  ft <- fisher.test(matrix(c(fw[1], nrow(dec) - fw[1], fw[2], nrow(acc) - fw[2]), 2))
  mw <- function(v) wilcox.test(dec[[v]], acc[[v]], exact = FALSE)$p.value
  data.frame(
    comparison = label,
    n_declined = nrow(dec), n_other = nrow(acc),
    female_head_pct_declined = 100 * fw[1] / nrow(dec),
    female_head_pct_other    = 100 * fw[2] / nrow(acc),
    female_head_p_fisher     = ft$p.value,
    hh_size_mean_declined = mean(dec$hh_size), hh_size_mean_other = mean(acc$hh_size),
    hh_size_p_mw = mw("hh_size"),
    head_age_mean_declined = mean(dec$head_age), head_age_mean_other = mean(acc$head_age),
    head_age_p_mw = mw("head_age"),
    education_median_declined = median(dec$head_education_years, na.rm = TRUE),
    education_median_other    = median(acc$head_education_years, na.rm = TRUE),
    education_p_mw = mw("head_education_years")
  )
}
comparison <- bind_rows(lapply(names(groups), function(g) compare(declined, groups[[g]], g)))
print(t(mutate(comparison, across(where(is.numeric), ~ round(.x, 3)))))

# 3. Share declining by village ----
village_table <- function(acc, label) {
  tab <- table(c(declined$village, acc$village),
               c(rep("Declined", nrow(declined)), rep("Other", nrow(acc))))
  test <- chisq.test(tab, simulate.p.value = TRUE, B = 20000)
  cat("\nVillage,", label, ": chi-square with simulated p-value, p =",
      signif(test$p.value, 3), "\n")
  data.frame(comparison = label, village = rownames(tab),
             declined = tab[, "Declined"], other = tab[, "Other"],
             pct_declined = round(100 * tab[, "Declined"] / rowSums(tab), 1),
             p_simulated = test$p.value, row.names = NULL)
}
by_village <- bind_rows(lapply(names(groups), function(g) village_table(groups[[g]], g)))
print(by_village)

# Save outputs ----
if (!dir.exists("results")) dir.create("results", recursive = TRUE)
write.csv(reasons, "results/refusal_reasons.csv", row.names = FALSE)
write.csv(comparison, "results/refusal_comparison.csv", row.names = FALSE)
write.csv(by_village, "results/refusal_by_village.csv", row.names = FALSE)
