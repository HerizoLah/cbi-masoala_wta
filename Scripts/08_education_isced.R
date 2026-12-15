# 08_education_isced.R
# Education of the household head (Appendix S1 Table S1, Panel C):
#   - ISCED 2011 attainment levels from years of schooling
#   - attendance categories comparable with the national DHS
#
# Head_Education = years of schooling, converted from the highest class
# reached: primary T1-T5 = 1-5, lower secondary 6e-3e = 6-9,
# upper secondary Seconde-Terminale = 10-12, university = 13 or more.
#
# ISCED 2011 attainment is the highest level completed. Reaching the first
# class of a cycle implies completion of the previous cycle; reaching the
# final class of a cycle (T5, 3e, Terminale) is counted as completing it.
#   0-4 years  ISCED 0  less than primary (no schooling or incomplete primary)
#   5-8 years  ISCED 1  primary completed
#   9-11 years ISCED 2  lower secondary completed
#   12 years   ISCED 3  upper secondary completed
#   13+ years  University attendance (tertiary completion not recorded)
#
# Run from the Scripts/ folder.

library(dplyr)

df <- read.csv("data/processed/df_10-11-2026.csv")

# 1. Checks ----
stopifnot(!any(is.na(df$Head_Education)),
          all(df$Head_Education == round(df$Head_Education)),
          all(df$Head_Education >= 0))
cat("Years of schooling (household head):\n")
print(table(df$Head_Education))

# 2. ISCED 2011 attainment ----
isced_levels <- c("ISCED 0", "ISCED 1", "ISCED 2", "ISCED 3",
                  "University attendance")

df <- df %>%
  mutate(
    ISCED_level = case_when(
      Head_Education <= 4  ~ "ISCED 0",
      Head_Education <= 8  ~ "ISCED 1",
      Head_Education <= 11 ~ "ISCED 2",
      Head_Education == 12 ~ "ISCED 3",
      TRUE                 ~ "University attendance"),
    ISCED_level = factor(ISCED_level, levels = isced_levels, ordered = TRUE),
    # Highest cycle attended, as in the DHS categories
    # (no education, primary, secondary, higher)
    attendance = case_when(
      Head_Education == 0  ~ "No schooling",
      Head_Education <= 5  ~ "Primary",
      Head_Education <= 12 ~ "Secondary",
      TRUE                 ~ "Higher"),
    attendance = factor(attendance,
                        levels = c("No schooling", "Primary",
                                   "Secondary", "Higher"))
  )

# 3. Distributions ----
pct_table <- function(data, var, by = NULL) {
  data %>%
    count(across(all_of(c(by, var)))) %>%
    group_by(across(all_of(by))) %>%
    mutate(percent = 100 * n / sum(n)) %>%
    ungroup()
}

isced_all    <- pct_table(df, "ISCED_level")
isced_gender <- pct_table(df, "ISCED_level", by = "Head_Gender")
attend_gender <- pct_table(df, "attendance", by = "Head_Gender")

# Printed with one decimal; saved unrounded
show <- function(x) print(mutate(x, percent = round(percent, 1)))
cat("\nISCED 2011 attainment, all heads (Table S1, Panel C):\n");   show(isced_all)
cat("\nISCED 2011 attainment by gender of the head:\n");  show(isced_gender)
cat("\nHighest cycle attended by gender (comparison with DHS):\n")
show(attend_gender)

# 4. Save outputs ----
if (!dir.exists("results")) dir.create("results", recursive = TRUE)
write.csv(isced_all,     "results/education_isced.csv", row.names = FALSE)
write.csv(isced_gender,  "results/education_isced_by_gender.csv",
          row.names = FALSE)
write.csv(attend_gender, "results/education_attendance_by_gender.csv",
          row.names = FALSE)
cat("\nOutputs saved in results/\n")
