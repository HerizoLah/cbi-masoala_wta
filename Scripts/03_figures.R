# 03_figures.R
# Figure 1: Turnbull survival function, median interval and restricted mean
# Figure 2: % change in median WTA from the interval regression
# Reads the outputs of 02_analysis.R (run it first, from the Scripts/ folder).

library(ggplot2)
library(dplyr)

turnbull_tab <- read.csv("results/turnbull_intervals.csv")
key          <- read.csv("results/turnbull_key_results.csv")
coef_tab     <- readRDS("results/coef_table.rds")

get_key <- function(s) key$value[key$statistic == s]
med_low <- get_key("median_lower")
med_up  <- get_key("median_upper")
tau     <- get_key("tau")
rmean   <- get_key("restricted_mean")

# Figure 1. Turnbull survival function ----
x_max <- ceiling(tau / 10) * 10 + 10

# Shaded areas: intervals where the Turnbull estimate does not identify the
# location of the mass
rect_df <- turnbull_tab %>%
  mutate(xmin = L,
         xmax = ifelse(is.finite(R), R, x_max),
         ymin = surv,
         ymax = surv + mass)

# Step function, mass placed at upper endpoints (same convention as rmean)
fin <- is.finite(turnbull_tab$R)
surv_df <- data.frame(bid = c(0, turnbull_tab$R[fin], x_max),
                      S   = c(1, turnbull_tab$surv[fin],
                              tail(turnbull_tab$surv[fin], 1)))

fig1 <- ggplot() +
  geom_rect(data = rect_df,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "grey60", alpha = 0.35) +
  geom_step(data = surv_df, aes(x = bid, y = S), linewidth = 0.8) +
  geom_vline(xintercept = c(med_low, med_up), linetype = "dashed",
             linewidth = 0.6) +
  geom_vline(xintercept = rmean, linetype = "dotdash", linewidth = 0.7) +
  annotate("segment", x = (med_low + med_up) / 2 + 8,
           xend = (med_low + med_up) / 2, y = 0.92, yend = 0.52,
           arrow = arrow(length = grid::unit(0.18, "cm"))) +
  annotate("text", x = (med_low + med_up) / 2 + 8, y = 0.92, hjust = 0,
           label = sprintf("Median interval: US$%.1f to %.1f", med_low, med_up)) +
  annotate("segment", x = rmean + 12, xend = rmean, y = 0.83, yend = 0.58,
           arrow = arrow(length = grid::unit(0.18, "cm"))) +
  annotate("text", x = rmean + 12, y = 0.83, hjust = 0,
           label = sprintf("Restricted mean (to US$%.1f): US$%.1f", tau, rmean)) +
  scale_x_continuous(limits = c(0, x_max), breaks = seq(0, x_max, 20)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(x = "Monthly offer (US$ per household)",
       y = "Proportion rejecting the offer, S(offer)") +
  theme_bw(base_size = 16) +
  theme(panel.grid.minor = element_blank())

# Figure 2. Percentage change in median WTA ----
coef_tab$color <- ifelse(coef_tab$pct < 0, "red", "blue")   # red = lower WTA

fig2 <- ggplot(coef_tab, aes(x = pct, y = label, color = color)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbar(aes(xmin = pct_lo, xmax = pct_hi), width = 0.25,
                orientation = "y") +
  geom_point(size = 2) +
  geom_text(aes(label = paste0(sprintf("%.1f", pct), "%", sig)),
            vjust = -0.8, size = 4, color = "black") +
  scale_color_identity() +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") +
  labs(x = "% change in median WTA (95% CI)", y = NULL) +
  theme_minimal(base_size = 14) +
  theme(panel.grid.major.y = element_blank(),
        strip.text.y = element_text(angle = 0),
        axis.text.y = element_text(size = 14))

print(fig1)
print(fig2)

# Save ----
if (!dir.exists("results/figures")) dir.create("results/figures", recursive = TRUE)
ggsave("results/figures/figure1_turnbull_survival.png", fig1,
       width = 10, height = 7, dpi = 300)
ggsave("results/figures/figure2_wta_regression.png", fig2,
       width = 10, height = 9, dpi = 300)
cat("Figures saved in results/figures/\n")
