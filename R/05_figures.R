# 05_figures.R
# Main-text figures:
#   Fig 2: observed WMFI scores by group (box plot) -- descriptive, so
#          unchanged from the original submission
#   Fig 3: predicted WMFI distributions and QQ plot, boosted vs.
#          unvaccinated, from the revised primary model: long-COVID quantile
#          regression adjusted for calendar time of infection, ns(df = 4),
#          calendar time = years from Dec 1, 2021 (same model as 02_main_qr.R).
#          Axis labels match the manuscript (Unvaccinated / Boosted).
# (Fig 1, the flow diagram, was made in word. its numbers come from
#  04_fig1_counts.R.)
#
# Output (in figures/):
#   WMFI_boxplot.png
#   QR_WMFI_boost_vs_none_density_calspline.png
#   QR_WMFI_boost_vs_none_QQ_calspline.png
# =====================================================================

library(dplyr)
library(ggplot2)
library(quantreg)
library(splines)

source(here::here("R", "00_setup.R"))   # paths, output folders, Functions.R
plots_dir <- figures_dir                 # set in 00_setup.R
stopifnot(exists("prep_model_data"))

combined <- readRDS(analytic_file)
subs     <- make_subsets(combined)

lc <- subs$lc %>%
  mutate(calendar_time = as.numeric(as.Date(infectdt) - as.Date("2021-12-01")) / 365.25)

# Same participants and covariates as the calendar-adjusted main QR
p   <- prep_model_data(lc, c(qr_covars, "calendar_time"))
rhs <- c(setdiff(p$rhs, "calendar_time"), "ns(calendar_time, df = 4)")
lc_cc <- p$d


# --- Figure helpers (unchanged from the original figure script) ------

# Fine tau grid for prediction; no bootstrap needed for the figure
fit_fine_qr <- function(data, taus = seq(0.05, 0.95, 0.01)) {
  rq(reformulate(rhs, response = "cogscore"), tau = taus, data = data, method = "br")
}

# Mean predicted quantile curve with everyone counterfactually assigned
# to one vaccine category (all other covariates, incl. calendar time, as observed)
mean_pred_quantiles <- function(fit, data, level) {
  nd <- data
  nd$vacc_cat <- factor(level, levels = levels(data$vacc_cat))
  colMeans(predict(fit, newdata = nd), na.rm = TRUE)
}

make_density_df <- function(fit, data, level_a, level_b, label_a, label_b) {
  data.frame(
    WMFI = c(mean_pred_quantiles(fit, data, level_a),
             mean_pred_quantiles(fit, data, level_b)),
    vacc = factor(rep(c(label_a, label_b), each = length(fit$tau)),
                  levels = c(label_a, label_b))
  )
}

plot_density_pair <- function(density_df) {
  ggplot(density_df, aes(x = WMFI, fill = vacc)) +
    geom_density(alpha = 0.35, kernel = "epanechnikov") +
    scale_fill_manual(values = c("#F8766D", "#00BFC4")) +
    labs(x = "Predicted WMFI score", y = "Density", fill = "") +
    theme_minimal(base_size = 10) +
    theme(
      legend.position = c(.97, .97),
      legend.justification = c(1, 1),
      legend.key.size = unit(0.7, "lines"),
      axis.text.x = element_text(size = 10),
      axis.text.y = element_text(size = 10)
    )
}

plot_qq_pair <- function(fit, data, level_x, level_y, xlab, ylab) {
  qq_df <- data.frame(
    x = mean_pred_quantiles(fit, data, level_x),
    y = mean_pred_quantiles(fit, data, level_y)
  )
  ggplot(qq_df, aes(x = x, y = y)) +
    geom_abline(intercept = 0, slope = 1, linetype = 2, linewidth = .4) +
    geom_point(size = 2, alpha = 0.8, colour = "black") +
    labs(x = xlab, y = ylab) +
    theme_minimal(base_size = 10)
}

save_fig <- function(p, filename) {
  ggsave(filename, plot = p, path = plots_dir, width = 3.5, height = 3, dpi = 300)
}


# --- Figure 3: Long-COVID, boosted vs. unvaccinated (calendar-adjusted) --

fit_lc_fine <- fit_fine_qr(lc_cc)

# Sanity check: booster coefficients at the 25th/50th/75th percentiles
# should match model C (approx. -0.7, -1.2, -2.8)
taus_chk <- which(round(fit_lc_fine$tau, 2) %in% c(0.25, 0.50, 0.75))
print(round(coef(fit_lc_fine)["vacc_cat3_Booster", taus_chk], 2))

dens_lc <- make_density_df(
  fit_lc_fine, lc_cc,
  level_a = "0_None",     level_b = "3_Booster",
  label_a = "Unvaccinated", label_b = "Boosted"
)

p_dens_lc <- plot_density_pair(dens_lc)
p_dens_lc
save_fig(p_dens_lc, "QR_WMFI_boost_vs_none_density_calspline.png")

p_qq_lc <- plot_qq_pair(
  fit_lc_fine, lc_cc,
  level_x = "0_None", level_y = "3_Booster",
  xlab = "Predicted WMFI quantiles, unvaccinated",
  ylab = "Predicted WMFI quantiles, boosted"
)
p_qq_lc
save_fig(p_qq_lc, "QR_WMFI_boost_vs_none_QQ_calspline.png")


# --- Figure 2: Box plot of observed WMFI by group ----------------------
# (unchanged from the original submission)

wmfi_df <- bind_rows(
  subs$noninfected %>% transmute(group = "never-infected",  wmfi = cogscore),
  subs$recovered   %>% transmute(group = "recovered-COVID", wmfi = cogscore),
  subs$lc          %>% transmute(group = "long-COVID",      wmfi = cogscore)
) %>%
  filter(!is.na(wmfi)) %>%
  mutate(group = factor(group,
                        levels = c("never-infected", "recovered-COVID",
                                   "long-COVID")))

p_box <- ggplot(wmfi_df, aes(x = group, y = wmfi, fill = group)) +
  geom_boxplot(outlier.colour = "black", outlier.shape = 16,
               outlier.size = 1.5, width = 0.6, alpha = 0.5) +
  stat_summary(fun = mean, geom = "point", shape = 23, fill = "white",
               color = "black", size = 2.2, stroke = 0.7) +
  scale_fill_manual(values = c("#3B82F6", "#10B981", "#F59E0B")) +
  scale_x_discrete(labels = c("never-infected", "recovered-\nCOVID",
                              "long-COVID")) +
  labs(x = NULL, y = "WMFI score") +
  theme_minimal(base_size = 10) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  )

p_box
save_fig(p_box, "WMFI_boxplot.png")
