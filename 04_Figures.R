library(dplyr)
library(ggplot2)
library(quantreg)


source("Functions.R")

# --- Paths -----------------------------------------------------------
base_dir    <- "/Users/madelinekane/Library/CloudStorage/OneDrive-JohnsHopkins/Priya Duggal/COVID Long"
analyst_dir <- file.path(base_dir, "Analyst Folders", "Madeline", "WMFI Analysis")
plots_dir   <- file.path(analyst_dir, "Plots")

combined <- readRDS(file.path(analyst_dir, "novid_covid_combined_clean.rds"))
subs     <- make_subsets(combined)


# --- Figure helpers --------------------------------------------------

# Fit the adjusted QR over a fine tau grid for prediction. No bootstrap
# summary is needed for the figures, so this is fast.
# NOTE: formula must stay in sync with run_qr() in R/functions.R
fit_fine_qr <- function(data, taus = seq(0.05, 0.95, 0.01)) {
  rq(
    cogscore ~ vacc_cat + date_diff_centered_years +
      genderdm + survage + modified_race + educationdm + region +
      diab_stroke + lungdis_combined + cvd_combined +
      depression + anxiety + occupation_collapsed,
    tau = taus, data = data, method = "br"
  )
}

# Mean predicted quantile curve with everyone counterfactually assigned
# to one vaccine category (all other covariates as observed)
mean_pred_quantiles <- function(fit, data, level) {
  nd <- data
  nd$vacc_cat <- factor(level, levels = levels(data$vacc_cat))
  colMeans(predict(fit, newdata = nd), na.rm = TRUE)
}

# Long data frame of two counterfactual curves, for the density plot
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
    labs(x = "Predicted WMFI", y = "Density", fill = "") +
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
  ggsave(filename, plot = p, path = plots_dir,
         width = 3.5, height = 3, dpi = 300)
}


# --- Figure 1: Long-COVID, booster vs. no vaccine --------------------

fit_lc_fine <- fit_fine_qr(subs$lc)

dens_lc <- make_density_df(
  fit_lc_fine, subs$lc,
  level_a = "0_None",    level_b = "3_Booster",
  label_a = "No vaccine", label_b = "Booster"
)

p_dens_lc <- plot_density_pair(dens_lc)
p_dens_lc
save_fig(p_dens_lc, "QR_WMFI_boost_vs_none_density.png")

p_qq_lc <- plot_qq_pair(
  fit_lc_fine, subs$lc,
  level_x = "0_None", level_y = "3_Booster",
  xlab = "No-vaccine predicted quantiles",
  ylab = "Booster predicted quantiles"
)
p_qq_lc
save_fig(p_qq_lc, "QR_WMFI_boost_vs_none_QQ.png")


# --- Figure 2: Boxplot of observed WMFI by group ---------------------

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


# --- Supp Figure 2: Recovered-COVID, booster vs. fully vaccinated ----
# TODO: confirm comparison levels (2_Full vs 3_Booster) and final
# filenames before submission -- this figure was unfinished in the
# original analysis script

fit_recovered_fine <- fit_fine_qr(subs$recovered)

dens_recovered <- make_density_df(
  fit_recovered_fine, subs$recovered,
  level_a = "2_Full",           level_b = "3_Booster",
  label_a = "Fully vaccinated", label_b = "Booster"
)

p_dens_recovered <- plot_density_pair(dens_recovered)
p_dens_recovered
save_fig(p_dens_recovered, "QR_WMFI_recovered_boost_vs_full_density.png")

p_qq_recovered <- plot_qq_pair(
  fit_recovered_fine, subs$recovered,
  level_x = "2_Full", level_y = "3_Booster",
  xlab = "Fully-vaccinated predicted quantiles",
  ylab = "Booster predicted quantiles"
)
p_qq_recovered
save_fig(p_qq_recovered, "QR_WMFI_recovered_boost_vs_full_QQ.png")
