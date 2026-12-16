# 10_after_12_weeks.R
# Sensitivity analysis: revised primary (calendar-adjusted) long-COVID models using only
# WMFI assessments taken >= 84 days (12 weeks) after infection.
# Earlier assessments may reflect acute-illness fatigue rather than
# long-COVID, and they are much more common among boosted participants.
#
# Same models as the new main analysis (QR at 25th/50th/75th; linear mixed
# model; Table 2 covariates + ns(calendar time, df = 4); partials included).
#
# Output: printed comparison + output/tables/lc_after12wk_calspline.txt
# =====================================================================

library(dplyr)
library(tidyr)
library(quantreg)
library(lmerTest)
library(splines)

source(here::here("R", "00_setup.R"))   # paths, output folders, Functions.R
stopifnot(exists("prep_model_data"))

combined <- readRDS(analytic_file)
subs     <- make_subsets(combined)

lc <- subs$lc %>%
  mutate(calendar_time = as.numeric(as.Date(infectdt) - as.Date("2021-12-01")) / 365.25)

fit_both <- function(data, taus = c(0.25, 0.50, 0.75), R = 1000, seed = 20250814) {
  out <- list()
  for (type in c("qr", "lmm")) {
    base <- if (type == "qr") qr_covars else lmm_covars
    p    <- prep_model_data(data, c(base, "calendar_time"))
    rhs  <- c(setdiff(p$rhs, "calendar_time"), "ns(calendar_time, df = 4)")
    N_used <- n_distinct(p$d$record_id); n_obs_used <- nrow(p$d)
    if (type == "qr") {
      fit <- rq(reformulate(rhs, response = "cogscore"), tau = taus, data = p$d, method = "br")
      set.seed(seed)
      sf  <- summary(fit, se = "boot", cluster = p$d$record_id, R = R)
      res <- extract_vacc_results(fit, sf) %>%
        mutate(Model = paste0("QR ", round(Quantile * 100), "th")) %>% select(-Quantile)
    } else {
      fit <- lmer(reformulate(c(rhs, "(1 | record_id)"), response = "cogscore"), data = p$d)
      res <- extract_vacc_fixef(fit) %>% mutate(Model = "Mixed model")
    }
    out[[type]] <- res %>% mutate(N = N_used, n_obs = n_obs_used)
  }
  bind_rows(out)
}

message("All assessments (main analysis)")
res_all <- fit_both(lc) %>% mutate(Analysis = "All assessments")

message("Assessments >= 84 days after infection")
lc_84 <- lc %>% filter(date_diff >= 84)
res_84 <- fit_both(lc_84) %>% mutate(Analysis = "Assessments >= 12 weeks")

fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001", ifelse(p < 0.01 | (p >= 0.04 & p < 0.06), paste0("p = ", sprintf("%.3f", p)), paste0("p = ", sprintf("%.2f", p))))

tab <- bind_rows(res_all, res_84) %>%
  filter(Status != "vacc_cat1_Partial") %>%
  mutate(Vaccination = recode(Status, vacc_cat2_Full = "Full", vacc_cat3_Booster = "Booster"),
         est = sprintf("%.2f (%.2f, %.2f); %s", Beta, Beta - 1.96 * SE, Beta + 1.96 * SE, fmt_p(p)),
         Model = factor(Model, levels = c("QR 25th", "QR 50th", "QR 75th", "Mixed model"))) %>%
  select(Model, Vaccination, Analysis, est) %>%
  pivot_wider(names_from = Analysis, values_from = est) %>%
  arrange(Model, Vaccination)


sink(file.path(tables_dir, "lc_after12wk_calspline.txt"), split = TRUE)
old <- options(width = 200)
cat("\nBoosted and fully vaccinated vs. unvaccinated:\n"); print(as.data.frame(tab), row.names = FALSE)
options(old)
sink()
