# 03_main_mm.R
# PRIMARY ANALYSIS (revised): adjusted mean differences in WMFI score
# (cogscore) by pre-infection vaccination -> Table 2
#
#   All participants: linear mixed model (random intercept per participant);
#     never-infected participants assigned t = 0 days since infection.
#   Infected, long-COVID, recovered COVID: linear mixed models with a random
#     intercept per participant (repeated WMFI assessments), adjusted for
#     time since infection and, in the revision, calendar time of infection
#     with ns(calendar_time, df = 4), calendar time = years from Dec 1, 2021.
#   Never infected: ordinary linear regression (only one WMFI assessment per
#     participant, so a random intercept wouldn't make sense). no time
#     since infection or calendar time.
#
# Revision: partially vaccinated participants are now INCLUDED in the
# never-infected and recovered-COVID models, as in all other models (the
# original submission excluded them from these two). The long-COVID
# Omicron-only model moved to 08_calendar_time_models.R (models D/E).
#
# Covariates: lmm_covars in Functions.R.
# Partially vaccinated participants are included in the models; their
# estimates are not displayed in Table 2.
#
#
# Input:  analytic_file (set in 00_setup.R; from 01_build_cohorts.R)
# Output: output/tables/mm_vaccine_results_calspline.csv
# =====================================================================

library(dplyr)
library(tidyr)
library(lmerTest)    # p-values for the mixed models
library(splines)

source(here::here("R", "00_setup.R"))   # paths, output folders, Functions.R
stopifnot(exists("add_calendar_time"))   # make sure the current Functions.R loaded

combined <- readRDS(analytic_file)
subs     <- make_subsets(combined)


# --- Fit -----------------------------------------------------------------
fit_all <- run_lmm(subs$everyone)              # never-infected have no infection date: no calendar spline
fit_inf <- run_lmm(add_calendar_time(subs$infected),  spline_var = "calendar_time")
fit_lc  <- run_lmm(add_calendar_time(subs$lc),        spline_var = "calendar_time")
fit_rec <- run_lmm(add_calendar_time(subs$recovered), spline_var = "calendar_time")
fit_ni  <- run_lm(subs$noninfected, include_time = FALSE)

mm_results <- bind_rows(
  extract_vacc_fixef(fit_all) %>%
    mutate(Group = "All participants", Model = "Linear mixed model",
           N = ngrps(fit_all)[["record_id"]], n_obs = nobs(fit_all), .before = 1),
  extract_vacc_fixef(fit_inf) %>%
    mutate(Group = "Infected", Model = "Linear mixed model",
           N = ngrps(fit_inf)[["record_id"]], n_obs = nobs(fit_inf), .before = 1),
  extract_vacc_fixef(fit_lc) %>%
    mutate(Group = "Long-COVID", Model = "Linear mixed model",
           N = ngrps(fit_lc)[["record_id"]], n_obs = nobs(fit_lc), .before = 1),
  extract_vacc_fixef(fit_rec) %>%
    mutate(Group = "Recovered COVID", Model = "Linear mixed model",
           N = ngrps(fit_rec)[["record_id"]], n_obs = nobs(fit_rec), .before = 1),
  extract_vacc_fixef(fit_ni) %>%
    mutate(Group = "Never infected", Model = "Linear regression",
           N = nobs(fit_ni), n_obs = nobs(fit_ni), .before = 1)
)

write.csv(mm_results, file.path(tables_dir, "mm_vaccine_results_calspline.csv"), row.names = FALSE)


# --- Print (Table 2 format; partially vaccinated not shown) -------------

fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001",
                     ifelse(p < 0.01 | (p >= 0.04 & p < 0.06), paste0("p = ", sprintf("%.3f", p)), paste0("p = ", sprintf("%.2f", p))))

mm_results %>%
  filter(Status != "vacc_cat1_Partial") %>%
  mutate(Vaccination = recode(Status, vacc_cat2_Full = "Fully vaccinated",
                              vacc_cat3_Booster = "Boosted"),
         est = sprintf("%.1f (%.1f, %.1f); %s",
                       Beta, Beta - 1.96 * SE, Beta + 1.96 * SE, fmt_p(p))) %>%
  select(Group, Model, Vaccination, est) %>%
  as.data.frame() %>%
  print(row.names = FALSE)

message("Saved: mm_vaccine_results_calspline.csv")
