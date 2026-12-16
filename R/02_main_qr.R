# 02_main_qr.R
# PRIMARY ANALYSIS (revised): adjusted quantile regressions of WMFI score
# (cogscore) on pre-infection vaccination at the 25th, 50th, and 75th
# percentiles -> Table 2
#
#
# Revision: models restricted to infected participants (infected,
# long-COVID, recovered COVID) are additionally adjusted for calendar time
# of infection with a natural cubic spline, ns(calendar_time, df = 4),
# calendar time = years from December 1, 2021. Never-infected participants
# have no infection date, so the never-infected and all-participant models
# are unchanged.

# Covariates: qr_covars in Functions.R.
# Partially vaccinated participants are included in the models but estimates not 
# displayed in Table 2.

# Input:  analytic_file (set in 00_setup.R; from 01_build_cohorts.R)
# Output: output/tables/qr_vaccine_results_calspline.csv
# =====================================================================

library(dplyr)
library(tidyr)
library(quantreg)
library(splines)

source(here::here("R", "00_setup.R"))   # paths, output folders, Functions.R
stopifnot(exists("add_calendar_time"))   # make sure the current Functions.R loaded

combined <- readRDS(analytic_file)
subs     <- make_subsets(combined)


# --- Fit -----------------------------------------------------------------
qr_results <- bind_rows(
  run_qr(subs$everyone) %>%                       # never-infected have no infection date so no calendar spline
    mutate(Group = "All participants", .before = 1),
  run_qr(add_calendar_time(subs$infected), spline_var = "calendar_time") %>%
    mutate(Group = "Infected", .before = 1),
  run_qr(add_calendar_time(subs$lc), spline_var = "calendar_time") %>%
    mutate(Group = "Long-COVID", .before = 1),
  run_qr(add_calendar_time(subs$recovered), spline_var = "calendar_time") %>%
    mutate(Group = "Recovered COVID", .before = 1),
  run_qr(subs$noninfected, include_time = FALSE) %>%
    mutate(Group = "Never infected", .before = 1)
)

write.csv(qr_results, file.path(tables_dir, "qr_vaccine_results_calspline.csv"), row.names = FALSE)


# --- Print (Table 2 format; partially vaccinated not shown) -------------

fmt_p <- function(p) ifelse(p < 0.001, "p < 0.001",
                     ifelse(p < 0.01 | (p >= 0.04 & p < 0.06), paste0("p = ", sprintf("%.3f", p)), paste0("p = ", sprintf("%.2f", p))))

qr_results %>%
  filter(Status != "vacc_cat1_Partial") %>%
  mutate(Vaccination = recode(Status, vacc_cat2_Full = "Fully vaccinated",
                              vacc_cat3_Booster = "Boosted"),
         Percentile = paste0(round(Quantile * 100), "th"),
         est = sprintf("%.1f (%.1f, %.1f); %s",
                       Beta, Beta - 1.96 * SE, Beta + 1.96 * SE, fmt_p(p))) %>%
  select(Group, Percentile, Vaccination, est) %>%
  pivot_wider(names_from = Group, values_from = est) %>%
  as.data.frame() %>%
  print(row.names = FALSE)

message("Saved: qr_vaccine_results_calspline.csv")
