# =====================================================================
# 02_quantile_regressions.R
# Adjusted quantile regressions of WMFI (cogscore) on vaccine category
# at the 25th, 50th, and 75th percentiles, overall and by infection /
# recovery status. Bootstrap SEs clustered on record_id.
#
# Input:  novid_covid_combined_clean.rds (from 01_build_cohorts.R)
# Output: qr_vaccine_results.csv
# =====================================================================

library(dplyr)
library(quantreg)

source('Functions.R')

# --- Paths -----------------------------------------------------------
base_dir    <- "/Users/madelinekane/Library/CloudStorage/OneDrive-JohnsHopkins/Priya Duggal/COVID Long"
analyst_dir <- file.path(base_dir, "Analyst Folders", "Madeline", "WMFI Analysis")

combined <- readRDS(file.path(analyst_dir, "novid_covid_combined_clean.rds"))
subs     <- make_subsets(combined)


# --- Models ----------------------------------------------------------
# include_time = FALSE for the never-infected model only, since time
# since infection is undefined for that group

results_everyone <- run_qr(subs$everyone)
results_noninfecteds <- run_qr(subs$noninfected, include_time = FALSE)
results_infecteds <- run_qr(subs$infected)
results_recovereds <- run_qr(subs$recovered)
results_lc <- run_qr(subs$lc)

print(results_everyone)
print(results_noninfecteds)
print(results_infecteds)
print(results_recovereds)
print(results_lc)


# --- Combine and save ------------------------------------------------

qr_results <- bind_rows(
  results_everyone %>% mutate(Group = "All participants"),
  results_noninfecteds %>% mutate(Group = "Never-infected"),
  results_infecteds %>% mutate(Group = "Infected"),
  results_recovereds %>% mutate(Group = "Recovered-COVID"),
  results_lc %>% mutate(Group = "Long-COVID")
) %>%
  relocate(Group)

write.csv(qr_results,
          file = file.path(analyst_dir, "qr_vaccine_results.csv"),
          row.names = FALSE)
