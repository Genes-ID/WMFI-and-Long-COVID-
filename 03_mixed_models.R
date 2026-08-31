# =====================================================================
# 03_mixed_models.R
# Adjusted linear mixed models of WMFI (cogscore) on vaccine category,
# with a random intercept per participant, by infection / recovery
# status. The never-infected sensitivity model uses plain OLS because
# that subset has one observation per participant.
#
# Unlike the quantile regressions (02), these models also adjust for
# ovrwt_obese.
#
# Input:  novid_covid_combined_clean.rds (from 01_build_cohorts.R)
# Output: lmm_vaccine_results.csv
# =====================================================================

library(dplyr)
library(lme4)
library(lmerTest)

source("Functions.R")

# --- Paths -----------------------------------------------------------
base_dir    <- "/Users/madelinekane/Library/CloudStorage/OneDrive-JohnsHopkins/Priya Duggal/COVID Long"
analyst_dir <- file.path(base_dir, "Analyst Folders", "Madeline", "WMFI Analysis")

combined <- readRDS(file.path(analyst_dir, "novid_covid_combined_clean.rds"))
subs     <- make_subsets(combined)


# --- Models ----------------------------------------------------------

mm_everyone <- run_lmm(subs$everyone)
summary(mm_everyone)

# Never-infected, excluding partially vaccinated: one row per
# participant, so OLS rather than a mixed model; no time-since-infection
# term for this group
lm_noninfected_no_partials <- run_lm(subs$noninfected_no_partials,
                                     include_time = FALSE)
summary(lm_noninfected_no_partials)

mm_infected <- run_lmm(subs$infected)
summary(mm_infected)

mm_recovered_no_partials <- run_lmm(subs$recovered_no_partials)
summary(mm_recovered_no_partials)

mm_lc <- run_lmm(subs$lc)
summary(mm_lc)

mm_lc_omicron <- run_lmm(subs$lc_omicron)
summary(mm_lc_omicron)


# --- Combine vaccine effects and save --------------------------------

lmm_results <- bind_rows(
  extract_vacc_fixef(mm_everyone)                %>% mutate(Group = "All participants"),
  extract_vacc_fixef(lm_noninfected_no_partials) %>% mutate(Group = "Never-infected, no partials (OLS)"),
  extract_vacc_fixef(mm_infected)                %>% mutate(Group = "Infected"),
  extract_vacc_fixef(mm_recovered_no_partials)   %>% mutate(Group = "Recovered-COVID, no partials"),
  extract_vacc_fixef(mm_lc)                      %>% mutate(Group = "Long-COVID"),
  extract_vacc_fixef(mm_lc_omicron)              %>% mutate(Group = "Long-COVID, omicron era")
) %>%
  relocate(Group)

write.csv(lmm_results,
          file = file.path(analyst_dir, "lmm_vaccine_results.csv"),
          row.names = FALSE)
