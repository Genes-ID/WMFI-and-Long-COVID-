# 12_attrition_table.R
# Supplementary table: baseline characteristics of participants with
# long-COVID, overall (analytic sample) and by follow-up status
# (followed vs. not followed, among those with long-COVID established at
# baseline).
#
# Builds the baseline long-COVID population from the baseline summary
# files on OneDrive, then makes the Word table.
#
# Input:  baseline summary files (baseline_dir), international_121924.csv
#         (data_dir), analytic dataset (analytic_file) -- set in 00_setup.R
# Output: output/tables/table_s_attrition.docx
# Footnotes are added by hand in Word.
# =====================================================================

library(dplyr)
library(lubridate)
library(gtsummary)
library(flextable)

source(here::here("R", "00_setup.R"))   # paths, output folders, Functions.R


# --- Read baseline files (one row per person) --------------------------

read_baseline <- function(file, ...) {
  read.csv(file.path(baseline_dir, file)) %>%
    mutate(record_id = as.character(record_id)) %>%
    select(record_id, ...) %>%
    distinct(record_id, .keep_all = TRUE)   # one row per person
}

# --- Cleaning: same recodes as 01_build_cohorts.R ---------------------
clean_vars <- function(df) {
  df %>%
    mutate(
      genderdm = case_when(
        genderdm == 2 ~ 0,
        genderdm %in% c(3, 4, 5, 6, 97, 98) ~ 2,
        TRUE ~ as.numeric(genderdm)
      ),
      genderdm = factor(genderdm, levels = c(0, 1, 2),
                        labels = c("women", "men", "other")),
      
      racesum = factor(racesum, levels = 1:8,
                       labels = c("White", "Black", "East Asian", "South Asian",
                                  "Native American/American Indian or Alaska Native",
                                  "Native Hawaiian or Other Pacific Islander",
                                  "Other", "Multi-race")),
      modified_race = case_when(
        racesum %in% c("Black", "Native Hawaiian or Other Pacific Islander",
                       "Multi-race") ~ "black_pac",
        racesum %in% c("East Asian", "South Asian",
                       "Native American/American Indian or Alaska Native",
                       "Other") ~ "asian_nativ",
        racesum == "White" ~ "white",
        TRUE ~ NA_character_
      ),
      modified_race = factor(modified_race,
                             levels = c("white", "black_pac", "asian_nativ")),
      
      educationdm = case_when(
        educationdm %in% c(1, 2, 3, 4) ~ 1,
        educationdm == 5 ~ 2,
        educationdm == 6 ~ 3,
        educationdm == 7 ~ 4
      ),
      educationdm = factor(educationdm, levels = 1:4,
                           labels = c("hsorless", "somecoll", "college", "post-bach")),
      
      region = factor(region, levels = 1:4,
                      labels = c("Northeast", "South", "Midwest", "West")),
      
      occupation_collapsed = case_when(
        occupationdm == 1 ~ "healthcare_hospital",
        occupationdm == 2 ~ "healthcare_community",
        occupationdm %in% c(3, 19) ~ "long_term_care_home",
        occupationdm == 4 ~ "educator",
        occupationdm %in% c(5, 6) ~ "guard",
        occupationdm %in% c(7, 14) ~ "laborer",
        occupationdm %in% c(8, 9, 10) ~ "hospitality",
        occupationdm %in% c(12, 21) ~ "food",
        occupationdm %in% c(15, 17, 18, 20, 22, 23) ~ "legal_researcher",
        TRUE ~ "other"
      ),
      
      vacc_cat = factor(vaccsts.inf, levels = 0:3,
                        labels = c("Unvaccinated", "Partial", "Full", "Boosted")),
      
      cvd_combined     = if_else(cvd == 1 | chf == 1 | heartatt == 1, 1, 0),
      lungdis_combined = if_else(lungdis == 1 | asthma == 1, 1, 0),
      diab_stroke      = if_else(diabetes == 1 | stroke == 1, 1, 0),
      ovrwt_obese      = case_when(is.na(bmicat) ~ NA_real_,
                                   bmicat %in% 4:6 ~ 1,
                                   TRUE ~ 0),
      
      variant = case_when(
        is.na(infectdt)               ~ NA_character_,
        infectdt <  ymd("2021-02-01") ~ "ancestral",
        infectdt <= ymd("2021-06-30") ~ "alpha",
        infectdt <= ymd("2021-11-30") ~ "delta",
        TRUE                          ~ "omicron"
      )
    )
}

# --- Baseline inputs (everyone, not just people with follow-up) ------

covid_international <- read.csv(file.path(data_dir, "international_121924.csv")) %>%
  mutate(record_id = as.character(record_id))

socdem  <- read_baseline("socdem_102323.csv",
                         genderdm, survage, racesum, educationdm, region, occupationdm)
comorb  <- read_baseline("risksum_102323.csv",
                         totcomo, bmicat, diabetes, cvd, heartatt, chf, stroke,
                         lungdis, asthma, ckd, depression, anxiety)
vacc    <- read_baseline("vacchist_102323.csv", vaccsts.inf, need_corr)
covhist <- read_baseline("covhist_102323.csv", infectdt) %>%
  mutate(infectdt = as.Date(parse_date_time(infectdt, orders = c("mdy", "ymd"))))
pop     <- read_baseline("population_102323_REV.csv", fup, long12)
bl_wmfi <- read_baseline("cognition_102323.csv", bl_wmfi = cogscore)

# --- Build the eligible baseline long-COVID population ----------------

covid_bl <- socdem %>%
  left_join(comorb,  by = "record_id") %>%
  left_join(vacc,    by = "record_id") %>%
  left_join(covhist, by = "record_id") %>%
  left_join(pop,     by = "record_id") %>%
  left_join(bl_wmfi, by = "record_id") %>%
  clean_vars()

covid_bl <- covid_bl %>% filter(!record_id %in% covid_international$record_id)

covid_bl <- covid_bl %>% filter(!is.na(variant), variant != "ancestral")

covid_bl <- covid_bl %>% filter(need_corr == 0, !is.na(vaccsts.inf))

covid_lc <- covid_bl %>% filter(long12 == 1)

# --- Analytic sample IDs ----------------------------------------------

analytic_ids <- readRDS(analytic_file) %>%
  filter(infected == 1, long12 == 1) %>%
  distinct(record_id) %>%
  pull(record_id)

# Some analytic participants were classified as long COVID at their first
# follow-up visit (< 12 weeks post-infection at baseline), so baseline long12
# is not 1 for them. They are kept in the "All analytic" column but not in
# the followed vs. not followed comparison.

# --- Groups ----------------------------------------------------------
# long12 == 2 = too early to classify at baseline (< 12 weeks post-infection).
# Analytic participants with long12 == 2 were classified at first follow-up.
# fup == 1 assumed to mean consented to follow-up.

covid_lc <- covid_bl %>%
  filter(long12 == 1 | record_id %in% analytic_ids) %>%
  mutate(
    group = case_when(
      record_id %in% analytic_ids & long12 == 1 ~ "Analytic: long COVID at baseline",
      record_id %in% analytic_ids               ~ "Analytic: classified at follow-up",
      fup == 1                                  ~ "Consented, no follow-up WMFI",
      TRUE                                      ~ "Baseline only"
    ),
    group = factor(group, levels = c("Analytic: long COVID at baseline",
                                     "Analytic: classified at follow-up",
                                     "Consented, no follow-up WMFI",
                                     "Baseline only")),
    followed = factor(if_else(record_id %in% analytic_ids,
                              "Analytic sample", "Not followed"),
                      levels = c("Analytic sample", "Not followed"))
  )

# Like-for-like population: long COVID established at baseline
covid_lc_bl <- covid_lc %>% filter(long12 == 1)


# --- Display labels (models are unaffected) ---------------------------

pretty_labels <- function(df) {
  df %>%
    mutate(
      genderdm = factor(genderdm, levels = c("women", "men", "other"),
                        labels = c("Women", "Men", "Different identity")),
      # All 8 race categories, in Table 1 order and wording
      racesum = factor(as.character(racesum),
                       levels = c("White", "Black", "East Asian", "South Asian",
                                  "Native American/American Indian or Alaska Native",
                                  "Native Hawaiian or Other Pacific Islander",
                                  "Multi-race", "Other"),
                       labels = c("White", "Black", "East Asian", "South Asian",
                                  "Native American/American Indian/Alaska Native",
                                  "Native Hawaiian/Pacific Islander",
                                  "Multiracial", "Other")),
      educationdm = factor(educationdm,
                           levels = c("hsorless", "somecoll", "college", "post-bach"),
                           labels = c("High school or less", "Some college",
                                      "Bachelor's degree", "Any post-graduate studies")),
      occupation_collapsed = factor(occupation_collapsed,
                                    levels = c("healthcare_hospital", "healthcare_community",
                                               "long_term_care_home", "educator", "guard",
                                               "laborer", "hospitality", "food",
                                               "legal_researcher", "other"),
                                    labels = c("Healthcare (hospital)", "Healthcare (community)",
                                               "Long-term care / social services", "Educator",
                                               "Protective services", "Laborer", "Hospitality",
                                               "Food service", "Legal / research", "Other")),
      vacc_cat = factor(vacc_cat, levels = c("Unvaccinated", "Partial", "Full", "Boosted"),
                        labels = c("Unvaccinated", "Partially vaccinated",
                                   "Fully vaccinated", "Boosted")),
      variant = factor(variant, levels = c("alpha", "delta", "omicron"),
                       labels = c("Alpha", "Delta", "Omicron"))
    )
}

tbl_vars <- c("survage", "genderdm", "racesum", "educationdm", "region",
              "occupation_collapsed", "vacc_cat", "variant", "bl_wmfi",
              "cvd_combined", "lungdis_combined", "diab_stroke",
              "ovrwt_obese", "depression", "anxiety")

tbl_labels <- list(survage ~ "Age, years", genderdm ~ "Gender",
                   racesum ~ "Race", educationdm ~ "Education",
                   region ~ "Region", occupation_collapsed ~ "Occupation",
                   vacc_cat ~ "Vaccination status at infection",
                   variant ~ "Variant period of infection",
                   bl_wmfi ~ "Baseline WMFI score",
                   cvd_combined ~ "Cardiovascular disease",
                   lungdis_combined ~ "Chronic lung disease or asthma",
                   diab_stroke ~ "Diabetes or history of stroke",
                   ovrwt_obese ~ "Overweight/obese",
                   depression ~ "Depression",
                   anxiety ~ "Anxiety/other mental health condition")

summ <- function(data, ...) {
  data %>%
    pretty_labels() %>%
    tbl_summary(include = all_of(tbl_vars),
                type = list(bl_wmfi ~ "continuous"),
                label = tbl_labels,
                missing = "no",          # no "Missing" rows
                ...)
}


# --- Build -----------------------------------------------------------

# Column 1: full analytic long-COVID sample (matches Table 1)
tbl_all <- covid_lc %>%
  filter(followed == "Analytic sample") %>%
  summ() %>%
  modify_header(stat_0 = "**All analytic**  \nN = {N}")

# Columns 2-3: long-COVID at baseline, followed vs. not
tbl_cmp <- covid_lc_bl %>%
  summ(by = followed) %>%
  modify_header(stat_1 = "**Followed**  \nN = {n}",
                stat_2 = "**Not followed**  \nN = {n}")

tbl_s <- tbl_merge(
  list(tbl_all, tbl_cmp),
  tab_spanner = c("**Analytic sample**",
                  "**Long-COVID established at baseline**")
) %>%
  modify_table_body(~ dplyr::arrange(.x, factor(variable, levels = tbl_vars))) %>%
  bold_labels() %>%
  modify_caption(paste(
    "**S[X] Table. Baseline characteristics of participants with long-COVID,",
    "overall and by follow-up status.**"
  ))

tbl_s


# --- Export to Word --------------------------------------------------
# Styling below is a placeholder

ft <- tbl_s %>%
  as_flex_table() %>%
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 10, part = "all") %>%
  delete_part(part = "footer") %>%     
  autofit()

save_as_docx(ft, path = file.path(tables_dir, "table_s_attrition.docx"))
