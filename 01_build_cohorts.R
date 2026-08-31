# NOVID df, COVID df, combine, clean variables, write combined CSV


library(dplyr)
library(tidyr)
library(lubridate)

# --- Paths -----------------------------------------------------------
# All data live outside the repo. Change base_dir to your local copy.
base_dir    <- "/Users/owner/Library/CloudStorage/OneDrive-JohnsHopkins/Priya Duggal/COVID Long"
nc_dir      <- file.path(base_dir, "Summary Files", "Non-COVID Cohort", "November 10, 2023 (baseline)")
covid_dir   <- file.path(base_dir, "Summary Files", "COVID Cohort", "October 23, 2023 (baseline)")
analyst_dir <- file.path(base_dir, "Analyst Folders", "Madeline", "WMFI Analysis")


# --- NOVID cohort ----------------------------------------------------

novid_cog <- read.csv(file.path(nc_dir, "cognition_nc_111023.csv")) %>%
  select(record_id, cogscore)

novid_socdem <- read.csv(file.path(nc_dir, "socdem_nc_111023.csv")) %>%
  select(record_id, gender, survage, racesum, eductn, region, occup)

novid_vacc <- read.csv(file.path(nc_dir, "vacchist_nc_111023.csv")) %>%
  select(record_id, need_corr, vaccsts.td, matches("^vac[1-7]date$"),
         vacctypets, vaccspects)

novid_comorb <- read.csv(file.path(nc_dir, "risksum_nc_111023.csv")) %>%
  select(record_id, comodata, totcomo, overwt, bmicat, diabetes, cvd,
         heartatt, chf, stroke, autoimmune, lungdis, asthma, ckd, cancer,
         depression, anxiety)

novid_international <- read.csv(file.path(analyst_dir, "NOVID_international.csv"))

novid_data <- novid_cog %>%
  left_join(novid_socdem, by = "record_id") %>%
  left_join(novid_vacc,   by = "record_id") %>%
  left_join(comorb, by = "record_id") %>%
  filter(
    !record_id %in% novid_international$record_id,
    !is.na(vaccsts.td),   # drops 205 rows missing vaccine info
    need_corr == 0
  ) %>%
  rename(
    genderdm     = gender,
    occupationdm = occup,
    educationdm  = eductn
  ) %>%
  mutate(
    across(matches("^vac[1-7]date$"), ymd),
    # For NOVIDs, any vaccination is by definition pre-infection
    vacc_cat = factor(vaccsts.td, levels = 0:3,
                      labels = c("0_None", "1_Partial", "2_Full", "3_Booster")),
    # "_2" suffix keeps NOVID ids distinct from COVID ids after bind_rows
    record_id = paste0(record_id, "_2"),
    infected  = 0,
    visit     = 1
  ) %>%
  droplevels()


# --- COVID cohort ----------------------------------------------------

covid_international <- read.csv(file.path(analyst_dir, "international_121924.csv"))

covid_comorb <- read.csv(file.path(covid_dir, "risksum_102323.csv")) %>%
  select(record_id, comodata, totcomo, overwt, bmicat, diabetes, cvd,
         heartatt, chf, stroke, autoimmune, lungdis, asthma, ckd, cancer,
         depression, anxiety)

covid_data <- read.csv(file.path(analyst_dir, "cog_3m_042924.csv")) %>%
  filter(
    need_corr == 0,
    !record_id %in% covid_international$record_id,
    !is.na(vaccsts.inf)
  ) %>%
  select(record_id, cogscore, genderdm, survage, racesum, long12,
         vaccsts.inf, date_diff, educationdm, region, occupationdm,
         matches("^vac[1-7]date$"), infectdt, vacctypets, visit, vaccspects) %>%
  left_join(covid_comorb, by = "record_id") %>%
  mutate(
    # centered at 84 days (12 weeks) post-infection; scripts 02+ redefine
    # this for the "everyone" analysis to include noninfecteds
    date_diff_centered_years = (date_diff - 84) / 365.25,
    infectdt = parse_date_time(infectdt, orders = c("mdy", "ymd")),
    across(matches("^vac[1-7]date$"), mdy),
    vacc_cat = factor(vaccsts.inf, levels = 0:3,
                      labels = c("0_None", "1_Partial", "2_Full", "3_Booster")),
    record_id = as.character(record_id),
    infected  = 1
  ) %>%
  droplevels()


# --- Combine cohorts -------------------------------------------------

combined <- bind_rows(novid_data, covid_data) %>%
  mutate(noninfected = 1 - infected)


# --- Clean demographic variables -------------------------------------

combined <- combined %>%
  mutate(
    # Recode gender: women (originally 2) as reference; all responses other
    # than man/woman collapsed to "other"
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
    racesum = relevel(racesum, ref = "White"),
    
    # Collapsed race variable used in models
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
    
    # Education: collapse to 4 levels, HS-or-less as reference
    educationdm = case_when(
      educationdm %in% c(1, 2, 3, 4) ~ 1,  # completed HS or less, or refused
      educationdm == 5 ~ 2,                # some college / associate's / technical
      educationdm == 6 ~ 3,                # bachelor's
      educationdm == 7 ~ 4                 # post-bachelor's
    ),
    educationdm = factor(educationdm, levels = 1:4,
                         labels = c("hsorless", "somecoll", "college", "post-bach")),
    educationdm = relevel(educationdm, ref = "hsorless"),
    
    region = factor(region, levels = 1:4,
                    labels = c("Northeast", "South", "Midwest", "West")),
    
    occupation_collapsed = case_when(
      occupationdm == 1 ~ "healthcare_hospital",
      occupationdm == 2 ~ "healthcare_community",
      occupationdm %in% c(3, 19) ~ "long_term_care_home",  # nursing home + social service
      occupationdm == 4 ~ "educator",
      occupationdm %in% c(5, 6) ~ "guard",
      occupationdm %in% c(7, 14) ~ "laborer",
      occupationdm %in% c(8, 9, 10) ~ "hospitality",
      occupationdm %in% c(12, 21) ~ "food",
      occupationdm %in% c(15, 17, 18, 20, 22, 23) ~ "legal_researcher",
      TRUE ~ "other"
    )
  )


# --- Combine comorbidity variables -----------------------------------
# NA only when all component variables are NA; note that a row with a mix
# of NA and 0 components can still return NA (any 1 always returns 1)

combined$cvd_combined <- ifelse(
  is.na(combined$cvd) & is.na(combined$chf) & is.na(combined$heartatt), NA,
  ifelse(combined$cvd == 1 | combined$chf == 1 | combined$heartatt == 1, 1, 0)
)

combined$lungdis_combined <- ifelse(
  is.na(combined$lungdis) & is.na(combined$asthma), NA,
  ifelse(combined$lungdis == 1 | combined$asthma == 1, 1, 0)
)

combined$diab_stroke <- ifelse(
  is.na(combined$diabetes) & is.na(combined$stroke), NA,
  ifelse(combined$diabetes == 1 | combined$stroke == 1, 1, 0)
)

combined$ovrwt_obese <- ifelse(
  is.na(combined$bmicat), NA,
  ifelse(combined$bmicat %in% c(4, 5, 6), 1, 0)
)


# --- Variant era and vaccine type ------------------------------------

combined <- combined %>%
  mutate(
    variant = case_when(
      is.na(infectdt)               ~ NA_character_,   # noninfecteds
      infectdt <  ymd("2021-02-01") ~ "ancestral",
      infectdt <= ymd("2021-06-30") ~ "alpha",
      infectdt <= ymd("2021-11-30") ~ "delta",
      TRUE                          ~ "omicron"
    ),
    vacctype_grouped = case_when(
      vacctypets %in% c(1, 2)  ~ "mRNA",
      vacctypets %in% c(3, 4)  ~ "adenoviral",
      vacctypets == 5          ~ "protein subunit",
      vacctypets %in% c(9, 10) ~ "inactivated",
      vacctypets %in% c(6, 7, 8, 11, 12, 13, 14) ~ "other",
      vacctypets %in% c(97, 98) ~ NA_character_,
      is.na(vacctypets)         ~ NA_character_,
      TRUE ~ "other"
    )
  ) %>%
  # Exclude ancestral-era infections; NAs (noninfecteds) are retained
  filter(is.na(variant) | variant != "ancestral")


# --- Write analytic dataset ------------------------------------------

write.csv(combined,
          file = file.path(analyst_dir, "novid_covid_combined_clean.csv"),
          row.names = FALSE)

saveRDS(combined, file.path(analyst_dir, "novid_covid_combined_clean.rds"))
