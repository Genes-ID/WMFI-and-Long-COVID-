# 04_fig1_counts.R
# Fig 1 (participant flow diagram). Reproduces every number in the infected branch of the revised Fig 1.
# Self-contained: reads the baseline summary files and the analytic dataset.
# (The never-infected branch -- 1,136 / 31 / 236 / 900 -- is carried over
#  unchanged from the original Fig 1 and is not recomputed here.)
# =====================================================================

library(dplyr)
library(lubridate)

source(here::here("R", "00_setup.R"))   # paths, output folders, Functions.R
covid_dir   <- baseline_dir   # baseline summary files (OneDrive)
analyst_dir <- data_dir

read_baseline <- function(file, ...) {
  read.csv(file.path(covid_dir, file)) %>%
    mutate(record_id = as.character(record_id)) %>%
    select(record_id, ...) %>%
    distinct(record_id, .keep_all = TRUE) # one row per person
}

# International status was only ascertained among participants in follow-up,
# so the international exclusion is applied AFTER the follow-up step.

# --- Baseline COVID cohort ----------------------------------------------
socdem  <- read_baseline("socdem_102323.csv", genderdm)         
covhist <- read_baseline("covhist_102323.csv", infectdt) %>%
  mutate(infectdt = as.Date(parse_date_time(infectdt, orders = c("mdy", "ymd"))))
vacc    <- read_baseline("vacchist_102323.csv", vaccsts.inf, need_corr)
pop     <- read_baseline("population_102323_REV.csv", long12)  # long-COVID status at baseline
intl    <- read.csv(file.path(analyst_dir, "international_121924.csv")) %>%
  mutate(record_id = as.character(record_id))

bl <- socdem %>%
  left_join(covhist, by = "record_id") %>%
  left_join(vacc,    by = "record_id") %>%
  left_join(pop,     by = "record_id")

step <- function(label, d) { cat(sprintf("%-55s n = %s\n", label, format(nrow(d), big.mark = ","))); d }

cat("\n--- Exclusions (applied in this order) ---\n")
s0 <- step("Previously infected with a baseline survey", bl)
cat(sprintf("%-55s n = %s\n", "   Excluded: ancestral period (infected < 2021-02-01)",
            format(sum(!is.na(s0$infectdt) & s0$infectdt < ymd("2021-02-01")), big.mark = ",")))
cat(sprintf("%-55s n = %s\n", "   Excluded: missing infection date",
            format(sum(is.na(s0$infectdt)), big.mark = ",")))
s1 <- filter(s0, !is.na(infectdt), infectdt >= ymd("2021-02-01"))
cat(sprintf("%-55s n = %s\n", "   Excluded: invalid or missing vaccination data",
            format(sum(!(s1$need_corr == 0 & !is.na(s1$vaccsts.inf)) | is.na(s1$need_corr)), big.mark = ",")))
s2 <- step("Eligible participants",
           filter(s1, need_corr == 0, !is.na(vaccsts.inf)))

# --- Follow-up: from the RAW follow-up file (still contains international) ---
cog_raw <- read.csv(file.path(analyst_dir, "cog_3m_042924.csv")) %>%
  mutate(record_id = as.character(record_id))
fu_ids  <- cog_raw %>% filter(visit > 1, !is.na(cogscore)) %>% distinct(record_id) %>% pull()

s2 <- s2 %>% mutate(has_fu = record_id %in% fu_ids)
cat(sprintf("%-55s n = %s\n", "   Excluded: no follow-up WMFI assessment", format(sum(!s2$has_fu), big.mark = ",")))
cat(sprintf("%-55s n = %s\n", "      of whom long COVID at baseline",
            format(sum(!s2$has_fu & s2$long12 %in% 1), big.mark = ",")))
s3 <- step("Participants with >=1 follow-up WMFI", filter(s2, has_fu))

cat(sprintf("%-55s n = %s\n", "   Excluded: international participants",
            format(sum(s3$record_id %in% intl$record_id), big.mark = ",")))
s4 <- step("Final study population", filter(s3, !record_id %in% intl$record_id))

# --- Check against the analytic dataset -------------------------------------
cb <- readRDS(analytic_file) %>% filter(infected == 1)
analytic_lc  <- cb %>% filter(long12 == 1) %>% distinct(record_id) %>% pull()
analytic_rec <- cb %>% filter(long12 == 0) %>% distinct(record_id) %>% pull()

s4 <- s4 %>% mutate(
  baseline = case_when(long12 == 1 ~ "Classified at baseline", long12 == 0 ~ "Classified at baseline (recovered)",
                       long12 == 2 ~ "Classified at first follow-up", TRUE ~ "Status missing at baseline"),
  analytic = case_when(record_id %in% analytic_lc ~ "Long COVID", record_id %in% analytic_rec ~ "Recovered",
                       TRUE ~ "NOT in analytic dataset"))

cat("\n--- Final population by analytic group and timing of classification ---\n")
print(s4 %>% count(analytic, baseline) %>% as.data.frame(), row.names = FALSE)
cat("\nShould be: Long COVID 1,320 (787 + 533); Recovered 414 (95 + 319); none 'NOT in analytic dataset'.\n")
