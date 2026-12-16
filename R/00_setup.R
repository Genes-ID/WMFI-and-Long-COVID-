# 00_setup.R


library(here) # here() = the folder containing wmfi_analysis.Rproj

# --- Data (OneDrive; read only) ---------------------------------------
onedrive_dir  <- "~/Library/CloudStorage/OneDrive-JohnsHopkins/Priya Duggal/COVID Long"
data_dir      <- file.path(onedrive_dir, "Analyst Folders", "Madeline", "WMFI Analysis")
baseline_dir  <- file.path(onedrive_dir, "Summary Files", "COVID Cohort",
                           "Baseline", "October 23, 2023 (baseline)")
novid_dir     <- file.path(onedrive_dir, "Summary Files", "Non-COVID Cohort",
                           "November 10, 2023 (baseline)")
analytic_file <- file.path(data_dir, "novid_covid_combined_clean.rds") # from 01_build_cohorts.R

# --- Outputs (inside the project) -------------------------------------
tables_dir  <- here("output", "tables") 
models_dir  <- here("output", "models")   
figures_dir <- here("figures")

for (d in c(tables_dir, models_dir, figures_dir))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# --- Shared functions -------------------------------------------------
source(here("R", "Functions.R"))
