# 08_calendar_time_models.R
# Calendar-time / infection-period analyses (Reviewer comment on boosted
# participants being infected mostly during Omicron). Each model is fit and
# printed with the full summary() output; 09_calendar_time_tables.R makes
# compact tables from the saved models.
#
# Model C is the revised primary analysis (same as 02/03, long-COVID).
#
# Models (long-COVID; same covariates as Table 2; partials included):
#   A. Original-submission model, no calendar adjustment (reference)
#   B. + variant period (categorical; Omicron = reference)
#   C. + ns(calendar time of infection, df = 4), centred at Dec 1, 2021
#      = revised primary analysis
#   D. Omicron only, no calendar adjustment
#   E. Omicron only, + ns(calendar time, df = 4)
# Each has a quantile regression (25th/50th/75th) and a linear mixed model.
#
# Everything printed is ALSO saved, so results can't be lost:
#   output/tables/calendar_time_models_output.txt  -- all printed output
#   output/models/calendar_time_models.rds         -- all fitted models; reload with readRDS()
# =====================================================================

library(dplyr)
library(tidyr)
library(quantreg)
library(lmerTest)
library(splines)

source(here::here("R", "00_setup.R"))   # paths, output folders, Functions.R
stopifnot(exists("prep_model_data"))   # make sure the current Functions.R loaded

combined <- readRDS(analytic_file)
subs     <- make_subsets(combined)

omicron_start <- as.Date("2021-12-01")
add_calendar <- function(d) {
  d %>% mutate(
    calendar_time = as.numeric(as.Date(infectdt) - omicron_start) / 365.25,  # years from Dec 1, 2021
    variant = factor(variant, levels = c("omicron", "alpha", "delta"))
  )
}
lc         <- add_calendar(subs$lc)
lc_omicron <- add_calendar(subs$lc_omicron)


# --- Fit one QR + one mixed model; return the fitted objects ----------
fit_models <- function(data, add_vars = NULL, spline_var = NULL, spline_df = 4,
                       cc_vars = NULL, taus = c(0.25, 0.50, 0.75),
                       R = 1000, seed = 20250814) {
  out <- list()
  for (type in c("qr", "lmm")) {
    base <- if (type == "qr") qr_covars else lmm_covars
    p    <- prep_model_data(data, c(base, add_vars, spline_var, cc_vars))
    rhs  <- setdiff(p$rhs, c(spline_var, cc_vars))
    if (!is.null(spline_var))
      rhs <- c(rhs, sprintf("ns(%s, df = %d)", spline_var, spline_df))

    if (type == "qr") {
      out$qr <- rq(reformulate(rhs, response = "cogscore"),
                   tau = taus, data = p$d, method = "br")
      set.seed(seed)
      out$qr_summary <- summary(out$qr, se = "boot",
                                cluster = p$d$record_id, R = R)
      out$qr_N <- n_distinct(p$d$record_id)
    } else {
      out$lmm <- lmer(reformulate(c(rhs, "(1 | record_id)"), response = "cogscore"),
                      data = p$d)
      out$lmm_N <- n_distinct(p$d$record_id)
    }
  }
  out
}


# --- Fit all five ------------------------------------------------------
models <- list(
  A_main             = fit_models(lc, cc_vars = "calendar_time"),
  B_variant          = fit_models(lc, add_vars = "variant"),
  C_spline           = fit_models(lc, spline_var = "calendar_time"),
  D_omicron          = fit_models(lc_omicron, cc_vars = "calendar_time"),
  E_omicron_spline   = fit_models(lc_omicron, spline_var = "calendar_time")
)
saveRDS(models, file.path(models_dir, "calendar_time_models.rds"))


# --- Print each model separately (and save the printout) --------------
sink(file.path(tables_dir, "calendar_time_models_output.txt"), split = TRUE)   # prints AND writes to file

titles <- c(A_main           = "A. No calendar adjustment (original-submission model)",
            B_variant        = "B. + variant period (categorical)",
            C_spline         = "C. + ns(calendar time of infection, df = 4) = primary analysis",
            D_omicron        = "D. Omicron only, no calendar adjustment",
            E_omicron_spline = "E. Omicron only + ns(calendar time of infection, df = 4)")

for (m in names(models)) {
  cat("\n\n", strrep("=", 78), "\n", titles[[m]], "\n", strrep("=", 78), "\n", sep = "")

  cat("\n--- Quantile regression (cluster bootstrap SEs, R = 1000) ---\n")
  print(models[[m]]$qr_summary)

  cat("\n--- Linear mixed model ---\n")
  print(summary(models[[m]]$lmm))
}

sink()
message("Saved: calendar_time_models_output.txt and calendar_time_models.rds")
