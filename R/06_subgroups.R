# 06_subgroups.R
# Subgroup analyses (long-COVID; education, gender, race): quantile
# regression (25th/50th/75th) and linear mixed model, using the revised
# primary model -- calendar time of infection as a natural spline,
# ns(df = 4), centred at Dec 1, 2021. Same covariates as 02/03, partially
# vaccinated included but not displayed, and the stratifying covariate
# (constant within a stratum) dropped automatically.
#
# The spline knots are fixed at those from the full long-COVID sample, so
# every stratum adjusts for calendar time in the same way. The "Overall"
# rows therefore reproduce the long-COVID results of 02/03 exactly.
#
# Output in output/tables/ (read by 07_subgroup_table.R):
#   lc_vaccine_subgroup_qr_long_calspline.csv
#   lc_vaccine_subgroup_qr_table_calspline.csv   (includes n per vaccine group)
#   lc_vaccine_subgroup_mm_long_calspline.csv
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

# --- Fixed spline basis (knots from the full long-COVID sample) --------
spline_term <- function(covars) {
  d  <- prep_model_data(lc, c(covars, "calendar_time"), quiet = TRUE)$d
  b  <- ns(d$calendar_time, df = 4)
  sprintf("ns(calendar_time, knots = c(%s), Boundary.knots = c(%s))",
          paste(signif(attr(b, "knots"), 15), collapse = ", "),
          paste(signif(attr(b, "Boundary.knots"), 15), collapse = ", "))
}
spl <- list(qr = spline_term(qr_covars), lmm = spline_term(lmm_covars))

# --- Model functions ---------------------------------------------------
fit_qr_spl <- function(d, taus = c(0.25, 0.50, 0.75), R = 1000, seed = 20250814) {
  p   <- prep_model_data(d, c(qr_covars, "calendar_time"))
  rhs <- c(setdiff(p$rhs, "calendar_time"), spl$qr)
  fit <- rq(reformulate(rhs, response = "cogscore"), tau = taus, data = p$d, method = "br")
  set.seed(seed)
  sf  <- summary(fit, se = "boot", cluster = p$d$record_id, R = R)
  N_used <- n_distinct(p$d$record_id); n_obs_used <- nrow(p$d)
  extract_vacc_results(fit, sf) %>% mutate(N = N_used, n_obs = n_obs_used)
}

fit_lmm_spl <- function(d) {
  p   <- prep_model_data(d, c(lmm_covars, "calendar_time"))
  rhs <- c(setdiff(p$rhs, "calendar_time"), spl$lmm, "(1 | record_id)")
  fit <- lmer(reformulate(rhs, response = "cogscore"), data = p$d)
  N_used <- ngrps(fit)[["record_id"]]; n_obs_used <- nobs(fit)
  extract_vacc_fixef(fit) %>% mutate(N = N_used, n_obs = n_obs_used)
}

# --- Run over overall + strata -----------------------------------------
strata <- make_strata(lc)

qr_long <- bind_rows(lapply(strata, function(s) {
  message("QR: ", s$Stratum)
  fit_qr_spl(s$data) %>% mutate(Subgroup = s$Subgroup, Stratum = s$Stratum)
})) %>% relocate(Subgroup, Stratum, N, n_obs)

mm_long <- bind_rows(lapply(strata, function(s) {
  message("MM: ", s$Stratum)
  fit_lmm_spl(s$data) %>% mutate(Subgroup = s$Subgroup, Stratum = s$Stratum)
})) %>% relocate(Subgroup, Stratum, N, n_obs)

ns_tab <- bind_rows(lapply(strata, function(s) {
  vacc_ns(s$data, c(qr_covars, "calendar_time")) %>%
    mutate(Subgroup = s$Subgroup, Stratum = s$Stratum, .before = 1)
})) %>% mutate(across(starts_with("n_"), ~ coalesce(.x, 0L)))

# --- Check: Overall should match 02/03 (model C) ------------------------
cat("\nOverall, boosted (compare with model C: mixed model -2.23; QR 75th -2.76):\n")
print(bind_rows(
  qr_long %>% filter(Subgroup == "Overall", Status == "vacc_cat3_Booster") %>%
    transmute(Model = paste0("QR ", round(Quantile * 100), "th"), Beta, p),
  mm_long %>% filter(Subgroup == "Overall", Status == "vacc_cat3_Booster") %>%
    transmute(Model = "Mixed model", Beta, p)))

# --- Save ---------------------------------------------------------------
qr_table <- qr_long %>%
  mutate(Q = paste0("Q", round(Quantile * 100)),
         est = sprintf("%.2f [%.2f, %.2f]", Beta, Beta - 1.96 * SE, Beta + 1.96 * SE)) %>%
  filter(Status != "vacc_cat1_Partial") %>%
  select(Subgroup, Stratum, N, Status, Q, est) %>%
  pivot_wider(names_from = Q, values_from = est) %>%
  left_join(ns_tab, by = c("Subgroup", "Stratum"))

write.csv(qr_long,  file.path(tables_dir, "lc_vaccine_subgroup_qr_long_calspline.csv"),  row.names = FALSE)
write.csv(qr_table, file.path(tables_dir, "lc_vaccine_subgroup_qr_table_calspline.csv"), row.names = FALSE)
write.csv(mm_long,  file.path(tables_dir, "lc_vaccine_subgroup_mm_long_calspline.csv"),  row.names = FALSE)
message("Done. Now run 07_subgroup_table.R.")
