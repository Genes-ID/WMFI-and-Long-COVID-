# 11_time_interaction.R
# Vaccination-by-time interaction (Reviewer 2) in the revised primary analysis:
# long-COVID linear mixed model adjusted for calendar time of infection,
# ns(calendar time, df = 4), calendar time = years from Dec 1, 2021.
#
#   M0: main model (with calendar spline), no interaction
#   M1: M0 + vacc_cat x time since infection
# Interaction tested with a likelihood ratio test (both models fit by ML).
#
# Also reports the vaccine difference at 84 days, 6 months, and 12 months
# after infection (estimate, 95% CI, p) from M1.
#
# Output: printed results + output/tables/lc_time_interaction_calspline.txt
# =====================================================================

library(dplyr)
library(lmerTest)
library(splines)

source(here::here("R", "00_setup.R"))   # paths, output folders, Functions.R
stopifnot(exists("prep_model_data"))

combined <- readRDS(analytic_file)
subs     <- make_subsets(combined)

lc <- subs$lc %>%
  mutate(calendar_time = as.numeric(as.Date(infectdt) - as.Date("2021-12-01")) / 365.25)

# Same participants and covariates as the calendar-adjusted main mixed model
p   <- prep_model_data(lc, c(lmm_covars, "calendar_time"))
rhs <- c(setdiff(p$rhs, "calendar_time"), "ns(calendar_time, df = 4)", "(1 | record_id)")

f0 <- reformulate(rhs, response = "cogscore")
f1 <- update(f0, . ~ . + vacc_cat:date_diff_centered_years)

m0 <- lmer(f0, data = p$d, REML = FALSE)
m1 <- lmer(f1, data = p$d, REML = FALSE)

fmt_p <- function(p) ifelse(p < 0.001, "<0.001", ifelse(p < 0.01 | (p >= 0.04 & p < 0.06), sprintf("%.3f", p), sprintf("%.2f", p)))

# Vaccine difference at time t (years since infection), from M1:
#   beta_vacc + beta_interaction * (t - 84/365.25)
lincom <- function(fit, vacc, days) {
  b  <- fixef(fit); V <- as.matrix(vcov(fit))
  ti <- paste0(vacc, ":date_diff_centered_years")
  w  <- setNames(rep(0, length(b)), names(b))
  w[vacc] <- 1
  w[ti]   <- (days - 84) / 365.25
  est <- sum(w * b); se <- sqrt(drop(t(w) %*% V %*% w))
  data.frame(Vaccination = sub("vacc_cat\\d_", "", vacc), Days_after_infection = days,
             Estimate = round(est, 2), CI_low = round(est - 1.96 * se, 2),
             CI_high = round(est + 1.96 * se, 2), p = fmt_p(2 * pnorm(-abs(est / se))))
}

sink(file.path(tables_dir, "lc_time_interaction_calspline.txt"), split = TRUE)

cat("\nLong-COVID mixed model, adjusted for calendar time (ns, df = 4)\n")

cat("\n--- Likelihood ratio test for vaccination x time since infection ---\n")
print(anova(m0, m1))

cat("\n--- Interaction terms (change in vaccine difference per year since infection) ---\n")
cc <- coef(summary(m1))
print(round(cc[grep(":date_diff", rownames(cc)), c("Estimate", "Std. Error", "Pr(>|t|)")], 3))

cat("\n--- Vaccine main effects in M1 (= difference at 84 days after infection) ---\n")
print(round(cc[c("vacc_cat2_Full", "vacc_cat3_Booster"), c("Estimate", "Std. Error", "Pr(>|t|)")], 3))

cat("\n--- Vaccinated vs. unvaccinated difference at selected times (from M1) ---\n")
print(bind_rows(lapply(c("vacc_cat2_Full", "vacc_cat3_Booster"), function(v)
  bind_rows(lapply(c(84, 182, 365), function(d) lincom(m1, v, d))))), row.names = FALSE)

cat("\n--- For comparison: vaccine effects in M0 (no interaction; average over follow-up) ---\n")
c0 <- coef(summary(m0))
print(round(c0[c("vacc_cat2_Full", "vacc_cat3_Booster"), c("Estimate", "Std. Error", "Pr(>|t|)")], 3))

sink()
