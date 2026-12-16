# 09_calendar_time_tables.R
# Compact tables for the calendar-time sensitivity models.
# Reads the models saved by 08_calendar_time_models.R (no refitting).
#
# One table per model. Rows = vaccination terms + the terms that differ
# between models (time since infection, variant period, calendar-time spline).
# Columns = QR 25th, QR 50th, QR 75th, mixed model. Cells = estimate (95% CI); p.
#
# Output: printed tables + output/tables/calendar_time_tables.txt
# =====================================================================

source(here::here("R", "00_setup.R"))   # paths, output folders, Functions.R
library(dplyr)
library(tidyr)
library(quantreg)
library(lmerTest)
library(splines)

models <- readRDS(file.path(models_dir, "calendar_time_models.rds"))

# Which terms to show (everything else = adjustment covariates, hidden)
keep <- function(term) grepl("^vacc_cat|^variant|^ns\\(|^date_diff_centered_years", term)

fmt_p <- function(p) case_when(p < 0.001 ~ "p < 0.001",
                               p < 0.01 | (p >= 0.04 & p < 0.06) ~ paste0("p = ", sprintf("%.3f", p)),
                               TRUE      ~ paste0("p = ", sprintf("%.2f", p)))
fmt <- function(b, se, p) sprintf("%.2f (%.2f, %.2f); %s",
                                  b, b - 1.96 * se, b + 1.96 * se, fmt_p(p))

# Readable row labels
pretty_term <- function(term) {
  term %>%
    sub("^vacc_cat1_Partial$", "Partially vaccinated (vs. unvaccinated)", .) %>%
    sub("^vacc_cat2_Full$",    "Fully vaccinated (vs. unvaccinated)", .) %>%
    sub("^vacc_cat3_Booster$", "Boosted (vs. unvaccinated)", .) %>%
    sub("^date_diff_centered_years$", "Time since infection (per year, centred at 84 days)", .) %>%
    sub("^variantalpha$", "Alpha period (vs. Omicron)", .) %>%
    sub("^variantdelta$", "Delta period (vs. Omicron)", .) %>%
    sub("^ns\\(calendar_time, df = 4\\)(\\d)$", "Calendar-time spline basis \\1", .)
}

qr_terms <- function(sf, taus = c(0.25, 0.50, 0.75)) {
  bind_rows(lapply(seq_along(sf), function(i) {
    tau <- sf[[i]]$tau
    if (!round(tau, 2) %in% taus) return(NULL)
    cc <- sf[[i]]$coefficients
    data.frame(term = rownames(cc), col = paste0("QR ", round(tau * 100), "th"),
               est = fmt(cc[, "Value"], cc[, "Std. Error"], cc[, "Pr(>|t|)"]),
               row.names = NULL)
  }))
}
lmm_terms <- function(fit) {
  cc <- coef(summary(fit))
  data.frame(term = rownames(cc), col = "Mixed model",
             est = fmt(cc[, "Estimate"], cc[, "Std. Error"], cc[, "Pr(>|t|)"]),
             row.names = NULL)
}

titles <- c(A_main           = "A. No calendar adjustment (original-submission model)",
            B_variant        = "B. + variant period (categorical)",
            C_spline         = "C. + ns(calendar time of infection, df = 4) = primary analysis",
            D_omicron        = "D. Omicron only, no calendar adjustment",
            E_omicron_spline = "E. Omicron only + ns(calendar time of infection, df = 4)")

old_width <- options(width = 250)   # keep each table on one set of lines
sink(file.path(tables_dir, "calendar_time_tables.txt"), split = TRUE)
for (m in names(models)) {
  mod <- models[[m]]
  tab <- bind_rows(qr_terms(mod$qr_summary), lmm_terms(mod$lmm)) %>%
    filter(keep(term)) %>%
    mutate(order = match(term, unique(term)), Term = pretty_term(term)) %>%
    select(order, Term, col, est) %>%
    pivot_wider(names_from = col, values_from = est) %>%
    arrange(order) %>% select(-order)

  cat("\n\n", strrep("=", 70), "\n", titles[[m]], "\n",
      strrep("=", 70), "\n", sep = "")
  print(as.data.frame(tab), row.names = FALSE, right = FALSE)
}
sink()
options(old_width)
