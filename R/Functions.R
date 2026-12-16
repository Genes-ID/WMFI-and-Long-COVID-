# Functions.R
# Functions for the WMFI analysis 
#
# Contents: covariate lists, analytic subsets, calendar time of infection,
# model fitting (quantile regression, mixed model, linear regression),
# coefficient extraction, and long-COVID subgroup definitions.
#
# The primary analysis adjusts models restricted to infected participants
# for calendar time of infection: run_qr() / run_lmm() with
# spline_var = "calendar_time" (natural spline, df = 4).


# Vaccine-category coefficient names extracted from every model
vacc_terms <- paste0("vacc_cat", c("1_Partial", "2_Full", "3_Booster"))

# Covariates for the quantile regressions (qr_covars) and the linear /
# mixed models (lmm_covars)
qr_covars <- c(
  "genderdm", "survage", "modified_race", "educationdm", "region",
  "diab_stroke", "lungdis_combined", "cvd_combined",
  "depression", "anxiety", "occupation_collapsed"
)
lmm_covars <- c(qr_covars, "ovrwt_obese")


# --- Analytic subsets ------------------------------------------------
# Build every analytic subset from the combined dataset in one place so
# scripts 02-05 can't drift apart on subset definitions.
make_subsets <- function(combined) {

  # For the all-participant model, noninfected participants are assigned
  # t = 0 days since infection, i.e. (0 - 84)/365.25 centered years
  # (approach confirmed with B. Lau)
  everyone <- combined %>%
    mutate(date_diff_centered_years = ifelse(
      noninfected == 1,
      (0 - 84) / 365.25,
      (date_diff - 84) / 365.25
    ))

  noninfected <- everyone %>% filter(noninfected == 1)

  infected <- everyone %>%
    filter(noninfected == 0) %>%
    mutate(recovered = 1L - long12)

  recovered  <- infected %>% filter(recovered == 1)
  lc         <- infected %>% filter(recovered == 0)
  lc_omicron <- lc %>% filter(variant == "omicron")

  # Sensitivity subsets excluding partially vaccinated participants
  noninfected_no_partials <- noninfected %>%
    filter(vacc_cat != "1_Partial") %>% droplevels()

  recovered_no_partials <- recovered %>%
    filter(vacc_cat != "1_Partial") %>% droplevels()

  list(
    everyone    = everyone,
    noninfected = noninfected,
    infected    = infected,
    recovered   = recovered,
    lc          = lc,
    lc_omicron  = lc_omicron,
    noninfected_no_partials = noninfected_no_partials,
    recovered_no_partials   = recovered_no_partials
  )
}


# --- Calendar time of infection --------------------------------------

# Calendar time = years from December 1, 2021 (start of the Omicron period).
# Only defined for infected participants (infectdt).
add_calendar_time <- function(data, origin = as.Date("2021-12-01")) {
  data %>% mutate(
    calendar_time = as.numeric(as.Date(infectdt) - origin) / 365.25
  )
}

# Build the right-hand side: model variables, with spline_var (if given)
# replaced by a natural spline term ns(spline_var, df = spline_df)
spline_rhs <- function(rhs, spline_var = NULL, spline_df = 4) {
  if (is.null(spline_var)) return(rhs)
  c(setdiff(rhs, spline_var), sprintf("ns(%s, df = %d)", spline_var, spline_df))
}


# --- Model data preparation ------------------------------------------

# Restrict to complete cases on the outcome + model variables, then drop
# covariates that are constant in what remains. vacc_cat is always kept.
# Returns list(d = model data, rhs = right-hand-side variable names).
prep_model_data <- function(data, covars, include_time = TRUE, quiet = FALSE) {

  rhs_vars <- c("vacc_cat",
                if (include_time) "date_diff_centered_years",
                covars)

  d <- data %>%
    filter(if_all(all_of(c("cogscore", rhs_vars)), ~ !is.na(.x))) %>%
    droplevels()

  varies <- vapply(rhs_vars,
                   function(v) length(unique(d[[v]])) > 1,
                   logical(1))
  varies["vacc_cat"] <- TRUE

  if (!quiet && any(!varies))
    message("  dropped (constant in subset): ",
            paste(rhs_vars[!varies], collapse = ", "))

  list(d = d, rhs = rhs_vars[varies])
}

# Participants per vaccine group in the model's analytic data (one row,
# columns n_0_None, n_1_Partial, n_2_Full, n_3_Booster)
vacc_ns <- function(data, covars, include_time = TRUE) {
  prep_model_data(data, covars, include_time, quiet = TRUE)$d %>%
    distinct(record_id, vacc_cat) %>%
    count(vacc_cat) %>%
    tidyr::pivot_wider(names_from = vacc_cat, values_from = n,
                       names_prefix = "n_")
}


# --- Quantile regression helpers -------------------------------------

# Pull one coefficient row from an rq summary, returning NAs if the term
# was dropped (e.g., an empty factor level in a subgroup)
get_row <- function(sf, term) {
  cc <- sf$coefficients
  if (term %in% rownames(cc)) {
    cc[term, c("Value", "Std. Error", "Pr(>|t|)")]
  } else {
    c(Value = NA, `Std. Error` = NA, `Pr(>|t|)` = NA)
  }
}

# Extract the vaccine-category coefficients (with 95% CIs) from a fitted
# multi-tau rq model and its bootstrap summary
extract_vacc_results <- function(fit, sum_fit, keep_tau = c(0.25, 0.50, 0.75)) {

  wanted <- which(round(fit$tau, 2) %in% keep_tau)

  results <- do.call(rbind, lapply(wanted, function(i) {
    cc <- t(sapply(vacc_terms, get_row, sf = sum_fit[[i]]))
    data.frame(
      Quantile = fit$tau[i],
      Status   = rownames(cc),
      Beta     = cc[, "Value"],
      SE       = cc[, "Std. Error"],
      p        = cc[, "Pr(>|t|)"],
      row.names = NULL
    )
  }))

  results %>%
    mutate(
      CI_95 = sprintf("[%.3f, %.3f]", Beta - 1.96 * SE, Beta + 1.96 * SE)
    )
}

# Fit one adjusted quantile regression of WMFI (cogscore) on vaccine
# category and extract the vaccine coefficients.
#   include_time : add date_diff_centered_years (TRUE for any model that
#                  includes infected participants)
#   spline_var   : e.g. "calendar_time" to adjust for ns(calendar_time, df = 4)
#                  (requires library(splines); NULL = original model)
run_qr <- function(data,
                   include_time = TRUE,
                   spline_var = NULL,
                   spline_df = 4,
                   taus = c(0.25, 0.50, 0.75),
                   R = 1000,
                   seed = 20250814) {

  p   <- prep_model_data(data, c(qr_covars, spline_var), include_time)
  fml <- reformulate(spline_rhs(p$rhs, spline_var, spline_df), response = "cogscore")

  fit <- rq(fml, tau = taus, data = p$d, method = "br")

  set.seed(seed)
  sum_fit <- summary(fit, se = "boot", cluster = p$d$record_id, R = R)

  # Compute these outside mutate(): the results already have a column
  # named `p` (p-values), which would mask the object `p` inside mutate()
  N_used     <- n_distinct(p$d$record_id)
  n_obs_used <- nrow(p$d)

  extract_vacc_results(fit, sum_fit) %>%
    mutate(N = N_used, n_obs = n_obs_used)
}


# --- Linear / mixed model helpers ------------------------------------

# Fit an adjusted linear mixed model of WMFI on vaccine category with a
# random intercept per participant.
# N used: ngrps(fit)[["record_id"]]
run_lmm <- function(data, include_time = TRUE, spline_var = NULL, spline_df = 4) {

  p   <- prep_model_data(data, c(lmm_covars, spline_var), include_time)
  fml <- reformulate(c(spline_rhs(p$rhs, spline_var, spline_df), "(1 | record_id)"),
                     response = "cogscore")

  lmer(fml, data = p$d)
}

# Plain linear regression version, for subsets with one row per
# participant (a random intercept is not identifiable there)
# N used: nobs(fit)
run_lm <- function(data, include_time = TRUE) {

  p   <- prep_model_data(data, lmm_covars, include_time)
  fml <- reformulate(p$rhs, response = "cogscore")

  lm(fml, data = p$d)
}

# Extract vaccine-category fixed effects (with 95% CIs) from a fitted
# lm or lmerTest model
extract_vacc_fixef <- function(fit) {

  cc <- coef(summary(fit))
  present <- vacc_terms[vacc_terms %in% rownames(cc)]

  data.frame(
    Status = present,
    Beta   = cc[present, "Estimate"],
    SE     = cc[present, "Std. Error"],
    p      = cc[present, "Pr(>|t|)"],
    row.names = NULL
  ) %>%
    mutate(
      CI_95 = sprintf("[%.3f, %.3f]", Beta - 1.96 * SE, Beta + 1.96 * SE)
    )
}


# --- Subgroups (long-COVID) ------------------------------------------

stratifiers <- list(
  postgrad = list(
    label = "Education", src = "educationdm",
    fun = function(d) d$educationdm == "post-bach",
    yes = "Any post-graduate studies", no = "Less than post-graduate"),
  women = list(
    label = "Gender", src = "genderdm",
    fun = function(d) d$genderdm == "women",
    yes = "Women", no = "Men and other genders"),
  white = list(
    label = "Race", src = "modified_race",
    fun = function(d) d$modified_race == "white",
    yes = "White", no = "Races other than white")
)

# Overall + two strata per stratifier. Participants missing the
# stratifying variable fall out of the strata (they are also dropped from
# the overall model, since every stratifier is a model covariate).
make_strata <- function(data) {
  out <- list(list(Subgroup = "Overall", Stratum = "All long-COVID",
                   data = data))
  for (s in stratifiers) {
    flag <- s$fun(data)                       # NA where src is missing
    out <- c(out,
             list(list(Subgroup = s$label, Stratum = s$yes,
                       data = data[which(flag), ])),
             list(list(Subgroup = s$label, Stratum = s$no,
                       data = data[which(!flag), ])))
  }
  out
}
