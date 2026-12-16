# 07_subgroup_table.R
# Builds the supplementary subgroup table (long-COVID only) in the same
# layout as main-text Table 2: rows = quantile-regression percentiles and
# the mixed model; columns = overall long-COVID + each subgroup stratum.
#
# Run 06_subgroups.R first.
#
# Input (output/tables/):
#         lc_vaccine_subgroup_qr_long_calspline.csv   (from 06)
#         lc_vaccine_subgroup_qr_table_calspline.csv  (from 06)
#         lc_vaccine_subgroup_mm_long_calspline.csv   (from 06)
# Output: output/tables/S_Table_subgroups_calspline.docx  (formatted Word table, landscape)
#         output/tables/S_Table_subgroups_calspline.csv   (same content, plain text)
# =====================================================================

source(here::here("R", "00_setup.R"))   # paths, output folders, Functions.R
library(dplyr)
library(flextable)   # install.packages(c("flextable", "officer")) if needed
library(officer)

# --- Which analysis? ---------------------------------------------------
#   suffix <- "_calspline"  revised primary model (06_subgroups.R outputs)
#   suffix <- ""            original-submission subgroups without calendar
#                           adjustment (scripts in the v1 release only)
suffix <- "_calspline"
adj_calendar <- suffix == "_calspline"

qr_long <- read.csv(file.path(tables_dir, paste0("lc_vaccine_subgroup_qr_long", suffix, ".csv")))
mm_long <- read.csv(file.path(tables_dir, paste0("lc_vaccine_subgroup_mm_long", suffix, ".csv")))
qr_ns   <- read.csv(file.path(tables_dir, paste0("lc_vaccine_subgroup_qr_table", suffix, ".csv")), check.names = FALSE) %>%
  distinct(Stratum, N, n_0_None, n_1_Partial, n_2_Full, n_3_Booster)

# Column order = order the strata were fit in (Overall first)
strata    <- unique(qr_long$Stratum)
subgroups <- qr_long %>% distinct(Subgroup, Stratum) %>%
  slice(match(strata, Stratum)) %>% pull(Subgroup)
k <- length(strata)


# --- Helpers ---------------------------------------------------------

fmt_est <- function(b, se)
  sprintf("%.1f (%.1f, %.1f)", b, b - 1.96 * se, b + 1.96 * se)

# One row of estimates for a vaccine term, in column order
est_row <- function(df, status, label) {
  v <- df %>% filter(Status == status)
  c(label, fmt_est(v$Beta, v$SE)[match(strata, v$Stratum)])
}
ref_row     <- function() c("Unvaccinated", rep("Ref", k))
section_row <- function(label) c(label, rep("", k))
n_row <- function(col, label)
  c(label, as.character(qr_ns[[col]][match(strata, qr_ns$Stratum)]))

rows  <- list()
type  <- character()          # "section", "subsection", "item" (for styling)
add <- function(r, t) { rows[[length(rows) + 1]] <<- r; type <<- c(type, t) }


# --- Build rows ------------------------------------------------------


add(section_row("Quantile regression (95% CI)"), "section")
for (q in c(0.25, 0.50, 0.75)) {
  qd <- qr_long %>% filter(round(Quantile, 2) == q)
  add(section_row(paste0(q * 100, "th percentile")), "subsection")
  add(ref_row(), "item")
  add(est_row(qd, "vacc_cat2_Full",    "Fully vaccinated"), "item")
  add(est_row(qd, "vacc_cat3_Booster", "Boosted"),          "item")
}

add(section_row("Mixed-effects model (95% CI)"), "section")
add(ref_row(), "item")
add(est_row(mm_long, "vacc_cat2_Full",    "Fully vaccinated"), "item")
add(est_row(mm_long, "vacc_cat3_Booster", "Boosted"),          "item")

body <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
keys <- c("row", paste0("s", seq_len(k)))
names(body) <- keys


# --- Headers ---------------------------------------------------------

col_labels <- c("", strata)

spans <- rle(subgroups)

ft <- flextable(body, col_keys = keys) %>%
  set_header_labels(values = setNames(as.list(col_labels), keys)) %>%
  add_header_row(values = c("", spans$values),
                 colwidths = c(1, spans$lengths)) %>%
  add_header_row(values = c("", "WMFI score difference"),
                 colwidths = c(1, k))


# --- Styling ---------------------------------------------------------

ft <- ft %>%
  theme_booktabs() %>%
  font(fontname = "Times New Roman", part = "all") %>%
  fontsize(size = 9, part = "all") %>%
  bold(part = "header") %>%
  align(j = 2:(k + 1), align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  bold(i = which(type == "section"), j = 1) %>%
  italic(i = which(type == "subsection"), j = 1) %>%
  padding(i = which(type == "subsection"), j = 1, padding.left = 10) %>%
  padding(i = which(type == "item"),       j = 1, padding.left = 20) %>%
  hline(i = 1, j = 2:(k + 1), part = "header") %>%
  hline(i = 2, j = 2:(k + 1), part = "header") %>%
  width(j = 1, width = 1.6) %>%
  width(j = 2:(k + 1), width = 1.15)


# --- Save ------------------------------------------------------------

table_title <- paste0("S Table X. Association between pre-infection COVID-19 vaccination and WMFI score among ",
                      "participants with long-COVID, overall and by education, gender, and race",
                      if (adj_calendar) ", adjusted for calendar time of infection." else ".")
save_as_docx(
  values = setNames(list(ft), table_title),
  path = file.path(tables_dir, paste0("S_Table_subgroups", suffix, ".docx")),
  pr_section = prop_section(page_size = page_size(orient = "landscape"))
)

write.csv(setNames(body, c("", gsub("\n", " ", col_labels[-1]))),
          file.path(tables_dir, paste0("S_Table_subgroups", suffix, ".csv")), row.names = FALSE)

ft   # preview in the RStudio Viewer
