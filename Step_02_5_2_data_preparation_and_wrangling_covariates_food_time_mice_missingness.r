# =============================================================================
# Step_02_5_2_mice_missingness_v4_3_step0251_based_m50_iter10_parallel_mice3190_compat_na_standardized_progress.r
#
# Purpose
#   Rebuild the covariate-missingness audit and survival-aware multiple
#   imputation using the EXACT covariate dataset created by:
#   Step_02_5_1_data_preparation_and_wrangling_covariates_food_time.R
#
# Frozen input cohort and joins
#   - ukb_data_food_group.RData       (180,484 dietary respondents)
#   - ukb_data_outcomes.RData
#   - ukb_data_cancer_outcomes.RData
#   - ukb_data_covariates.RData       (output of Step_02_5_1)
#
# Original join keys recovered from the user's original analysis log:
#   food_group + outcomes : eid + date_food_baseline
#   then cancer            : eid
#   then covariates        : eid + date_food_baseline
#
# Critical design:
#   1. Do NOT rebuild/recode covariates in this script.
#   2. Do NOT apply the old 13-variable complete-case exclusion before MICE.
#   3. Reproduce the old 13-variable complete-case count as an AUDIT only.
#   4. Apply the original outcome eligibility filters in the same order:
#        lost_follow_up_status == 0
#        depression_time > 0
#        depression_baseline_dx != 1
#      No additional time, exposure, or covariate exclusion is introduced.
#   5. Impute covariates only; do not impute foods, depression outcome, or time.
#   6. MICE specification: m = 50, maxit = 10 (500 iteration-imputation units).
#   7. Standardize the Nelson-Aalen auxiliary (mean 0, SD 1) to avoid
#      mice remove.lindep() low-variance screening on its raw scale.
#   8. Show live multi-core progress with progressr + future.apply.
#
# Run from the UK Biobank project root (the directory containing ./data).
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE, scipen = 999, max.print = 1000)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(ggplot2)
  library(mice)
  library(survival)
})

# Compatibility layer:
# This script deliberately supports mice 3.19.0 (the version installed on
# the user's server). Instead of mice >= 3.19.13 native parallel=TRUE / the
# newer future=TRUE interface, it runs 50 independent one-imputation MICE
# chains with future.apply::future_lapply(), then combines them with
# mice::ibind(). This preserves chain-specific loggedEvents for QC.
if (!exists("ibind", envir = asNamespace("mice"), inherits = FALSE)) {
  stop(
    "The installed mice package does not export mice::ibind(). ",
    "Please install a supported mice version.",
    call. = FALSE
  )
}

parallel_required_packages <- c("future", "future.apply", "parallelly", "progressr")
parallel_missing_packages <- parallel_required_packages[
  !vapply(parallel_required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(parallel_missing_packages) > 0L) {
  stop(
    paste0(
      "Parallel MICE requires these package(s): ",
      paste(parallel_missing_packages, collapse = ", "),
      ". Install them with: install.packages(c(",
      paste(sprintf("'%s'", parallel_missing_packages), collapse = ", "),
      "))"
    ),
    call. = FALSE
  )
}

MICE_VERSION <- as.character(utils::packageVersion("mice"))
FUTURE_VERSION <- as.character(utils::packageVersion("future"))
FUTURE_APPLY_VERSION <- as.character(utils::packageVersion("future.apply"))
PARALLELLY_VERSION <- as.character(utils::packageVersion("parallelly"))
PROGRESSR_VERSION <- as.character(utils::packageVersion("progressr"))

# -----------------------------------------------------------------------------
# 0. Frozen paths and parameters
# -----------------------------------------------------------------------------

INPUT_FILES <- c(
  food_group = "./data/ukb_data_food_group.RData",
  outcomes = "./data/ukb_data_outcomes.RData",
  cancer = "./data/ukb_data_cancer_outcomes.RData",
  covariates = "./data/ukb_data_covariates.RData"
)

EXPECTED_OBJECTS <- c(
  food_group = "ukb_data_food_group",
  outcomes = "ukb_data_outcomes",
  cancer = "ukb_data_cancer_outcomes",
  covariates = "ukb_data_covariates"
)

OUT_DIR <- paste0(
  "./results/Step_02/",
  "Step_02_5_2_MICE_MISSINGNESS_V4_2_STEP0251_BASED_M50_ITER10_PARALLEL_MICE3190_COMPAT"
)

AUDIT_DIR <- file.path(OUT_DIR, "audit")
TABLE_DIR <- file.path(OUT_DIR, "tables")
FIGURE_DIR <- file.path(OUT_DIR, "figures")
DATA_DIR <- file.path(OUT_DIR, "data")

MICE_M <- 50L
MICE_MAXIT <- 10L
MICE_SEED <- 20261113L

# Parallel backend compatible with mice 3.19.0: future.apply runs one
# independent m=1 MICE chain per task; mice::ibind combines the 50 chains.
# At most six workers are used and one available CPU slot is reserved.
MICE_PARALLEL <- TRUE
MICE_N_CORE_MAX <- 6L
MICE_PROGRESS_ENABLED <- TRUE
MICE_FUTURE_SCHEDULING <- 1

# The progress bar advances once each independent imputation chain finishes.
# progressr relays progress conditions from future multisession workers to the
# main R session. The existing one-future-per-worker scheduling is retained to
# avoid repeatedly serializing the large MI input to many small futures.

# availableCores() respects scheduler/container CPU limits (e.g. Slurm and
# cgroups). One CPU slot is reserved; the worker count is capped at six and
# cannot exceed the number of imputations.
MICE_AVAILABLE_CPU_SLOTS <- as.integer(parallelly::availableCores())
MICE_AVAILABLE_WORKER_SLOTS <- as.integer(
  parallelly::availableCores(omit = 1L)
)
MICE_N_CORE <- as.integer(max(
  1L,
  min(MICE_N_CORE_MAX, MICE_M, MICE_AVAILABLE_WORKER_SLOTS)
))

EXPECTED_FOOD_RESPONDENT_N <- 180484L
EXPECTED_LEGACY_COMPLETE_CASE_N_BEFORE_OUTCOME <- 116109L
EXPECTED_LEGACY_COMPLETE_CASE_N_AFTER_OUTCOME <- 109397L
EXPECTED_LEGACY_INCOMPLETE_N_BEFORE_OUTCOME <- 64375L

# If the frozen Step_03 manifest exists, stop if the reconstructed original
# complete-case eligible EID set does not match it exactly. This prevents
# running a sensitivity analysis on a silently changed cohort.
STOP_ON_FROZEN_MANIFEST_MISMATCH <- TRUE

SPLIT_MANIFEST_FILE <- paste0(
  "./results/Step_03/ukb_70_30_split/",
  "ukb_70_30_split_manifest.csv"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(AUDIT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)

stop_now <- function(...) {
  stop(paste0(...), call. = FALSE)
}

write_csv_utf8 <- function(x, file) {
  utils::write.csv(
    x,
    file = file,
    row.names = FALSE,
    na = "",
    fileEncoding = "UTF-8"
  )
}

parallel_configuration_audit <- tibble::tibble(
  setting = c(
    "parallel_requested",
    "parallel_backend",
    "mice_version",
    "future_version",
    "future_apply_version",
    "parallelly_version",
    "progressr_version",
    "progress_bar_enabled",
    "future_scheduling",
    "available_cpu_slots_scheduler_aware",
    "available_worker_slots_after_reserving_one",
    "maximum_workers_requested",
    "workers_selected",
    "imputations",
    "iterations_per_imputation",
    "total_iteration_imputation_combinations",
    "random_seed"
  ),
  value = as.character(c(
    MICE_PARALLEL,
    "future.apply::future_lapply; future::multisession; one MICE chain per task; mice::ibind",
    MICE_VERSION,
    FUTURE_VERSION,
    FUTURE_APPLY_VERSION,
    PARALLELLY_VERSION,
    PROGRESSR_VERSION,
    MICE_PROGRESS_ENABLED,
    MICE_FUTURE_SCHEDULING,
    MICE_AVAILABLE_CPU_SLOTS,
    MICE_AVAILABLE_WORKER_SLOTS,
    MICE_N_CORE_MAX,
    MICE_N_CORE,
    MICE_M,
    MICE_MAXIT,
    MICE_M * MICE_MAXIT,
    MICE_SEED
  ))
)
write_csv_utf8(
  parallel_configuration_audit,
  file.path(AUDIT_DIR, "MICE_parallel_configuration_audit.csv")
)

# -----------------------------------------------------------------------------
# 1. Safe RData loading: each file is loaded into its own environment
# -----------------------------------------------------------------------------

load_rdata_table <- function(path, preferred_name) {
  if (!file.exists(path)) {
    stop_now("Required input file does not exist: ", path)
  }

  env <- new.env(parent = globalenv())
  loaded_names <- load(path, envir = env)

  if (preferred_name %in% loaded_names) {
    selected_name <- preferred_name
  } else {
    data_frame_candidates <- loaded_names[
      vapply(
        loaded_names,
        function(nm) is.data.frame(env[[nm]]),
        logical(1)
      )
    ]

    if (length(data_frame_candidates) != 1L) {
      stop_now(
        "Cannot uniquely identify the data.frame inside: ", path,
        "\nObjects found: ", paste(loaded_names, collapse = ", "),
        "\nData.frame candidates: ",
        paste(data_frame_candidates, collapse = ", ")
      )
    }
    selected_name <- data_frame_candidates[[1]]
  }

  out <- env[[selected_name]]

  if (!is.data.frame(out)) {
    stop_now(
      "Selected object '", selected_name,
      "' in ", path, " is not a data.frame/tibble."
    )
  }

  attr(out, "loaded_object_name") <- selected_name
  out
}

source_data <- lapply(
  names(INPUT_FILES),
  function(nm) load_rdata_table(
    INPUT_FILES[[nm]],
    EXPECTED_OBJECTS[[nm]]
  )
)
names(source_data) <- names(INPUT_FILES)

ukb_data_food_group <- source_data$food_group
ukb_data_outcomes <- source_data$outcomes
ukb_data_cancer_outcomes <- source_data$cancer
ukb_data_covariates <- source_data$covariates

source_load_audit <- purrr::map_dfr(
  names(source_data),
  function(nm) {
    x <- source_data[[nm]]
    tibble::tibble(
      source = nm,
      file = INPUT_FILES[[nm]],
      selected_object = attr(x, "loaded_object_name"),
      n_rows = nrow(x),
      n_columns = ncol(x),
      has_eid = "eid" %in% names(x),
      has_date_food_baseline = "date_food_baseline" %in% names(x)
    )
  }
)
write_csv_utf8(
  source_load_audit,
  file.path(AUDIT_DIR, "RData_object_load_audit.csv")
)

# EID normalization is only a key-format harmonization; no participant is
# removed or re-screened by this operation.
normalize_eid <- function(x) {
  z <- trimws(as.character(x))
  z[z == ""] <- NA_character_
  z <- sub("\\.0+$", "", z)
  z
}

for (nm in names(source_data)) {
  if (!"eid" %in% names(source_data[[nm]])) {
    stop_now("Source '", nm, "' has no EID column.")
  }
  source_data[[nm]]$eid <- normalize_eid(source_data[[nm]]$eid)
}

ukb_data_food_group <- source_data$food_group
ukb_data_outcomes <- source_data$outcomes
ukb_data_cancer_outcomes <- source_data$cancer
ukb_data_covariates <- source_data$covariates

# The original joins used these exact keys, as shown in the user's log.
required_join_columns <- list(
  food_group = c("eid", "date_food_baseline"),
  outcomes = c("eid", "date_food_baseline"),
  cancer = "eid",
  covariates = c("eid", "date_food_baseline")
)

for (nm in names(required_join_columns)) {
  missing_cols <- setdiff(
    required_join_columns[[nm]],
    names(source_data[[nm]])
  )
  if (length(missing_cols) > 0L) {
    stop_now(
      "Source '", nm, "' is missing original join column(s): ",
      paste(missing_cols, collapse = ", ")
    )
  }
}

# Check uniqueness on the exact join keys. This prevents silent row expansion.
assert_unique_key <- function(dat, key, label) {
  key_data <- dat[, key, drop = FALSE]
  if (anyNA(key_data)) {
    stop_now(label, " has missing values in join key: ",
             paste(key, collapse = " + "))
  }
  if (anyDuplicated(key_data) > 0L) {
    stop_now(label, " has duplicate rows for join key: ",
             paste(key, collapse = " + "))
  }
  invisible(TRUE)
}

assert_unique_key(
  ukb_data_food_group,
  c("eid", "date_food_baseline"),
  "ukb_data_food_group"
)
assert_unique_key(
  ukb_data_outcomes,
  c("eid", "date_food_baseline"),
  "ukb_data_outcomes"
)
assert_unique_key(
  ukb_data_cancer_outcomes,
  "eid",
  "ukb_data_cancer_outcomes"
)
assert_unique_key(
  ukb_data_covariates,
  c("eid", "date_food_baseline"),
  "ukb_data_covariates"
)

if (anyDuplicated(ukb_data_food_group$eid) > 0L) {
  stop_now("Food-group respondent cohort has duplicated EIDs.")
}
if (anyDuplicated(ukb_data_outcomes$eid) > 0L) {
  stop_now("Outcome source has duplicated EIDs.")
}
if (anyDuplicated(ukb_data_cancer_outcomes$eid) > 0L) {
  stop_now("Cancer source has duplicated EIDs.")
}
if (anyDuplicated(ukb_data_covariates$eid) > 0L) {
  stop_now("Step_02_5_1 covariate output has duplicated EIDs.")
}

N_FOOD_RESPONDENTS <- nrow(ukb_data_food_group)

if (N_FOOD_RESPONDENTS != EXPECTED_FOOD_RESPONDENT_N) {
  stop_now(
    "Food respondent N differs from the frozen Step_02_5_1 cohort. Expected ",
    EXPECTED_FOOD_RESPONDENT_N, ", observed ", N_FOOD_RESPONDENTS,
    ". Do not continue until the input cohort is reconciled."
  )
}

# Check key coverage before joining. These are audits, not new exclusions.
food_keys <- ukb_data_food_group %>%
  dplyr::select(eid, date_food_baseline)

unmatched_outcome_keys <- dplyr::anti_join(
  food_keys,
  ukb_data_outcomes %>% dplyr::select(eid, date_food_baseline),
  by = c("eid", "date_food_baseline")
)
unmatched_covariate_keys <- dplyr::anti_join(
  food_keys,
  ukb_data_covariates %>% dplyr::select(eid, date_food_baseline),
  by = c("eid", "date_food_baseline")
)
unmatched_cancer_ids <- dplyr::anti_join(
  food_keys %>% dplyr::distinct(eid),
  ukb_data_cancer_outcomes %>% dplyr::distinct(eid),
  by = "eid"
)

join_key_audit <- tibble::tibble(
  source = c("outcomes", "Step_02_5_1_covariates", "cancer"),
  join_key = c(
    "eid + date_food_baseline",
    "eid + date_food_baseline",
    "eid"
  ),
  master_n = N_FOOD_RESPONDENTS,
  unmatched_n = c(
    nrow(unmatched_outcome_keys),
    nrow(unmatched_covariate_keys),
    nrow(unmatched_cancer_ids)
  )
)
write_csv_utf8(
  join_key_audit,
  file.path(AUDIT_DIR, "source_join_key_audit.csv")
)

if (nrow(unmatched_outcome_keys) > 0L ||
    nrow(unmatched_covariate_keys) > 0L ||
    nrow(unmatched_cancer_ids) > 0L) {
  stop_now(
    "At least one source does not fully match the food respondent cohort ",
    "on the original join keys. See audit/source_join_key_audit.csv. ",
    "No substitute join or participant exclusion has been applied."
  )
}

# EXACT original join sequence/keys from the user's main-analysis log.
ukb_data <- ukb_data_food_group %>%
  dplyr::left_join(
    ukb_data_outcomes,
    by = c("eid", "date_food_baseline")
  ) %>%
  dplyr::left_join(
    ukb_data_cancer_outcomes,
    by = "eid"
  ) %>%
  dplyr::left_join(
    ukb_data_covariates,
    by = c("eid", "date_food_baseline"),
    suffix = c("", "_covariate")
  )

if (nrow(ukb_data) != N_FOOD_RESPONDENTS) {
  stop_now(
    "The original joins changed the row count. Expected ",
    N_FOOD_RESPONDENTS, ", observed ", nrow(ukb_data), "."
  )
}
if (!identical(ukb_data$eid, ukb_data_food_group$eid)) {
  stop_now("EID order changed during the original left-join sequence.")
}
if (anyDuplicated(ukb_data$eid) > 0L) {
  stop_now("Duplicate EID appeared after source joins.")
}

# -----------------------------------------------------------------------------
# 2. Frozen Model 3 covariates and original complete-case filter variables
# -----------------------------------------------------------------------------

MODEL3_COVARIATES <- c(
  "age_food",
  "sex",
  "ethnicity",
  "education_attainment",
  "twnsend",
  "career",
  "smoking_status",
  "drink_status",
  "bmi_group",
  "physical_activity_proup",
  "sedentary_group",
  "household_income",
  "energy_intake",
  "central_obesity",
  "triglycerides",
  "hdl_cholesterol",
  "t2diabetes_status_final",
  "hypertension_status_final",
  "dyslipidemia_status_final",
  "cvd_status_final",
  "all_cancer_status_final"
)

# These are exactly the 13 variables filtered in the user's original
# Step 1.3.1 complete-case code. They are used only to reconstruct the old
# complete-case cohort and are NOT used to exclude participants before MICE.
LEGACY_COMPLETE_CASE_VARS <- c(
  "twnsend",
  "career",
  "smoking_status",
  "drink_status",
  "bmi",
  "education_attainment",
  "physical_activity_proup",
  "sedentary_group",
  "central_obesity",
  "triglycerides",
  "hdl_cholesterol",
  "household_income",
  "energy_intake"
)

RWDID_FOODS <- c(
  "citrus_fruits",
  "red_orange_veg",
  "other_veg",
  "potatoes",
  "refined_grains",
  "eggs",
  "low_fat_dairy",
  "red_meats",
  "processed_meats",
  "fish_seafood",
  "coffee",
  "fruit_juices",
  "sweetened_bev",
  "water",
  "wine"
)

required_outcome_fields <- c(
  "lost_follow_up_status",
  "depression_time",
  "depression_status",
  "depression_baseline_dx",
  "t2diabetes_baseline_status",
  "t2diabetes_baseline_dx",
  "all_stroke_baseline_status",
  "all_stroke_baseline_dx",
  "hypertension_baseline_status",
  "hypertension_baseline_dx",
  "dyslipidemia_baseline_status",
  "dyslipidemia_baseline_dx",
  "AF_baseline_status",
  "AF_baseline_dx",
  "HF_baseline_status",
  "HF_baseline_dx",
  "MI_baseline_status",
  "MI_baseline_dx",
  "all_cancer_baseline_status",
  "all_cancer_baseline_dx"
)

required_food_vars <- unique(c(
  RWDID_FOODS,
  paste0(RWDID_FOODS, "_group_range"),
  paste0(RWDID_FOODS, "_group_range_num")
))

# Five final Model 3 disease covariates are derived immediately below from
# the complete outcome/cancer source fields, so they are intentionally not
# required as pre-existing columns at this point.
DERIVED_DISEASE_MODEL3_VARS <- c(
  "t2diabetes_status_final",
  "hypertension_status_final",
  "dyslipidemia_status_final",
  "cvd_status_final",
  "all_cancer_status_final"
)

required_model_vars <- unique(c(
  setdiff(MODEL3_COVARIATES, DERIVED_DISEASE_MODEL3_VARS),
  LEGACY_COMPLETE_CASE_VARS,
  required_outcome_fields,
  required_food_vars
))

missing_required_vars <- setdiff(required_model_vars, names(ukb_data))
if (length(missing_required_vars) > 0L) {
  stop_now(
    "Merged source is missing required analysis variable(s): ",
    paste(missing_required_vars, collapse = ", ")
  )
}

# -----------------------------------------------------------------------------
# 3. Derive the same baseline disease covariates used by the Model 3 scripts
# -----------------------------------------------------------------------------

to_numeric_safe <- function(x) {
  if (is.logical(x)) return(as.numeric(x))
  suppressWarnings(as.numeric(as.character(x)))
}

baseline_binary_sources <- c(
  "t2diabetes_baseline_status", "t2diabetes_baseline_dx",
  "all_stroke_baseline_status", "all_stroke_baseline_dx",
  "hypertension_baseline_status", "hypertension_baseline_dx",
  "dyslipidemia_baseline_status", "dyslipidemia_baseline_dx",
  "AF_baseline_status", "AF_baseline_dx",
  "HF_baseline_status", "HF_baseline_dx",
  "MI_baseline_status", "MI_baseline_dx",
  "all_cancer_baseline_status", "all_cancer_baseline_dx"
)

for (v in baseline_binary_sources) {
  ukb_data[[v]] <- to_numeric_safe(ukb_data[[v]])
  observed <- unique(ukb_data[[v]][!is.na(ukb_data[[v]])])
  if (length(observed) > 0L && !all(observed %in% c(0, 1))) {
    stop_now(
      "Baseline disease source '", v,
      "' contains values other than 0/1: ",
      paste(observed, collapse = ", ")
    )
  }
}

row_pmax_na_safe <- function(...) {
  x <- list(...)
  out <- do.call(pmax, c(x, list(na.rm = TRUE)))
  all_missing <- Reduce(`&`, lapply(x, is.na))
  out[all_missing] <- NA_real_
  as.numeric(out)
}

ukb_data <- ukb_data %>%
  dplyr::mutate(
    t2diabetes_status_final = row_pmax_na_safe(
      t2diabetes_baseline_status,
      t2diabetes_baseline_dx
    ),
    all_stroke_status_final = row_pmax_na_safe(
      all_stroke_baseline_status,
      all_stroke_baseline_dx
    ),
    hypertension_status_final = row_pmax_na_safe(
      hypertension_baseline_status,
      hypertension_baseline_dx
    ),
    dyslipidemia_status_final = row_pmax_na_safe(
      dyslipidemia_baseline_status,
      dyslipidemia_baseline_dx
    ),
    AF_status_final = row_pmax_na_safe(
      AF_baseline_status,
      AF_baseline_dx
    ),
    HF_status_final = row_pmax_na_safe(
      HF_baseline_status,
      HF_baseline_dx
    ),
    MI_status_final = row_pmax_na_safe(
      MI_baseline_status,
      MI_baseline_dx
    ),
    all_cancer_status_final = row_pmax_na_safe(
      all_cancer_baseline_status,
      all_cancer_baseline_dx
    ),
    cvd_status_final = row_pmax_na_safe(
      all_stroke_status_final,
      AF_status_final,
      HF_status_final,
      MI_status_final
    )
  )

# Preserve the current analysis convention: unknown all-cancer baseline status
# is coded as 0. No other disease variable is silently recoded.
ukb_data$all_cancer_status_final[
  is.na(ukb_data$all_cancer_status_final)
] <- 0

# -----------------------------------------------------------------------------
# 4. Reproduce the original 13-variable complete-case exclusion as an audit
# -----------------------------------------------------------------------------

legacy_missing_matrix <- is.na(
  ukb_data[, LEGACY_COMPLETE_CASE_VARS, drop = FALSE]
)
legacy_complete_case_flag <- stats::complete.cases(
  ukb_data[, LEGACY_COMPLETE_CASE_VARS, drop = FALSE]
)

# Sequential audit mirrors the exact order of the original filter(!is.na())
# statements and makes the 64,375 exclusion traceable variable by variable.
current_keep <- rep(TRUE, nrow(ukb_data))
legacy_sequential_audit <- vector("list", length(LEGACY_COMPLETE_CASE_VARS))

for (i in seq_along(LEGACY_COMPLETE_CASE_VARS)) {
  v <- LEGACY_COMPLETE_CASE_VARS[[i]]
  n_before <- sum(current_keep)
  n_missing_at_step <- sum(current_keep & is.na(ukb_data[[v]]))
  current_keep <- current_keep & !is.na(ukb_data[[v]])
  n_after <- sum(current_keep)

  legacy_sequential_audit[[i]] <- tibble::tibble(
    step = i,
    variable = v,
    n_before = n_before,
    missing_at_this_step = n_missing_at_step,
    n_after = n_after,
    cumulative_excluded = nrow(ukb_data) - n_after
  )
}

legacy_sequential_audit <- dplyr::bind_rows(
  legacy_sequential_audit
)
write_csv_utf8(
  legacy_sequential_audit,
  file.path(TABLE_DIR, "Original_13_covariate_filter_sequential_audit.csv")
)

N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME <- sum(
  legacy_complete_case_flag
)
N_LEGACY_INCOMPLETE_BEFORE_OUTCOME <- sum(
  !legacy_complete_case_flag
)

legacy_cc_reconciliation <- tibble::tibble(
  source_cohort_n = nrow(ukb_data),
  original_13_complete_case_n = N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME,
  original_13_incomplete_n = N_LEGACY_INCOMPLETE_BEFORE_OUTCOME,
  original_13_complete_case_percent =
    100 * N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME / nrow(ukb_data),
  original_13_incomplete_percent =
    100 * N_LEGACY_INCOMPLETE_BEFORE_OUTCOME / nrow(ukb_data),
  expected_complete_case_n = EXPECTED_LEGACY_COMPLETE_CASE_N_BEFORE_OUTCOME,
  expected_incomplete_n = EXPECTED_LEGACY_INCOMPLETE_N_BEFORE_OUTCOME,
  complete_case_n_matches_original =
    N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME ==
      EXPECTED_LEGACY_COMPLETE_CASE_N_BEFORE_OUTCOME,
  incomplete_n_matches_reviewer_report =
    N_LEGACY_INCOMPLETE_BEFORE_OUTCOME ==
      EXPECTED_LEGACY_INCOMPLETE_N_BEFORE_OUTCOME
)
write_csv_utf8(
  legacy_cc_reconciliation,
  file.path(TABLE_DIR, "Complete_case_exclusion_reconciliation_before_outcome.csv")
)

if (N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME !=
    EXPECTED_LEGACY_COMPLETE_CASE_N_BEFORE_OUTCOME ||
    N_LEGACY_INCOMPLETE_BEFORE_OUTCOME !=
    EXPECTED_LEGACY_INCOMPLETE_N_BEFORE_OUTCOME) {
  stop_now(
    "The original Step_1.3.1 complete-case filter did not reproduce the ",
    "historical 116,109 complete / 64,375 incomplete split. Observed complete=",
    N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME,
    ", incomplete=", N_LEGACY_INCOMPLETE_BEFORE_OUTCOME,
    ". Inspect the sequential audit and verify that the Step_02_5_1 output ",
    "is the exact covariate source used by the original analysis. MICE was not run."
  )
}

# -----------------------------------------------------------------------------
# 5. Apply ONLY the original incident-depression eligibility filters
# -----------------------------------------------------------------------------

ukb_data$depression_time <- to_numeric_safe(ukb_data$depression_time)
ukb_data$depression_status <- to_numeric_safe(ukb_data$depression_status)
ukb_data$depression_baseline_dx <- to_numeric_safe(
  ukb_data$depression_baseline_dx
)
ukb_data$lost_follow_up_status <- to_numeric_safe(
  ukb_data$lost_follow_up_status
)

if (anyNA(ukb_data$depression_status) ||
    !all(ukb_data$depression_status %in% c(0, 1))) {
  stop_now(
    "depression_status must be complete and coded 0/1 in the outcome source."
  )
}
if (anyNA(ukb_data$depression_baseline_dx)) {
  stop_now(
    "depression_baseline_dx contains missing values; the outcome source was ",
    "expected to be complete. No participant was dropped to hide this issue."
  )
}
if (anyNA(ukb_data$lost_follow_up_status)) {
  stop_now(
    "lost_follow_up_status contains missing values; the outcome source was ",
    "expected to be complete."
  )
}

# Preserve the original Step_03 / Step_04 order and expressions exactly.
cohort_stage1 <- ukb_data
cohort_stage2 <- cohort_stage1 %>%
  dplyr::filter(lost_follow_up_status == 0)
cohort_stage3 <- cohort_stage2 %>%
  dplyr::filter(depression_time > 0)
cohort_stage4 <- cohort_stage3 %>%
  dplyr::filter(depression_baseline_dx != 1)

ukb_data_mi <- cohort_stage4

if (nrow(ukb_data_mi) == 0L ||
    sum(ukb_data_mi$depression_status == 1, na.rm = TRUE) == 0L) {
  stop_now("No eligible incident-depression cohort/events remain.")
}
if (anyNA(ukb_data_mi$eid) || anyDuplicated(ukb_data_mi$eid) > 0L) {
  stop_now("EID must remain non-missing and unique in the final MI cohort.")
}
if (any(!ukb_data_mi$depression_status %in% c(0, 1))) {
  stop_now("Final MI cohort depression_status is not coded 0/1.")
}
if (any(ukb_data_mi$depression_time <= 0)) {
  stop_now("Final MI cohort contains non-positive depression follow-up time.")
}

N_MI_COHORT <- nrow(ukb_data_mi)
N_MI_EVENTS <- sum(ukb_data_mi$depression_status == 1L)
N_MI_NON_EVENTS <- sum(ukb_data_mi$depression_status == 0L)

# The historical complete-case cohort is the intersection of the same final
# outcome-eligible cohort and the original 13-variable complete-case rule.
legacy_cc_flag_final <- stats::complete.cases(
  ukb_data_mi[, LEGACY_COMPLETE_CASE_VARS, drop = FALSE]
)
legacy_cc_eligible <- ukb_data_mi[legacy_cc_flag_final, , drop = FALSE]

N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME <- nrow(legacy_cc_eligible)

cohort_flow <- tibble::tibble(
  stage = c(
    "Food-group respondent cohort after dietary QC",
    "After lost_follow_up_status == 0",
    "After depression_time > 0",
    "After depression_baseline_dx != 1 (full MI-eligible cohort)",
    "Historical complete-case subset after the same outcome restrictions"
  ),
  participants = c(
    nrow(cohort_stage1),
    nrow(cohort_stage2),
    nrow(cohort_stage3),
    nrow(cohort_stage4),
    N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME
  ),
  depression_events = c(
    sum(cohort_stage1$depression_status == 1L),
    sum(cohort_stage2$depression_status == 1L),
    sum(cohort_stage3$depression_status == 1L),
    sum(cohort_stage4$depression_status == 1L),
    sum(legacy_cc_eligible$depression_status == 1L)
  ),
  non_events = c(
    sum(cohort_stage1$depression_status == 0L),
    sum(cohort_stage2$depression_status == 0L),
    sum(cohort_stage3$depression_status == 0L),
    sum(cohort_stage4$depression_status == 0L),
    sum(legacy_cc_eligible$depression_status == 0L)
  )
)
write_csv_utf8(
  cohort_flow,
  file.path(OUT_DIR, "cohort_flow.csv")
)

if (N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME !=
    EXPECTED_LEGACY_COMPLETE_CASE_N_AFTER_OUTCOME) {
  stop_now(
    "The reconstructed historical complete-case cohort does not equal the ",
    "frozen 109,397 participants. Observed ",
    N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME,
    ", expected ", EXPECTED_LEGACY_COMPLETE_CASE_N_AFTER_OUTCOME,
    ". MICE was not run. Check original outcome filters and input joins."
  )
}

# Compare exact EID membership with the frozen Step_03 manifest when available.
manifest_reconciliation <- tibble::tibble(
  manifest_file = SPLIT_MANIFEST_FILE,
  manifest_available = file.exists(SPLIT_MANIFEST_FILE),
  reconstructed_complete_case_n = N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME,
  frozen_manifest_n = NA_integer_,
  exact_id_set_match = NA,
  missing_from_manifest_n = NA_integer_,
  extra_in_manifest_n = NA_integer_,
  status = "NOT_RUN_MANIFEST_NOT_FOUND"
)

if (file.exists(SPLIT_MANIFEST_FILE)) {
  frozen_manifest <- utils::read.csv(
    SPLIT_MANIFEST_FILE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = "character"
  )

  manifest_id_col <- if ("participant_id" %in% names(frozen_manifest)) {
    "participant_id"
  } else if ("eid" %in% names(frozen_manifest)) {
    "eid"
  } else {
    NA_character_
  }

  if (is.na(manifest_id_col)) {
    stop_now(
      "Frozen Step_03 manifest has neither participant_id nor eid column."
    )
  }

  cc_ids <- normalize_eid(legacy_cc_eligible$eid)
  manifest_ids <- normalize_eid(frozen_manifest[[manifest_id_col]])

  exact_match <- setequal(cc_ids, manifest_ids)

  manifest_reconciliation <- tibble::tibble(
    manifest_file = SPLIT_MANIFEST_FILE,
    manifest_available = TRUE,
    reconstructed_complete_case_n = length(cc_ids),
    frozen_manifest_n = length(manifest_ids),
    exact_id_set_match = exact_match,
    missing_from_manifest_n = length(setdiff(cc_ids, manifest_ids)),
    extra_in_manifest_n = length(setdiff(manifest_ids, cc_ids)),
    status = ifelse(
      exact_match,
      "PASS_EXACT_MATCH",
      "FAIL_EID_SET_MISMATCH"
    )
  )

  if (!exact_match && isTRUE(STOP_ON_FROZEN_MANIFEST_MISMATCH)) {
    write_csv_utf8(
      manifest_reconciliation,
      file.path(AUDIT_DIR, "complete_case_vs_frozen_Step03_manifest.csv")
    )
    stop_now(
      "The reconstructed 109,397 complete-case EID set does not match the ",
      "frozen Step_03 manifest. MICE was not run. See ",
      "audit/complete_case_vs_frozen_Step03_manifest.csv."
    )
  }
}

write_csv_utf8(
  manifest_reconciliation,
  file.path(AUDIT_DIR, "complete_case_vs_frozen_Step03_manifest.csv")
)

# EID-level complete-case status for audit only. No participant is removed.
complete_case_status_by_eid <- tibble::tibble(
  eid = ukb_data_mi$eid,
  legacy_13_complete_case = legacy_cc_flag_final,
  n_missing_legacy_13 = rowSums(
    is.na(ukb_data_mi[, LEGACY_COMPLETE_CASE_VARS, drop = FALSE])
  )
)
write_csv_utf8(
  complete_case_status_by_eid,
  file.path(DATA_DIR, "complete_case_status_by_eid.csv")
)

# -----------------------------------------------------------------------------
# 6. Validate current 21 Model 3 covariates and the 15 frozen food predictors
# -----------------------------------------------------------------------------

missing_model3 <- setdiff(MODEL3_COVARIATES, names(ukb_data_mi))
if (length(missing_model3) > 0L) {
  stop_now(
    "Missing final Model 3 covariate(s): ",
    paste(missing_model3, collapse = ", ")
  )
}

missing_food <- setdiff(RWDID_FOODS, names(ukb_data_mi))
if (length(missing_food) > 0L) {
  stop_now(
    "Missing frozen RWDID food exposure(s): ",
    paste(missing_food, collapse = ", ")
  )
}

food_complete_status <- vapply(
  RWDID_FOODS,
  function(v) all(!is.na(ukb_data_mi[[v]])),
  logical(1)
)
if (!all(food_complete_status)) {
  stop_now(
    "One or more of the 15 frozen food exposures contain missing values. ",
    "Food exposures are not imputed in this script. Incomplete: ",
    paste(names(food_complete_status)[!food_complete_status], collapse = ", ")
  )
}

# -----------------------------------------------------------------------------
# 7. Missingness amount and pattern for each Model 3 covariate
# -----------------------------------------------------------------------------

make_missingness_table <- function(dat, variables, cohort_label) {
  tibble::tibble(
    cohort = cohort_label,
    variable = variables,
    n_total = nrow(dat),
    n_missing = purrr::map_int(
      variables,
      ~ sum(is.na(dat[[.x]]))
    ),
    n_observed = n_total - n_missing,
    missing_percent = 100 * n_missing / n_total
  )
}

missingness_full_food_cohort <- make_missingness_table(
  ukb_data,
  MODEL3_COVARIATES,
  "Dietary-QC food respondent cohort (N=180,484)"
)
missingness_final_mi_cohort <- make_missingness_table(
  ukb_data_mi,
  MODEL3_COVARIATES,
  paste0("Final outcome-eligible MI cohort (N=", N_MI_COHORT, ")")
)

write_csv_utf8(
  missingness_full_food_cohort,
  file.path(TABLE_DIR, "Table_Sx_Model3_covariate_missingness_food_QC_cohort.csv")
)
write_csv_utf8(
  missingness_final_mi_cohort,
  file.path(TABLE_DIR, "Table_Sx_Model3_covariate_missingness_final_MI_cohort.csv")
)

# Main reviewer-facing table is the final outcome-eligible MI cohort.
write_csv_utf8(
  missingness_final_mi_cohort,
  file.path(TABLE_DIR, "Table_Sx_Model3_covariate_missingness.csv")
)

# Also report missingness in the original 13 complete-case filter variables.
legacy_missingness <- make_missingness_table(
  ukb_data_mi,
  LEGACY_COMPLETE_CASE_VARS,
  "Final outcome-eligible MI cohort"
)
write_csv_utf8(
  legacy_missingness,
  file.path(TABLE_DIR, "Table_Sx_original_13_filter_variable_missingness.csv")
)

# IPAQ-specific audit uses the variables actually saved by Step_02_5_1.
ipaq_vars <- intersect(
  c("physical_activity", "physical_activity_proup"),
  names(ukb_data_mi)
)
ipaq_audit <- make_missingness_table(
  ukb_data_mi,
  ipaq_vars,
  "Final outcome-eligible MI cohort"
) %>%
  dplyr::mutate(
    source_field = "UKB Field 22040 (IPAQ)",
    note = dplyr::case_when(
      variable == "physical_activity" ~
        "Continuous source value used for imputation",
      variable == "physical_activity_proup" ~
        "Derived group reconstructed after imputation from physical_activity",
      TRUE ~ ""
    )
  )
write_csv_utf8(
  ipaq_audit,
  file.path(TABLE_DIR, "Table_Sx_IPAQ_Field22040_missingness.csv")
)

# Missingness patterns and pairwise missingness are computed on all 21
# final Model 3 covariates in the final eligible cohort.
model3_data_for_pattern <- ukb_data_mi %>%
  dplyr::select(dplyr::all_of(MODEL3_COVARIATES))

md_pattern <- mice::md.pattern(
  as.data.frame(model3_data_for_pattern),
  plot = FALSE
)
missingness_pattern_df <- as.data.frame(
  md_pattern,
  check.names = FALSE
) %>%
  tibble::rownames_to_column("missingness_pattern")
write_csv_utf8(
  missingness_pattern_df,
  file.path(TABLE_DIR, "Table_Sx_Model3_missingness_patterns.csv")
)

pairwise_missingness <- mice::md.pairs(
  as.data.frame(model3_data_for_pattern)
)
for (nm in names(pairwise_missingness)) {
  write_csv_utf8(
    as.data.frame(pairwise_missingness[[nm]], check.names = FALSE) %>%
      tibble::rownames_to_column("variable"),
    file.path(AUDIT_DIR, paste0("missingness_pairwise_", nm, ".csv"))
  )
}

# -----------------------------------------------------------------------------
# 8. Survival auxiliary variables: event indicator + Nelson-Aalen cumulative
#    baseline hazard. Actual follow-up time remains in the analysis base and
#    is NOT used as an imputation predictor.
# -----------------------------------------------------------------------------

survival_aux_data <- data.frame(
  .mi_time = as.numeric(ukb_data_mi$depression_time),
  .mi_event = as.integer(ukb_data_mi$depression_status)
)

if (anyNA(survival_aux_data$.mi_time) ||
    any(!is.finite(survival_aux_data$.mi_time)) ||
    any(survival_aux_data$.mi_time <= 0) ||
    anyNA(survival_aux_data$.mi_event) ||
    !all(survival_aux_data$.mi_event %in% c(0, 1))) {
  stop_now(
    "Survival time/event data are invalid after the original cohort filters."
  )
}

surv_null_fit <- survival::coxph(
  survival::Surv(.mi_time, .mi_event) ~ 1,
  data = survival_aux_data,
  ties = "breslow"
)

surv_basehaz <- survival::basehaz(
  surv_null_fit,
  centered = FALSE
)

if (nrow(surv_basehaz) == 0L ||
    anyNA(surv_basehaz$time) ||
    anyNA(surv_basehaz$hazard)) {
  stop_now("Nelson-Aalen baseline cumulative hazard could not be estimated.")
}

hazard_index <- findInterval(
  survival_aux_data$.mi_time,
  surv_basehaz$time
)

nelson_aalen <- ifelse(
  hazard_index == 0L,
  0,
  surv_basehaz$hazard[pmax(hazard_index, 1L)]
)

if (anyNA(nelson_aalen) ||
    any(!is.finite(nelson_aalen)) ||
    length(unique(nelson_aalen)) < 2L) {
  stop_now(
    "Nelson-Aalen auxiliary has no usable variation. ",
    "Inspect survival time/event and basehaz calculation."
  )
}

ukb_data_mi$.mi_event <- factor(
  survival_aux_data$.mi_event,
  levels = c(0, 1)
)

# IMPORTANT:
# The raw Nelson-Aalen cumulative baseline hazard is on a small numerical
# scale (in the previous run, variance was approximately 1.49e-5). In mice
# 3.19.0, remove.lindep() can classify a predictor with variance <= 1e-4 as
# near-constant and remove it from every target model. Standardization changes
# only the numerical scale, not the information/ranking of this auxiliary.
nelson_aalen_raw <- as.numeric(nelson_aalen)

if (length(nelson_aalen_raw) != N_MI_COHORT ||
    anyNA(nelson_aalen_raw) ||
    any(!is.finite(nelson_aalen_raw))) {
  stop_now("Raw Nelson-Aalen vector has invalid length or non-finite values.")
}

nelson_aalen_raw_mean <- mean(nelson_aalen_raw)
nelson_aalen_raw_sd <- stats::sd(nelson_aalen_raw)

if (!is.finite(nelson_aalen_raw_mean) ||
    !is.finite(nelson_aalen_raw_sd) ||
    nelson_aalen_raw_sd <= 0) {
  stop_now("Raw Nelson-Aalen mean/SD is invalid; standardization cannot proceed.")
}

nelson_aalen_scaled <- as.numeric(
  (nelson_aalen_raw - nelson_aalen_raw_mean) / nelson_aalen_raw_sd
)

nelson_aalen_scaled_mean <- mean(nelson_aalen_scaled)
nelson_aalen_scaled_sd <- stats::sd(nelson_aalen_scaled)
nelson_aalen_scaled_variance <- stats::var(nelson_aalen_scaled)

if (anyNA(nelson_aalen_scaled) ||
    any(!is.finite(nelson_aalen_scaled)) ||
    !is.finite(nelson_aalen_scaled_variance) ||
    abs(nelson_aalen_scaled_mean) > 1e-8 ||
    abs(nelson_aalen_scaled_sd - 1) > 1e-8 ||
    abs(nelson_aalen_scaled_variance - 1) > 1e-8 ||
    nelson_aalen_scaled_variance <= 1e-4) {
  stop_now(
    "Standardized Nelson-Aalen QC failed. Mean=",
    signif(nelson_aalen_scaled_mean, 10),
    "; SD=", signif(nelson_aalen_scaled_sd, 10),
    "; variance=", signif(nelson_aalen_scaled_variance, 10)
  )
}

ukb_data_mi$.mi_nelson_aalen <- nelson_aalen_scaled

nelson_aalen_standardization_audit <- tibble::tibble(
  variable = c(
    "Nelson-Aalen raw",
    ".mi_nelson_aalen standardized"
  ),
  n = c(length(nelson_aalen_raw), length(nelson_aalen_scaled)),
  mean = c(nelson_aalen_raw_mean, nelson_aalen_scaled_mean),
  sd = c(nelson_aalen_raw_sd, nelson_aalen_scaled_sd),
  variance = c(
    stats::var(nelson_aalen_raw),
    nelson_aalen_scaled_variance
  ),
  minimum = c(min(nelson_aalen_raw), min(nelson_aalen_scaled)),
  maximum = c(max(nelson_aalen_raw), max(nelson_aalen_scaled)),
  n_unique = c(
    length(unique(nelson_aalen_raw)),
    length(unique(nelson_aalen_scaled))
  ),
  used_as_imputation_predictor = c(FALSE, TRUE)
)
write_csv_utf8(
  nelson_aalen_standardization_audit,
  file.path(AUDIT_DIR, "Nelson_Aalen_standardization_audit.csv")
)

cat("\n========== NELSON-AALEN STANDARDIZATION QC ==========\n")
cat("Original mean: ", signif(nelson_aalen_raw_mean, 10), "\n", sep = "")
cat("Original SD: ", signif(nelson_aalen_raw_sd, 10), "\n", sep = "")
cat("Standardized mean: ", signif(nelson_aalen_scaled_mean, 10), "\n", sep = "")
cat("Standardized SD: ", signif(nelson_aalen_scaled_sd, 10), "\n", sep = "")
cat("Standardized variance: ", signif(nelson_aalen_scaled_variance, 10), "\n", sep = "")
cat("Standardization audit: ", file.path(AUDIT_DIR, "Nelson_Aalen_standardization_audit.csv"), "\n", sep = "")
cat("Nelson-Aalen standardization PASSED.\n")

nelson_aalen_audit <- tibble::tibble(
  variable = c(".mi_event", ".mi_nelson_aalen", "depression_time"),
  n = N_MI_COHORT,
  n_unique = c(
    length(unique(ukb_data_mi$.mi_event)),
    length(unique(ukb_data_mi$.mi_nelson_aalen)),
    length(unique(ukb_data_mi$depression_time))
  ),
  mean = c(
    NA_real_,
    mean(ukb_data_mi$.mi_nelson_aalen),
    mean(ukb_data_mi$depression_time)
  ),
  minimum = c(
    NA_real_,
    min(ukb_data_mi$.mi_nelson_aalen),
    min(ukb_data_mi$depression_time)
  ),
  maximum = c(
    NA_real_,
    max(ukb_data_mi$.mi_nelson_aalen),
    max(ukb_data_mi$depression_time)
  ),
  sd = c(
    NA_real_,
    stats::sd(ukb_data_mi$.mi_nelson_aalen),
    stats::sd(ukb_data_mi$depression_time)
  ),
  variance = c(
    NA_real_,
    stats::var(ukb_data_mi$.mi_nelson_aalen),
    stats::var(ukb_data_mi$depression_time)
  ),
  used_as_imputation_predictor = c(TRUE, TRUE, FALSE)
)
write_csv_utf8(
  nelson_aalen_audit,
  file.path(AUDIT_DIR, "Survival_auxiliary_variable_audit.csv")
)

# -----------------------------------------------------------------------------
# 9. Build the MICE input from the Step_02_5_1-derived variables
# -----------------------------------------------------------------------------

# BMI group and physical-activity group are derived from their continuous
# source variables after each imputation. Step_02_5_1 does not export a
# sedentary_score source column, so sedentary_group is imputed directly.
DERIVED_MODEL3_FROM_CONTINUOUS <- c(
  bmi_group = "bmi",
  physical_activity_proup = "physical_activity"
)

direct_model3_targets <- setdiff(
  MODEL3_COVARIATES,
  names(DERIVED_MODEL3_FROM_CONTINUOUS)
)

mi_target_candidates <- unique(c(
  direct_model3_targets,
  unname(DERIVED_MODEL3_FROM_CONTINUOUS)
))

missing_mi_target_columns <- setdiff(
  mi_target_candidates,
  names(ukb_data_mi)
)
if (length(missing_mi_target_columns) > 0L) {
  stop_now(
    "MICE target/source variable(s) are missing: ",
    paste(missing_mi_target_columns, collapse = ", ")
  )
}

# Convert source variables to the intended MICE data types.
CATEGORICAL_MI_VARS <- c(
  "sex",
  "ethnicity",
  "career",
  "smoking_status",
  "drink_status",
  "sedentary_group",
  "household_income",
  "central_obesity",
  "triglycerides",
  "hdl_cholesterol",
  "t2diabetes_status_final",
  "hypertension_status_final",
  "dyslipidemia_status_final",
  "cvd_status_final",
  "all_cancer_status_final"
)

NUMERIC_MI_VARS <- c(
  "age_food",
  "education_attainment",
  "twnsend",
  "bmi",
  "physical_activity",
  "energy_intake"
)

for (v in intersect(NUMERIC_MI_VARS, names(ukb_data_mi))) {
  ukb_data_mi[[v]] <- to_numeric_safe(ukb_data_mi[[v]])
}

for (v in intersect(CATEGORICAL_MI_VARS, names(ukb_data_mi))) {
  ukb_data_mi[[v]] <- factor(as.character(ukb_data_mi[[v]]))
}

# Validate all 15 food predictors as numeric and complete. They are auxiliary
# predictors only and are never imputed.
for (v in RWDID_FOODS) {
  food_numeric <- to_numeric_safe(ukb_data_mi[[v]])
  if (anyNA(food_numeric) || any(!is.finite(food_numeric))) {
    stop_now(
      "Food exposure '", v,
      "' is not complete numeric data. It will not be imputed."
    )
  }
  ukb_data_mi[[v]] <- food_numeric
}

# Target variables with no missing values are kept as predictors but receive
# an empty MICE method.
mi_targets_with_missing <- mi_target_candidates[
  vapply(
    mi_target_candidates,
    function(v) anyNA(ukb_data_mi[[v]]),
    logical(1)
  )
]

if (length(mi_targets_with_missing) == 0L) {
  stop_now("No missing values were found in the MICE target/source variables.")
}

# Check that every missing target has enough observed information.
for (v in mi_targets_with_missing) {
  x <- ukb_data_mi[[v]]
  observed <- x[!is.na(x)]

  if (length(observed) == 0L) {
    stop_now("MICE target '", v, "' is entirely missing.")
  }

  if (is.factor(x) &&
      nlevels(droplevels(observed)) < 2L) {
    stop_now(
      "Categorical MICE target '", v,
      "' has fewer than two observed levels."
    )
  }

  if (is.numeric(x) &&
      length(unique(observed)) < 2L) {
    stop_now(
      "Numeric MICE target '", v,
      "' has no observed variation."
    )
  }
}

# Put the two survival auxiliaries first in the input column order. This
# prioritizes retaining them if mice's automatic collinearity check needs to
# remove a redundant predictor. No raw follow-up-time variable is included.
mi_input_vars <- unique(c(
  ".mi_event",
  ".mi_nelson_aalen",
  RWDID_FOODS,
  mi_target_candidates
))

mi_data <- ukb_data_mi %>%
  dplyr::select(dplyr::all_of(mi_input_vars)) %>%
  as.data.frame()

for (v in names(mi_data)) {
  if (is.character(mi_data[[v]])) {
    mi_data[[v]] <- factor(mi_data[[v]])
  }
}
mi_data <- droplevels(mi_data)

# Reconfirm survival auxiliary variables survived the input conversion.
if (!all(c(".mi_event", ".mi_nelson_aalen") %in% names(mi_data))) {
  stop_now("Survival auxiliary variables are absent from the MICE input.")
}
if (length(unique(mi_data$.mi_event)) != 2L ||
    length(unique(mi_data$.mi_nelson_aalen)) < 2L) {
  stop_now("Survival auxiliary variables have insufficient variation.")
}

# -----------------------------------------------------------------------------
# 10. Variable-specific MICE methods and predictor matrix
# -----------------------------------------------------------------------------

mi_method <- stats::setNames(
  rep("", ncol(mi_data)),
  names(mi_data)
)

for (v in mi_targets_with_missing) {
  x <- mi_data[[v]]

  if (is.numeric(x) || is.integer(x)) {
    mi_method[v] <- "pmm"

  } else if (is.ordered(x)) {
    mi_method[v] <- "polr"

  } else if (is.factor(x)) {
    observed_factor <- droplevels(x[!is.na(x)])
    n_levels <- nlevels(observed_factor)
    min_cell <- min(table(observed_factor))

    if (n_levels == 2L) {
      mi_method[v] <- if (min_cell < 10L) "cart" else "logreg"
    } else if (n_levels > 2L) {
      mi_method[v] <- if (min_cell < 10L) "cart" else "polyreg"
    } else {
      stop_now("Unsupported categorical structure for MICE target '", v, "'.")
    }

  } else {
    stop_now(
      "Unsupported class for MICE target '", v, "': ",
      paste(class(x), collapse = "/")
    )
  }
}

predictor_matrix <- mice::make.predictorMatrix(mi_data)
diag(predictor_matrix) <- 0L

# Auxiliary predictors are never imputed, but they can predict missing
# covariates.
auxiliary_only <- c(
  ".mi_event",
  ".mi_nelson_aalen",
  RWDID_FOODS
)
auxiliary_only <- intersect(auxiliary_only, names(mi_data))

mi_method[auxiliary_only] <- ""
predictor_matrix[auxiliary_only, ] <- 0L

# Explicitly retain the survival auxiliaries as predictors for every imputed
# covariate/source variable. Actual depression_time is not in mi_data.
for (v in mi_targets_with_missing) {
  predictor_matrix[v, ".mi_event"] <- 1L
  predictor_matrix[v, ".mi_nelson_aalen"] <- 1L
}

# Remove constant predictors only; do not alter the target cohort.
constant_predictors <- names(mi_data)[
  vapply(
    mi_data,
    function(x) length(unique(x[!is.na(x)])) <= 1L,
    logical(1)
  )
]
constant_predictors <- setdiff(
  constant_predictors,
  mi_targets_with_missing
)
if (length(constant_predictors) > 0L) {
  predictor_matrix[, constant_predictors] <- 0L
}

# No target is allowed to lose both survival auxiliaries.
for (v in mi_targets_with_missing) {
  if (predictor_matrix[v, ".mi_event"] != 1L ||
      predictor_matrix[v, ".mi_nelson_aalen"] != 1L) {
    stop_now(
      "Survival auxiliaries are not active predictors for target '", v, "'."
    )
  }

  if (sum(predictor_matrix[v, ] != 0L) == 0L) {
    stop_now("No usable predictors remain for target '", v, "'.")
  }
}

method_audit <- tibble::tibble(
  variable = names(mi_method),
  role = dplyr::case_when(
    names(mi_method) %in% mi_targets_with_missing ~
      "Imputation target",
    names(mi_method) %in% auxiliary_only ~
      "Auxiliary predictor only (not imputed)",
    TRUE ~
      "Model 3/source predictor (no missingness or passive source)"
  ),
  missing_n = purrr::map_int(
    names(mi_method),
    ~ sum(is.na(mi_data[[.x]]))
  ),
  observed_n = nrow(mi_data) - missing_n,
  method = unname(mi_method),
  class = purrr::map_chr(
    names(mi_method),
    ~ paste(class(mi_data[[.x]]), collapse = "/")
  ),
  n_observed_levels = purrr::map_int(
    names(mi_method),
    function(v) {
      x <- mi_data[[v]]
      if (is.factor(x)) nlevels(droplevels(x[!is.na(x)])) else NA_integer_
    }
  )
)
write_csv_utf8(
  method_audit,
  file.path(AUDIT_DIR, "MICE_variable_specific_methods.csv")
)

write_csv_utf8(
  as.data.frame(predictor_matrix, check.names = FALSE) %>%
    tibble::rownames_to_column("target_variable"),
  file.path(AUDIT_DIR, "MICE_predictor_matrix.csv")
)

# Explicit audit of the survival auxiliary predictors before MICE.
survival_predictor_audit <- tibble::tibble(
  target_variable = mi_targets_with_missing,
  event_predictor_active = vapply(
    mi_targets_with_missing,
    function(v) predictor_matrix[v, ".mi_event"] == 1L,
    logical(1)
  ),
  nelson_aalen_predictor_active = vapply(
    mi_targets_with_missing,
    function(v) predictor_matrix[v, ".mi_nelson_aalen"] == 1L,
    logical(1)
  )
)
write_csv_utf8(
  survival_predictor_audit,
  file.path(AUDIT_DIR, "MICE_survival_auxiliary_predictor_audit.csv")
)

# -----------------------------------------------------------------------------
# 11. Build analysis base and EID map; no complete-case participant deletion
# -----------------------------------------------------------------------------

ANALYSIS_BASE_VARS <- unique(c(
  "eid",
  "depression_time",
  "depression_status",
  "depression_baseline_dx",
  "lost_follow_up_status",
  MODEL3_COVARIATES,
  "bmi",
  "physical_activity",
  RWDID_FOODS,
  paste0(RWDID_FOODS, "_group_range"),
  paste0(RWDID_FOODS, "_group_range_num")
))

missing_analysis_base_vars <- setdiff(
  ANALYSIS_BASE_VARS,
  names(ukb_data_mi)
)
if (length(missing_analysis_base_vars) > 0L) {
  stop_now(
    "Final MI analysis base is missing: ",
    paste(missing_analysis_base_vars, collapse = ", ")
  )
}

mi_analysis_base <- ukb_data_mi %>%
  dplyr::select(dplyr::all_of(ANALYSIS_BASE_VARS))

mi_id_map <- tibble::tibble(
  mi_row = seq_len(nrow(mi_data)),
  eid = ukb_data_mi$eid
)

if (nrow(mi_id_map) != nrow(mi_data) ||
    !identical(mi_id_map$eid, ukb_data_mi$eid)) {
  stop_now("MICE row-to-EID map does not match the final MI cohort order.")
}

saveRDS(
  mi_analysis_base,
  file.path(DATA_DIR, "mi_analysis_base_full_cohort.rds")
)
saveRDS(
  mi_data,
  file.path(DATA_DIR, "ukb_covariates_mice_input_without_eid.rds")
)
saveRDS(
  ukb_data_covariates,
  file.path(DATA_DIR, "ukb_data_covariates_step0251_original_NA.rds")
)
write_csv_utf8(
  mi_id_map,
  file.path(DATA_DIR, "ukb_covariates_mice_row_to_eid.csv")
)

# -----------------------------------------------------------------------------
# 12. MICE prerequisites
# -----------------------------------------------------------------------------

all_model3_available <- all(MODEL3_COVARIATES %in% names(ukb_data_mi))
all_15_food_complete <- all(food_complete_status)
survival_auxiliary_available <- all(
  c(".mi_event", ".mi_nelson_aalen") %in% names(mi_data)
) &&
  length(unique(mi_data$.mi_event)) == 2L &&
  length(unique(mi_data$.mi_nelson_aalen)) >= 2L

nelson_aalen_scaled_variance_ok <-
  is.finite(stats::var(mi_data$.mi_nelson_aalen)) &&
  stats::var(mi_data$.mi_nelson_aalen) > 1e-4 &&
  abs(stats::var(mi_data$.mi_nelson_aalen) - 1) < 1e-8

MICE_PREREQUISITES <- tibble::tibble(
  prerequisite = c(
    "Step_02_5_1 covariate source loaded",
    "Food respondent cohort N is 180,484",
    "Original 13-variable complete-case count is 116,109",
    "Original 13-variable incomplete count is 64,375",
    "Historical complete-case eligible cohort N is 109,397",
    "Frozen Step_03 manifest exact EID match (if manifest exists)",
    "All 21 final Model 3 covariates available",
    "All 15 frozen RWDID food predictors available and complete",
    "Depression event and Nelson-Aalen auxiliaries available",
    "Standardized Nelson-Aalen variance is approximately 1 and > 1e-4",
    "At least one MICE target contains missing values",
    "MICE m is 50",
    "MICE maxit is 10"
  ),
  passed = c(
    TRUE,
    N_FOOD_RESPONDENTS == EXPECTED_FOOD_RESPONDENT_N,
    N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME ==
      EXPECTED_LEGACY_COMPLETE_CASE_N_BEFORE_OUTCOME,
    N_LEGACY_INCOMPLETE_BEFORE_OUTCOME ==
      EXPECTED_LEGACY_INCOMPLETE_N_BEFORE_OUTCOME,
    N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME ==
      EXPECTED_LEGACY_COMPLETE_CASE_N_AFTER_OUTCOME,
    if (file.exists(SPLIT_MANIFEST_FILE)) {
      isTRUE(manifest_reconciliation$exact_id_set_match[[1]])
    } else {
      TRUE
    },
    all_model3_available,
    all_15_food_complete,
    survival_auxiliary_available,
    nelson_aalen_scaled_variance_ok,
    length(mi_targets_with_missing) > 0L,
    MICE_M == 50L,
    MICE_MAXIT == 10L
  ),
  detail = c(
    "Loaded ./data/ukb_data_covariates.RData produced by Step_02_5_1",
    paste0("Observed N=", N_FOOD_RESPONDENTS),
    paste0("Observed complete cases=", N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME),
    paste0("Observed incomplete cases=", N_LEGACY_INCOMPLETE_BEFORE_OUTCOME),
    paste0("Observed eligible complete cases=", N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME),
    if (file.exists(SPLIT_MANIFEST_FILE)) {
      manifest_reconciliation$status[[1]]
    } else {
      "Manifest not present; exact-ID comparison not run"
    },
    paste0(sum(MODEL3_COVARIATES %in% names(ukb_data_mi)), "/21 available"),
    paste0(sum(food_complete_status), "/15 complete"),
    paste0(
      "Event unique=", length(unique(mi_data$.mi_event)),
      "; Nelson-Aalen unique=", length(unique(mi_data$.mi_nelson_aalen))
    ),
    paste0(
      "Standardized Nelson-Aalen mean=", signif(mean(mi_data$.mi_nelson_aalen), 8),
      "; SD=", signif(stats::sd(mi_data$.mi_nelson_aalen), 8),
      "; variance=", signif(stats::var(mi_data$.mi_nelson_aalen), 8)
    ),
    paste(mi_targets_with_missing, collapse = "; "),
    as.character(MICE_M),
    as.character(MICE_MAXIT)
  )
)
write_csv_utf8(
  MICE_PREREQUISITES,
  file.path(AUDIT_DIR, "MICE_prerequisite_audit.csv")
)

if (!all(MICE_PREREQUISITES$passed)) {
  stop_now(
    "One or more MICE prerequisites failed. MICE was not run. ",
    "See audit/MICE_prerequisite_audit.csv."
  )
}

# -----------------------------------------------------------------------------
# 13. Run MICE: exactly 50 imputations x 10 iterations
# -----------------------------------------------------------------------------

message("")
message("============================================================")
message("STEP_02_5_2 MICE V4.3 PARALLEL (mice 3.19.0 COMPATIBLE) - STEP_02_5_1-BASED COHORT")
message("============================================================")
message("Food respondent cohort N: ", N_FOOD_RESPONDENTS)
message("Final outcome-eligible MI cohort N: ", N_MI_COHORT)
message("Historical complete-case cohort N: ",
        N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME)
message("Historical original 13-variable exclusions before outcomes: ",
        N_LEGACY_INCOMPLETE_BEFORE_OUTCOME)
message("Final Model 3 covariates: ", length(MODEL3_COVARIATES))
message("MICE target variables with missingness: ",
        length(mi_targets_with_missing))
message("MICE imputations (m): ", MICE_M)
message("MICE iterations per imputation (maxit): ", MICE_MAXIT)
message("Total iteration-imputation combinations: ",
        MICE_M * MICE_MAXIT)
message("Survival auxiliaries: .mi_event + standardized .mi_nelson_aalen")
message("Nelson-Aalen standardized variance: ", signif(stats::var(mi_data$.mi_nelson_aalen), 8))
message("Parallel workers selected: ", MICE_N_CORE, " / maximum ", MICE_N_CORE_MAX)
message("Live progress bar: ", MICE_PROGRESS_ENABLED, " (one update per completed imputation)")
message("============================================================")

set.seed(MICE_SEED)

mice_run_error <- NULL
mice_run_started_at <- Sys.time()

run_mice_with_future <- function() {
  # Preserve any future plan already active in the user's R session.
  old_future_plan <- future::plan()
  on.exit(future::plan(old_future_plan), add = TRUE)

  # Portable PSOCK-based multisession workers work on Linux, Windows and macOS.
  future::plan(future::multisession, workers = MICE_N_CORE)

  # Use progressr to relay progress conditions from parallel workers.
  # The bar advances once for each completed imputation chain (50 updates).
  chain_results <- progressr::with_progress(
    {
      p <- progressr::progressor(steps = MICE_M)

      future.apply::future_lapply(
        X = seq_len(MICE_M),
        FUN = function(imputation_id,
                       data,
                       method,
                       predictor_matrix,
                       maxit) {
          chain_started <- Sys.time()

          chain_fit <- mice::mice(
            data = data,
            m = 1L,
            maxit = maxit,
            method = method,
            predictorMatrix = predictor_matrix,
            printFlag = FALSE,
            remove.constant = TRUE,
            remove.collinear = TRUE,
            ridge = 1e-05
          )

          chain_finished <- Sys.time()
          elapsed_chain <- as.numeric(
            difftime(chain_finished, chain_started, units = "secs")
          )
          worker_pid <- Sys.getpid()

          # Report only after a chain has actually completed.
          p(message = sprintf(
            "Imputation %02d/%02d completed | PID %s | %.1f min",
            imputation_id,
            MICE_M,
            worker_pid,
            elapsed_chain / 60
          ))

          list(
            imputation_id = as.integer(imputation_id),
            mids = chain_fit,
            worker_pid = worker_pid,
            worker_host = as.character(Sys.info()[["nodename"]]),
            started_at = as.character(chain_started),
            finished_at = as.character(chain_finished),
            elapsed_seconds = elapsed_chain
          )
        },
        data = mi_data,
        method = mi_method,
        predictor_matrix = predictor_matrix,
        maxit = MICE_MAXIT,
        future.seed = MICE_SEED,
        future.packages = c("mice", "progressr"),
        future.scheduling = MICE_FUTURE_SCHEDULING
      )
    },
    handlers = progressr::handler_txtprogressbar(),
    enable = MICE_PROGRESS_ENABLED
  )

  if (length(chain_results) != MICE_M) {
    stop_now(
      "Parallel MICE returned ", length(chain_results),
      " chains; expected ", MICE_M, "."
    )
  }

  chain_mids <- lapply(chain_results, `[[`, "mids")
  chain_valid <- vapply(
    chain_mids,
    function(x) inherits(x, "mids") && x$m == 1L &&
      x$iteration == MICE_MAXIT,
    logical(1)
  )
  if (!all(chain_valid)) {
    stop_now(
      "At least one parallel MICE chain did not return a valid m=1, maxit=",
      MICE_MAXIT, " mids object."
    )
  }

  # Combine the 50 independent mids objects into one standard mids object.
  combined_mids <- Reduce(mice::ibind, chain_mids)

  # ibind() retains only the first block's loggedEvents in some mice versions.
  # Rebuild the event log from all 50 chains so QC does not lose information.
  event_parts <- lapply(seq_along(chain_mids), function(i) {
    ev <- chain_mids[[i]]$loggedEvents
    if (is.null(ev) || nrow(ev) == 0L) return(NULL)
    ev <- as.data.frame(ev)
    if ("im" %in% names(ev)) ev$im <- i
    ev
  })
  event_parts <- Filter(Negate(is.null), event_parts)
  if (length(event_parts)) {
    combined_mids$loggedEvents <- do.call(rbind, event_parts)
    rownames(combined_mids$loggedEvents) <- NULL
  } else {
    combined_mids$loggedEvents <- NULL
  }

  chain_run_audit <- tibble::tibble(
    imputation_id = vapply(chain_results, `[[`, integer(1), "imputation_id"),
    worker_pid = vapply(chain_results, `[[`, integer(1), "worker_pid"),
    worker_host = vapply(chain_results, `[[`, character(1), "worker_host"),
    started_at = vapply(chain_results, `[[`, character(1), "started_at"),
    finished_at = vapply(chain_results, `[[`, character(1), "finished_at"),
    elapsed_seconds = vapply(
      chain_results, `[[`, numeric(1), "elapsed_seconds"
    )
  )

  list(
    mids = combined_mids,
    chain_run_audit = chain_run_audit
  )
}

mice_run_clock <- system.time({
  mice_run_result <- tryCatch(
    run_mice_with_future(),
    error = function(e) {
      mice_run_error <<- conditionMessage(e)
      NULL
    }
  )
})
mice_run_finished_at <- Sys.time()
mice_elapsed_seconds <- as.numeric(mice_run_clock[["elapsed"]])

if (is.null(mice_run_result)) {
  write_csv_utf8(
    tibble::tibble(
      run_status = "FAILED",
      error = mice_run_error,
      m = MICE_M,
      maxit = MICE_MAXIT,
      seed = MICE_SEED,
      future_parallel = MICE_PARALLEL,
      future_backend = "future.apply::future_lapply + future::multisession",
      n_core = MICE_N_CORE,
      started_at = as.character(mice_run_started_at),
      finished_at = as.character(mice_run_finished_at),
      elapsed_seconds = mice_elapsed_seconds
    ),
    file.path(AUDIT_DIR, "MICE_run_failure.csv")
  )
  stop_now("Parallel MICE failed: ", mice_run_error)
}

ukb_data_covariates_mids <- mice_run_result$mids
chain_run_audit <- mice_run_result$chain_run_audit
workers_observed <- length(unique(chain_run_audit$worker_pid))
parallel_chain_audit_observed <-
  nrow(chain_run_audit) == MICE_M &&
  identical(sort(chain_run_audit$imputation_id), seq_len(MICE_M)) &&
  workers_observed >= 1L && workers_observed <= MICE_N_CORE

if (!parallel_chain_audit_observed) {
  stop_now(
    "Parallel chain audit failed. Expected exactly ", MICE_M,
    " completed chains and no more than ", MICE_N_CORE, " workers."
  )
}

write_csv_utf8(
  chain_run_audit,
  file.path(AUDIT_DIR, "MICE_parallel_chain_audit.csv")
)

# Save a candidate object for forensic inspection, but do not overwrite the
# downstream MIDS file until survival-auxiliary and residual-missingness QC pass.
MIDS_CANDIDATE_FILE <- file.path(
  DATA_DIR,
  "ukb_covariates_mids_m50_iter10_candidate.rds"
)
saveRDS(ukb_data_covariates_mids, MIDS_CANDIDATE_FILE)

if (ukb_data_covariates_mids$m != MICE_M ||
    ukb_data_covariates_mids$iteration != MICE_MAXIT) {
  stop_now(
    "The candidate MIDS object does not report m=50 and maxit=10 as requested."
  )
}

parallel_run_audit <- tibble::tibble(
  run_status = "COMPLETED",
  parallel_requested = MICE_PARALLEL,
  parallel_chain_audit_observed = parallel_chain_audit_observed,
  backend = "future.apply::future_lapply + future::multisession; one m=1 MICE chain per task; mice::ibind",
  mice_version = MICE_VERSION,
  available_cpu_slots = MICE_AVAILABLE_CPU_SLOTS,
  available_worker_slots_after_reserving_one = MICE_AVAILABLE_WORKER_SLOTS,
  workers_selected = MICE_N_CORE,
  distinct_worker_processes_observed = workers_observed,
  maximum_workers_requested = MICE_N_CORE_MAX,
  completed_chains = nrow(chain_run_audit),
  imputations = MICE_M,
  iterations_per_imputation = MICE_MAXIT,
  total_iteration_imputation_combinations = MICE_M * MICE_MAXIT,
  seed = MICE_SEED,
  started_at = as.character(mice_run_started_at),
  finished_at = as.character(mice_run_finished_at),
  elapsed_seconds = mice_elapsed_seconds,
  elapsed_minutes = mice_elapsed_seconds / 60
)
write_csv_utf8(
  parallel_run_audit,
  file.path(AUDIT_DIR, "MICE_parallel_run_audit.csv")
)

# Check that mice did not automatically remove the two survival auxiliaries
# from every imputation model. This specifically addresses the issue seen in
# the previous V3.1 loggedEvents output.
logged_events <- ukb_data_covariates_mids$loggedEvents

if (is.null(logged_events) || nrow(logged_events) == 0L) {
  logged_events_export <- tibble::tibble(
    message = "No logged MICE events."
  )
} else {
  logged_events_export <- as.data.frame(logged_events)
}

write_csv_utf8(
  logged_events_export,
  file.path(AUDIT_DIR, "MICE_logged_events.csv")
)

if (!is.null(logged_events) && nrow(logged_events) > 0L &&
    "out" %in% names(logged_events)) {
  dropped_survival_aux <- intersect(
    c(".mi_event", ".mi_nelson_aalen"),
    as.character(logged_events$out)
  )
  if (length(dropped_survival_aux) > 0L) {
    write_csv_utf8(
      tibble::tibble(
        run_status = "FAILED_SURVIVAL_AUXILIARY_REMOVED",
        removed_auxiliaries = paste(unique(dropped_survival_aux), collapse = ";"),
        candidate_mids_file = MIDS_CANDIDATE_FILE,
        final_mids_published = FALSE
      ),
      file.path(AUDIT_DIR, "MICE_survival_auxiliary_QC_failure.csv")
    )
    stop_now(
      "MICE logged automatic removal of survival auxiliary predictor(s): ",
      paste(unique(dropped_survival_aux), collapse = ", "),
      ". Candidate MIDS saved for inspection; final downstream MIDS was NOT overwritten."
    )
  }
}

used_predictor_matrix <- ukb_data_covariates_mids$predictorMatrix
survival_predictor_used <- tibble::tibble(
  target_variable = mi_targets_with_missing,
  event_predictor_used = vapply(
    mi_targets_with_missing,
    function(v) {
      v %in% rownames(used_predictor_matrix) &&
        ".mi_event" %in% colnames(used_predictor_matrix) &&
        used_predictor_matrix[v, ".mi_event"] != 0
    },
    logical(1)
  ),
  nelson_aalen_predictor_used = vapply(
    mi_targets_with_missing,
    function(v) {
      v %in% rownames(used_predictor_matrix) &&
        ".mi_nelson_aalen" %in% colnames(used_predictor_matrix) &&
        used_predictor_matrix[v, ".mi_nelson_aalen"] != 0
    },
    logical(1)
  )
)
write_csv_utf8(
  survival_predictor_used,
  file.path(AUDIT_DIR, "MICE_survival_auxiliary_predictors_used.csv")
)

if (!all(survival_predictor_used$event_predictor_used) ||
    !all(survival_predictor_used$nelson_aalen_predictor_used)) {
  stop_now(
    "The final MIDS predictor matrix does not retain both survival ",
    "auxiliaries for every imputation target. See ",
    "audit/MICE_survival_auxiliary_predictors_used.csv."
  )
}

# -----------------------------------------------------------------------------
# 14. Post-imputation derivation helper for Model 3 grouped covariates
# -----------------------------------------------------------------------------

derive_model3_after_imputation <- function(data) {
  if ("bmi" %in% names(data)) {
    data$bmi_group <- dplyr::case_when(
      is.na(data$bmi) ~ NA_character_,
      data$bmi < 18.5 ~ "Underweight (<18.5)",
      data$bmi < 25 ~ "Normal weight (18.5 to <25)",
      data$bmi < 30 ~ "Overweight (25 to <30)",
      data$bmi >= 30 ~ "Obese (>=30)",
      TRUE ~ NA_character_
    )
    data$bmi_group <- factor(
      data$bmi_group,
      levels = c(
        "Underweight (<18.5)",
        "Normal weight (18.5 to <25)",
        "Overweight (25 to <30)",
        "Obese (>=30)"
      )
    )
  }

  if ("physical_activity" %in% names(data)) {
    data$physical_activity_proup <- dplyr::case_when(
      is.na(data$physical_activity) ~ NA_character_,
      data$physical_activity >= 3000 ~ "High physical activity",
      TRUE ~ "Low physical activity"
    )
    data$physical_activity_proup <- factor(
      data$physical_activity_proup,
      levels = c(
        "Low physical activity",
        "High physical activity"
      )
    )
  }

  data
}

complete_mi_dataset <- function(
    mids_object,
    imputation_number,
    id_map) {

  if (length(imputation_number) != 1L ||
      is.na(imputation_number) ||
      imputation_number < 1L ||
      imputation_number > mids_object$m) {
    stop("Invalid imputation_number supplied to complete_mi_dataset().")
  }

  completed <- mice::complete(
    mids_object,
    action = imputation_number
  )

  completed <- derive_model3_after_imputation(completed)

  completed$eid <- id_map$eid[
    match(seq_len(nrow(completed)), id_map$mi_row)
  ]

  if (anyNA(completed$eid) || anyDuplicated(completed$eid) > 0L) {
    stop("EID restoration failed in complete_mi_dataset().")
  }

  completed
}

helper_source <- c(
  "derive_model3_after_imputation <- function(data) {",
  "  if ('bmi' %in% names(data)) {",
  "    data$bmi_group <- dplyr::case_when(is.na(data$bmi) ~ NA_character_, data$bmi < 18.5 ~ 'Underweight (<18.5)', data$bmi < 25 ~ 'Normal weight (18.5 to <25)', data$bmi < 30 ~ 'Overweight (25 to <30)', data$bmi >= 30 ~ 'Obese (>=30)', TRUE ~ NA_character_)",
  "    data$bmi_group <- factor(data$bmi_group, levels = c('Underweight (<18.5)', 'Normal weight (18.5 to <25)', 'Overweight (25 to <30)', 'Obese (>=30)'))",
  "  }",
  "  if ('physical_activity' %in% names(data)) {",
  "    data$physical_activity_proup <- dplyr::case_when(is.na(data$physical_activity) ~ NA_character_, data$physical_activity >= 3000 ~ 'High physical activity', TRUE ~ 'Low physical activity')",
  "    data$physical_activity_proup <- factor(data$physical_activity_proup, levels = c('Low physical activity', 'High physical activity'))",
  "  }",
  "  data",
  "}",
  "",
  "complete_mi_dataset <- function(mids_object, imputation_number, id_map) {",
  "  if (length(imputation_number) != 1L || is.na(imputation_number) || imputation_number < 1L || imputation_number > mids_object$m) stop('Invalid imputation_number.')",
  "  completed <- mice::complete(mids_object, action = imputation_number)",
  "  completed <- derive_model3_after_imputation(completed)",
  "  completed$eid <- id_map$eid[match(seq_len(nrow(completed)), id_map$mi_row)]",
  "  if (anyNA(completed$eid) || anyDuplicated(completed$eid) > 0L) stop('EID restoration failed.')",
  "  completed",
  "}"
)

writeLines(
  helper_source,
  con = file.path(OUT_DIR, "MI_derive_Model3_covariates_helper.R"),
  useBytes = TRUE
)

derived_rules <- tibble::tibble(
  analysis_variable = c(
    "bmi_group",
    "physical_activity_proup",
    "sedentary_group"
  ),
  imputed_source_variable = c(
    "bmi",
    "physical_activity",
    "sedentary_group"
  ),
  derivation = c(
    "<18.5; 18.5 to <25; 25 to <30; >=30 kg/m2",
    ">=3000 MET-min/week = High; otherwise Low",
    "Direct categorical imputation; Step_02_5_1 output does not retain sedentary_score"
  )
)
write_csv_utf8(
  derived_rules,
  file.path(AUDIT_DIR, "MICE_post_imputation_derived_covariate_rules.csv")
)

# -----------------------------------------------------------------------------
# 15. Post-imputation QC across all 50 completed datasets
# -----------------------------------------------------------------------------

residual_missingness_list <- vector("list", MICE_M)

for (imp in seq_len(MICE_M)) {
  completed_imp <- mice::complete(
    ukb_data_covariates_mids,
    action = imp
  )
  completed_imp <- derive_model3_after_imputation(completed_imp)

  residual_vars <- MODEL3_COVARIATES
  missing_after <- vapply(
    residual_vars,
    function(v) {
      if (!v %in% names(completed_imp)) return(NA_integer_)
      sum(is.na(completed_imp[[v]]))
    },
    integer(1)
  )

  residual_missingness_list[[imp]] <- tibble::tibble(
    imputation = imp,
    variable = residual_vars,
    n_missing_after_imputation = as.integer(missing_after)
  )

  rm(completed_imp)
  if (imp %% 5L == 0L) {
    invisible(gc())
    message("Post-imputation residual-missingness QC: ", imp, "/", MICE_M)
  }
}

residual_missingness <- dplyr::bind_rows(
  residual_missingness_list
)
write_csv_utf8(
  residual_missingness,
  file.path(TABLE_DIR, "MICE_residual_missingness_all_50_imputations.csv")
)

if (anyNA(residual_missingness$n_missing_after_imputation) ||
    any(residual_missingness$n_missing_after_imputation > 0L)) {
  stop_now(
    "At least one final Model 3 covariate remains missing in one or more ",
    "completed imputations. See MICE_residual_missingness_all_50_imputations.csv."
  )
}

# -----------------------------------------------------------------------------
# 16. MICE trace plot and diagnostic outputs
# -----------------------------------------------------------------------------

trace_pdf <- file.path(
  FIGURE_DIR,
  "Figure_Sx_MICE_trace_plots.pdf"
)

grDevices::pdf(
  trace_pdf,
  width = 10,
  height = 7,
  onefile = TRUE
)

trace_plot_error <- NULL
tryCatch(
  {
    trace_plot_obj <- plot(ukb_data_covariates_mids)
    if (!is.null(trace_plot_obj)) {
      print(trace_plot_obj)
    }
  },
  error = function(e) {
    trace_plot_error <<- conditionMessage(e)
  }
)

grDevices::dev.off()

trace_file_size <- if (file.exists(trace_pdf)) {
  file.info(trace_pdf)$size
} else {
  0
}

trace_plot_audit <- tibble::tibble(
  file = trace_pdf,
  exists = file.exists(trace_pdf),
  size_bytes = trace_file_size,
  plot_error = ifelse(
    is.null(trace_plot_error),
    "",
    trace_plot_error
  ),
  status = ifelse(
    file.exists(trace_pdf) && trace_file_size > 1000 &&
      is.null(trace_plot_error),
    "EXPORTED",
    "REVIEW_REQUIRED"
  )
)
write_csv_utf8(
  trace_plot_audit,
  file.path(AUDIT_DIR, "MICE_trace_plot_export_audit.csv")
)

# Publish the final MIDS file only after survival-auxiliary retention and
# all-50-imputation residual-missingness QC have passed.
MIDS_FILE <- file.path(
  DATA_DIR,
  "ukb_covariates_mids_m50_iter10.rds"
)
saveRDS(ukb_data_covariates_mids, MIDS_FILE)

if (!file.exists(MIDS_FILE) ||
    ukb_data_covariates_mids$m != MICE_M ||
    ukb_data_covariates_mids$iteration != MICE_MAXIT) {
  stop_now("Final MIDS publication check failed.")
}

# -----------------------------------------------------------------------------
# 17. Save final objects and run metadata
# -----------------------------------------------------------------------------

saveRDS(
  ukb_data_mi,
  file.path(DATA_DIR, "ukb_data_final_MI_eligible_cohort_original_covariates.rds")
)

mi_metadata <- tibble::tibble(
  item = c(
    "food_respondent_source_N",
    "final_MI_eligible_N",
    "final_MI_events",
    "final_MI_non_events",
    "legacy_complete_case_N_before_outcome",
    "legacy_incomplete_covariate_N_before_outcome",
    "legacy_complete_case_N_after_outcome",
    "model3_covariates_expected",
    "model3_covariates_available",
    "MICE_m",
    "MICE_maxit",
    "MICE_total_iteration_imputation_units",
    "MICE_seed",
    "MICE_future_apply_parallel",
    "MICE_future_backend",
    "MICE_available_cpu_slots",
    "MICE_workers_selected",
    "MICE_workers_maximum",
    "MICE_elapsed_seconds",
    "mice_package_version",
    "future_package_version",
    "future_apply_package_version",
    "parallelly_package_version",
    "progressr_package_version",
    "progress_bar_enabled",
    "nelson_aalen_raw_variance",
    "nelson_aalen_standardized_mean",
    "nelson_aalen_standardized_sd",
    "nelson_aalen_standardized_variance",
    "MICE_run_status",
    "survival_event_auxiliary",
    "survival_nelson_aalen_auxiliary",
    "survival_followup_time_used_as_predictor",
    "food_exposure_predictors",
    "MICE_target_variables_with_missingness"
  ),
  value = c(
    N_FOOD_RESPONDENTS,
    N_MI_COHORT,
    N_MI_EVENTS,
    N_MI_NON_EVENTS,
    N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME,
    N_LEGACY_INCOMPLETE_BEFORE_OUTCOME,
    N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME,
    length(MODEL3_COVARIATES),
    length(intersect(MODEL3_COVARIATES, names(ukb_data_mi))),
    MICE_M,
    MICE_MAXIT,
    MICE_M * MICE_MAXIT,
    MICE_SEED,
    MICE_PARALLEL,
    "future.apply::future_lapply + future::multisession; mice::ibind",
    MICE_AVAILABLE_CPU_SLOTS,
    MICE_N_CORE,
    MICE_N_CORE_MAX,
    mice_elapsed_seconds,
    MICE_VERSION,
    FUTURE_VERSION,
    FUTURE_APPLY_VERSION,
    PARALLELLY_VERSION,
    PROGRESSR_VERSION,
    MICE_PROGRESS_ENABLED,
    stats::var(nelson_aalen_raw),
    mean(mi_data$.mi_nelson_aalen),
    stats::sd(mi_data$.mi_nelson_aalen),
    stats::var(mi_data$.mi_nelson_aalen),
    "COMPLETED",
    ".mi_event",
    ".mi_nelson_aalen",
    "NO",
    paste(RWDID_FOODS, collapse = ";"),
    paste(mi_targets_with_missing, collapse = ";")
  )
)
write_csv_utf8(
  mi_metadata,
  file.path(OUT_DIR, "MICE_run_metadata.csv")
)

mice_timing_audit <- tibble::tibble(
  started_at = as.character(mice_run_started_at),
  finished_at = as.character(mice_run_finished_at),
  elapsed_seconds = mice_elapsed_seconds,
  elapsed_minutes = mice_elapsed_seconds / 60,
  m = MICE_M,
  maxit = MICE_MAXIT,
  total_iteration_imputation_combinations = MICE_M * MICE_MAXIT,
  parallel = MICE_PARALLEL,
  n_core = MICE_N_CORE,
  mice_version = MICE_VERSION
)
write_csv_utf8(
  mice_timing_audit,
  file.path(AUDIT_DIR, "MICE_runtime_audit.csv")
)

methodology_lines <- c(
  "Multiple-imputation specification - Step_02_5_2 V4.3 PARALLEL",
  "===============================================================",
  paste0("Imputations (m): ", MICE_M),
  paste0("Iterations per imputation (maxit): ", MICE_MAXIT),
  paste0("Total iteration-imputation combinations: ", MICE_M * MICE_MAXIT),
  paste0("Random seed: ", MICE_SEED),
  paste0("Future-based parallel: ", MICE_PARALLEL),
  paste0("Parallel workers selected: ", MICE_N_CORE),
  paste0("Maximum workers allowed: ", MICE_N_CORE_MAX),
  "Backend: future.apply::future_lapply using future::multisession; one independent m=1 MICE chain per task; combine with mice::ibind.",
  "A progressr text progress bar reports each completed imputation chain in the main R session.",
  "The number of workers is limited by scheduler/container-aware available CPU slots, with one slot reserved.",
  paste0("mice version: ", MICE_VERSION),
  paste0("future version: ", FUTURE_VERSION),
  paste0("future.apply version: ", FUTURE_APPLY_VERSION),
  paste0("parallelly version: ", PARALLELLY_VERSION),
  paste0("progressr version: ", PROGRESSR_VERSION),
  paste0("Live progress bar enabled: ", MICE_PROGRESS_ENABLED),
  paste0("Nelson-Aalen raw variance: ", signif(stats::var(nelson_aalen_raw), 8)),
  paste0("Nelson-Aalen standardized mean: ", signif(mean(mi_data$.mi_nelson_aalen), 8)),
  paste0("Nelson-Aalen standardized SD: ", signif(stats::sd(mi_data$.mi_nelson_aalen), 8)),
  paste0("Nelson-Aalen standardized variance: ", signif(stats::var(mi_data$.mi_nelson_aalen), 8)),
  "Nelson-Aalen was standardized using the cohort mean and SD before inclusion as a survival auxiliary predictor; this rescaling does not alter its rank or underlying information.",
  "",
  "Source cohort and population:",
  paste0("The master population is the ", N_FOOD_RESPONDENTS,
         " participant dietary-QC cohort in ukb_data_food_group.RData."),
  "Covariates are loaded from ukb_data_covariates.RData, generated by the user's Step_02_5_1 script. This MICE script does not rebuild or recode the covariates.",
  "Outcome and cancer data are joined using the original keys recorded in the user's main-analysis log.",
  "The original outcome eligibility restrictions are applied in the original order: lost_follow_up_status == 0; depression_time > 0; depression_baseline_dx != 1.",
  "No complete-case covariate filter is applied before MICE.",
  "",
  "Historical complete-case reconstruction:",
  "The original 13-variable complete-case filter is reconstructed only for audit and comparison. It is not used to remove participants from the MI cohort.",
  paste0("Historical complete cases before outcome restrictions: ",
         N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME),
  paste0("Historical participants with >=1 missing original filter covariate: ",
         N_LEGACY_INCOMPLETE_BEFORE_OUTCOME),
  paste0("Historical complete-case eligible cohort after outcome restrictions: ",
         N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME),
  "",
  "Imputation model:",
  "Only Model 3 covariates and their continuous source variables are imputed.",
  "Food exposures, depression event status, and follow-up time are not imputed.",
  "The 15 frozen RWDID food exposures are included as auxiliary predictors when complete.",
  "The depression event indicator and Nelson-Aalen cumulative baseline hazard are included as survival auxiliary predictors.",
  "Raw depression follow-up time is retained in the analysis base for Cox modelling but is not used as an imputation predictor.",
  "Continuous variables are imputed using predictive mean matching (PMM).",
  "Binary categorical variables are imputed using logistic regression (logreg), with CART fallback for sparse observed categories.",
  "Unordered categorical variables with more than two levels are imputed using polytomous logistic regression (polyreg), with CART fallback for sparse observed categories.",
  "BMI and physical activity are imputed on their continuous source scales; bmi_group and physical_activity_proup are reconstructed after each imputation using the original cut-points.",
  "The Step_02_5_1 output does not retain sedentary_score; sedentary_group is therefore imputed directly as a categorical covariate.",
  "Household income preserves the Step_02_5_1 coding: -1 and -3 are missing; observed response categories are treated as categorical levels.",
  "",
  "Assumptions and inference:",
  "The primary identifying assumption is Missing At Random (MAR), conditional on the variables included in the imputation model. MAR cannot be verified from observed data.",
  "The same Cox model must be fitted in each of the 50 completed datasets and estimates must be pooled using Rubin's rules.",
  "Do not use a single completed dataset for inferential analyses.",
  "The frozen RWDID food components, scoring intervals, and beta weights must not be re-estimated in the MI cohort."
)
writeLines(
  methodology_lines,
  con = file.path(OUT_DIR, "MICE_methodology_specification.txt"),
  useBytes = TRUE
)

readme_lines <- c(
  "STEP_02_5_2 MICE V4.3 PARALLEL - STEP_02_5_1 BASED, m=50, maxit=10",
  "====================================================================",
  paste0("Food respondent cohort N: ", N_FOOD_RESPONDENTS),
  paste0("Final MI eligible cohort N: ", N_MI_COHORT),
  paste0("Final MI events: ", N_MI_EVENTS),
  paste0("Historical complete-case cohort after outcome filters: ",
         N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME),
  paste0("Historical original 13-variable exclusions before outcome filters: ",
         N_LEGACY_INCOMPLETE_BEFORE_OUTCOME),
  paste0("MICE imputations: ", MICE_M),
  paste0("MICE iterations per imputation: ", MICE_MAXIT),
  paste0("Total iteration-imputation combinations: ", MICE_M * MICE_MAXIT),
  paste0("MICE seed: ", MICE_SEED),
  paste0("Future-based parallel: ", MICE_PARALLEL),
  paste0("Workers selected (maximum 6): ", MICE_N_CORE),
  paste0("Live progress bar enabled: ", MICE_PROGRESS_ENABLED),
  paste0("Nelson-Aalen standardized variance: ", signif(stats::var(mi_data$.mi_nelson_aalen), 8)),
  "Backend: future.apply::future_lapply; future::multisession; mice::ibind; progressr",
  paste0("Elapsed seconds: ", round(mice_elapsed_seconds, 2)),
  "MICE run status: COMPLETED",
  "",
  "Important:",
  "1. This script uses the covariate output from Step_02_5_1. It does not load or rebuild raw covariates.",
  "2. No original dietary-QC or outcome eligibility rule was added or changed.",
  "3. The original 13-variable complete-case filter is audited but is NOT applied to the MI cohort.",
  "4. The MICE model imputes covariates only; foods, depression status, and follow-up time are not imputed.",
  "5. Use all 50 completed datasets and Rubin's rules for inferential analyses.",
  "6. Check the exact frozen-manifest comparison before interpreting the MI sensitivity analysis.",
  "",
  "Main outputs:",
  "- cohort_flow.csv",
  "- MICE_run_metadata.csv",
  "- MICE_methodology_specification.txt",
  "- tables/Table_Sx_Model3_covariate_missingness.csv",
  "- tables/Table_Sx_Model3_missingness_patterns.csv",
  "- tables/Complete_case_exclusion_reconciliation_before_outcome.csv",
  "- audit/complete_case_vs_frozen_Step03_manifest.csv",
  "- audit/MICE_variable_specific_methods.csv",
  "- audit/MICE_predictor_matrix.csv",
  "- audit/MICE_parallel_configuration_audit.csv",
  "- audit/MICE_parallel_run_audit.csv",
  "- audit/MICE_parallel_chain_audit.csv",
  "- audit/MICE_survival_auxiliary_predictors_used.csv",
  "- audit/MICE_logged_events.csv",
  "- audit/Nelson_Aalen_standardization_audit.csv",
  "- audit/Survival_auxiliary_variable_audit.csv",
  "- tables/MICE_residual_missingness_all_50_imputations.csv",
  "- figures/Figure_Sx_MICE_trace_plots.pdf",
  "- data/mi_analysis_base_full_cohort.rds",
  "- data/ukb_covariates_mids_m50_iter10.rds",
  "- data/ukb_covariates_mice_row_to_eid.csv",
  "- MI_derive_Model3_covariates_helper.R",
  "",
  "Downstream use:",
  "output_dir <- './results/Step_02/Step_02_5_2_MICE_MISSINGNESS_V4_2_STEP0251_BASED_M50_ITER10_PARALLEL_MICE3190_COMPAT'",
  "source(file.path(output_dir, 'MI_derive_Model3_covariates_helper.R'))",
  "mids <- readRDS(file.path(output_dir, 'data/ukb_covariates_mids_m50_iter10.rds'))",
  "id_map <- read.csv(file.path(output_dir, 'data/ukb_covariates_mice_row_to_eid.csv'))",
  "dat_imp1 <- complete_mi_dataset(mids, 1L, id_map)"
)
writeLines(
  readme_lines,
  con = file.path(OUT_DIR, "README_MICE_analysis.txt"),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(OUT_DIR, "sessionInfo.txt"),
  useBytes = TRUE
)

# -----------------------------------------------------------------------------
# 18. Console summary
# -----------------------------------------------------------------------------

cat("\n============================================================\n")
cat("STEP_02_5_2 MICE V4.3 PARALLEL (mice 3.19.0 COMPATIBLE) STEP_02_5_1-BASED COMPLETED\n")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("RData object loading: PASS\n")
cat("Food respondent cohort N: ", N_FOOD_RESPONDENTS, "\n", sep = "")
cat("Final MI eligible cohort N: ", N_MI_COHORT, "\n", sep = "")
cat("Final MI events: ", N_MI_EVENTS, "\n", sep = "")
cat("Final MI non-events: ", N_MI_NON_EVENTS, "\n", sep = "")
cat("Historical complete-case N before outcome filters: ",
    N_LEGACY_COMPLETE_CASE_BEFORE_OUTCOME, "\n", sep = "")
cat("Historical incomplete N before outcome filters: ",
    N_LEGACY_INCOMPLETE_BEFORE_OUTCOME, "\n", sep = "")
cat("Historical complete-case N after outcome filters: ",
    N_LEGACY_COMPLETE_CASE_AFTER_OUTCOME, "\n", sep = "")
cat("Final Model 3 covariates: ", length(MODEL3_COVARIATES), "/21\n", sep = "")
cat("MICE imputations (m): ", MICE_M, "\n", sep = "")
cat("MICE iterations (maxit): ", MICE_MAXIT, "\n", sep = "")
cat("MICE future.apply parallel: ", MICE_PARALLEL, "\n", sep = "")
cat("MICE workers selected: ", MICE_N_CORE, " (maximum ", MICE_N_CORE_MAX, ")\n", sep = "")
cat("MICE elapsed seconds: ", round(mice_elapsed_seconds, 2), "\n", sep = "")
cat("MICE package version: ", MICE_VERSION, "\n", sep = "")
cat("Total iteration-imputation combinations: ",
    MICE_M * MICE_MAXIT, "\n", sep = "")
cat("Survival auxiliaries retained: event + standardized Nelson-Aalen\n")
cat("Nelson-Aalen standardized mean: ", signif(mean(mi_data$.mi_nelson_aalen), 8), "\n", sep = "")
cat("Nelson-Aalen standardized SD: ", signif(stats::sd(mi_data$.mi_nelson_aalen), 8), "\n", sep = "")
cat("Nelson-Aalen standardized variance: ", signif(stats::var(mi_data$.mi_nelson_aalen), 8), "\n", sep = "")
cat("Live progress bar enabled: ", MICE_PROGRESS_ENABLED, "\n", sep = "")
cat("progressr package version: ", PROGRESSR_VERSION, "\n", sep = "")
cat("Final MIDS published after QC: ", file.exists(MIDS_FILE), "\n", sep = "")
cat("Parallel chain audit confirmed: ", parallel_chain_audit_observed, "\n", sep = "")
cat("Distinct worker processes observed: ", workers_observed, "\n", sep = "")
cat("MICE status: COMPLETED\n")
cat("IMPORTANT: downstream pooled Cox models must use all 50 imputations and Rubin's rules.\n")
cat("============================================================\n")
