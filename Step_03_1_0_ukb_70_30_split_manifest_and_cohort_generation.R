# =============================================================================
# STEP_03_1_0
# UK Biobank 70/30 split manifest and cohort generation
#
# Purpose:
#   1. Reconstruct the eligible depression cohort using the original
#      Step_03_1_2 REF2 cohort-definition rules.
#   2. Create the 70/30 split manifest once, or reuse the existing manifest
#      without replacing it.
#   3. Save all split-related outputs directly under:
#        ./results/ukb_70_30_split/
#
# Important:
#   - This script does NOT run food-group association models or generate plots.
#   - An existing ukb_70_30_split_manifest.csv is NEVER overwritten.
#   - If an existing manifest does not match the current eligible cohort or
#     split settings, the script stops; it does not silently create a new split.
#   - No files or folders outside SPLIT_DIR are created, modified, or deleted.
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
})

# -----------------------------------------------------------------------------
# 0. Global settings
# -----------------------------------------------------------------------------

SPLIT_SEED <- 20261103L
TRAIN_PROP <- 0.70

SPLIT_DIR <- "./results/ukb_70_30_split"
SPLIT_MANIFEST_FILE <- file.path(
  SPLIT_DIR,
  "ukb_70_30_split_manifest.csv"
)

dir.create(
  SPLIT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!dir.exists(SPLIT_DIR)) {
  stop("STOP: Could not create output directory: ", SPLIT_DIR)
}

# -----------------------------------------------------------------------------
# 1. Load the four original UK Biobank source datasets
# -----------------------------------------------------------------------------

load_required_object <- function(path, object_name) {

  if (!file.exists(path)) {
    stop("STOP: Required input file was not found: ", path)
  }

  loaded_objects <- load(path, envir = .GlobalEnv)

  if (!object_name %in% loaded_objects ||
      !exists(object_name, envir = .GlobalEnv, inherits = FALSE)) {
    stop(
      "STOP: Input file does not contain the expected object '",
      object_name, "': ", path
    )
  }

  message("Loaded: ", path, " -> ", object_name)
  invisible(TRUE)
}

load_required_object(
  "./data/ukb_data_food_group.RData",
  "ukb_data_food_group"
)

load_required_object(
  "./data/ukb_data_outcomes.RData",
  "ukb_data_outcomes"
)

load_required_object(
  "./data/ukb_data_cancer_outcomes.RData",
  "ukb_data_cancer_outcomes"
)

load_required_object(
  "./data/ukb_data_covariates.RData",
  "ukb_data_covariates"
)

# -----------------------------------------------------------------------------
# 2. Reconstruct the original analysis dataset
# -----------------------------------------------------------------------------
# Keep the original left_join() behavior and source order.
# No alternative data source or replacement mapping is introduced.

ukb_data <- ukb_data_food_group %>%
  left_join(ukb_data_outcomes) %>%
  left_join(ukb_data_cancer_outcomes) %>%
  left_join(ukb_data_covariates)

# -----------------------------------------------------------------------------
# 3. Validate columns required by the original cohort construction
# -----------------------------------------------------------------------------

required_columns <- c(
  "depression_status",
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
  "energy_intake",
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
  "all_cancer_baseline_dx",
  "lost_follow_up_status",
  "depression_time",
  "depression_baseline_dx"
)

missing_required_columns <- setdiff(
  required_columns,
  names(ukb_data)
)

if (length(missing_required_columns) > 0L) {
  stop(
    "STOP: Required columns are missing after data combination: ",
    paste(missing_required_columns, collapse = ", ")
  )
}

# -----------------------------------------------------------------------------
# 4. Original covariate complete-case exclusions
# -----------------------------------------------------------------------------
# These exclusions are retained exactly from the source script.

n_before_covariate_filter <- nrow(ukb_data)

ukb_data <- ukb_data %>%
  filter(!is.na(twnsend)) %>%
  filter(!is.na(career)) %>%
  filter(!is.na(smoking_status)) %>%
  filter(!is.na(drink_status)) %>%
  filter(!is.na(bmi)) %>%
  filter(!is.na(education_attainment)) %>%
  filter(!is.na(physical_activity_proup)) %>%
  filter(!is.na(sedentary_group)) %>%
  filter(!is.na(central_obesity)) %>%
  filter(!is.na(triglycerides)) %>%
  filter(!is.na(hdl_cholesterol)) %>%
  filter(!is.na(household_income)) %>%
  filter(!is.na(energy_intake))

n_after_covariate_filter <- nrow(ukb_data)

# -----------------------------------------------------------------------------
# 5. Original derived baseline disease-status variables
# -----------------------------------------------------------------------------
# Retained so the saved cohort RDS preserves the original data structure.

ukb_data <- ukb_data %>%
  mutate(
    t2diabetes_status_final = pmax(
      t2diabetes_baseline_status,
      t2diabetes_baseline_dx,
      na.rm = TRUE
    ),
    all_stroke_status_final = pmax(
      all_stroke_baseline_status,
      all_stroke_baseline_dx,
      na.rm = TRUE
    ),
    hypertension_status_final = pmax(
      hypertension_baseline_status,
      hypertension_baseline_dx,
      na.rm = TRUE
    ),
    dyslipidemia_status_final = pmax(
      dyslipidemia_baseline_status,
      dyslipidemia_baseline_dx,
      na.rm = TRUE
    ),
    AF_status_final = pmax(
      AF_baseline_status,
      AF_baseline_dx,
      na.rm = TRUE
    ),
    HF_status_final = pmax(
      HF_baseline_status,
      HF_baseline_dx,
      na.rm = TRUE
    ),
    MI_status_final = pmax(
      MI_baseline_status,
      MI_baseline_dx,
      na.rm = TRUE
    ),
    all_cancer_status_final = pmax(
      all_cancer_baseline_status,
      all_cancer_baseline_dx,
      na.rm = TRUE
    ),
    cvd_status_final = pmax(
      all_stroke_status_final,
      AF_status_final,
      HF_status_final,
      MI_status_final,
      na.rm = TRUE
    )
  )

# -----------------------------------------------------------------------------
# 6. Original follow-up and depression baseline eligibility filters
# -----------------------------------------------------------------------------

n_before_followup_filter <- nrow(ukb_data)

ukb_data <- ukb_data %>%
  filter(lost_follow_up_status == 0)

n_after_followup_filter <- nrow(ukb_data)

# The original source script defines the eligible depression cohort using:
#   depression_time > 0
#   depression_baseline_dx != 1
#
# filter() also removes rows for which either condition evaluates to NA,
# matching the original dplyr filtering behavior.

ukb_data_depression <- ukb_data %>%
  filter(depression_time > 0) %>%
  filter(depression_baseline_dx != 1)

if (nrow(ukb_data_depression) == 0L) {
  stop("STOP: The eligible depression cohort contains zero participants.")
}

message(
  "Cohort construction completed. ",
  "N before covariate exclusions = ", n_before_covariate_filter,
  "; after covariate exclusions = ", n_after_covariate_filter,
  "; before follow-up exclusion = ", n_before_followup_filter,
  "; after follow-up exclusion = ", n_after_followup_filter,
  "; eligible depression cohort N = ", nrow(ukb_data_depression)
)

# -----------------------------------------------------------------------------
# 7. Original food-group factor coding
# -----------------------------------------------------------------------------
# Preserve the 34 food-group factor conversions used before the original
# training/test RDS files were saved. For each variable, the reference level
# remains the second sorted observed value, followed by the other sorted values.
#
# This step changes factor coding only; it does not change cohort membership.

food_group_range_variables <- c(
  "berries_group_range",
  "citrus_fruits_group_range",
  "other_fruits_group_range",
  "green_leafy_veg_group_range",
  "red_orange_veg_group_range",
  "other_veg_group_range",
  "potatoes_group_range",
  "refined_grains_group_range",
  "whole_grains_group_range",
  "legumes_group_range",
  "nuts_group_range",
  "eggs_group_range",
  "high_fat_dairy_group_range",
  "low_fat_dairy_group_range",
  "red_meats_group_range",
  "processed_meats_group_range",
  "poultry_group_range",
  "fish_seafood_group_range",
  "organ_meats_group_range",
  "butter_group_range",
  "margarine_group_range",
  "olive_oil_group_range",
  "other_oil_group_range",
  "beer_group_range",
  "coffee_group_range",
  "fruit_juices_group_range",
  "liquor_group_range",
  "sweetened_bev_group_range",
  "tea_group_range",
  "water_group_range",
  "wine_group_range",
  "pizza_group_range",
  "snacks_pastries_group_range",
  "fried_fast_foods_group_range"
)

missing_food_group_columns <- setdiff(
  food_group_range_variables,
  names(ukb_data_depression)
)

if (length(missing_food_group_columns) > 0L) {
  stop(
    "STOP: Food-group range columns required for original factor coding ",
    "are missing: ",
    paste(missing_food_group_columns, collapse = ", ")
  )
}

for (variable_name in food_group_range_variables) {

  observed_values <- sort(
    unique(ukb_data_depression[[variable_name]])
  )

  if (length(observed_values) < 2L) {
    stop(
      "STOP: Fewer than two observed categories for ",
      variable_name,
      ". Original reference-level coding cannot be reproduced."
    )
  }

  factor_levels <- c(
    observed_values[2],
    observed_values[-2]
  )

  ukb_data_depression[[variable_name]] <- factor(
    ukb_data_depression[[variable_name]],
    levels = factor_levels,
    ordered = FALSE
  )
}

# -----------------------------------------------------------------------------
# 8. Identify and validate the participant ID column
# -----------------------------------------------------------------------------

ID_CANDIDATES <- c(
  "eid",
  "f.eid",
  "participant_id",
  "participant.id",
  "participantid",
  "ukb_id",
  "ukb_eid",
  "id"
)

id_match <- match(
  ID_CANDIDATES,
  tolower(names(ukb_data_depression))
)

id_match <- id_match[!is.na(id_match)]

if (length(id_match) > 0L) {

  ID_COL <- names(ukb_data_depression)[id_match[1]]

} else {

  ID_COL <- names(ukb_data_depression)[1]

  warning(
    "No standard participant ID column name was found. ",
    "The first column will be used as ID: ", ID_COL,
    ". Please verify that this is the unique UK Biobank participant ID."
  )
}

id_values <- trimws(
  as.character(ukb_data_depression[[ID_COL]])
)

if (anyNA(id_values) || any(id_values == "")) {
  stop("STOP: Missing or blank participant IDs detected.")
}

if (anyDuplicated(id_values) > 0L) {
  stop(
    "STOP: Participant IDs are not unique in the eligible depression cohort. ",
    "Resolve duplicated participant rows before splitting."
  )
}

eligible_ids <- sort(
  id_values,
  method = "radix"
)

n_eligible <- length(eligible_ids)
n_train_expected <- as.integer(round(TRAIN_PROP * n_eligible))
n_test_expected <- n_eligible - n_train_expected

if (n_train_expected < 1L || n_test_expected < 1L) {
  stop("STOP: The eligible cohort is too small for a 70/30 split.")
}

# -----------------------------------------------------------------------------
# 9. Create or reuse the frozen shared manifest
# -----------------------------------------------------------------------------
# Critical rule:
#   If the manifest already exists, read it and NEVER overwrite it.
#   If it does not exist, create it once using the frozen seed.

manifest_preexisting <- file.exists(SPLIT_MANIFEST_FILE)

if (manifest_preexisting) {

  message(
    "Existing manifest detected. It will be reused and will NOT be replaced: ",
    normalizePath(SPLIT_MANIFEST_FILE, mustWork = TRUE)
  )

  split_manifest <- read.csv(
    SPLIT_MANIFEST_FILE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = c(
      participant_id = "character",
      split = "character",
      id_column = "character",
      split_seed = "integer",
      training_fraction = "numeric"
    )
  )

} else {

  message(
    "No existing manifest found. Creating the frozen 70/30 manifest."
  )

  set.seed(SPLIT_SEED)

  training_ids_created <- sample(
    eligible_ids,
    size = n_train_expected,
    replace = FALSE
  )

  split_manifest <- data.frame(
    participant_id = eligible_ids,
    split = ifelse(
      eligible_ids %in% training_ids_created,
      "training",
      "test"
    ),
    id_column = ID_COL,
    split_seed = SPLIT_SEED,
    training_fraction = TRAIN_PROP,
    stringsAsFactors = FALSE
  )

  # This is the only code path that writes the manifest.
  # The existence check above prevents replacement of an existing manifest.
  write.csv(
    split_manifest,
    file = SPLIT_MANIFEST_FILE,
    row.names = FALSE,
    na = ""
  )
}

# -----------------------------------------------------------------------------
# 10. Strict manifest validation
# -----------------------------------------------------------------------------

required_manifest_columns <- c(
  "participant_id",
  "split",
  "id_column",
  "split_seed",
  "training_fraction"
)

if (!all(required_manifest_columns %in% names(split_manifest))) {
  stop(
    "STOP: The shared manifest has an unexpected structure. ",
    "The existing manifest has not been modified."
  )
}

if (anyNA(split_manifest$participant_id) ||
    any(trimws(split_manifest$participant_id) == "")) {
  stop("STOP: Missing or blank participant IDs in the shared manifest.")
}

if (anyDuplicated(split_manifest$participant_id) > 0L) {
  stop("STOP: Duplicate participant IDs in the shared manifest.")
}

if (!setequal(split_manifest$participant_id, eligible_ids)) {

  missing_from_manifest <- length(
    setdiff(eligible_ids, split_manifest$participant_id)
  )

  extra_in_manifest <- length(
    setdiff(split_manifest$participant_id, eligible_ids)
  )

  stop(
    "STOP: Current eligible cohort does not exactly match the shared manifest. ",
    "IDs missing from manifest = ", missing_from_manifest,
    "; extra IDs in manifest = ", extra_in_manifest,
    ". The existing manifest was NOT replaced. ",
    "Check the source data and cohort inclusion rules."
  )
}

if (anyNA(split_manifest$id_column) ||
    any(split_manifest$id_column != ID_COL)) {
  stop(
    "STOP: Participant ID column differs from the frozen manifest. ",
    "The existing manifest was NOT replaced."
  )
}

if (anyNA(split_manifest$split_seed) ||
    any(split_manifest$split_seed != SPLIT_SEED)) {
  stop(
    "STOP: Split seed differs from the frozen manifest. ",
    "The existing manifest was NOT replaced."
  )
}

if (anyNA(split_manifest$training_fraction) ||
    any(abs(split_manifest$training_fraction - TRAIN_PROP) > 1e-12)) {
  stop(
    "STOP: Training fraction differs from the frozen manifest. ",
    "The existing manifest was NOT replaced."
  )
}

if (!all(split_manifest$split %in% c("training", "test"))) {
  stop("STOP: The manifest contains invalid split labels.")
}

if (sum(split_manifest$split == "training") != n_train_expected ||
    sum(split_manifest$split == "test") != n_test_expected) {
  stop(
    "STOP: Training/test counts in the manifest do not match the 70/30 rule."
  )
}

# Align the manifest to the sorted eligible ID order.
split_manifest <- split_manifest[
  match(eligible_ids, split_manifest$participant_id),
  ,
  drop = FALSE
]

if (anyNA(split_manifest$split)) {
  stop("STOP: Some eligible participants have no split assignment.")
}

training_ids <- split_manifest$participant_id[
  split_manifest$split == "training"
]

test_ids <- split_manifest$participant_id[
  split_manifest$split == "test"
]

# -----------------------------------------------------------------------------
# 11. Save the shared participant ID lists
# -----------------------------------------------------------------------------

write.csv(
  data.frame(participant_id = training_ids),
  file = file.path(
    SPLIT_DIR,
    "ukb_70_30_training_ids.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(participant_id = test_ids),
  file = file.path(
    SPLIT_DIR,
    "ukb_70_30_test_ids.csv"
  ),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 12. Apply the frozen split to the factorized eligible cohort
# -----------------------------------------------------------------------------

ukb_data_depression_full <- ukb_data_depression

id_values_factorized <- trimws(
  as.character(ukb_data_depression_full[[ID_COL]])
)

if (anyNA(id_values_factorized) ||
    any(id_values_factorized == "") ||
    anyDuplicated(id_values_factorized) > 0L) {
  stop("STOP: Participant ID QC failed after factor conversion.")
}

split_lookup <- setNames(
  split_manifest$split,
  split_manifest$participant_id
)

ukb_data_depression_full$analysis_split <- unname(
  split_lookup[id_values_factorized]
)

if (anyNA(ukb_data_depression_full$analysis_split)) {
  stop(
    "STOP: Some eligible participants could not be assigned ",
    "to training or test."
  )
}

ukb_data_depression_train <- ukb_data_depression_full %>%
  filter(analysis_split == "training")

ukb_data_depression_test <- ukb_data_depression_full %>%
  filter(analysis_split == "test")

# -----------------------------------------------------------------------------
# 13. Exact ID identity, overlap, and reconstruction checks
# -----------------------------------------------------------------------------

train_ids_observed <- sort(
  as.character(ukb_data_depression_train[[ID_COL]]),
  method = "radix"
)

test_ids_observed <- sort(
  as.character(ukb_data_depression_test[[ID_COL]]),
  method = "radix"
)

if (!identical(
  train_ids_observed,
  sort(training_ids, method = "radix")
)) {
  stop("STOP: Training participant IDs do not match the shared manifest.")
}

if (!identical(
  test_ids_observed,
  sort(test_ids, method = "radix")
)) {
  stop("STOP: Test participant IDs do not match the shared manifest.")
}

train_test_overlap_n <- length(
  intersect(train_ids_observed, test_ids_observed)
)

if (train_test_overlap_n != 0L) {
  stop("STOP: Participant overlap detected between training and test sets.")
}

if (!identical(
  sort(c(train_ids_observed, test_ids_observed), method = "radix"),
  eligible_ids
)) {
  stop(
    "STOP: Training/test union does not reconstruct the eligible cohort."
  )
}

if (nrow(ukb_data_depression_train) != n_train_expected ||
    nrow(ukb_data_depression_test) != n_test_expected) {
  stop("STOP: Saved cohort row counts do not match the expected 70/30 split.")
}

# -----------------------------------------------------------------------------
# 14. Cohort summary
# -----------------------------------------------------------------------------

summarise_depression_split <- function(dat, split_label) {

  tibble(
    split = split_label,
    participants = nrow(dat),
    depression_events = sum(
      dat$depression_status == 1,
      na.rm = TRUE
    ),
    non_events = sum(
      dat$depression_status == 0,
      na.rm = TRUE
    ),
    missing_depression_status = sum(
      is.na(dat$depression_status)
    )
  )
}

split_cohort_summary <- bind_rows(
  summarise_depression_split(
    ukb_data_depression_full,
    "full_cohort"
  ),
  summarise_depression_split(
    ukb_data_depression_train,
    "training"
  ),
  summarise_depression_split(
    ukb_data_depression_test,
    "test"
  )
) %>%
  mutate(
    event_percent = ifelse(
      participants > 0,
      100 * depression_events / participants,
      NA_real_
    )
  )

write.csv(
  split_cohort_summary,
  file = file.path(
    SPLIT_DIR,
    "ukb_70_30_split_cohort_summary.csv"
  ),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 15. Save training and test cohort RDS files
# -----------------------------------------------------------------------------
# Both files are saved directly in SPLIT_DIR; no main/ref0 subfolder is used.

saveRDS(
  ukb_data_depression_train,
  file = file.path(
    SPLIT_DIR,
    "ukb_depression_training_cohort.rds"
  )
)

saveRDS(
  ukb_data_depression_test,
  file = file.path(
    SPLIT_DIR,
    "ukb_depression_test_cohort.rds"
  )
)

# -----------------------------------------------------------------------------
# 16. Split run QC
# -----------------------------------------------------------------------------

manifest_md5 <- unname(
  tools::md5sum(SPLIT_MANIFEST_FILE)
)

split_run_qc <- data.frame(
  script_tag = "Step_03_1_0",
  id_column = ID_COL,
  split_seed = SPLIT_SEED,
  training_fraction = TRAIN_PROP,
  eligible_n = nrow(ukb_data_depression_full),
  training_n = nrow(ukb_data_depression_train),
  test_n = nrow(ukb_data_depression_test),
  eligible_events = sum(
    ukb_data_depression_full$depression_status == 1,
    na.rm = TRUE
  ),
  training_events = sum(
    ukb_data_depression_train$depression_status == 1,
    na.rm = TRUE
  ),
  test_events = sum(
    ukb_data_depression_test$depression_status == 1,
    na.rm = TRUE
  ),
  train_ids_match_manifest = TRUE,
  test_ids_match_manifest = TRUE,
  train_test_overlap_n = train_test_overlap_n,
  manifest_md5 = manifest_md5,
  manifest_reused = manifest_preexisting,
  stringsAsFactors = FALSE
)

write.csv(
  split_run_qc,
  file = file.path(
    SPLIT_DIR,
    "split_run_qc.csv"
  ),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 17. Final QC report and output inventory
# -----------------------------------------------------------------------------

cat("\n")
cat("============================================================\n")
cat("STEP_03_1_0: UKB 70/30 SPLIT GENERATION COMPLETED\n")
cat("============================================================\n")
cat("Output directory: ", normalizePath(SPLIT_DIR), "\n", sep = "")
cat("Manifest reused (not replaced): ", manifest_preexisting, "\n", sep = "")
cat("Eligible cohort N: ", nrow(ukb_data_depression_full), "\n", sep = "")
cat("Training N: ", nrow(ukb_data_depression_train), "\n", sep = "")
cat("Test N: ", nrow(ukb_data_depression_test), "\n", sep = "")
cat("Training/test overlap: ", train_test_overlap_n, "\n", sep = "")
cat("Manifest MD5: ", manifest_md5, "\n", sep = "")
cat("------------------------------------------------------------\n")
print(split_cohort_summary)
cat("------------------------------------------------------------\n")
print(split_run_qc)
cat("------------------------------------------------------------\n")
cat("Files in the split output directory:\n")
print(list.files(SPLIT_DIR, full.names = FALSE))
cat("============================================================\n")

# Final hard check: all required outputs must exist in the one target folder.
required_output_files <- c(
  "ukb_70_30_split_manifest.csv",
  "ukb_70_30_training_ids.csv",
  "ukb_70_30_test_ids.csv",
  "ukb_70_30_split_cohort_summary.csv",
  "ukb_depression_training_cohort.rds",
  "ukb_depression_test_cohort.rds",
  "split_run_qc.csv"
)

missing_output_files <- required_output_files[
  !file.exists(file.path(SPLIT_DIR, required_output_files))
]

if (length(missing_output_files) > 0L) {
  stop(
    "STOP: One or more expected split outputs were not created: ",
    paste(missing_output_files, collapse = ", ")
  )
}

message(
  "PASS: All Step_03_1_0 outputs are saved under ",
  normalizePath(SPLIT_DIR),
  ". No analysis models or plots were generated."
)
