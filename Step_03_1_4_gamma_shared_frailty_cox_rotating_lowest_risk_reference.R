# =============================================================================
# Step_03_1_4_GAMMA_SHARED_FRAILTY_COX_ROTATING_LOWEST_RISK_REFERENCE_V1_3_POSITIONAL_COEFFICIENT_MAPPING_FIX.R
#
# Purpose:
#   Add a Gamma shared-frailty Cox sensitivity analysis using baseline
#   assessment centre as the clustering variable, with exhaustive rotation
#   of categorical intake references and final lowest-risk reference tables.
#
# Design safeguards:
#   1. Does NOT modify the original MAIN script or its 70/30 manifest.
#   2. Reuses the exact saved training/test cohorts and split manifest.
#   3. Uses the existing Model 2 fixed covariates.
#   4. Adds frailty(assessment_centre, distribution = "gamma") as a random
#      shared-frailty term; assessment_centre is NOT also entered as a
#      fixed-effect covariate.
#   5. Fits models in the original TRAINING cohort only. The TEST cohort
#      remains untouched and is used only for split verification.
#   6. Reattaches assessment_centre from the current
#      ./data/ukb_data_covariates.RData by participant ID.
#   7. Rotates every observed category as the reference for conventional and
#      Gamma-frailty categorical models; selects the lowest-risk category from
#      centered category log-HRs. Both final model tables use the Gamma-selected
#      reference to permit direct conventional-versus-frailty comparisons.
#   8. Exports complete result tables and eight MAIN-style Model 2 forestplots.
#   9. The forestplots reproduce the MAIN Model 2 style and 84/85-170 split.
#  10. Writes to a new versioned output directory and does not overwrite prior results.
#
# Run from the project root after the original MAIN script has generated:
#   ./results/Step_03/ukb_70_30_split/main/
#       ukb_depression_training_cohort.rds
#       ukb_depression_test_cohort.rds
#
# Output:
#   ./results/Step_03/Step_03_1_4/
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(forestplot)
  library(cols4all)
  library(grid)
})

cat("\n")
cat("============================================================\n")
cat("GAMMA SHARED-FRAILTY COX: ROTATING LOWEST-RISK REFERENCES V1.3\n")
cat("============================================================\n")

# -----------------------------------------------------------------------------
# 0. Paths and frozen split settings
# -----------------------------------------------------------------------------

SPLIT_DIR <- "./results/Step_03/ukb_70_30_split"
MAIN_SPLIT_DIR <- file.path(SPLIT_DIR, "main")

SPLIT_MANIFEST_FILE <- file.path(
  SPLIT_DIR,
  "ukb_70_30_split_manifest.csv"
)

TRAIN_RDS <- file.path(
  MAIN_SPLIT_DIR,
  "ukb_depression_training_cohort.rds"
)

TEST_RDS <- file.path(
  MAIN_SPLIT_DIR,
  "ukb_depression_test_cohort.rds"
)

COVARIATES_RDATA <- "./data/ukb_data_covariates.RData"

OUT_DIR <- "./results/Step_03/Step_03_1_4"

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

EXPECTED_SEED <- 20261103L
EXPECTED_TRAIN_PROP <- 0.70

# These are the counts previously confirmed from the frozen split.
EXPECTED_TRAIN_N <- 76578L
EXPECTED_TEST_N <- 32819L
EXPECTED_TRAIN_EVENTS <- 2122L
EXPECTED_TEST_EVENTS <- 875L

# -----------------------------------------------------------------------------
# 1. Load and validate the original 70/30 split
# -----------------------------------------------------------------------------

required_files <- c(
  SPLIT_MANIFEST_FILE,
  TRAIN_RDS,
  TEST_RDS,
  COVARIATES_RDATA
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0L) {
  stop(
    "STOP: Required input file(s) not found:\n",
    paste(missing_files, collapse = "\n"),
    "\nRun the original MAIN script first if the saved split cohorts ",
    "have not yet been generated."
  )
}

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

required_manifest_cols <- c(
  "participant_id",
  "split",
  "id_column",
  "split_seed",
  "training_fraction"
)

if (!all(required_manifest_cols %in% names(split_manifest))) {
  stop("STOP: The frozen split manifest has an unexpected structure.")
}

if (anyNA(split_manifest$participant_id) ||
    any(trimws(split_manifest$participant_id) == "") ||
    anyDuplicated(split_manifest$participant_id) > 0L) {
  stop("STOP: Missing or duplicated participant IDs in split manifest.")
}

if (!all(split_manifest$split %in% c("training", "test"))) {
  stop("STOP: Invalid split labels in manifest.")
}

if (length(unique(split_manifest$id_column)) != 1L ||
    is.na(unique(split_manifest$id_column)[1]) ||
    unique(split_manifest$id_column)[1] == "") {
  stop("STOP: The manifest does not contain one unique ID-column name.")
}

if (length(unique(split_manifest$split_seed)) != 1L ||
    unique(split_manifest$split_seed)[1] != EXPECTED_SEED) {
  stop("STOP: The split seed does not match the frozen seed 20261103.")
}

if (length(unique(split_manifest$training_fraction)) != 1L ||
    abs(unique(split_manifest$training_fraction)[1] -
        EXPECTED_TRAIN_PROP) > 1e-12) {
  stop("STOP: The manifest is not the frozen 70/30 split.")
}

ID_COL <- unique(split_manifest$id_column)[1]

training_ids_manifest <- split_manifest$participant_id[
  split_manifest$split == "training"
]

test_ids_manifest <- split_manifest$participant_id[
  split_manifest$split == "test"
]

if (length(intersect(training_ids_manifest, test_ids_manifest)) > 0L) {
  stop("STOP: Training/test overlap exists in the split manifest.")
}

ukb_data_depression_train <- readRDS(TRAIN_RDS)
ukb_data_depression_test <- readRDS(TEST_RDS)

if (!is.data.frame(ukb_data_depression_train) ||
    !is.data.frame(ukb_data_depression_test)) {
  stop("STOP: Saved training/test RDS files are not data frames.")
}

if (!ID_COL %in% names(ukb_data_depression_train) ||
    !ID_COL %in% names(ukb_data_depression_test)) {
  stop("STOP: The manifest ID column is absent from one or both RDS files.")
}

if (!all(c("depression_status", "depression_time") %in%
         names(ukb_data_depression_train)) ||
    !all(c("depression_status", "depression_time") %in%
         names(ukb_data_depression_test))) {
  stop("STOP: Depression outcome/time variables are missing.")
}

train_ids_saved <- trimws(
  as.character(ukb_data_depression_train[[ID_COL]])
)

test_ids_saved <- trimws(
  as.character(ukb_data_depression_test[[ID_COL]])
)

if (anyNA(train_ids_saved) ||
    any(train_ids_saved == "") ||
    anyDuplicated(train_ids_saved) > 0L) {
  stop("STOP: Invalid or duplicated IDs in saved training RDS.")
}

if (anyNA(test_ids_saved) ||
    any(test_ids_saved == "") ||
    anyDuplicated(test_ids_saved) > 0L) {
  stop("STOP: Invalid or duplicated IDs in saved test RDS.")
}

if (!setequal(train_ids_saved, training_ids_manifest)) {
  stop("STOP: Saved training RDS does not match the frozen manifest.")
}

if (!setequal(test_ids_saved, test_ids_manifest)) {
  stop("STOP: Saved test RDS does not match the frozen manifest.")
}

if (length(intersect(train_ids_saved, test_ids_saved)) > 0L) {
  stop("STOP: Participant overlap detected between saved training/test RDS.")
}

if (!setequal(c(train_ids_saved, test_ids_saved),
              split_manifest$participant_id)) {
  stop("STOP: Training/test RDS union does not reconstruct the manifest.")
}

status_as_character <- function(x) {
  trimws(as.character(x))
}

train_events <- sum(
  status_as_character(ukb_data_depression_train$depression_status) == "1",
  na.rm = TRUE
)

test_events <- sum(
  status_as_character(ukb_data_depression_test$depression_status) == "1",
  na.rm = TRUE
)

if (nrow(ukb_data_depression_train) != EXPECTED_TRAIN_N ||
    nrow(ukb_data_depression_test) != EXPECTED_TEST_N ||
    train_events != EXPECTED_TRAIN_EVENTS ||
    test_events != EXPECTED_TEST_EVENTS) {
  stop(
    "STOP: The saved cohort counts differ from the previously frozen split. ",
    "Observed training N/events = ",
    nrow(ukb_data_depression_train), "/", train_events,
    "; test N/events = ",
    nrow(ukb_data_depression_test), "/", test_events,
    ". No new split has been generated."
  )
}

cat("\n[FROZEN SPLIT VERIFIED]\n")
cat("ID column: ", ID_COL, "\n", sep = "")
cat("Seed: ", EXPECTED_SEED, "\n", sep = "")
cat("Training: ", nrow(ukb_data_depression_train),
    " participants; ", train_events, " events\n", sep = "")
cat("Test: ", nrow(ukb_data_depression_test),
    " participants; ", test_events, " events\n", sep = "")
cat("Manifest MD5: ",
    unname(tools::md5sum(SPLIT_MANIFEST_FILE)), "\n", sep = "")

# -----------------------------------------------------------------------------
# 2. Reattach the current assessment_centre column by participant ID
# -----------------------------------------------------------------------------
# This avoids changing the split if the saved training RDS predates the
# addition of assessment_centre to ukb_data_covariates.RData.

cov_env <- new.env(parent = globalenv())
loaded_cov_objects <- load(COVARIATES_RDATA, envir = cov_env)

if ("ukb_data_covariates" %in% loaded_cov_objects) {
  ukb_data_covariates_current <- get(
    "ukb_data_covariates",
    envir = cov_env
  )
} else {
  candidate_objects <- loaded_cov_objects[
    vapply(
      loaded_cov_objects,
      function(object_name) {
        obj <- get(object_name, envir = cov_env)
        is.data.frame(obj) &&
          "assessment_centre" %in% names(obj) &&
          any(c("eid", "f.eid", ID_COL) %in% names(obj))
      },
      logical(1)
    )
  ]

  if (length(candidate_objects) != 1L) {
    stop(
      "STOP: Could not uniquely identify ukb_data_covariates in ",
      COVARIATES_RDATA,
      ". Expected an object named ukb_data_covariates or one unique ",
      "data frame containing assessment_centre and participant ID."
    )
  }

  ukb_data_covariates_current <- get(
    candidate_objects[1],
    envir = cov_env
  )
}

if (!is.data.frame(ukb_data_covariates_current)) {
  stop("STOP: ukb_data_covariates is not a data frame.")
}

if (!"assessment_centre" %in% names(ukb_data_covariates_current)) {
  stop(
    "STOP: assessment_centre is absent from the current ",
    "COVARIATES_RDATA object."
  )
}

cov_id_candidates <- unique(c(ID_COL, "eid", "f.eid",
                               "participant_id", "ukb_id"))

cov_id_candidates <- cov_id_candidates[
  cov_id_candidates %in% names(ukb_data_covariates_current)
]

if (length(cov_id_candidates) < 1L) {
  stop("STOP: No participant ID column found in ukb_data_covariates.")
}

COV_ID_COL <- cov_id_candidates[1]

cov_ids <- trimws(
  as.character(ukb_data_covariates_current[[COV_ID_COL]])
)

if (anyNA(cov_ids) ||
    any(cov_ids == "") ||
    anyDuplicated(cov_ids) > 0L) {
  stop(
    "STOP: The current covariate data contain missing or duplicated IDs. ",
    "Resolve this before attaching assessment_centre."
  )
}

train_cov_index <- match(train_ids_saved, cov_ids)
test_cov_index <- match(test_ids_saved, cov_ids)

if (anyNA(train_cov_index)) {
  stop(
    "STOP: ",
    sum(is.na(train_cov_index)),
    " training participants cannot be matched to the current ",
    "ukb_data_covariates file."
  )
}

if (anyNA(test_cov_index)) {
  stop(
    "STOP: ",
    sum(is.na(test_cov_index)),
    " test participants cannot be matched to the current ",
    "ukb_data_covariates file."
  )
}

# Baseline recruitment assessment-centre mapping (22 centres).
# Follow-up/revisit and imaging-centre codes are deliberately not included.
centre_lookup <- tibble(
  centre_code = c(
    "11012", "11021", "11011", "11008", "11003", "11020",
    "11005", "11004", "11018", "11010", "11016", "11001",
    "11017", "11009", "11013", "11002", "11007", "11014",
    "10003", "11006", "11022", "11023"
  ),
  centre_name = c(
    "Barts", "Birmingham", "Bristol", "Bury", "Cardiff", "Croydon",
    "Edinburgh", "Glasgow", "Hounslow", "Leeds", "Liverpool",
    "Manchester", "Middlesbrough", "Newcastle", "Nottingham",
    "Oxford", "Reading", "Sheffield", "Stockport (pilot)",
    "Stoke", "Swansea", "Wrexham"
  )
)

normalise_centre <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_

  code_match <- match(x, centre_lookup$centre_code)
  name_match <- match(x, centre_lookup$centre_name)

  out <- rep(NA_character_, length(x))

  is_code <- !is.na(code_match)
  is_name <- !is.na(name_match)

  out[is_code] <- centre_lookup$centre_name[code_match[is_code]]
  out[is_name] <- centre_lookup$centre_name[name_match[is_name]]

  # Also allow a previously assigned centre ID (1-22) and map it by lookup order.
  is_numeric_id <- !is.na(x) &
    x %in% as.character(seq_len(nrow(centre_lookup)))

  out[is_numeric_id & is.na(out)] <- centre_lookup$centre_name[
    as.integer(x[is_numeric_id & is.na(out)])
  ]

  unknown <- unique(x[!is.na(x) & is.na(out)])

  if (length(unknown) > 0L) {
    stop(
      "STOP: Unrecognised assessment_centre value(s): ",
      paste(unknown, collapse = ", "),
      ". The expected baseline-centre set contains 22 centres. ",
      "Check that p54_i0 was used and that revisit/imaging codes ",
      "were not mixed into the baseline-centre variable."
    )
  }

  out
}

centre_raw <- ukb_data_covariates_current$assessment_centre

centre_normalised <- normalise_centre(centre_raw)

ukb_data_depression_train$assessment_centre <- factor(
  centre_normalised[train_cov_index],
  levels = unique(centre_lookup$centre_name)
)

ukb_data_depression_test$assessment_centre <- factor(
  centre_normalised[test_cov_index],
  levels = unique(centre_lookup$centre_name)
)

if (anyNA(ukb_data_depression_train$assessment_centre)) {
  stop(
    "STOP: Missing assessment_centre values in the training cohort: ",
    sum(is.na(ukb_data_depression_train$assessment_centre)),
    ". The script will not silently drop these participants."
  )
}

n_centres_training <- nlevels(
  droplevels(ukb_data_depression_train$assessment_centre)
)

if (n_centres_training < 2L) {
  stop("STOP: Fewer than two assessment centres are represented in training.")
}

if (n_centres_training != 22L) {
  warning(
    "The training cohort contains ",
    n_centres_training,
    " observed baseline assessment centres, rather than all 22. ",
    "The model will use the observed centres; inspect the centre audit."
  )
}

cat("\n[ASSESSMENT CENTRE VERIFIED]\n")
cat("Observed centres in training: ", n_centres_training, "\n", sep = "")
cat("Missing training-centre values: 0\n")

# -----------------------------------------------------------------------------
# 3. Validate Model 2 variables and define the 34 food groups
# -----------------------------------------------------------------------------

MODEL2_COVARS <- c(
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

# The list follows the original MAIN script's Step 4/Step 5 food-group order.
FOOD_GROUPS <- tribble(
  ~exposure, ~numeric_exposure, ~group,
  "berries_group_range", "berries_group_range_num", "Berries",
  "citrus_fruits_group_range", "citrus_fruits_group_range_num", "Citrus fruits",
  "other_fruits_group_range", "other_fruits_group_range_num", "Other fruits",
  "green_leafy_veg_group_range", "green_leafy_veg_group_range_num", "Green leafy vegetables",
  "red_orange_veg_group_range", "red_orange_veg_group_range_num", "Red/orange vegetables",
  "other_veg_group_range", "other_veg_group_range_num", "Other vegetables",
  "potatoes_group_range", "potatoes_group_range_num", "Potatoes",
  "refined_grains_group_range", "refined_grains_group_range_num", "Refined grains",
  "whole_grains_group_range", "whole_grains_group_range_num", "Whole grains",
  "legumes_group_range", "legumes_group_range_num", "Legumes",
  "nuts_group_range", "nuts_group_range_num", "Nuts",
  "eggs_group_range", "eggs_group_range_num", "Eggs",
  "high_fat_dairy_group_range", "high_fat_dairy_group_range_num", "High fat dairy",
  "low_fat_dairy_group_range", "low_fat_dairy_group_range_num", "Low fat dairy",
  "red_meats_group_range", "red_meats_group_range_num", "Red meats",
  "processed_meats_group_range", "processed_meats_group_range_num", "Processed meats",
  "poultry_group_range", "poultry_group_range_num", "Poultry",
  "fish_seafood_group_range", "fish_seafood_group_range_num", "Fish and seafood",
  "organ_meats_group_range", "organ_meats_group_range_num", "Organ meats",
  "butter_group_range", "butter_group_range_num", "Butter",
  "margarine_group_range", "margarine_group_range_num", "Margarine",
  "olive_oil_group_range", "olive_oil_group_range_num", "Olive oil",
  "other_oil_group_range", "other_oil_group_range_num", "Other oil",
  "beer_group_range", "beer_group_range_num", "Beer",
  "coffee_group_range", "coffee_group_range_num", "Coffee",
  "fruit_juices_group_range", "fruit_juices_group_range_num", "Fruit juices",
  "liquor_group_range", "liquor_group_range_num", "Liquor",
  "sweetened_bev_group_range", "sweetened_bev_group_range_num", "Sweetened beverages",
  "tea_group_range", "tea_group_range_num", "Tea",
  "water_group_range", "water_group_range_num", "Water",
  "wine_group_range", "wine_group_range_num", "Wine",
  "pizza_group_range", "pizza_group_range_num", "Pizza",
  "snacks_pastries_group_range", "snacks_pastries_group_range_num", "Snacks and pastries",
  "fried_fast_foods_group_range", "fried_fast_foods_group_range_num", "Fried and fast foods"
)

if (nrow(FOOD_GROUPS) != 34L) {
  stop("STOP: The food-group list does not contain exactly 34 groups.")
}

required_model_vars <- unique(c(
  ID_COL,
  "depression_time",
  "depression_status",
  "assessment_centre",
  MODEL2_COVARS,
  FOOD_GROUPS$exposure,
  FOOD_GROUPS$numeric_exposure
))

missing_model_vars <- setdiff(
  required_model_vars,
  names(ukb_data_depression_train)
)

if (length(missing_model_vars) > 0L) {
  stop(
    "STOP: Required variables are missing from the saved training cohort:\n",
    paste(missing_model_vars, collapse = "\n")
  )
}

# The model uses the same fixed covariates as original Model 2.
# assessment_centre is represented by the Gamma frailty term, not by a
# separate fixed-effect term.
if (anyNA(ukb_data_depression_train$assessment_centre)) {
  stop("STOP: Missing assessment_centre values detected before model fitting.")
}

# -----------------------------------------------------------------------------
# 4. Centre distribution audit (training and test; no model fitting in test)
# -----------------------------------------------------------------------------

summarise_centre_distribution <- function(dat, split_label) {
  dat %>%
    mutate(
      depression_status_chr = status_as_character(depression_status)
    ) %>%
    group_by(assessment_centre, .drop = FALSE) %>%
    summarise(
      split = split_label,
      participants = n(),
      depression_events = sum(
        depression_status_chr == "1",
        na.rm = TRUE
      ),
      non_events = sum(
        depression_status_chr == "0",
        na.rm = TRUE
      ),
      event_rate_percent = ifelse(
        participants > 0,
        100 * depression_events / participants,
        NA_real_
      ),
      .groups = "drop"
    ) %>%
    mutate(assessment_centre = as.character(assessment_centre))
}

assessment_centre_audit <- bind_rows(
  summarise_centre_distribution(
    ukb_data_depression_train,
    "training"
  ),
  summarise_centre_distribution(
    ukb_data_depression_test,
    "test"
  )
)

write.csv(
  assessment_centre_audit,
  file = file.path(
    OUT_DIR,
    "assessment_centre_distribution_training_test.csv"
  ),
  row.names = FALSE,
  na = ""
)

# -----------------------------------------------------------------------------
# 5. Helpers for Cox model fitting and result extraction
# -----------------------------------------------------------------------------

format_p_value <- function(p) {
  if (length(p) == 0L || is.na(p) || !is.finite(p)) {
    return(NA_character_)
  }

  if (p < 0.001) {
    return("< 0.001")
  }

  formatC(p, format = "f", digits = 3)
}

format_hr_ci <- function(hr, lower, upper) {
  if (any(!is.finite(c(hr, lower, upper)))) {
    return(NA_character_)
  }

  paste0(
    formatC(hr, format = "f", digits = 2),
    " (",
    formatC(lower, format = "f", digits = 2),
    ", ",
    formatC(upper, format = "f", digits = 2),
    ")"
  )
}

safe_fit_cox <- function(formula, data, model_label) {
  warning_messages <- character(0)

  # Gamma shared-frailty categorical rotations retain the model frame so that
  # factor coefficients can be mapped through model-matrix term assignments
  # and treatment contrasts. This avoids parsing frailty-model coefficient
  # names as if they were always "variable + raw factor label".
  store_model_frame <- grepl(
    "gamma shared frailty",
    model_label,
    ignore.case = TRUE
  )

  fit <- tryCatch(
    withCallingHandlers(
      coxph(
        formula = formula,
        data = data,
        ties = "efron",
        na.action = na.fail,
        control = coxph.control(iter.max = 50),
        model = store_model_frame
      ),
      warning = function(w) {
        warning_messages <<- c(
          warning_messages,
          conditionMessage(w)
        )
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    return(list(
      fit = NULL,
      error = conditionMessage(fit),
      warnings = paste(unique(warning_messages), collapse = " | ")
    ))
  }

  list(
    fit = fit,
    error = NA_character_,
    warnings = paste(unique(warning_messages), collapse = " | ")
  )
}

get_summary_p_column <- function(coef_matrix) {
  possible <- c("Pr(>|z|)", "p", "P")
  found <- possible[possible %in% colnames(coef_matrix)]

  if (length(found) > 0L) {
    return(found[1])
  }

  NA_character_
}

get_fixed_effect_table <- function(fit, exposure_name) {

  # -------------------------------------------------------------------------
  # Gamma shared-frailty Cox models are coxph.penal objects.
  #
  # IMPORTANT:
  #   The V1.2 implementation tried to match full model-matrix column names
  #   against row names returned by summary.coxph.penal(). In the supplied
  #   V1.2 run, the penalized-summary coefficient labels were shortened to
  #   25 characters, so long food-variable/category names no longer matched.
  #
  #   V1.3 therefore does NOT match coefficient labels at all for Gamma fits.
  #   survival::coxph.penal stores the original term-to-coefficient position
  #   map in fit$assign2. The exposure indices are used directly to extract
  #   beta and the corresponding diagonal of fit$var. Factor labels are
  #   recovered independently from the treatment-contrast matrix.
  #
  #   For an unpenalized conventional Cox fit, retain the original MAIN-style
  #   summary extraction route.
  # -------------------------------------------------------------------------

  use_penalized_mapping <- !is.null(fit$model)

  if (use_penalized_mapping) {

    if (is.null(fit$coefficients) ||
        is.null(fit$var) ||
        is.null(fit$assign2) ||
        !is.list(fit$assign2)) {
      stop(
        "Gamma-frailty fit does not contain the required coefficients, ",
        "variance matrix, and assign2 term map for exposure: ",
        exposure_name
      )
    }

    if (is.null(fit$model) ||
        !exposure_name %in% names(fit$model)) {
      stop(
        "The retained Gamma-frailty model frame does not contain exposure: ",
        exposure_name
      )
    }

    exposure_factor <- fit$model[[exposure_name]]

    if (!is.factor(exposure_factor)) {
      stop(
        "Exposure in the retained Gamma-frailty model frame is not a factor: ",
        exposure_name
      )
    }

    contrast_matrix <- stats::contrasts(exposure_factor)

    if (is.null(contrast_matrix) ||
        !is.matrix(contrast_matrix) ||
        ncol(contrast_matrix) < 1L) {
      stop(
        "Could not retrieve the factor contrast matrix for exposure: ",
        exposure_name
      )
    }

    # Confirm that each treatment-contrast column maps to one non-reference
    # category and preserve the exact contrast-column ordering.
    contrast_category_labels <- character(ncol(contrast_matrix))
    contrast_tolerance <- 1e-8

    for (j in seq_len(ncol(contrast_matrix))) {
      contrast_values <- as.numeric(contrast_matrix[, j])

      one_index <- which(
        abs(contrast_values - 1) <= contrast_tolerance
      )

      if (length(one_index) != 1L) {
        stop(
          "Exposure contrast column ", j,
          " is not a one-category treatment contrast for exposure: ",
          exposure_name
        )
      }

      other_index <- setdiff(
        seq_along(contrast_values),
        one_index
      )

      if (length(other_index) > 0L &&
          any(abs(contrast_values[other_index]) > contrast_tolerance)) {
        stop(
          "Exposure contrast column ", j,
          " is not a one-category treatment contrast for exposure: ",
          exposure_name
        )
      }

      contrast_category_labels[j] <- rownames(contrast_matrix)[one_index]
    }

    if (anyNA(contrast_category_labels) ||
        any(contrast_category_labels == "") ||
        anyDuplicated(contrast_category_labels) > 0L) {
      stop(
        "The exposure contrast matrix did not map uniquely to factor levels: ",
        exposure_name
      )
    }

    assign_names <- names(fit$assign2)

    if (is.null(assign_names) ||
        !exposure_name %in% assign_names) {
      stop(
        "The Gamma-frailty assign2 map does not contain exposure term '",
        exposure_name,
        "'. Available terms: ",
        paste(assign_names, collapse = " | ")
      )
    }

    # These are coefficient-vector positions, not coefficient labels.
    coefficient_indices <- as.integer(
      fit$assign2[[exposure_name]]
    )

    if (length(coefficient_indices) != ncol(contrast_matrix)) {
      stop(
        "The number of assign2 coefficient positions (",
        length(coefficient_indices),
        ") does not match the number of factor contrasts (",
        ncol(contrast_matrix),
        ") for exposure: ",
        exposure_name
      )
    }

    if (anyNA(coefficient_indices) ||
        any(coefficient_indices < 1L) ||
        any(coefficient_indices > length(fit$coefficients)) ||
        anyDuplicated(coefficient_indices) > 0L) {
      stop(
        "The assign2 coefficient positions are invalid or duplicated for ",
        "exposure: ",
        exposure_name
      )
    }

    beta_all <- as.numeric(fit$coefficients)
    variance_matrix <- as.matrix(fit$var)

    if (length(beta_all) != nrow(variance_matrix) ||
        nrow(variance_matrix) != ncol(variance_matrix)) {
      stop(
        "Gamma-frailty coefficient vector and variance matrix dimensions ",
        "do not agree for exposure: ",
        exposure_name
      )
    }

    beta <- beta_all[coefficient_indices]
    variance_diagonal <- diag(variance_matrix)
    se <- sqrt(variance_diagonal[coefficient_indices])

    if (any(!is.finite(beta)) ||
        any(!is.finite(se)) ||
        any(se <= 0)) {
      stop(
        "One or more Gamma-frailty exposure coefficients or standard errors ",
        "are non-finite/invalid for exposure: ",
        exposure_name
      )
    }

    # This reproduces summary.coxph.penal()'s Wald inference for ordinary
    # (non-penalized) fixed-effect terms: beta^2 / diag(var), df = 1.
    wald_chisq <- (beta / se)^2
    p_value <- stats::pchisq(
      wald_chisq,
      df = 1,
      lower.tail = FALSE
    )

    z_critical <- stats::qnorm(0.975)
    hazard_ratio <- exp(beta)
    lower <- exp(beta - z_critical * se)
    upper <- exp(beta + z_critical * se)

    if (any(!is.finite(hazard_ratio)) ||
        any(!is.finite(lower)) ||
        any(!is.finite(upper)) ||
        any(hazard_ratio <= 0) ||
        any(lower <= 0) ||
        any(upper <= 0)) {
      stop(
        "Gamma-frailty HR or 95% CI contains non-finite/non-positive values ",
        "for exposure: ",
        exposure_name
      )
    }

    return(
      tibble(
        variable = contrast_category_labels,
        hazard_ratio = hazard_ratio,
        ci_low = lower,
        ci_high = upper,
        p_value_numeric = p_value
      )
    )
  }

  # -------------------------------------------------------------------------
  # Conventional Cox: preserve the original MAIN-style coefficient
  # extraction and full coefficient-name matching.
  # -------------------------------------------------------------------------

  sm <- summary(fit)
  coef_matrix <- sm$coefficients
  conf_matrix <- sm$conf.int

  if (is.null(coef_matrix) || is.null(dim(coef_matrix))) {
    stop("The Cox model did not return a coefficient matrix.")
  }

  term_names <- rownames(coef_matrix)

  if (is.null(term_names) || anyNA(term_names)) {
    stop("The Cox model coefficient matrix has missing term names.")
  }

  keep <- startsWith(term_names, exposure_name)

  if (!any(keep)) {
    stop(
      "No fixed-effect coefficient was found for exposure: ",
      exposure_name,
      ". Available coefficient rows: ",
      paste(term_names, collapse = " | ")
    )
  }

  coef_sub <- coef_matrix[keep, , drop = FALSE]
  term_sub <- term_names[keep]

  variable_label <- substring(
    term_sub,
    nchar(exposure_name) + 1L
  )

  coef_col <- if ("coef" %in% colnames(coef_sub)) {
    "coef"
  } else {
    colnames(coef_sub)[1]
  }

  beta <- as.numeric(coef_sub[, coef_col])
  p_col <- get_summary_p_column(coef_sub)

  if (!is.na(p_col)) {
    p_value <- as.numeric(coef_sub[, p_col])
  } else {
    se_col <- grep(
      "se\\(coef\\)",
      colnames(coef_sub),
      value = TRUE
    )[1]

    if (is.na(se_col)) {
      stop("Could not identify the standard-error or P-value column.")
    }

    se <- as.numeric(coef_sub[, se_col])
    p_value <- 2 * stats::pnorm(abs(beta / se), lower.tail = FALSE)
  }

  lower <- upper <- rep(NA_real_, length(beta))

  if (!is.null(conf_matrix) && !is.null(dim(conf_matrix))) {
    lower_col <- grep(
      "lower",
      colnames(conf_matrix),
      value = TRUE,
      ignore.case = TRUE
    )[1]

    upper_col <- grep(
      "upper",
      colnames(conf_matrix),
      value = TRUE,
      ignore.case = TRUE
    )[1]

    if (!is.na(lower_col) && !is.na(upper_col)) {
      conf_rows <- match(term_sub, rownames(conf_matrix))

      if (anyNA(conf_rows)) {
        stop(
          "Exposure coefficient rows could not be matched to confidence ",
          "intervals for exposure: ",
          exposure_name
        )
      }

      lower <- as.numeric(conf_matrix[conf_rows, lower_col])
      upper <- as.numeric(conf_matrix[conf_rows, upper_col])
    }
  }

  if (any(!is.finite(lower)) || any(!is.finite(upper))) {
    se_col <- grep(
      "se\\(coef\\)",
      colnames(coef_sub),
      value = TRUE
    )[1]

    if (is.na(se_col)) {
      stop("Could not calculate confidence intervals for exposure coefficients.")
    }

    se <- as.numeric(coef_sub[, se_col])
    lower <- exp(beta - 1.96 * se)
    upper <- exp(beta + 1.96 * se)
  }

  tibble(
    variable = variable_label,
    hazard_ratio = exp(beta),
    ci_low = lower,
    ci_high = upper,
    p_value_numeric = p_value
  )
}

get_first_term_p <- function(fit) {
  sm <- summary(fit)
  coef_matrix <- sm$coefficients

  if (is.null(coef_matrix) || is.null(dim(coef_matrix)) ||
      nrow(coef_matrix) < 1L) {
    return(NA_real_)
  }

  p_col <- get_summary_p_column(coef_matrix)

  if (!is.na(p_col)) {
    return(as.numeric(coef_matrix[1, p_col]))
  }

  coef_col <- if ("coef" %in% colnames(coef_matrix)) {
    "coef"
  } else {
    colnames(coef_matrix)[1]
  }

  se_col <- grep(
    "se\\(coef\\)",
    colnames(coef_matrix),
    value = TRUE
  )[1]

  if (is.na(se_col)) {
    return(NA_real_)
  }

  beta <- as.numeric(coef_matrix[1, coef_col])
  se <- as.numeric(coef_matrix[1, se_col])

  2 * pnorm(abs(beta / se), lower.tail = FALSE)
}

extract_frailty_theta <- function(fit) {
  if (is.null(fit$history)) {
    return(NA_real_)
  }

  recursive_theta <- function(x) {
    out <- numeric(0)

    if (is.list(x)) {
      if (!is.null(x$theta)) {
        candidate <- suppressWarnings(as.numeric(x$theta))
        out <- c(out, candidate[is.finite(candidate)])
      }

      for (element in x) {
        out <- c(out, recursive_theta(element))
      }
    }

    out
  }

  theta_values <- recursive_theta(fit$history)

  if (length(theta_values) < 1L) {
    return(NA_real_)
  }

  tail(theta_values, 1)
}

extract_fit_n <- function(fit) {
  if (is.null(fit)) return(NA_integer_)
  as.integer(fit$n)
}

extract_fit_events <- function(fit) {
  if (is.null(fit)) return(NA_integer_)
  as.integer(fit$nevent)
}

extract_fit_iter <- function(fit) {
  if (is.null(fit) || is.null(fit$iter)) return(NA_character_)
  paste(fit$iter, collapse = ";")
}

# Build one results table from the categorical model and its trend model.
build_food_result_table <- function(
    categorical_fit,
    trend_fit,
    data_for_counts,
    exposure_name,
    group_name,
    model_label,
    ordered_levels,
    reference_level
) {
  fixed_effects <- get_fixed_effect_table(
    categorical_fit,
    exposure_name
  )

  fixed_effects <- fixed_effects %>%
    mutate(
      model = model_label,
      group = group_name,
      hr_ci = mapply(
        format_hr_ci,
        hazard_ratio,
        ci_low,
        ci_high
      ),
      p_value = vapply(
        p_value_numeric,
        format_p_value,
        character(1)
      )
    ) %>%
    select(
      variable,
      model,
      group,
      hr_ci,
      p_value,
      p_value_numeric,
      hazard_ratio,
      ci_low,
      ci_high
    )

  reference_row <- tibble(
    variable = reference_level,
    model = model_label,
    group = group_name,
    hr_ci = "Ref.",
    p_value = "Ref.",
    p_value_numeric = NA_real_,
    hazard_ratio = 1,
    ci_low = 1,
    ci_high = 1
  )

  category_results <- bind_rows(
    fixed_effects,
    reference_row
  ) %>%
    mutate(
      variable_order = factor(
        variable,
        levels = ordered_levels
      )
    ) %>%
    arrange(variable_order) %>%
    mutate(variable = as.character(variable)) %>%
    select(-variable_order)

  trend_p <- if (!is.null(trend_fit)) {
    get_first_term_p(trend_fit)
  } else {
    NA_real_
  }

  trend_row <- tibble(
    variable = "P for trend",
    model = model_label,
    group = group_name,
    hr_ci = NA_character_,
    p_value = format_p_value(trend_p),
    p_value_numeric = trend_p,
    hazard_ratio = NA_real_,
    ci_low = NA_real_,
    ci_high = NA_real_
  )

  count_df <- data_for_counts %>%
    filter(!is.na(.data[[exposure_name]])) %>%
    group_by(.data[[exposure_name]]) %>%
    summarise(
      total = n(),
      events = sum(
        status_as_character(depression_status) == "1",
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    mutate(
      variable = as.character(.data[[exposure_name]]),
      Events_Total = paste0(
        formatC(events, format = "d", big.mark = ","),
        "/",
        formatC(total, format = "d", big.mark = ",")
      )
    ) %>%
    select(variable, Events_Total)

  bind_rows(
    category_results,
    trend_row
  ) %>%
    left_join(count_df, by = "variable") %>%
    select(
      group,
      model,
      variable,
      Events_Total,
      hr_ci,
      p_value,
      p_value_numeric,
      hazard_ratio,
      ci_low,
      ci_high
    )
}

# -----------------------------------------------------------------------------
# 6. Fit conventional Model 2 and Gamma shared-frailty Model 2
#    with exhaustive categorical-reference rotation.
#
# Reference-selection principle:
#   - Each observed intake category is used as the reference in turn.
#   - For each fit, the log-HR of the reference category is set to zero and
#     the remaining category log-HRs are extracted.
#   - Because changing the reference adds the same constant to all category
#     effects, the category effects are centered within each rotation.
#   - Centered category effects are averaged across rotations. The category
#     with the smallest mean centered log-HR is selected as the lowest-risk
#     category.
#   - The Gamma-frailty-selected category is then used as the COMMON reference
#     for both conventional and Gamma-frailty final tables, so their HRs are
#     directly comparable.
# -----------------------------------------------------------------------------

cat("\n[MODEL FITTING: ROTATING REFERENCES]\n")
cat("Analysis cohort: frozen training set only\n")
cat("Food groups: ", nrow(FOOD_GROUPS), "\n", sep = "")
cat("Fixed covariates: original Model 2\n")
cat("Frailty term: Gamma shared frailty by assessment_centre\n")
cat("Reference selection: exhaustive rotation; lowest mean centered log-HR\n")
cat("Final conventional/frailty comparison: common Gamma-selected reference\n\n")

# Fit the same categorical model repeatedly, changing only the reference level.
fit_reference_rotation <- function(
    data,
    exposure_name,
    observed_levels,
    model_formula,
    model_label,
    group_name
) {
  fit_by_reference <- setNames(
    vector("list", length(observed_levels)),
    observed_levels
  )

  detail_list <- list()
  summary_list <- list()

  for (j in seq_along(observed_levels)) {
    reference_level <- observed_levels[j]

    rotation_data <- data
    rotation_data[[exposure_name]] <- stats::relevel(
      droplevels(rotation_data[[exposure_name]]),
      ref = reference_level
    )

    fit_result <- safe_fit_cox(
      formula = model_formula,
      data = rotation_data,
      model_label = paste(
        group_name,
        model_label,
        "reference",
        j,
        sep = "_"
      )
    )

    fit_by_reference[[reference_level]] <- fit_result

    if (is.null(fit_result$fit)) {
      summary_list[[j]] <- tibble(
        model = model_label,
        group = group_name,
        exposure = exposure_name,
        reference_category = reference_level,
        n_categories = length(observed_levels),
        rotation_status = "FAIL",
        lowest_risk_category_this_rotation = NA_character_,
        rotation_error = fit_result$error,
        rotation_warnings = fit_result$warnings
      )
      next
    }

    effect_result <- tryCatch(
      get_fixed_effect_table(
        fit = fit_result$fit,
        exposure_name = exposure_name
      ),
      error = function(e) e
    )

    if (inherits(effect_result, "error")) {
      fit_by_reference[[reference_level]]$extract_error <-
        conditionMessage(effect_result)

      summary_list[[j]] <- tibble(
        model = model_label,
        group = group_name,
        exposure = exposure_name,
        reference_category = reference_level,
        n_categories = length(observed_levels),
        rotation_status = "EXTRACTION_FAIL",
        lowest_risk_category_this_rotation = NA_character_,
        rotation_error = conditionMessage(effect_result),
        rotation_warnings = fit_result$warnings
      )
      next
    }

    # Reconstruct the category-specific log-HR vector for this rotation.
    # The reference category has log-HR = 0 by definition.
    category_scores <- tibble(
      category = observed_levels,
      log_hr_relative_to_reference = NA_real_,
      hazard_ratio_relative_to_reference = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value_numeric = NA_real_
    )

    ref_index <- match(reference_level, category_scores$category)
    category_scores$log_hr_relative_to_reference[ref_index] <- 0
    category_scores$hazard_ratio_relative_to_reference[ref_index] <- 1
    category_scores$ci_low[ref_index] <- 1
    category_scores$ci_high[ref_index] <- 1

    effect_index <- match(effect_result$variable, category_scores$category)

    if (anyNA(effect_index) || anyDuplicated(effect_index) > 0L) {
      fit_by_reference[[reference_level]]$extract_error <-
        paste0(
          "Could not uniquely map all exposure coefficients to observed ",
          "factor categories for reference: ",
          reference_level
        )

      summary_list[[j]] <- tibble(
        model = model_label,
        group = group_name,
        exposure = exposure_name,
        reference_category = reference_level,
        n_categories = length(observed_levels),
        rotation_status = "CATEGORY_MAPPING_FAIL",
        lowest_risk_category_this_rotation = NA_character_,
        rotation_error = fit_by_reference[[reference_level]]$extract_error,
        rotation_warnings = fit_result$warnings
      )
      next
    }

    category_scores$log_hr_relative_to_reference[effect_index] <-
      log(effect_result$hazard_ratio)
    category_scores$hazard_ratio_relative_to_reference[effect_index] <-
      effect_result$hazard_ratio
    category_scores$ci_low[effect_index] <- effect_result$ci_low
    category_scores$ci_high[effect_index] <- effect_result$ci_high
    category_scores$p_value_numeric[effect_index] <-
      effect_result$p_value_numeric

    if (any(!is.finite(category_scores$log_hr_relative_to_reference))) {
      fit_by_reference[[reference_level]]$extract_error <-
        "One or more category log-HR estimates are missing or non-finite."

      summary_list[[j]] <- tibble(
        model = model_label,
        group = group_name,
        exposure = exposure_name,
        reference_category = reference_level,
        n_categories = length(observed_levels),
        rotation_status = "NONFINITE_CATEGORY_EFFECT",
        lowest_risk_category_this_rotation = NA_character_,
        rotation_error = fit_by_reference[[reference_level]]$extract_error,
        rotation_warnings = fit_result$warnings
      )
      next
    }

    # Centering removes the arbitrary reference-dependent constant.
    category_scores <- category_scores %>%
      mutate(
        centered_log_hr = log_hr_relative_to_reference -
          mean(log_hr_relative_to_reference)
      )

    lowest_index <- which.min(category_scores$centered_log_hr)
    lowest_category <- category_scores$category[lowest_index]

    detail_list[[j]] <- category_scores %>%
      mutate(
        model = model_label,
        group = group_name,
        exposure = exposure_name,
        reference_category = reference_level,
        rotation_number = j,
        model_n = extract_fit_n(fit_result$fit),
        model_events = extract_fit_events(fit_result$fit),
        rotation_warnings = fit_result$warnings,
        .before = 1
      )

    summary_list[[j]] <- tibble(
      model = model_label,
      group = group_name,
      exposure = exposure_name,
      reference_category = reference_level,
      n_categories = length(observed_levels),
      rotation_status = "PASS",
      lowest_risk_category_this_rotation = lowest_category,
      minimum_centered_log_hr = min(category_scores$centered_log_hr),
      model_n = extract_fit_n(fit_result$fit),
      model_events = extract_fit_events(fit_result$fit),
      rotation_error = NA_character_,
      rotation_warnings = fit_result$warnings
    )
  }

  rotation_detail <- bind_rows(detail_list)
  rotation_summary <- bind_rows(summary_list)

  if (nrow(rotation_detail) > 0L) {
    category_score_summary <- rotation_detail %>%
      group_by(category) %>%
      summarise(
        mean_centered_log_hr = mean(centered_log_hr, na.rm = TRUE),
        sd_centered_log_hr = sd(centered_log_hr, na.rm = TRUE),
        n_successful_rotations = sum(is.finite(centered_log_hr)),
        .groups = "drop"
      ) %>%
      mutate(
        model = model_label,
        group = group_name,
        exposure = exposure_name,
        .before = 1
      ) %>%
      arrange(mean_centered_log_hr, match(category, observed_levels))
  } else {
    category_score_summary <- tibble(
      model = character(),
      group = character(),
      exposure = character(),
      category = character(),
      mean_centered_log_hr = numeric(),
      sd_centered_log_hr = numeric(),
      n_successful_rotations = integer()
    )
  }

  all_rotations_pass <- (
    nrow(rotation_summary) == length(observed_levels) &&
      all(rotation_summary$rotation_status == "PASS")
  )

  selected_reference <- if (
    nrow(category_score_summary) == length(observed_levels) &&
      all(category_score_summary$n_successful_rotations ==
            length(observed_levels))
  ) {
    category_score_summary$category[1]
  } else {
    NA_character_
  }

  lowest_categories <- rotation_summary$lowest_risk_category_this_rotation[
    rotation_summary$rotation_status == "PASS"
  ]

  rotation_lowest_category_agreement <- if (
    length(lowest_categories) > 0L && !is.na(selected_reference)
  ) {
    mean(lowest_categories == selected_reference)
  } else {
    NA_real_
  }

  list(
    fit_by_reference = fit_by_reference,
    detail = rotation_detail,
    summary = rotation_summary,
    category_score_summary = category_score_summary,
    selected_reference = selected_reference,
    all_rotations_pass = all_rotations_pass,
    rotation_lowest_category_agreement =
      rotation_lowest_category_agreement,
    rotations_requested = length(observed_levels),
    rotations_passed = sum(rotation_summary$rotation_status == "PASS")
  )
}

conventional_result_list <- list()
frailty_result_list <- list()
diagnostic_list <- list()
reference_detail_list <- list()
reference_summary_list <- list()
reference_score_summary_list <- list()
reference_selection_list <- list()

for (i in seq_len(nrow(FOOD_GROUPS))) {

  exposure_name <- FOOD_GROUPS$exposure[i]
  numeric_exposure <- FOOD_GROUPS$numeric_exposure[i]
  group_name <- FOOD_GROUPS$group[i]

  cat(
    sprintf(
      "[%02d/%02d] %s\n",
      i,
      nrow(FOOD_GROUPS),
      group_name
    )
  )

  if (!is.factor(ukb_data_depression_train[[exposure_name]])) {
    stop(
      "STOP: ",
      exposure_name,
      " is not a factor in the saved training cohort. ",
      "Rerun the original MAIN script to regenerate the factorized split RDS."
    )
  }

  if (!is.numeric(ukb_data_depression_train[[numeric_exposure]])) {
    stop(
      "STOP: ",
      numeric_exposure,
      " is not numeric. The original P-for-trend specification ",
      "cannot be reproduced safely."
    )
  }

  # Use the same complete-case definitions as the original script.
  # assessment_centre is included in the row-completeness check for both
  # conventional and frailty models, ensuring identical analytic samples.
  categorical_required <- unique(c(
    "depression_time",
    "depression_status",
    exposure_name,
    MODEL2_COVARS,
    "assessment_centre"
  ))

  trend_required <- unique(c(
    "depression_time",
    "depression_status",
    numeric_exposure,
    MODEL2_COVARS,
    "assessment_centre"
  ))

  categorical_data <- ukb_data_depression_train[
    complete.cases(
      ukb_data_depression_train[, categorical_required, drop = FALSE]
    ),
    ,
    drop = FALSE
  ]

  trend_data <- ukb_data_depression_train[
    complete.cases(
      ukb_data_depression_train[, trend_required, drop = FALSE]
    ),
    ,
    drop = FALSE
  ]

  if (nrow(categorical_data) < 1L ||
      sum(status_as_character(categorical_data$depression_status) == "1") < 1L) {
    warning("No usable categorical-model data/events for ", group_name)
  }

  if (nrow(trend_data) < 1L ||
      sum(status_as_character(trend_data$depression_status) == "1") < 1L) {
    warning("No usable trend-model data/events for ", group_name)
  }

  # Drop factor levels absent from this food-specific complete-case sample.
  # Only categories with actual participants are eligible as references.
  original_factor_levels <- levels(
    ukb_data_depression_train[[exposure_name]]
  )

  observed_categories <- unique(
    as.character(categorical_data[[exposure_name]])
  )

  observed_levels <- original_factor_levels[
    original_factor_levels %in% observed_categories
  ]

  if (length(observed_levels) < 2L) {
    stop(
      "STOP: Fewer than two observed intake categories in the categorical ",
      "complete-case sample for ",
      group_name,
      "."
    )
  }

  categorical_data[[exposure_name]] <- factor(
    as.character(categorical_data[[exposure_name]]),
    levels = observed_levels
  )

  # Preserve the original display ordering convention from the prior script.
  ordered_levels <- c(
    observed_levels[2],
    observed_levels[-2]
  )

  fixed_part <- paste(
    MODEL2_COVARS,
    collapse = " + "
  )

  categorical_formula_conventional <- as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ ",
      exposure_name,
      " + ",
      fixed_part
    )
  )

  categorical_formula_frailty <- as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ ",
      exposure_name,
      " + ",
      fixed_part,
      " + frailty(assessment_centre, distribution = 'gamma')"
    )
  )

  trend_formula_conventional <- as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ as.numeric(",
      numeric_exposure,
      ") + ",
      fixed_part
    )
  )

  trend_formula_frailty <- as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ as.numeric(",
      numeric_exposure,
      ") + ",
      fixed_part,
      " + frailty(assessment_centre, distribution = 'gamma')"
    )
  )

  # Rotate every observed category as the reference in both model types.
  conv_rotation <- fit_reference_rotation(
    data = categorical_data,
    exposure_name = exposure_name,
    observed_levels = observed_levels,
    model_formula = categorical_formula_conventional,
    model_label = "Model 2 conventional Cox",
    group_name = group_name
  )

  frail_rotation <- fit_reference_rotation(
    data = categorical_data,
    exposure_name = exposure_name,
    observed_levels = observed_levels,
    model_formula = categorical_formula_frailty,
    model_label = "Model 2 gamma shared frailty Cox",
    group_name = group_name
  )

  # Fit continuous trend models once; the reference rotation does not affect
  # the numeric exposure specification or its P-for-trend.
  conv_trend <- safe_fit_cox(
    trend_formula_conventional,
    trend_data,
    paste0(group_name, "_conventional_trend")
  )

  frail_trend <- safe_fit_cox(
    trend_formula_frailty,
    trend_data,
    paste0(group_name, "_gamma_frailty_trend")
  )

  # The Gamma-frailty model determines the common lowest-risk reference.
  # Both final categorical result tables use this same reference so that
  # conventional and frailty HRs can be compared category by category.
  gamma_lowest_reference <- frail_rotation$selected_reference
  conventional_lowest_reference <- conv_rotation$selected_reference

  if (is.na(gamma_lowest_reference) ||
      !gamma_lowest_reference %in% observed_levels) {
    warning(
      "Could not determine a complete Gamma-frailty lowest-risk reference for ",
      group_name,
      ". This food group will be marked REVIEW."
    )
  }

  conv_common <- if (
    !is.na(gamma_lowest_reference) &&
      gamma_lowest_reference %in% names(conv_rotation$fit_by_reference)
  ) {
    conv_rotation$fit_by_reference[[gamma_lowest_reference]]
  } else {
    list(fit = NULL, error = "Gamma-selected common reference unavailable.",
         warnings = NA_character_)
  }

  frail_common <- if (
    !is.na(gamma_lowest_reference) &&
      gamma_lowest_reference %in% names(frail_rotation$fit_by_reference)
  ) {
    frail_rotation$fit_by_reference[[gamma_lowest_reference]]
  } else {
    list(fit = NULL, error = "Gamma-selected reference unavailable.",
         warnings = NA_character_)
  }

  # Extract conventional results using the Gamma-selected common reference.
  conv_table <- NULL
  conv_extract_error <- NA_character_

  if (!is.null(conv_common$fit)) {
    conv_table <- tryCatch(
      build_food_result_table(
        categorical_fit = conv_common$fit,
        trend_fit = conv_trend$fit,
        data_for_counts = ukb_data_depression_train,
        exposure_name = exposure_name,
        group_name = group_name,
        model_label = "Model 2 conventional Cox (Gamma-selected reference)",
        ordered_levels = ordered_levels,
        reference_level = gamma_lowest_reference
      ),
      error = function(e) {
        conv_extract_error <<- conditionMessage(e)
        NULL
      }
    )
  }

  # Extract Gamma-frailty results using its own lowest-risk reference.
  frail_table <- NULL
  frail_extract_error <- NA_character_

  if (!is.null(frail_common$fit)) {
    frail_table <- tryCatch(
      build_food_result_table(
        categorical_fit = frail_common$fit,
        trend_fit = frail_trend$fit,
        data_for_counts = ukb_data_depression_train,
        exposure_name = exposure_name,
        group_name = group_name,
        model_label = "Model 2 gamma shared frailty Cox (lowest-risk reference)",
        ordered_levels = ordered_levels,
        reference_level = gamma_lowest_reference
      ),
      error = function(e) {
        frail_extract_error <<- conditionMessage(e)
        NULL
      }
    )
  }

  if (!is.null(conv_table)) {
    conventional_result_list[[group_name]] <- conv_table
  }

  if (!is.null(frail_table)) {
    frailty_result_list[[group_name]] <- frail_table
  }

  # Preserve complete reference-rotation audit outputs.
  reference_detail_list[[paste0(group_name, "_conventional")]] <-
    conv_rotation$detail
  reference_detail_list[[paste0(group_name, "_gamma_frailty")]] <-
    frail_rotation$detail

  reference_summary_list[[paste0(group_name, "_conventional")]] <-
    conv_rotation$summary
  reference_summary_list[[paste0(group_name, "_gamma_frailty")]] <-
    frail_rotation$summary

  reference_score_summary_list[[paste0(group_name, "_conventional")]] <-
    conv_rotation$category_score_summary
  reference_score_summary_list[[paste0(group_name, "_gamma_frailty")]] <-
    frail_rotation$category_score_summary

  reference_selection_list[[group_name]] <- tibble(
    group = group_name,
    exposure = exposure_name,
    observed_categories = length(observed_levels),
    conventional_lowest_risk_category =
      conventional_lowest_reference,
    gamma_frailty_lowest_risk_category =
      gamma_lowest_reference,
    common_reference_used = gamma_lowest_reference,
    conventional_gamma_reference_agreement = (
      !is.na(conventional_lowest_reference) &&
        !is.na(gamma_lowest_reference) &&
        conventional_lowest_reference == gamma_lowest_reference
    ),
    conventional_rotations_requested =
      conv_rotation$rotations_requested,
    conventional_rotations_passed =
      conv_rotation$rotations_passed,
    gamma_frailty_rotations_requested =
      frail_rotation$rotations_requested,
    gamma_frailty_rotations_passed =
      frail_rotation$rotations_passed,
    conventional_lowest_category_rotation_agreement =
      conv_rotation$rotation_lowest_category_agreement,
    gamma_lowest_category_rotation_agreement =
      frail_rotation$rotation_lowest_category_agreement,
    gamma_reference_selection_status = ifelse(
      !is.na(gamma_lowest_reference) &&
        frail_rotation$all_rotations_pass &&
        is.finite(frail_rotation$rotation_lowest_category_agreement) &&
        frail_rotation$rotation_lowest_category_agreement >= (1 - 1e-8),
      "PASS",
      "REVIEW"
    )
  )

  # Sample-size and convergence diagnostics.
  same_categorical_sample <- (
    !is.null(conv_common$fit) &&
      !is.null(frail_common$fit) &&
      identical(conv_common$fit$n, frail_common$fit$n) &&
      identical(conv_common$fit$nevent, frail_common$fit$nevent)
  )

  same_trend_sample <- (
    !is.null(conv_trend$fit) &&
      !is.null(frail_trend$fit) &&
      identical(conv_trend$fit$n, frail_trend$fit$n) &&
      identical(conv_trend$fit$nevent, frail_trend$fit$nevent)
  )

  all_core_fits_ok <- (
    conv_rotation$all_rotations_pass &&
      frail_rotation$all_rotations_pass &&
      !is.null(conv_common$fit) &&
      !is.null(frail_common$fit) &&
      !is.null(conv_trend$fit) &&
      !is.null(frail_trend$fit) &&
      is.na(conv_extract_error) &&
      is.na(frail_extract_error) &&
      !is.na(gamma_lowest_reference) &&
      is.finite(frail_rotation$rotation_lowest_category_agreement) &&
      frail_rotation$rotation_lowest_category_agreement >= (1 - 1e-8)
  )

  rotation_error_text <- function(rotation_object) {
    failed <- rotation_object$summary %>%
      filter(rotation_status != "PASS")

    if (nrow(failed) == 0L) {
      return(NA_character_)
    }

    paste(
      paste0(
        failed$reference_category,
        ": ",
        failed$rotation_error
      ),
      collapse = " | "
    )
  }

  diagnostic_list[[group_name]] <- tibble(
    group = group_name,
    exposure = exposure_name,
    numeric_exposure = numeric_exposure,
    training_n_categorical = nrow(categorical_data),
    training_events_categorical = sum(
      status_as_character(categorical_data$depression_status) == "1",
      na.rm = TRUE
    ),
    training_n_trend = nrow(trend_data),
    training_events_trend = sum(
      status_as_character(trend_data$depression_status) == "1",
      na.rm = TRUE
    ),
    centres_categorical = n_distinct(categorical_data$assessment_centre),
    centres_trend = n_distinct(trend_data$assessment_centre),
    observed_categories = length(observed_levels),
    conventional_reference_rotations_requested =
      conv_rotation$rotations_requested,
    conventional_reference_rotations_passed =
      conv_rotation$rotations_passed,
    gamma_reference_rotations_requested =
      frail_rotation$rotations_requested,
    gamma_reference_rotations_passed =
      frail_rotation$rotations_passed,
    conventional_rotation_all_pass =
      conv_rotation$all_rotations_pass,
    gamma_rotation_all_pass =
      frail_rotation$all_rotations_pass,
    conventional_lowest_risk_reference =
      conventional_lowest_reference,
    gamma_lowest_risk_reference =
      gamma_lowest_reference,
    gamma_rotation_lowest_category_agreement =
      frail_rotation$rotation_lowest_category_agreement,
    reference_selection_agreement = (
      !is.na(conventional_lowest_reference) &&
        !is.na(gamma_lowest_reference) &&
        conventional_lowest_reference == gamma_lowest_reference
    ),
    conventional_categorical_status = ifelse(
      is.null(conv_common$fit), "FAIL", "PASS"
    ),
    conventional_trend_status = ifelse(
      is.null(conv_trend$fit), "FAIL", "PASS"
    ),
    gamma_frailty_categorical_status = ifelse(
      is.null(frail_common$fit), "FAIL", "PASS"
    ),
    gamma_frailty_trend_status = ifelse(
      is.null(frail_trend$fit), "FAIL", "PASS"
    ),
    same_categorical_sample = same_categorical_sample,
    same_trend_sample = same_trend_sample,
    gamma_theta_categorical = if (!is.null(frail_common$fit)) {
      extract_frailty_theta(frail_common$fit)
    } else {
      NA_real_
    },
    gamma_theta_trend = if (!is.null(frail_trend$fit)) {
      extract_frailty_theta(frail_trend$fit)
    } else {
      NA_real_
    },
    gamma_iter_categorical = extract_fit_iter(frail_common$fit),
    gamma_iter_trend = extract_fit_iter(frail_trend$fit),
    conventional_categorical_error = conv_common$error,
    conventional_trend_error = conv_trend$error,
    gamma_frailty_categorical_error = frail_common$error,
    gamma_frailty_trend_error = frail_trend$error,
    conventional_rotation_error = rotation_error_text(conv_rotation),
    gamma_rotation_error = rotation_error_text(frail_rotation),
    conventional_extract_error = conv_extract_error,
    frailty_extract_error = frail_extract_error,
    gamma_categorical_warnings = frail_common$warnings,
    gamma_trend_warnings = frail_trend$warnings,
    overall_status = ifelse(all_core_fits_ok, "PASS", "REVIEW")
  )
}

# -----------------------------------------------------------------------------
# 7. Combine and export model results
# -----------------------------------------------------------------------------

conventional_model2_frailty_reference <- bind_rows(
  conventional_result_list
)

gamma_frailty_model2_results <- bind_rows(
  frailty_result_list
)

model_fit_diagnostics <- bind_rows(
  diagnostic_list
)

reference_rotation_detail <- bind_rows(
  reference_detail_list
)

reference_rotation_summary <- bind_rows(
  reference_summary_list
)

reference_category_score_summary <- bind_rows(
  reference_score_summary_list
)

reference_selection_summary <- bind_rows(
  reference_selection_list
)

if (nrow(conventional_model2_frailty_reference) < 1L) {
  stop("STOP: No conventional common-reference results were produced.")
}

if (nrow(gamma_frailty_model2_results) < 1L) {
  stop(
    "STOP: No Gamma shared-frailty lowest-risk-reference results were produced. ",
    "Inspect model_fit_diagnostics.csv."
  )
}

if (nrow(reference_selection_summary) != nrow(FOOD_GROUPS)) {
  stop(
    "STOP: Reference-selection summary does not contain all 34 food groups."
  )
}

# Significant food groups: preserve the original criterion.
# Retain all rows for a food group if at least one non-reference category
# has P < 0.05. P-for-trend rows are not used to define significance.
significant_frailty_groups <- gamma_frailty_model2_results %>%
  filter(
    !is.na(hazard_ratio),
    !is.na(p_value_numeric),
    p_value_numeric < 0.05
  ) %>%
  distinct(group)

gamma_frailty_model2_results_sig <- gamma_frailty_model2_results %>%
  semi_join(
    significant_frailty_groups,
    by = "group"
  )

# MAIN-style significance definition for forestplot export:
# retain every row belonging to a food group for which at least one
# non-reference category has a 95% CI that excludes HR = 1.
# This is intentionally kept separate from the existing P < 0.05
# significant-results table above, so the original statistical export
# is preserved unchanged.
make_main_style_sig_subset <- function(data) {
  significant_groups_ci <- data %>%
    filter(
      !is.na(hazard_ratio),
      !is.na(ci_low),
      !is.na(ci_high),
      ci_low > 1 | ci_high < 1
    ) %>%
    distinct(group)

  data %>%
    semi_join(significant_groups_ci, by = "group")
}

conventional_model2_frailty_reference_sig_ci <-
  make_main_style_sig_subset(conventional_model2_frailty_reference)

gamma_frailty_model2_results_sig_ci <-
  make_main_style_sig_subset(gamma_frailty_model2_results)

# Direct comparison of conventional and Gamma-frailty Model 2.
# Both tables use the same Gamma-frailty-selected reference for each food group.
conventional_compare <- conventional_model2_frailty_reference %>%
  select(
    group,
    variable,
    Events_Total,
    hr_ci,
    p_value,
    p_value_numeric,
    hazard_ratio,
    ci_low,
    ci_high
  ) %>%
  rename(
    Events_Total_conventional = Events_Total,
    hr_ci_conventional = hr_ci,
    p_value_conventional = p_value,
    p_value_numeric_conventional = p_value_numeric,
    hazard_ratio_conventional = hazard_ratio,
    ci_low_conventional = ci_low,
    ci_high_conventional = ci_high
  )

frailty_compare <- gamma_frailty_model2_results %>%
  select(
    group,
    variable,
    Events_Total,
    hr_ci,
    p_value,
    p_value_numeric,
    hazard_ratio,
    ci_low,
    ci_high
  ) %>%
  rename(
    Events_Total_frailty = Events_Total,
    hr_ci_gamma_frailty = hr_ci,
    p_value_gamma_frailty = p_value,
    p_value_numeric_gamma_frailty = p_value_numeric,
    hazard_ratio_gamma_frailty = hazard_ratio,
    ci_low_gamma_frailty = ci_low,
    ci_high_gamma_frailty = ci_high
  )

frailty_vs_conventional_comparison <- full_join(
  conventional_compare,
  frailty_compare,
  by = c("group", "variable")
) %>%
  mutate(
    Events_Total = coalesce(
      Events_Total_conventional,
      Events_Total_frailty
    ),
    HR_ratio_frailty_vs_conventional = ifelse(
      is.finite(hazard_ratio_gamma_frailty) &
        is.finite(hazard_ratio_conventional) &
        hazard_ratio_conventional > 0,
      hazard_ratio_gamma_frailty / hazard_ratio_conventional,
      NA_real_
    ),
    logHR_difference_frailty_minus_conventional = ifelse(
      is.finite(hazard_ratio_gamma_frailty) &
        is.finite(hazard_ratio_conventional) &
        hazard_ratio_gamma_frailty > 0 &
        hazard_ratio_conventional > 0,
      log(hazard_ratio_gamma_frailty) -
        log(hazard_ratio_conventional),
      NA_real_
    )
  ) %>%
  left_join(
    reference_selection_summary %>%
      select(
        group,
        conventional_lowest_risk_category,
        gamma_frailty_lowest_risk_category,
        common_reference_used,
        conventional_gamma_reference_agreement
      ),
    by = "group"
  ) %>%
  select(
    group,
    variable,
    conventional_lowest_risk_category,
    gamma_frailty_lowest_risk_category,
    common_reference_used,
    conventional_gamma_reference_agreement,
    Events_Total,
    hr_ci_conventional,
    p_value_conventional,
    hazard_ratio_conventional,
    ci_low_conventional,
    ci_high_conventional,
    hr_ci_gamma_frailty,
    p_value_gamma_frailty,
    hazard_ratio_gamma_frailty,
    ci_low_gamma_frailty,
    ci_high_gamma_frailty,
    HR_ratio_frailty_vs_conventional,
    logHR_difference_frailty_minus_conventional
  )

# Export new, clearly named outputs. The original frailty output directory
# and all original MAIN outputs remain untouched.
write.csv(
  conventional_model2_frailty_reference,
  file = file.path(
    OUT_DIR,
    "food_group_model2_conventional_gamma_selected_reference_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  gamma_frailty_model2_results,
  file = file.path(
    OUT_DIR,
    "food_group_model2_gamma_frailty_lowest_risk_reference_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  gamma_frailty_model2_results_sig,
  file = file.path(
    OUT_DIR,
    "food_group_model2_gamma_frailty_lowest_risk_reference_sig_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

# MAIN-style CI-based significant subsets, used by the forestplots.
write.csv(
  conventional_model2_frailty_reference_sig_ci,
  file = file.path(
    OUT_DIR,
    "food_group_model2_conventional_gamma_selected_reference_sig_ci_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  gamma_frailty_model2_results_sig_ci,
  file = file.path(
    OUT_DIR,
    "food_group_model2_gamma_frailty_lowest_risk_reference_sig_ci_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  reference_rotation_detail,
  file = file.path(
    OUT_DIR,
    "food_group_model2_reference_rotation_detail_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  reference_rotation_summary,
  file = file.path(
    OUT_DIR,
    "food_group_model2_reference_rotation_summary_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  reference_category_score_summary,
  file = file.path(
    OUT_DIR,
    "food_group_model2_reference_category_score_summary_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  reference_selection_summary,
  file = file.path(
    OUT_DIR,
    "food_group_model2_lowest_risk_reference_selection_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  frailty_vs_conventional_comparison,
  file = file.path(
    OUT_DIR,
    "food_group_model2_gamma_frailty_vs_conventional_same_reference_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  model_fit_diagnostics,
  file = file.path(
    OUT_DIR,
    "gamma_frailty_rotating_reference_model_fit_diagnostics_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

# Save a reproducibility bundle with the reference-rotation audit.
saveRDS(
  list(
    conventional_model2_common_reference = conventional_model2_frailty_reference,
    gamma_frailty_model2_lowest_risk_reference = gamma_frailty_model2_results,
    gamma_frailty_model2_significant_groups = gamma_frailty_model2_results_sig,
    conventional_model2_significant_groups_by_ci =
      conventional_model2_frailty_reference_sig_ci,
    gamma_frailty_model2_significant_groups_by_ci =
      gamma_frailty_model2_results_sig_ci,
    frailty_vs_conventional_same_reference = frailty_vs_conventional_comparison,
    reference_rotation_detail = reference_rotation_detail,
    reference_rotation_summary = reference_rotation_summary,
    reference_category_score_summary = reference_category_score_summary,
    reference_selection_summary = reference_selection_summary,
    model_fit_diagnostics = model_fit_diagnostics,
    assessment_centre_audit = assessment_centre_audit,
    food_groups = FOOD_GROUPS,
    model2_covariates = MODEL2_COVARS,
    split_manifest_md5 = unname(tools::md5sum(SPLIT_MANIFEST_FILE))
  ),
  file = file.path(
    OUT_DIR,
    "gamma_frailty_rotating_reference_reproducibility_bundle_training.rds"
  )
)

# -----------------------------------------------------------------------------
# 8. MAIN-style Model 2 forestplot exports
# -----------------------------------------------------------------------------
# The original MAIN script exports four Model 2 forestplots:
#   1) all rows
#   2) significant food groups (95% CI excludes HR = 1)
#   3) rows 1-84
#   4) rows 85-170
#
# This frailty script fits Model 2 only. Therefore, no Model 1 forestplots
# are created here. To make the conventional-vs-frailty comparison complete,
# the same four MAIN-style plots are generated for:
#   A) conventional Model 2 using the Gamma-selected common reference
#   B) Gamma shared-frailty Model 2 using that same reference
#
# Visual settings below are copied from Step_03_1_0 MAIN Model 2:
# friendly13 colors, five label columns, graph.pos=5, boxsize=0.2,
# log HR axis, HR=1 reference line, graphwidth=0.10 npc, the same x ticks,
# and the same split-figure text settings and PDF dimensions.

MAIN_MODEL2_EXPECTED_ROWS <- 170L
MAIN_MODEL2_SPLIT_ROW <- 84L
MAIN_MODEL2_EXPECTED_GROUPS <- nrow(FOOD_GROUPS)

mycolors <- cols4all::c4a("friendly13")

validate_main_style_result_table <- function(data, model_label) {
  required_plot_columns <- c(
    "group",
    "variable",
    "Events_Total",
    "hr_ci",
    "p_value",
    "p_value_numeric",
    "hazard_ratio",
    "ci_low",
    "ci_high"
  )

  missing_plot_columns <- setdiff(required_plot_columns, names(data))
  if (length(missing_plot_columns) > 0L) {
    stop(
      "STOP: ", model_label, " is missing forestplot column(s): ",
      paste(missing_plot_columns, collapse = ", ")
    )
  }

  if (nrow(data) != MAIN_MODEL2_EXPECTED_ROWS) {
    stop(
      "STOP: ", model_label, " contains ", nrow(data),
      " result rows; the MAIN-style Model 2 export expects exactly ",
      MAIN_MODEL2_EXPECTED_ROWS,
      " rows (84 + 86). Do not export a truncated forestplot. ",
      "Inspect model_fit_diagnostics and the result table."
    )
  }

  observed_groups <- unique(as.character(data$group))
  expected_groups <- as.character(FOOD_GROUPS$group)

  missing_groups <- setdiff(expected_groups, observed_groups)
  extra_groups <- setdiff(observed_groups, expected_groups)

  if (length(missing_groups) > 0L || length(extra_groups) > 0L ||
      length(observed_groups) != MAIN_MODEL2_EXPECTED_GROUPS) {
    stop(
      "STOP: ", model_label,
      " does not contain exactly all 34 expected food groups. Missing: ",
      paste(missing_groups, collapse = "; "),
      "; unexpected: ",
      paste(extra_groups, collapse = "; ")
    )
  }

  trend_rows_by_group <- data %>%
    mutate(group = as.character(group)) %>%
    group_by(group) %>%
    summarise(
      n_trend_rows = sum(variable == "P for trend", na.rm = TRUE),
      .groups = "drop"
    )

  missing_or_duplicate_trend <- trend_rows_by_group %>%
    filter(n_trend_rows != 1L)

  if (nrow(missing_or_duplicate_trend) > 0L) {
    stop(
      "STOP: ", model_label,
      " must contain exactly one P-for-trend row per food group. Affected groups: ",
      paste(
        paste0(
          missing_or_duplicate_trend$group,
          "=",
          missing_or_duplicate_trend$n_trend_rows
        ),
        collapse = "; "
      )
    )
  }

  duplicate_group_variable_rows <- data %>%
    mutate(
      group = as.character(group),
      variable = as.character(variable)
    ) %>%
    count(group, variable, name = "n_rows") %>%
    filter(n_rows > 1L)

  if (nrow(duplicate_group_variable_rows) > 0L) {
    stop(
      "STOP: ", model_label,
      " contains duplicated food-group/category rows."
    )
  }

  invisible(TRUE)
}

prepare_main_forestplot_labels <- function(data) {
  # The MAIN result table prints each food-group label only on its first row.
  # Apply this once before making full, significant, and split-panel plots.
  data %>%
    mutate(group = as.character(group)) %>%
    mutate(group = if_else(duplicated(group), NA_character_, group))
}

export_main_style_forestplot <- function(
    data,
    pdf_file,
    width,
    height,
    split_text_settings = FALSE
) {
  if (!all(c(
    "group", "variable", "Events_Total", "hr_ci", "p_value",
    "p_value_numeric", "hazard_ratio", "ci_low", "ci_high"
  ) %in% names(data))) {
    stop("STOP: Forestplot input does not contain all required columns.")
  }

  # Group labels have already been collapsed once before splitting.
  # Do not refill/re-collapse here: the MAIN 85-170 panel deliberately keeps
  # the original row-85 label state (which may be blank for a split group).
  forest_data <- data

  # Keep the same significant-CI row indexing used by the MAIN forestplots.
  model_col_number <- forest_data %>%
    filter(!is.na(hazard_ratio))

  model_col_number$p_value_num <- model_col_number$p_value_numeric

  sig_rows <- which(
    !is.na(model_col_number$hazard_ratio) &
      (model_col_number$ci_low > 1 | model_col_number$ci_high < 1)
  )

  # The callback and color assignment reproduce the MAIN script exactly:
  # significant rows use friendly13[1], other rows use friendly13[3].
  fn <- local({
    i <- 0
    function(..., clr.line, clr.marker) {
      i <<- i + 1
      if (i %in% sig_rows) {
        fpDrawCircleCI(
          ...,
          lwd = 1.5,
          clr.line = mycolors[1],
          clr.marker = mycolors[1]
        )
      } else {
        fpDrawCircleCI(
          ...,
          lwd = 1.5,
          clr.line = mycolors[3],
          clr.marker = mycolors[3]
        )
      }
    }
  })

  # Five-column label matrix: identical to the MAIN Model 2 forestplot.
  tabletext_HR <- cbind(
    c("Food Groups", forest_data$group),
    c("Consumption Level", forest_data$variable),
    c("Events/Total", forest_data$Events_Total),
    c("HR (95% CI)", forest_data$hr_ci),
    c("P value", forest_data$p_value)
  )

  # Keep the MAIN plotting arguments unchanged.
  forestplot_args <- list(
    labeltext = tabletext_HR,
    graph.pos = 5,
    fn.ci_norm = fn,
    boxsize = 0.2,
    mean = c(NA, forest_data$hazard_ratio),
    lower = c(NA, forest_data$ci_low),
    upper = c(NA, forest_data$ci_high),
    xlog = TRUE,
    col = fpColors(zero = "black"),
    zero = 1,
    graphwidth = grid::unit(0.10, "npc"),
    lty.zero = 3,
    lwd.zero = 1.5,
    xlab = "Hazard ratio (95% CI)",
    lwd.xaxis = 1.5,
    xticks = c(exp(-log(1.5)), 1, 1.5)
  )

  # The MAIN full and significant Model 2 figures do not specify txt_gp.
  # The 84-row and 85-170-row figures use these exact font settings.
  if (isTRUE(split_text_settings)) {
    forestplot_args$txt_gp <- fpTxtGp(
      label = grid::gpar(cex = 1.1),
      ticks = grid::gpar(cex = 0.8),
      xlab = grid::gpar(cex = 0.9)
    )
  }

  model_forestplot <- do.call(forestplot, forestplot_args)

  grDevices::pdf(
    file = pdf_file,
    width = width,
    height = height
  )
  pdf_device <- grDevices::dev.cur()

  tryCatch(
    print(model_forestplot),
    finally = {
      if (grDevices::dev.cur() == pdf_device) {
        grDevices::dev.off()
      }
    }
  )

  invisible(model_forestplot)
}

# Strictly validate both full result tables before producing any plot.
validate_main_style_result_table(
  conventional_model2_frailty_reference,
  "Conventional Model 2 (Gamma-selected common reference)"
)
validate_main_style_result_table(
  gamma_frailty_model2_results,
  "Gamma shared-frailty Model 2"
)

# Plot specifications: four outputs for each of the two Model 2 result tables.
forestplot_model_specs <- list(
  list(
    model = "Conventional Model 2 (Gamma-selected common reference)",
    prefix = "food_group_model2_conventional_gamma_selected_reference",
    data = prepare_main_forestplot_labels(
      conventional_model2_frailty_reference
    ),
    sig_data = prepare_main_forestplot_labels(
      conventional_model2_frailty_reference_sig_ci
    )
  ),
  list(
    model = "Gamma shared-frailty Model 2",
    prefix = "food_group_model2_gamma_frailty_lowest_risk_reference",
    data = prepare_main_forestplot_labels(
      gamma_frailty_model2_results
    ),
    sig_data = prepare_main_forestplot_labels(
      gamma_frailty_model2_results_sig_ci
    )
  )
)

forestplot_export_manifest_list <- list()

for (model_spec in forestplot_model_specs) {
  # The 84/170 split is based on the exact MAIN Model 2 row positions.
  plot_subsets <- list(
    list(
      subset = "all",
      suffix = "_forestplot",
      data = model_spec$data,
      width = 15,
      height = 16,
      split_text = FALSE,
      row_start = 1L,
      row_end = 170L
    ),
    list(
      subset = "significant_food_groups_95CI_excludes_1",
      suffix = "_forestplot_sig",
      data = model_spec$sig_data,
      width = 15,
      height = 16,
      split_text = FALSE,
      row_start = NA_integer_,
      row_end = NA_integer_
    ),
    list(
      subset = "rows_1_to_84",
      suffix = "_forestplot_84",
      data = model_spec$data[seq_len(MAIN_MODEL2_SPLIT_ROW), , drop = FALSE],
      width = 15,
      height = 20,
      split_text = TRUE,
      row_start = 1L,
      row_end = MAIN_MODEL2_SPLIT_ROW
    ),
    list(
      subset = "rows_85_to_170",
      suffix = "_forestplot_170",
      data = model_spec$data[seq.int(MAIN_MODEL2_SPLIT_ROW + 1L, MAIN_MODEL2_EXPECTED_ROWS), , drop = FALSE],
      width = 15,
      height = 20,
      split_text = TRUE,
      row_start = MAIN_MODEL2_SPLIT_ROW + 1L,
      row_end = MAIN_MODEL2_EXPECTED_ROWS
    )
  )

  # Explicit split completeness check: every original row must occur once.
  if (
    nrow(plot_subsets[[3]]$data) +
      nrow(plot_subsets[[4]]$data) !=
      nrow(model_spec$data)
  ) {
    stop(
      "STOP: The 84-row and 85-170-row plots do not reconstruct the full ",
      "170-row result table for ", model_spec$model, "."
    )
  }

  for (plot_spec in plot_subsets) {
    pdf_name <- paste0(
      model_spec$prefix,
      plot_spec$suffix,
      ".pdf"
    )
    pdf_path <- file.path(OUT_DIR, pdf_name)

    export_main_style_forestplot(
      data = plot_spec$data,
      pdf_file = pdf_path,
      width = plot_spec$width,
      height = plot_spec$height,
      split_text_settings = plot_spec$split_text
    )

    forestplot_export_manifest_list[[length(forestplot_export_manifest_list) + 1L]] <-
      tibble(
        model = model_spec$model,
        subset = plot_spec$subset,
        file = pdf_name,
        rows_exported = nrow(plot_spec$data),
        food_groups_exported = n_distinct(plot_spec$data$group),
        row_start = plot_spec$row_start,
        row_end = plot_spec$row_end,
        width_inches = plot_spec$width,
        height_inches = plot_spec$height
      )
  }
}

forestplot_export_manifest <- bind_rows(forestplot_export_manifest_list)

write.csv(
  forestplot_export_manifest,
  file = file.path(
    OUT_DIR,
    "food_group_model2_forestplot_export_manifest_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

forestplot_export_qc <- forestplot_export_manifest %>%
  mutate(
    path = file.path(OUT_DIR, file),
    exists = file.exists(path),
    bytes = ifelse(exists, as.numeric(file.info(path)$size), NA_real_),
    status = ifelse(
      exists & is.finite(bytes) & bytes > 0,
      "PASS",
      "FAIL"
    )
  )

write.csv(
  forestplot_export_qc,
  file = file.path(
    OUT_DIR,
    "food_group_model2_forestplot_export_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

cat("\n[MAIN-STYLE FORESTPLOT EXPORT]\n")
print(
  forestplot_export_qc %>%
    select(model, subset, rows_exported, food_groups_exported, file, bytes, status)
)

if (
  nrow(forestplot_export_qc) != 8L ||
    any(forestplot_export_qc$status != "PASS")
) {
  stop(
    "STOP: MAIN-style forestplot export is incomplete. ",
    "Expected eight non-empty PDF files (four conventional + four Gamma frailty). ",
    "Inspect food_group_model2_forestplot_export_QC_training.csv."
  )
}

# Verify every substantive result/audit CSV before finalising the run.
result_csv_expected <- c(
  "assessment_centre_distribution_training_test.csv",
  "food_group_model2_conventional_gamma_selected_reference_training.csv",
  "food_group_model2_conventional_gamma_selected_reference_sig_ci_training.csv",
  "food_group_model2_gamma_frailty_lowest_risk_reference_training.csv",
  "food_group_model2_gamma_frailty_lowest_risk_reference_sig_training.csv",
  "food_group_model2_gamma_frailty_lowest_risk_reference_sig_ci_training.csv",
  "food_group_model2_reference_rotation_detail_training.csv",
  "food_group_model2_reference_rotation_summary_training.csv",
  "food_group_model2_reference_category_score_summary_training.csv",
  "food_group_model2_lowest_risk_reference_selection_training.csv",
  "food_group_model2_gamma_frailty_vs_conventional_same_reference_training.csv",
  "gamma_frailty_rotating_reference_model_fit_diagnostics_training.csv",
  "food_group_model2_forestplot_export_manifest_training.csv",
  "food_group_model2_forestplot_export_QC_training.csv"
)

result_csv_export_qc <- tibble(
  file = result_csv_expected,
  path = file.path(OUT_DIR, result_csv_expected),
  exists = file.exists(path)
) %>%
  mutate(
    bytes = ifelse(exists, as.numeric(file.info(path)$size), NA_real_),
    status = ifelse(
      exists & is.finite(bytes) & bytes > 0,
      "PASS",
      "FAIL"
    )
  )

write.csv(
  result_csv_export_qc,
  file = file.path(
    OUT_DIR,
    "food_group_model2_result_csv_export_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

if (any(result_csv_export_qc$status != "PASS")) {
  stop(
    "STOP: One or more substantive result/audit CSV exports are missing or empty. ",
    "Inspect food_group_model2_result_csv_export_QC_training.csv."
  )
}

# -----------------------------------------------------------------------------
# 9. Final run-level QC
# -----------------------------------------------------------------------------

n_frailty_cat_pass <- sum(
  model_fit_diagnostics$gamma_frailty_categorical_status == "PASS"
)

n_frailty_trend_pass <- sum(
  model_fit_diagnostics$gamma_frailty_trend_status == "PASS"
)

n_complete_group_runs <- sum(
  model_fit_diagnostics$overall_status == "PASS"
)

n_conventional_rotation_requested <- sum(
  model_fit_diagnostics$conventional_reference_rotations_requested,
  na.rm = TRUE
)

n_conventional_rotation_passed <- sum(
  model_fit_diagnostics$conventional_reference_rotations_passed,
  na.rm = TRUE
)

n_gamma_rotation_requested <- sum(
  model_fit_diagnostics$gamma_reference_rotations_requested,
  na.rm = TRUE
)

n_gamma_rotation_passed <- sum(
  model_fit_diagnostics$gamma_reference_rotations_passed,
  na.rm = TRUE
)

n_gamma_rotation_groups_all_pass <- sum(
  model_fit_diagnostics$gamma_rotation_all_pass,
  na.rm = TRUE
)

n_gamma_reference_consistent_groups <- sum(
  model_fit_diagnostics$gamma_rotation_lowest_category_agreement >=
    (1 - 1e-8),
  na.rm = TRUE
)

run_qc <- tibble(
  analysis = paste(
    "Gamma shared-frailty Cox with rotating categorical references",
    "by baseline assessment centre"
  ),
  model = "Model 2",
  analysis_population = "Original 70% training cohort only",
  split_seed = EXPECTED_SEED,
  training_fraction = EXPECTED_TRAIN_PROP,
  training_n = nrow(ukb_data_depression_train),
  training_events = train_events,
  test_n = nrow(ukb_data_depression_test),
  test_events = test_events,
  training_id_match_manifest = TRUE,
  test_id_match_manifest = TRUE,
  train_test_overlap_n = 0L,
  assessment_centre_missing_training = sum(
    is.na(ukb_data_depression_train$assessment_centre)
  ),
  assessment_centres_observed_training = n_centres_training,
  food_groups_requested = nrow(FOOD_GROUPS),
  conventional_reference_rotations_requested =
    n_conventional_rotation_requested,
  conventional_reference_rotations_passed =
    n_conventional_rotation_passed,
  gamma_reference_rotations_requested = n_gamma_rotation_requested,
  gamma_reference_rotations_passed = n_gamma_rotation_passed,
  gamma_food_groups_all_reference_rotations_pass =
    n_gamma_rotation_groups_all_pass,
  gamma_food_groups_with_consistent_lowest_category =
    n_gamma_reference_consistent_groups,
  frailty_categorical_models_pass = n_frailty_cat_pass,
  frailty_trend_models_pass = n_frailty_trend_pass,
  food_groups_with_all_models_and_rotations_pass = n_complete_group_runs,
  conventional_result_rows = nrow(conventional_model2_frailty_reference),
  gamma_frailty_result_rows = nrow(gamma_frailty_model2_results),
  conventional_sig_food_groups_by_ci =
    n_distinct(conventional_model2_frailty_reference_sig_ci$group),
  gamma_frailty_sig_food_groups_by_ci =
    n_distinct(gamma_frailty_model2_results_sig_ci$group),
  forestplot_pdf_expected = 8L,
  forestplot_pdf_pass = sum(forestplot_export_qc$status == "PASS"),
  forestplot_export_status = ifelse(
    nrow(forestplot_export_qc) == 8L &&
      all(forestplot_export_qc$status == "PASS"),
    "PASS",
    "FAIL"
  ),
  result_csv_expected = length(result_csv_expected),
  result_csv_pass = sum(result_csv_export_qc$status == "PASS"),
  result_csv_export_status = ifelse(
    all(result_csv_export_qc$status == "PASS"),
    "PASS",
    "FAIL"
  ),
  manifest_md5 = unname(tools::md5sum(SPLIT_MANIFEST_FILE)),
  overall_status = ifelse(
    n_complete_group_runs == nrow(FOOD_GROUPS) &&
      n_gamma_rotation_groups_all_pass == nrow(FOOD_GROUPS) &&
      n_conventional_rotation_passed == n_conventional_rotation_requested &&
      n_gamma_rotation_passed == n_gamma_rotation_requested &&
      n_gamma_reference_consistent_groups == nrow(FOOD_GROUPS) &&
      nrow(conventional_model2_frailty_reference) == MAIN_MODEL2_EXPECTED_ROWS &&
      nrow(gamma_frailty_model2_results) == MAIN_MODEL2_EXPECTED_ROWS &&
      forestplot_export_status == "PASS" &&
      result_csv_export_status == "PASS",
    "PASS",
    "REVIEW"
  )
)

write.csv(
  run_qc,
  file = file.path(
    OUT_DIR,
    "gamma_frailty_rotating_reference_run_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

# Final file-level manifest includes every required PDF, result CSV, run QC,
# and the reproducibility bundle. The manifest itself is an additional audit.
final_expected_files <- c(
  forestplot_export_manifest$file,
  result_csv_expected,
  "food_group_model2_forestplot_export_manifest_training.csv",
  "food_group_model2_forestplot_export_QC_training.csv",
  "food_group_model2_result_csv_export_QC_training.csv",
  "gamma_frailty_rotating_reference_run_QC_training.csv",
  "gamma_frailty_rotating_reference_reproducibility_bundle_training.rds"
)
final_expected_files <- unique(final_expected_files)

final_output_file_qc <- tibble(
  file = final_expected_files,
  path = file.path(OUT_DIR, final_expected_files),
  exists = file.exists(path)
) %>%
  mutate(
    bytes = ifelse(exists, as.numeric(file.info(path)$size), NA_real_),
    status = ifelse(
      exists & is.finite(bytes) & bytes > 0,
      "PASS",
      "FAIL"
    )
  )

write.csv(
  final_output_file_qc,
  file = file.path(
    OUT_DIR,
    "gamma_frailty_complete_output_file_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

if (any(final_output_file_qc$status != "PASS")) {
  stop(
    "STOP: The final output manifest detected missing or empty files. ",
    "Inspect gamma_frailty_complete_output_file_QC_training.csv."
  )
}

cat("\n============================================================\n")
cat("GAMMA SHARED-FRAILTY COX WITH ROTATING REFERENCES COMPLETED\n")
cat("============================================================\n")
print(run_qc)

cat("\nLowest-risk reference selection:\n")
print(
  reference_selection_summary %>%
    select(
      group,
      conventional_lowest_risk_category,
      gamma_frailty_lowest_risk_category,
      common_reference_used,
      conventional_gamma_reference_agreement,
      conventional_lowest_category_rotation_agreement,
      gamma_lowest_category_rotation_agreement
    )
)

cat("\nModel-fit diagnostic summary:\n")
print(
  model_fit_diagnostics %>%
    count(
      overall_status,
      conventional_rotation_all_pass,
      gamma_rotation_all_pass,
      gamma_frailty_categorical_status,
      gamma_frailty_trend_status
    )
)

cat("\nReference rotations requested / passed:\n")
cat(
  "Conventional: ",
  n_conventional_rotation_passed,
  " / ",
  n_conventional_rotation_requested,
  "\n",
  sep = ""
)
cat(
  "Gamma frailty: ",
  n_gamma_rotation_passed,
  " / ",
  n_gamma_rotation_requested,
  "\n",
  sep = ""
)

cat("\nForestplot export status: ",
    run_qc$forestplot_export_status, " (",
    run_qc$forestplot_pdf_pass, "/",
    run_qc$forestplot_pdf_expected, " PDFs)\n", sep = "")
cat("Result CSV export status: ",
    run_qc$result_csv_export_status, " (",
    run_qc$result_csv_pass, "/",
    run_qc$result_csv_expected, " CSVs)\n", sep = "")
cat("Final output file QC: ",
    sum(final_output_file_qc$status == "PASS"), "/",
    nrow(final_output_file_qc), " files PASS\n", sep = "")

cat("\nOutput directory:\n")
cat(normalizePath(OUT_DIR, mustWork = FALSE), "\n")

cat("\nMain Gamma-frailty result file:\n")
cat(
  file.path(
    OUT_DIR,
    "food_group_model2_gamma_frailty_lowest_risk_reference_training.csv"
  ),
  "\n"
)

if (run_qc$overall_status != "PASS") {
  cat(
    "\nWARNING: One or more reference rotations or model fits require review. ",
    "Inspect the reference-rotation summary and model-fit diagnostics.\n",
    sep = ""
  )
} else {
  cat(
    "\nAll food groups passed all observed-category reference rotations, ",
    "the conventional/Gamma-frailty model checks, and the complete ",
    "MAIN-style forestplot export (8/8 PDFs).\n"
  )
}

cat(
  "\nThe original 70/30 manifest, original MAIN outputs, and previous ",
  "Gamma-frailty outputs were not modified.\n",
  sep = ""
)

# =============================================================================
# 10. ADDITIONAL MODEL 1 ANALYSIS
# =============================================================================
# This section is intentionally appended after the complete original Model 2
# workflow. The preceding Model 2 analysis, result tables, forestplots, QC and
# output files are not modified.
#
# Model 1 covariates are copied exactly from the supplied MAIN script:
# age_food + sex + ethnicity + education_attainment + twnsend + career +
# smoking_status + drink_status + bmi_group + physical_activity_proup +
# sedentary_group + household_income + energy_intake.
#
# As in Model 2:
#   1) conventional Cox and Gamma shared-frailty Cox each undergo exhaustive
#      reference-category rotation;
#   2) the Gamma shared-frailty Model 1 rotation independently selects the
#      lowest-risk category;
#   3) this Model 1 Gamma-selected reference is used in BOTH final Model 1
#      conventional and Gamma-frailty tables;
#   4) Model 1 and Model 2 do NOT share a selected reference category.
#
# The same Model 2 forestplot helper, labels, colors, axis, dimensions and
# 84/85-170 row split are reused for the Model 1 figures.
# =============================================================================

cat("\n============================================================\n")
cat("ADDITIONAL ANALYSIS: MODEL 1 CONVENTIONAL + GAMMA FRAILTY COX\n")
cat("============================================================\n")

MODEL1_COVARS <- c(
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
  "energy_intake"
)

missing_model1_covars <- setdiff(
  MODEL1_COVARS,
  names(ukb_data_depression_train)
)

if (length(missing_model1_covars) > 0L) {
  stop(
    "STOP: Model 1 covariate(s) are missing from the frozen training RDS: ",
    paste(missing_model1_covars, collapse = ", ")
  )
}

# The Model 1 exposure and outcome definitions are identical to Model 2.
# assessment_centre is included in the complete-case definition so that the
# conventional and Gamma-frailty Model 1 fits use the same analytic sample.
model1_conventional_result_list <- list()
model1_frailty_result_list <- list()
model1_diagnostic_list <- list()
model1_reference_detail_list <- list()
model1_reference_summary_list <- list()
model1_reference_score_summary_list <- list()
model1_reference_selection_list <- list()

for (i in seq_len(nrow(FOOD_GROUPS))) {

  exposure_name <- FOOD_GROUPS$exposure[i]
  numeric_exposure <- FOOD_GROUPS$numeric_exposure[i]
  group_name <- FOOD_GROUPS$group[i]

  cat(
    sprintf(
      "[MODEL 1 %02d/%02d] %s\n",
      i,
      nrow(FOOD_GROUPS),
      group_name
    )
  )

  if (!is.factor(ukb_data_depression_train[[exposure_name]])) {
    stop(
      "STOP: Model 1 exposure ", exposure_name,
      " is not a factor in the frozen training cohort."
    )
  }

  if (!is.numeric(ukb_data_depression_train[[numeric_exposure]])) {
    stop(
      "STOP: Model 1 trend variable ", numeric_exposure,
      " is not numeric."
    )
  }

  model1_categorical_required <- unique(c(
    "depression_time",
    "depression_status",
    exposure_name,
    MODEL1_COVARS,
    "assessment_centre"
  ))

  model1_trend_required <- unique(c(
    "depression_time",
    "depression_status",
    numeric_exposure,
    MODEL1_COVARS,
    "assessment_centre"
  ))

  model1_categorical_data <- ukb_data_depression_train[
    complete.cases(
      ukb_data_depression_train[
        ,
        model1_categorical_required,
        drop = FALSE
      ]
    ),
    ,
    drop = FALSE
  ]

  model1_trend_data <- ukb_data_depression_train[
    complete.cases(
      ukb_data_depression_train[
        ,
        model1_trend_required,
        drop = FALSE
      ]
    ),
    ,
    drop = FALSE
  ]

  model1_categorical_events <- sum(
    status_as_character(model1_categorical_data$depression_status) == "1",
    na.rm = TRUE
  )

  model1_trend_events <- sum(
    status_as_character(model1_trend_data$depression_status) == "1",
    na.rm = TRUE
  )

  if (nrow(model1_categorical_data) < 1L ||
      model1_categorical_events < 1L) {
    stop(
      "STOP: No usable Model 1 categorical data/events for ",
      group_name,
      "."
    )
  }

  if (nrow(model1_trend_data) < 1L ||
      model1_trend_events < 1L) {
    stop(
      "STOP: No usable Model 1 trend data/events for ",
      group_name,
      "."
    )
  }

  model1_original_factor_levels <- levels(
    ukb_data_depression_train[[exposure_name]]
  )

  model1_observed_categories <- unique(
    as.character(model1_categorical_data[[exposure_name]])
  )

  model1_observed_levels <- model1_original_factor_levels[
    model1_original_factor_levels %in% model1_observed_categories
  ]

  if (length(model1_observed_levels) < 2L) {
    stop(
      "STOP: Fewer than two observed Model 1 intake categories for ",
      group_name,
      "."
    )
  }

  model1_categorical_data[[exposure_name]] <- factor(
    as.character(model1_categorical_data[[exposure_name]]),
    levels = model1_observed_levels
  )

  # Match the existing Model 2 display ordering exactly.
  model1_ordered_levels <- c(
    model1_observed_levels[2],
    model1_observed_levels[-2]
  )

  model1_fixed_part <- paste(
    MODEL1_COVARS,
    collapse = " + "
  )

  model1_categorical_formula_conventional <- stats::as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ ",
      exposure_name,
      " + ",
      model1_fixed_part
    )
  )

  model1_categorical_formula_frailty <- stats::as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ ",
      exposure_name,
      " + ",
      model1_fixed_part,
      " + frailty(assessment_centre, distribution = 'gamma')"
    )
  )

  model1_trend_formula_conventional <- stats::as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ as.numeric(",
      numeric_exposure,
      ") + ",
      model1_fixed_part
    )
  )

  model1_trend_formula_frailty <- stats::as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ as.numeric(",
      numeric_exposure,
      ") + ",
      model1_fixed_part,
      " + frailty(assessment_centre, distribution = 'gamma')"
    )
  )

  # Exhaustive reference rotation: conventional Model 1.
  model1_conv_rotation <- fit_reference_rotation(
    data = model1_categorical_data,
    exposure_name = exposure_name,
    observed_levels = model1_observed_levels,
    model_formula = model1_categorical_formula_conventional,
    model_label = "Model 1 conventional Cox",
    group_name = group_name
  )

  # Exhaustive reference rotation: Gamma shared-frailty Model 1.
  model1_frail_rotation <- fit_reference_rotation(
    data = model1_categorical_data,
    exposure_name = exposure_name,
    observed_levels = model1_observed_levels,
    model_formula = model1_categorical_formula_frailty,
    model_label = "Model 1 gamma shared frailty Cox",
    group_name = group_name
  )

  # Trend models retain the original numeric exposure specification.
  model1_conv_trend <- safe_fit_cox(
    formula = model1_trend_formula_conventional,
    data = model1_trend_data,
    model_label = paste0(group_name, "_Model1_conventional_trend")
  )

  model1_frail_trend <- safe_fit_cox(
    formula = model1_trend_formula_frailty,
    data = model1_trend_data,
    model_label = paste0(
      group_name,
      "_Model1_gamma_shared_frailty_trend"
    )
  )

  # Model 1 has its own Gamma-selected common reference, independent of Model 2.
  model1_gamma_lowest_reference <- model1_frail_rotation$selected_reference
  model1_conventional_lowest_reference <-
    model1_conv_rotation$selected_reference

  model1_conv_common <- if (
    !is.na(model1_gamma_lowest_reference) &&
      model1_gamma_lowest_reference %in%
        names(model1_conv_rotation$fit_by_reference)
  ) {
    model1_conv_rotation$fit_by_reference[[model1_gamma_lowest_reference]]
  } else {
    list(
      fit = NULL,
      error = "Model 1 Gamma-selected common reference unavailable.",
      warnings = NA_character_
    )
  }

  model1_frail_common <- if (
    !is.na(model1_gamma_lowest_reference) &&
      model1_gamma_lowest_reference %in%
        names(model1_frail_rotation$fit_by_reference)
  ) {
    model1_frail_rotation$fit_by_reference[[model1_gamma_lowest_reference]]
  } else {
    list(
      fit = NULL,
      error = "Model 1 Gamma-selected reference unavailable.",
      warnings = NA_character_
    )
  }

  model1_conv_table <- NULL
  model1_conv_extract_error <- NA_character_

  if (!is.null(model1_conv_common$fit)) {
    model1_conv_table <- tryCatch(
      build_food_result_table(
        categorical_fit = model1_conv_common$fit,
        trend_fit = model1_conv_trend$fit,
        data_for_counts = ukb_data_depression_train,
        exposure_name = exposure_name,
        group_name = group_name,
        model_label = paste0(
          "Model 1 conventional Cox (Gamma-selected reference)"
        ),
        ordered_levels = model1_ordered_levels,
        reference_level = model1_gamma_lowest_reference
      ),
      error = function(e) {
        model1_conv_extract_error <<- conditionMessage(e)
        NULL
      }
    )
  }

  model1_frail_table <- NULL
  model1_frail_extract_error <- NA_character_

  if (!is.null(model1_frail_common$fit)) {
    model1_frail_table <- tryCatch(
      build_food_result_table(
        categorical_fit = model1_frail_common$fit,
        trend_fit = model1_frail_trend$fit,
        data_for_counts = ukb_data_depression_train,
        exposure_name = exposure_name,
        group_name = group_name,
        model_label = paste0(
          "Model 1 gamma shared frailty Cox (lowest-risk reference)"
        ),
        ordered_levels = model1_ordered_levels,
        reference_level = model1_gamma_lowest_reference
      ),
      error = function(e) {
        model1_frail_extract_error <<- conditionMessage(e)
        NULL
      }
    )
  }

  if (!is.null(model1_conv_table)) {
    model1_conventional_result_list[[group_name]] <- model1_conv_table
  }

  if (!is.null(model1_frail_table)) {
    model1_frailty_result_list[[group_name]] <- model1_frail_table
  }

  model1_reference_detail_list[[paste0(group_name, "_conventional")]] <-
    model1_conv_rotation$detail

  model1_reference_detail_list[[paste0(group_name, "_gamma_frailty")]] <-
    model1_frail_rotation$detail

  model1_reference_summary_list[[paste0(group_name, "_conventional")]] <-
    model1_conv_rotation$summary

  model1_reference_summary_list[[paste0(group_name, "_gamma_frailty")]] <-
    model1_frail_rotation$summary

  model1_reference_score_summary_list[[paste0(group_name, "_conventional")]] <-
    model1_conv_rotation$category_score_summary

  model1_reference_score_summary_list[[paste0(group_name, "_gamma_frailty")]] <-
    model1_frail_rotation$category_score_summary

  model1_gamma_reference_status <- (
    !is.na(model1_gamma_lowest_reference) &&
      model1_frail_rotation$all_rotations_pass &&
      is.finite(model1_frail_rotation$rotation_lowest_category_agreement) &&
      model1_frail_rotation$rotation_lowest_category_agreement >= (1 - 1e-8)
  )

  model1_reference_selection_list[[group_name]] <- tibble(
    group = group_name,
    exposure = exposure_name,
    observed_categories = length(model1_observed_levels),
    conventional_lowest_risk_category =
      model1_conventional_lowest_reference,
    gamma_frailty_lowest_risk_category =
      model1_gamma_lowest_reference,
    common_reference_used = model1_gamma_lowest_reference,
    conventional_gamma_reference_agreement = (
      !is.na(model1_conventional_lowest_reference) &&
        !is.na(model1_gamma_lowest_reference) &&
        model1_conventional_lowest_reference ==
          model1_gamma_lowest_reference
    ),
    conventional_rotations_requested =
      model1_conv_rotation$rotations_requested,
    conventional_rotations_passed =
      model1_conv_rotation$rotations_passed,
    gamma_frailty_rotations_requested =
      model1_frail_rotation$rotations_requested,
    gamma_frailty_rotations_passed =
      model1_frail_rotation$rotations_passed,
    conventional_lowest_category_rotation_agreement =
      model1_conv_rotation$rotation_lowest_category_agreement,
    gamma_lowest_category_rotation_agreement =
      model1_frail_rotation$rotation_lowest_category_agreement,
    gamma_reference_selection_status = ifelse(
      model1_gamma_reference_status,
      "PASS",
      "REVIEW"
    )
  )

  model1_same_categorical_sample <- (
    !is.null(model1_conv_common$fit) &&
      !is.null(model1_frail_common$fit) &&
      identical(
        model1_conv_common$fit$n,
        model1_frail_common$fit$n
      ) &&
      identical(
        model1_conv_common$fit$nevent,
        model1_frail_common$fit$nevent
      )
  )

  model1_same_trend_sample <- (
    !is.null(model1_conv_trend$fit) &&
      !is.null(model1_frail_trend$fit) &&
      identical(
        model1_conv_trend$fit$n,
        model1_frail_trend$fit$n
      ) &&
      identical(
        model1_conv_trend$fit$nevent,
        model1_frail_trend$fit$nevent
      )
  )

  model1_all_core_fits_ok <- (
    model1_conv_rotation$all_rotations_pass &&
      model1_frail_rotation$all_rotations_pass &&
      !is.null(model1_conv_common$fit) &&
      !is.null(model1_frail_common$fit) &&
      !is.null(model1_conv_trend$fit) &&
      !is.null(model1_frail_trend$fit) &&
      is.na(model1_conv_extract_error) &&
      is.na(model1_frail_extract_error) &&
      model1_gamma_reference_status &&
      model1_same_categorical_sample &&
      model1_same_trend_sample
  )

  model1_rotation_error_text <- function(rotation_object) {
    failed <- rotation_object$summary %>%
      filter(rotation_status != "PASS")

    if (nrow(failed) == 0L) {
      return(NA_character_)
    }

    paste(
      paste0(
        failed$reference_category,
        ": ",
        failed$rotation_error
      ),
      collapse = " | "
    )
  }

  model1_diagnostic_list[[group_name]] <- tibble(
    group = group_name,
    exposure = exposure_name,
    numeric_exposure = numeric_exposure,
    model1_n_categorical = nrow(model1_categorical_data),
    model1_events_categorical = model1_categorical_events,
    model1_n_trend = nrow(model1_trend_data),
    model1_events_trend = model1_trend_events,
    centres_categorical = n_distinct(
      model1_categorical_data$assessment_centre
    ),
    centres_trend = n_distinct(
      model1_trend_data$assessment_centre
    ),
    observed_categories = length(model1_observed_levels),
    conventional_reference_rotations_requested =
      model1_conv_rotation$rotations_requested,
    conventional_reference_rotations_passed =
      model1_conv_rotation$rotations_passed,
    gamma_reference_rotations_requested =
      model1_frail_rotation$rotations_requested,
    gamma_reference_rotations_passed =
      model1_frail_rotation$rotations_passed,
    conventional_rotation_all_pass =
      model1_conv_rotation$all_rotations_pass,
    gamma_rotation_all_pass =
      model1_frail_rotation$all_rotations_pass,
    conventional_lowest_risk_reference =
      model1_conventional_lowest_reference,
    gamma_lowest_risk_reference =
      model1_gamma_lowest_reference,
    gamma_rotation_lowest_category_agreement =
      model1_frail_rotation$rotation_lowest_category_agreement,
    reference_selection_agreement = (
      !is.na(model1_conventional_lowest_reference) &&
        !is.na(model1_gamma_lowest_reference) &&
        model1_conventional_lowest_reference ==
          model1_gamma_lowest_reference
    ),
    conventional_categorical_status = ifelse(
      is.null(model1_conv_common$fit), "FAIL", "PASS"
    ),
    conventional_trend_status = ifelse(
      is.null(model1_conv_trend$fit), "FAIL", "PASS"
    ),
    gamma_frailty_categorical_status = ifelse(
      is.null(model1_frail_common$fit), "FAIL", "PASS"
    ),
    gamma_frailty_trend_status = ifelse(
      is.null(model1_frail_trend$fit), "FAIL", "PASS"
    ),
    same_categorical_sample = model1_same_categorical_sample,
    same_trend_sample = model1_same_trend_sample,
    gamma_theta_categorical = if (!is.null(model1_frail_common$fit)) {
      extract_frailty_theta(model1_frail_common$fit)
    } else {
      NA_real_
    },
    gamma_theta_trend = if (!is.null(model1_frail_trend$fit)) {
      extract_frailty_theta(model1_frail_trend$fit)
    } else {
      NA_real_
    },
    gamma_iter_categorical = extract_fit_iter(
      model1_frail_common$fit
    ),
    gamma_iter_trend = extract_fit_iter(
      model1_frail_trend$fit
    ),
    conventional_categorical_error = model1_conv_common$error,
    conventional_trend_error = model1_conv_trend$error,
    gamma_frailty_categorical_error = model1_frail_common$error,
    gamma_frailty_trend_error = model1_frail_trend$error,
    conventional_rotation_error =
      model1_rotation_error_text(model1_conv_rotation),
    gamma_rotation_error =
      model1_rotation_error_text(model1_frail_rotation),
    conventional_extract_error = model1_conv_extract_error,
    frailty_extract_error = model1_frail_extract_error,
    gamma_categorical_warnings = model1_frail_common$warnings,
    gamma_trend_warnings = model1_frail_trend$warnings,
    overall_status = ifelse(
      model1_all_core_fits_ok,
      "PASS",
      "REVIEW"
    )
  )

  cat(
    "    Model 1 Gamma-selected reference: ",
    ifelse(
      is.na(model1_gamma_lowest_reference),
      "NOT AVAILABLE",
      model1_gamma_lowest_reference
    ),
    " | categorical N/events: ",
    nrow(model1_categorical_data),
    "/",
    model1_categorical_events,
    " | trend N/events: ",
    nrow(model1_trend_data),
    "/",
    model1_trend_events,
    " | status: ",
    ifelse(model1_all_core_fits_ok, "PASS", "REVIEW"),
    "\n",
    sep = ""
  )
}

# -----------------------------------------------------------------------------
# 10.1 Combine Model 1 results and reference-rotation audits
# -----------------------------------------------------------------------------

conventional_model1_frailty_reference <- bind_rows(
  model1_conventional_result_list
)

gamma_frailty_model1_results <- bind_rows(
  model1_frailty_result_list
)

model1_fit_diagnostics <- bind_rows(
  model1_diagnostic_list
)

model1_reference_rotation_detail <- bind_rows(
  model1_reference_detail_list
)

model1_reference_rotation_summary <- bind_rows(
  model1_reference_summary_list
)

model1_reference_category_score_summary <- bind_rows(
  model1_reference_score_summary_list
)

model1_reference_selection_summary <- bind_rows(
  model1_reference_selection_list
)

if (nrow(conventional_model1_frailty_reference) < 1L ||
    nrow(gamma_frailty_model1_results) < 1L) {
  stop("STOP: Model 1 did not produce conventional and Gamma-frailty results.")
}

if (nrow(model1_reference_selection_summary) != nrow(FOOD_GROUPS)) {
  stop(
    "STOP: Model 1 reference-selection summary does not contain all 34 food groups."
  )
}

# Model 1 P < 0.05 table: retain all rows for a food group if at least one
# non-reference categorical estimate has P < 0.05. P-for-trend is not used.
model1_significant_frailty_groups <- gamma_frailty_model1_results %>%
  filter(
    !is.na(hazard_ratio),
    !is.na(p_value_numeric),
    p_value_numeric < 0.05
  ) %>%
  distinct(group)

gamma_frailty_model1_results_sig <- gamma_frailty_model1_results %>%
  semi_join(
    model1_significant_frailty_groups,
    by = "group"
  )

# Forestplot subset: retain all rows for groups with at least one categorical
# 95% CI excluding HR = 1, matching the Model 2 forestplot selection rule.
conventional_model1_frailty_reference_sig_ci <-
  make_main_style_sig_subset(conventional_model1_frailty_reference)

gamma_frailty_model1_results_sig_ci <-
  make_main_style_sig_subset(gamma_frailty_model1_results)

# Direct comparison of Model 1 conventional and Gamma-frailty estimates.
# Both tables use the Model 1 Gamma-frailty-selected common reference.
model1_conventional_compare <- conventional_model1_frailty_reference %>%
  select(
    group,
    variable,
    Events_Total,
    hr_ci,
    p_value,
    p_value_numeric,
    hazard_ratio,
    ci_low,
    ci_high
  ) %>%
  rename(
    Events_Total_conventional = Events_Total,
    hr_ci_conventional = hr_ci,
    p_value_conventional = p_value,
    p_value_numeric_conventional = p_value_numeric,
    hazard_ratio_conventional = hazard_ratio,
    ci_low_conventional = ci_low,
    ci_high_conventional = ci_high
  )

model1_frailty_compare <- gamma_frailty_model1_results %>%
  select(
    group,
    variable,
    Events_Total,
    hr_ci,
    p_value,
    p_value_numeric,
    hazard_ratio,
    ci_low,
    ci_high
  ) %>%
  rename(
    Events_Total_frailty = Events_Total,
    hr_ci_gamma_frailty = hr_ci,
    p_value_gamma_frailty = p_value,
    p_value_numeric_gamma_frailty = p_value_numeric,
    hazard_ratio_gamma_frailty = hazard_ratio,
    ci_low_gamma_frailty = ci_low,
    ci_high_gamma_frailty = ci_high
  )

model1_frailty_vs_conventional_comparison <- full_join(
  model1_conventional_compare,
  model1_frailty_compare,
  by = c("group", "variable")
) %>%
  mutate(
    Events_Total = coalesce(
      Events_Total_conventional,
      Events_Total_frailty
    ),
    HR_ratio_frailty_vs_conventional = ifelse(
      is.finite(hazard_ratio_gamma_frailty) &
        is.finite(hazard_ratio_conventional) &
        hazard_ratio_conventional > 0,
      hazard_ratio_gamma_frailty / hazard_ratio_conventional,
      NA_real_
    ),
    logHR_difference_frailty_minus_conventional = ifelse(
      is.finite(hazard_ratio_gamma_frailty) &
        is.finite(hazard_ratio_conventional) &
        hazard_ratio_gamma_frailty > 0 &
        hazard_ratio_conventional > 0,
      log(hazard_ratio_gamma_frailty) -
        log(hazard_ratio_conventional),
      NA_real_
    )
  ) %>%
  left_join(
    model1_reference_selection_summary %>%
      select(
        group,
        conventional_lowest_risk_category,
        gamma_frailty_lowest_risk_category,
        common_reference_used,
        conventional_gamma_reference_agreement
      ),
    by = "group"
  ) %>%
  select(
    group,
    variable,
    conventional_lowest_risk_category,
    gamma_frailty_lowest_risk_category,
    common_reference_used,
    conventional_gamma_reference_agreement,
    Events_Total,
    hr_ci_conventional,
    p_value_conventional,
    hazard_ratio_conventional,
    ci_low_conventional,
    ci_high_conventional,
    hr_ci_gamma_frailty,
    p_value_gamma_frailty,
    hazard_ratio_gamma_frailty,
    ci_low_gamma_frailty,
    ci_high_gamma_frailty,
    HR_ratio_frailty_vs_conventional,
    logHR_difference_frailty_minus_conventional
  )

# -----------------------------------------------------------------------------
# 10.2 Export Model 1 tables and reference-rotation audit files
# -----------------------------------------------------------------------------

model1_result_csv_expected <- c(
  "food_group_model1_conventional_gamma_selected_reference_training.csv",
  "food_group_model1_gamma_frailty_lowest_risk_reference_training.csv",
  "food_group_model1_gamma_frailty_lowest_risk_reference_sig_training.csv",
  "food_group_model1_conventional_gamma_selected_reference_sig_ci_training.csv",
  "food_group_model1_gamma_frailty_lowest_risk_reference_sig_ci_training.csv",
  "food_group_model1_reference_rotation_detail_training.csv",
  "food_group_model1_reference_rotation_summary_training.csv",
  "food_group_model1_reference_category_score_summary_training.csv",
  "food_group_model1_lowest_risk_reference_selection_training.csv",
  "food_group_model1_gamma_frailty_vs_conventional_same_reference_training.csv",
  "gamma_frailty_rotating_reference_model1_fit_diagnostics_training.csv"
)

model1_result_objects <- list(
  conventional_model1_frailty_reference =
    conventional_model1_frailty_reference,
  gamma_frailty_model1_results =
    gamma_frailty_model1_results,
  gamma_frailty_model1_results_sig =
    gamma_frailty_model1_results_sig,
  conventional_model1_frailty_reference_sig_ci =
    conventional_model1_frailty_reference_sig_ci,
  gamma_frailty_model1_results_sig_ci =
    gamma_frailty_model1_results_sig_ci,
  model1_reference_rotation_detail =
    model1_reference_rotation_detail,
  model1_reference_rotation_summary =
    model1_reference_rotation_summary,
  model1_reference_category_score_summary =
    model1_reference_category_score_summary,
  model1_reference_selection_summary =
    model1_reference_selection_summary,
  model1_frailty_vs_conventional_comparison =
    model1_frailty_vs_conventional_comparison,
  model1_fit_diagnostics =
    model1_fit_diagnostics
)

for (object_name in names(model1_result_objects)) {
  output_file <- switch(
    object_name,
    conventional_model1_frailty_reference =
      model1_result_csv_expected[1],
    gamma_frailty_model1_results =
      model1_result_csv_expected[2],
    gamma_frailty_model1_results_sig =
      model1_result_csv_expected[3],
    conventional_model1_frailty_reference_sig_ci =
      model1_result_csv_expected[4],
    gamma_frailty_model1_results_sig_ci =
      model1_result_csv_expected[5],
    model1_reference_rotation_detail =
      model1_result_csv_expected[6],
    model1_reference_rotation_summary =
      model1_result_csv_expected[7],
    model1_reference_category_score_summary =
      model1_result_csv_expected[8],
    model1_reference_selection_summary =
      model1_result_csv_expected[9],
    model1_frailty_vs_conventional_comparison =
      model1_result_csv_expected[10],
    model1_fit_diagnostics =
      model1_result_csv_expected[11]
  )

  write.csv(
    model1_result_objects[[object_name]],
    file = file.path(OUT_DIR, output_file),
    row.names = FALSE,
    na = ""
  )
}

saveRDS(
  list(
    model = "Model 1",
    model1_covariates = MODEL1_COVARS,
    conventional_model1_common_reference =
      conventional_model1_frailty_reference,
    gamma_frailty_model1_lowest_risk_reference =
      gamma_frailty_model1_results,
    gamma_frailty_model1_significant_groups =
      gamma_frailty_model1_results_sig,
    conventional_model1_significant_groups_by_ci =
      conventional_model1_frailty_reference_sig_ci,
    gamma_frailty_model1_significant_groups_by_ci =
      gamma_frailty_model1_results_sig_ci,
    frailty_vs_conventional_same_reference =
      model1_frailty_vs_conventional_comparison,
    reference_rotation_detail =
      model1_reference_rotation_detail,
    reference_rotation_summary =
      model1_reference_rotation_summary,
    reference_category_score_summary =
      model1_reference_category_score_summary,
    reference_selection_summary =
      model1_reference_selection_summary,
    model_fit_diagnostics =
      model1_fit_diagnostics,
    food_groups = FOOD_GROUPS,
    split_manifest_md5 = unname(tools::md5sum(SPLIT_MANIFEST_FILE))
  ),
  file = file.path(
    OUT_DIR,
    "gamma_frailty_rotating_reference_model1_reproducibility_bundle_training.rds"
  )
)

# -----------------------------------------------------------------------------
# 10.3 MAIN-style Model 1 forestplots
# -----------------------------------------------------------------------------

# The same validation, labels, plotting helper, colors, axes, dimensions and
# row split used by Model 2 are deliberately reused without modification.
validate_main_style_result_table(
  conventional_model1_frailty_reference,
  "Conventional Model 1 (Gamma-selected common reference)"
)

validate_main_style_result_table(
  gamma_frailty_model1_results,
  "Gamma shared-frailty Model 1"
)

model1_forestplot_model_specs <- list(
  list(
    model = "Conventional Model 1 (Gamma-selected common reference)",
    prefix = "food_group_model1_conventional_gamma_selected_reference",
    data = prepare_main_forestplot_labels(
      conventional_model1_frailty_reference
    ),
    sig_data = prepare_main_forestplot_labels(
      conventional_model1_frailty_reference_sig_ci
    )
  ),
  list(
    model = "Gamma shared-frailty Model 1",
    prefix = "food_group_model1_gamma_frailty_lowest_risk_reference",
    data = prepare_main_forestplot_labels(
      gamma_frailty_model1_results
    ),
    sig_data = prepare_main_forestplot_labels(
      gamma_frailty_model1_results_sig_ci
    )
  )
)

model1_forestplot_export_manifest_list <- list()

for (model_spec in model1_forestplot_model_specs) {

  model1_plot_subsets <- list(
    list(
      subset = "all",
      suffix = "_forestplot",
      data = model_spec$data,
      width = 15,
      height = 16,
      split_text = FALSE,
      row_start = 1L,
      row_end = MAIN_MODEL2_EXPECTED_ROWS
    ),
    list(
      subset = "significant_food_groups_95CI_excludes_1",
      suffix = "_forestplot_sig",
      data = model_spec$sig_data,
      width = 15,
      height = 16,
      split_text = FALSE,
      row_start = NA_integer_,
      row_end = NA_integer_
    ),
    list(
      subset = "rows_1_to_84",
      suffix = "_forestplot_84",
      data = model_spec$data[
        seq_len(MAIN_MODEL2_SPLIT_ROW),
        ,
        drop = FALSE
      ],
      width = 15,
      height = 20,
      split_text = TRUE,
      row_start = 1L,
      row_end = MAIN_MODEL2_SPLIT_ROW
    ),
    list(
      subset = "rows_85_to_170",
      suffix = "_forestplot_170",
      data = model_spec$data[
        seq.int(
          MAIN_MODEL2_SPLIT_ROW + 1L,
          MAIN_MODEL2_EXPECTED_ROWS
        ),
        ,
        drop = FALSE
      ],
      width = 15,
      height = 20,
      split_text = TRUE,
      row_start = MAIN_MODEL2_SPLIT_ROW + 1L,
      row_end = MAIN_MODEL2_EXPECTED_ROWS
    )
  )

  if (
    nrow(model1_plot_subsets[[3]]$data) +
      nrow(model1_plot_subsets[[4]]$data) !=
      nrow(model_spec$data)
  ) {
    stop(
      "STOP: Model 1 84-row and 85-170-row plots do not reconstruct ",
      "the complete result table for ",
      model_spec$model,
      "."
    )
  }

  for (plot_spec in model1_plot_subsets) {

    model1_pdf_name <- paste0(
      model_spec$prefix,
      plot_spec$suffix,
      ".pdf"
    )

    model1_pdf_path <- file.path(
      OUT_DIR,
      model1_pdf_name
    )

    export_main_style_forestplot(
      data = plot_spec$data,
      pdf_file = model1_pdf_path,
      width = plot_spec$width,
      height = plot_spec$height,
      split_text_settings = plot_spec$split_text
    )

    model1_forestplot_export_manifest_list[[length(model1_forestplot_export_manifest_list) + 1L]] <- tibble(
      model = model_spec$model,
      subset = plot_spec$subset,
      file = model1_pdf_name,
      rows_exported = nrow(plot_spec$data),
      food_groups_exported = n_distinct(plot_spec$data$group),
      row_start = plot_spec$row_start,
      row_end = plot_spec$row_end,
      width_inches = plot_spec$width,
      height_inches = plot_spec$height
    )
  }
}

model1_forestplot_export_manifest <- bind_rows(
  model1_forestplot_export_manifest_list
)

write.csv(
  model1_forestplot_export_manifest,
  file = file.path(
    OUT_DIR,
    "food_group_model1_forestplot_export_manifest_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

model1_forestplot_export_qc <- model1_forestplot_export_manifest %>%
  mutate(
    path = file.path(OUT_DIR, file),
    exists = file.exists(path),
    bytes = ifelse(
      exists,
      as.numeric(file.info(path)$size),
      NA_real_
    ),
    status = ifelse(
      exists & is.finite(bytes) & bytes > 0,
      "PASS",
      "FAIL"
    )
  )

write.csv(
  model1_forestplot_export_qc,
  file = file.path(
    OUT_DIR,
    "food_group_model1_forestplot_export_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

cat("\n[MODEL 1 MAIN-STYLE FORESTPLOT EXPORT]\n")
print(
  model1_forestplot_export_qc %>%
    select(
      model,
      subset,
      rows_exported,
      food_groups_exported,
      file,
      bytes,
      status
    )
)

if (
  nrow(model1_forestplot_export_qc) != 8L ||
    any(model1_forestplot_export_qc$status != "PASS")
) {
  stop(
    "STOP: Model 1 MAIN-style forestplot export is incomplete. ",
    "Expected eight non-empty PDF files (four conventional + four Gamma frailty). ",
    "Inspect food_group_model1_forestplot_export_QC_training.csv."
  )
}

# -----------------------------------------------------------------------------
# 10.4 Model 1 CSV export QC
# -----------------------------------------------------------------------------

model1_result_csv_export_qc <- tibble(
  file = model1_result_csv_expected,
  path = file.path(OUT_DIR, model1_result_csv_expected),
  exists = file.exists(path)
) %>%
  mutate(
    bytes = ifelse(
      exists,
      as.numeric(file.info(path)$size),
      NA_real_
    ),
    status = ifelse(
      exists & is.finite(bytes) & bytes > 0,
      "PASS",
      "FAIL"
    )
  )

write.csv(
  model1_result_csv_export_qc,
  file = file.path(
    OUT_DIR,
    "food_group_model1_result_csv_export_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

if (any(model1_result_csv_export_qc$status != "PASS")) {
  stop(
    "STOP: One or more Model 1 result/audit CSV files are missing or empty. ",
    "Inspect food_group_model1_result_csv_export_QC_training.csv."
  )
}

# -----------------------------------------------------------------------------
# 10.5 Model 1 run-level QC and complete output-file QC
# -----------------------------------------------------------------------------

model1_n_conventional_rotation_requested <- sum(
  model1_fit_diagnostics$conventional_reference_rotations_requested,
  na.rm = TRUE
)

model1_n_conventional_rotation_passed <- sum(
  model1_fit_diagnostics$conventional_reference_rotations_passed,
  na.rm = TRUE
)

model1_n_gamma_rotation_requested <- sum(
  model1_fit_diagnostics$gamma_reference_rotations_requested,
  na.rm = TRUE
)

model1_n_gamma_rotation_passed <- sum(
  model1_fit_diagnostics$gamma_reference_rotations_passed,
  na.rm = TRUE
)

model1_n_gamma_rotation_groups_all_pass <- sum(
  model1_fit_diagnostics$gamma_rotation_all_pass,
  na.rm = TRUE
)

model1_n_gamma_reference_consistent_groups <- sum(
  model1_fit_diagnostics$gamma_rotation_lowest_category_agreement >=
    (1 - 1e-8),
  na.rm = TRUE
)

model1_n_complete_group_runs <- sum(
  model1_fit_diagnostics$overall_status == "PASS",
  na.rm = TRUE
)

model1_run_qc <- tibble(
  analysis = paste(
    "Model 1 Gamma shared-frailty Cox with rotating categorical references",
    "by baseline assessment centre"
  ),
  model = "Model 1",
  model1_covariates = paste(MODEL1_COVARS, collapse = " + "),
  analysis_population = "Original 70% training cohort only",
  split_seed = EXPECTED_SEED,
  training_fraction = EXPECTED_TRAIN_PROP,
  training_n = nrow(ukb_data_depression_train),
  training_events = train_events,
  test_n = nrow(ukb_data_depression_test),
  test_events = test_events,
  training_id_match_manifest = TRUE,
  test_id_match_manifest = TRUE,
  train_test_overlap_n = 0L,
  assessment_centre_missing_training = sum(
    is.na(ukb_data_depression_train$assessment_centre)
  ),
  assessment_centres_observed_training = n_centres_training,
  food_groups_requested = nrow(FOOD_GROUPS),
  conventional_reference_rotations_requested =
    model1_n_conventional_rotation_requested,
  conventional_reference_rotations_passed =
    model1_n_conventional_rotation_passed,
  gamma_reference_rotations_requested =
    model1_n_gamma_rotation_requested,
  gamma_reference_rotations_passed =
    model1_n_gamma_rotation_passed,
  gamma_food_groups_all_reference_rotations_pass =
    model1_n_gamma_rotation_groups_all_pass,
  gamma_food_groups_with_consistent_lowest_category =
    model1_n_gamma_reference_consistent_groups,
  food_groups_with_all_models_and_rotations_pass =
    model1_n_complete_group_runs,
  conventional_result_rows =
    nrow(conventional_model1_frailty_reference),
  gamma_frailty_result_rows =
    nrow(gamma_frailty_model1_results),
  conventional_sig_food_groups_by_ci =
    n_distinct(conventional_model1_frailty_reference_sig_ci$group),
  gamma_frailty_sig_food_groups_by_ci =
    n_distinct(gamma_frailty_model1_results_sig_ci$group),
  forestplot_pdf_expected = 8L,
  forestplot_pdf_pass = sum(
    model1_forestplot_export_qc$status == "PASS"
  ),
  forestplot_export_status = ifelse(
    nrow(model1_forestplot_export_qc) == 8L &&
      all(model1_forestplot_export_qc$status == "PASS"),
    "PASS",
    "FAIL"
  ),
  result_csv_expected = length(model1_result_csv_expected),
  result_csv_pass = sum(
    model1_result_csv_export_qc$status == "PASS"
  ),
  result_csv_export_status = ifelse(
    all(model1_result_csv_export_qc$status == "PASS"),
    "PASS",
    "FAIL"
  ),
  manifest_md5 = unname(tools::md5sum(SPLIT_MANIFEST_FILE)),
  overall_status = ifelse(
    model1_n_complete_group_runs == nrow(FOOD_GROUPS) &&
      model1_n_gamma_rotation_groups_all_pass == nrow(FOOD_GROUPS) &&
      model1_n_conventional_rotation_passed ==
        model1_n_conventional_rotation_requested &&
      model1_n_gamma_rotation_passed ==
        model1_n_gamma_rotation_requested &&
      model1_n_gamma_reference_consistent_groups == nrow(FOOD_GROUPS) &&
      nrow(conventional_model1_frailty_reference) ==
        MAIN_MODEL2_EXPECTED_ROWS &&
      nrow(gamma_frailty_model1_results) ==
        MAIN_MODEL2_EXPECTED_ROWS &&
      all(model1_forestplot_export_qc$status == "PASS") &&
      all(model1_result_csv_export_qc$status == "PASS"),
    "PASS",
    "REVIEW"
  )
)

write.csv(
  model1_run_qc,
  file = file.path(
    OUT_DIR,
    "model1_gamma_frailty_rotating_reference_run_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

model1_final_expected_files <- c(
  model1_forestplot_export_manifest$file,
  model1_result_csv_expected,
  "food_group_model1_forestplot_export_manifest_training.csv",
  "food_group_model1_forestplot_export_QC_training.csv",
  "food_group_model1_result_csv_export_QC_training.csv",
  "model1_gamma_frailty_rotating_reference_run_QC_training.csv",
  "gamma_frailty_rotating_reference_model1_reproducibility_bundle_training.rds"
)

model1_final_expected_files <- unique(model1_final_expected_files)

model1_final_output_file_qc <- tibble(
  file = model1_final_expected_files,
  path = file.path(OUT_DIR, model1_final_expected_files),
  exists = file.exists(path)
) %>%
  mutate(
    bytes = ifelse(
      exists,
      as.numeric(file.info(path)$size),
      NA_real_
    ),
    status = ifelse(
      exists & is.finite(bytes) & bytes > 0,
      "PASS",
      "FAIL"
    )
  )

write.csv(
  model1_final_output_file_qc,
  file = file.path(
    OUT_DIR,
    "model1_complete_output_file_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

if (any(model1_final_output_file_qc$status != "PASS")) {
  stop(
    "STOP: Model 1 final output-file QC detected missing or empty files. ",
    "Inspect model1_complete_output_file_QC_training.csv."
  )
}

cat("\n============================================================\n")
cat("ADDITIONAL MODEL 1 ANALYSIS COMPLETED\n")
cat("============================================================\n")
print(model1_run_qc)

cat("\nModel 1 lowest-risk reference selection:\n")
print(
  model1_reference_selection_summary %>%
    select(
      group,
      conventional_lowest_risk_category,
      gamma_frailty_lowest_risk_category,
      common_reference_used,
      conventional_gamma_reference_agreement,
      conventional_lowest_category_rotation_agreement,
      gamma_lowest_category_rotation_agreement,
      gamma_reference_selection_status
    )
)

cat(
  "\nModel 1 forestplot export status: ",
  model1_run_qc$forestplot_export_status,
  " (",
  model1_run_qc$forestplot_pdf_pass,
  "/",
  model1_run_qc$forestplot_pdf_expected,
  " PDFs)\n",
  sep = ""
)

cat(
  "Model 1 result CSV export status: ",
  model1_run_qc$result_csv_export_status,
  " (",
  model1_run_qc$result_csv_pass,
  "/",
  model1_run_qc$result_csv_expected,
  " CSVs)\n",
  sep = ""
)

cat(
  "Model 1 final output-file QC: ",
  sum(model1_final_output_file_qc$status == "PASS"),
  "/",
  nrow(model1_final_output_file_qc),
  " files PASS\n",
  sep = ""
)

cat("\nModel 1 output directory:\n")
cat(normalizePath(OUT_DIR, mustWork = FALSE), "\n")

if (model1_run_qc$overall_status != "PASS") {
  cat(
    "\nWARNING: One or more Model 1 food groups or reference rotations ",
    "require review. Inspect the Model 1 diagnostics and rotation audit files.\n",
    sep = ""
  )
} else {
  cat(
    "\nAll 34 food groups passed the Model 1 conventional/Gamma-frailty ",
    "reference-rotation checks and the complete MAIN-style forestplot export ",
    "(8/8 PDFs).\n",
    sep = ""
  )
}

cat(
  "\nThe original Model 2 analysis and its previously exported outputs ",
  "were not modified by the appended Model 1 section.\n",
  sep = ""
)
