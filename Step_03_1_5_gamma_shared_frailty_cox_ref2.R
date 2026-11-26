# =============================================================================
# Step_03_1_5_GAMMA_SHARED_FRAILTY_COX_SECOND_CATEGORY_REFERENCE_V1_2.R
#
# Purpose:
#   Gamma shared-frailty Cox Model 2 for the 34 food groups, using the second
#   category in each saved food-group factor's original level order as reference.
#
# Model:
#   Surv(depression_time, depression_status) ~ food-group category + Model 2
#   covariates + frailty(assessment_centre, distribution = "gamma").
#   A separate numeric food-intake trend model is fitted for each food group.
#
# Reference handling:
#   The second category in the original saved factor-level order is explicitly
#   used as the treatment-contrast reference for every food group. It must be
#   present in that food group's categorical complete-case analysis; the code
#   stops rather than silently substituting another category. The trend model,
#   cohort split, covariates, and all other model specifications are unchanged.
#
# Data handling:
#   Reuses the frozen 70/30 manifest and the exact training/test RDS created by
#   the corresponding source script. Fits models in training only. The test
#   cohort is used only to verify the frozen split. No new split is generated.
#
# Run from the project root after running the supplied REF2 source script.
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
cat("GAMMA SHARED-FRAILTY COX MODEL 2: REF2 REFERENCE\n")
cat("============================================================\n")

# -----------------------------------------------------------------------------
# 0. Paths and frozen split settings
# -----------------------------------------------------------------------------

SCRIPT_VARIANT <- "REF2"
SPLIT_DIR <- "./results/Step_03/ukb_70_30_split"
SPLIT_VARIANT_DIR <- file.path(SPLIT_DIR, "main")

SPLIT_MANIFEST_FILE <- file.path(
  SPLIT_DIR,
  "ukb_70_30_split_manifest.csv"
)

TRAIN_RDS <- file.path(
  SPLIT_VARIANT_DIR,
  "ukb_depression_training_cohort.rds"
)

TEST_RDS <- file.path(
  SPLIT_VARIANT_DIR,
  "ukb_depression_test_cohort.rds"
)

COVARIATES_RDATA <- "./data/ukb_data_covariates.RData"
OUT_DIR <- "./results/Step_03/Step_03_1_5"

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

EXPECTED_SEED <- 20261103L
EXPECTED_TRAIN_PROP <- 0.70
EXPECTED_TRAIN_N <- 76578L
EXPECTED_TEST_N <- 32819L
EXPECTED_TRAIN_EVENTS <- 2122L
EXPECTED_TEST_EVENTS <- 875L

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
    "\nRun the supplied REF2 source script first if the saved split cohorts ",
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

  # Gamma shared-frailty categorical models retain the model frame so that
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
    # The row names of contr.treatment(n = <integer>) are positional labels
    # such as "1", "2", "3"; they are NOT the original food-category labels.
    # Always recover the real labels from the factor's own level vector.
    factor_level_labels <- levels(exposure_factor)

    if (length(factor_level_labels) != nrow(contrast_matrix)) {
      stop(
        "The number of factor levels does not match the number of rows in ",
        "the treatment-contrast matrix for exposure: ",
        exposure_name
      )
    }

    contrast_category_labels <- character(ncol(contrast_matrix))
    contrast_tolerance <- 1e-8

    # For treatment contrasts, the reference category is represented by the
    # unique all-zero row. Detect it from the actual contrast matrix instead
    # of assuming that the first factor level is the reference.
    reference_row_index <- which(
      rowSums(abs(contrast_matrix)) <= contrast_tolerance
    )

    if (length(reference_row_index) != 1L) {
      stop(
        "Could not uniquely identify the treatment-contrast reference row ",
        "for exposure: ",
        exposure_name
      )
    }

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

      contrast_category_labels[j] <- factor_level_labels[one_index]
    }

    if (anyNA(contrast_category_labels) ||
        any(contrast_category_labels == "") ||
        anyDuplicated(contrast_category_labels) > 0L ||
        !all(contrast_category_labels %in% factor_level_labels) ||
        !setequal(
          contrast_category_labels,
          factor_level_labels[-reference_row_index]
        )) {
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

# -----------------------------------------------------------------------------
# 6. Fit Gamma shared-frailty Model 2 using the fixed reference from this script
# -----------------------------------------------------------------------------

cat("\n[MODEL FITTING: GAMMA SHARED-FRAILTY COX]\n")
cat("Reference scheme: ", SCRIPT_VARIANT, "\n", sep = "")
cat("Factor reference rule: second category in the original saved factor-level order\n")

frailty_result_list <- list()
reference_summary_list <- list()

for (i in seq_len(nrow(FOOD_GROUPS))) {

  exposure_name <- FOOD_GROUPS$exposure[i]
  numeric_exposure <- FOOD_GROUPS$numeric_exposure[i]
  group_name <- FOOD_GROUPS$group[i]

  cat(sprintf("[%02d/%02d] %s\n", i, nrow(FOOD_GROUPS), group_name))

  if (!is.factor(ukb_data_depression_train[[exposure_name]])) {
    stop(
      "STOP: ", exposure_name,
      " is not a factor in the selected saved cohort RDS. ",
      "Rerun the corresponding REF2/REF0 source script first."
    )
  }

  if (!is.numeric(ukb_data_depression_train[[numeric_exposure]])) {
    stop(
      "STOP: ", numeric_exposure,
      " is not numeric. The original Model 2 P-for-trend specification ",
      "cannot be reproduced safely."
    )
  }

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
    stop("STOP: No usable categorical-model data/events for ", group_name)
  }

  if (nrow(trend_data) < 1L ||
      sum(status_as_character(trend_data$depression_status) == "1") < 1L) {
    stop("STOP: No usable trend-model data/events for ", group_name)
  }

  # Preserve the exact factor-level order created by the corresponding source
  # script. The second category in this original order will be the reference.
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
      "complete-case sample for ", group_name, "."
    )
  }

  # Use the second category in the original saved factor-level order as the
  # reference. It must also be represented in this food group's categorical
  # complete-case sample; do not substitute another category if it is absent.
  if (length(original_factor_levels) < 2L) {
    stop(
      "STOP: The saved factor has fewer than two levels for ", group_name, "."
    )
  }

  reference_level <- original_factor_levels[2]
  reference_index <- match(reference_level, observed_levels)

  if (is.na(reference_index) ||
      is.na(reference_level) ||
      !nzchar(reference_level)) {
    stop(
      "STOP: The second category in the saved factor-level order ('",
      reference_level,
      "') is absent from the categorical complete-case sample for ",
      group_name,
      ". The script will not silently substitute another reference."
    )
  }

  categorical_data[[exposure_name]] <- factor(
    as.character(categorical_data[[exposure_name]]),
    levels = observed_levels
  )

  # Explicitly force treatment contrasts with the selected second original
  # factor category as the reference. It is the zero-contrast row; all other
  # observed categories are compared against it.
  attr(categorical_data[[exposure_name]], "contrasts") <-
    stats::contr.treatment(
      n = observed_levels,
      base = reference_index
    )

  fixed_part <- paste(MODEL2_COVARS, collapse = " + ")

  categorical_formula_frailty <- as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ ",
      exposure_name,
      " + ",
      fixed_part,
      " + frailty(assessment_centre, distribution = 'gamma')"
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

  categorical_fit <- safe_fit_cox(
    categorical_formula_frailty,
    categorical_data,
    paste0("gamma shared frailty categorical ", SCRIPT_VARIANT)
  )

  trend_fit <- safe_fit_cox(
    trend_formula_frailty,
    trend_data,
    paste0("gamma shared frailty trend ", SCRIPT_VARIANT)
  )

  if (is.null(categorical_fit$fit)) {
    stop(
      "STOP: Gamma frailty categorical Cox failed for ", group_name,
      ": ", categorical_fit$error
    )
  }

  if (is.null(trend_fit$fit)) {
    stop(
      "STOP: Gamma frailty trend Cox failed for ", group_name,
      ": ", trend_fit$error
    )
  }

  # The V1.3 positional coefficient mapping is retained, with the factor-label
  # recovery corrected to use levels(exposure_factor), not contrast row names.
  extracted_fixed_effects <- get_fixed_effect_table(
    categorical_fit$fit,
    exposure_name
  )

  expected_nonreference_levels <- observed_levels[-reference_index]

  if (nrow(extracted_fixed_effects) != length(expected_nonreference_levels) ||
      !setequal(extracted_fixed_effects$variable, expected_nonreference_levels)) {
    stop(
      "STOP: Positional coefficient mapping did not recover exactly the ",
      "non-reference categories for ", group_name,
      ". Expected: ", paste(expected_nonreference_levels, collapse = " | "),
      "; recovered: ", paste(extracted_fixed_effects$variable, collapse = " | ")
    )
  }

  model_label <- paste0(
    "Model 2 Gamma shared-frailty Cox (",
    SCRIPT_VARIANT,
    " reference)"
  )

  food_result <- build_food_result_table(
    categorical_fit = categorical_fit$fit,
    trend_fit = trend_fit$fit,
    data_for_counts = ukb_data_depression_train,
    exposure_name = exposure_name,
    group_name = group_name,
    model_label = model_label,
    ordered_levels = observed_levels,
    reference_level = reference_level
  ) %>%
    mutate(
      reference_scheme = SCRIPT_VARIANT,
      reference_category = reference_level,
      .before = variable
    )

  frailty_result_list[[group_name]] <- food_result

  reference_summary_list[[group_name]] <- tibble(
    group = group_name,
    exposure = exposure_name,
    reference_scheme = SCRIPT_VARIANT,
    reference_category = reference_level,
    factor_level_order = paste(observed_levels, collapse = " | "),
    n_observed_categories = length(observed_levels),
    categorical_n = nrow(categorical_data),
    categorical_events = sum(
      status_as_character(categorical_data$depression_status) == "1",
      na.rm = TRUE
    ),
    trend_n = nrow(trend_data),
    trend_events = sum(
      status_as_character(trend_data$depression_status) == "1",
      na.rm = TRUE
    )
  )

  cat(
    "    Reference: ", reference_level,
    " | categorical N/events: ", nrow(categorical_data), "/",
    sum(status_as_character(categorical_data$depression_status) == "1"),
    " | trend N/events: ", nrow(trend_data), "/",
    sum(status_as_character(trend_data$depression_status) == "1"),
    "\n",
    sep = ""
  )

  if (nzchar(categorical_fit$warnings)) {
    cat("    Categorical model warning(s): ", categorical_fit$warnings, "\n", sep = "")
  }
  if (nzchar(trend_fit$warnings)) {
    cat("    Trend model warning(s): ", trend_fit$warnings, "\n", sep = "")
  }
}

# -----------------------------------------------------------------------------
# 7. Combine and export the Gamma shared-frailty Model 2 results
# -----------------------------------------------------------------------------

gamma_frailty_model2_results <- bind_rows(frailty_result_list)
reference_category_summary <- bind_rows(reference_summary_list)

if (nrow(gamma_frailty_model2_results) < 1L) {
  stop("STOP: No Gamma shared-frailty Model 2 results were produced.")
}

if (n_distinct(gamma_frailty_model2_results$group) != nrow(FOOD_GROUPS)) {
  stop("STOP: The result table does not contain all 34 food groups.")
}

trend_check <- gamma_frailty_model2_results %>%
  mutate(group = as.character(group)) %>%
  group_by(group) %>%
  summarise(
    n_trend_rows = sum(variable == "P for trend", na.rm = TRUE),
    n_reference_rows = sum(hr_ci == "Ref.", na.rm = TRUE),
    .groups = "drop"
  )

if (any(trend_check$n_trend_rows != 1L) ||
    any(trend_check$n_reference_rows != 1L)) {
  stop("STOP: Each food group must have exactly one reference row and one P-for-trend row.")
}

if (nrow(gamma_frailty_model2_results) != 170L) {
  stop(
    "STOP: Expected 170 Model 2 result rows (34 groups, including one trend row ",
    "per group), but observed ", nrow(gamma_frailty_model2_results), "."
  )
}

# Keep the original significance definition: a food group is significant when
# at least one non-reference categorical intake estimate has P < 0.05.
significant_groups_p <- gamma_frailty_model2_results %>%
  filter(
    !is.na(hazard_ratio),
    !is.na(p_value_numeric),
    p_value_numeric < 0.05
  ) %>%
  distinct(group)

gamma_frailty_model2_results_sig <- gamma_frailty_model2_results %>%
  semi_join(significant_groups_p, by = "group")

# MAIN-style forestplot subset: at least one category has a 95% CI excluding 1.
significant_groups_ci <- gamma_frailty_model2_results %>%
  filter(
    !is.na(hazard_ratio),
    !is.na(ci_low),
    !is.na(ci_high),
    ci_low > 1 | ci_high < 1
  ) %>%
  distinct(group)

gamma_frailty_model2_results_sig_ci <- gamma_frailty_model2_results %>%
  semi_join(significant_groups_ci, by = "group")

write.csv(
  gamma_frailty_model2_results,
  file = file.path(
    OUT_DIR,
    paste0("food_group_model2_gamma_frailty_", SCRIPT_VARIANT, "_training.csv")
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  gamma_frailty_model2_results_sig,
  file = file.path(
    OUT_DIR,
    paste0("food_group_model2_gamma_frailty_", SCRIPT_VARIANT, "_sig_P_lt_0_05_training.csv")
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  gamma_frailty_model2_results_sig_ci,
  file = file.path(
    OUT_DIR,
    paste0("food_group_model2_gamma_frailty_", SCRIPT_VARIANT, "_sig_CI_excludes_1_training.csv")
  ),
  row.names = FALSE,
  na = ""
)

write.csv(
  reference_category_summary,
  file = file.path(
    OUT_DIR,
    paste0("food_group_model2_gamma_frailty_", SCRIPT_VARIANT, "_reference_categories_training.csv")
  ),
  row.names = FALSE,
  na = ""
)

saveRDS(
  list(
    script_variant = SCRIPT_VARIANT,
    reference_rule = "Second category in the original saved factor-level order; required to be present in each food-group categorical complete-case model",
    gamma_frailty_model2_results = gamma_frailty_model2_results,
    significant_groups_P_lt_0_05 = gamma_frailty_model2_results_sig,
    significant_groups_CI_excludes_1 = gamma_frailty_model2_results_sig_ci,
    reference_category_summary = reference_category_summary,
    food_groups = FOOD_GROUPS,
    model2_covariates = MODEL2_COVARS,
    split_manifest_md5 = unname(tools::md5sum(SPLIT_MANIFEST_FILE))
  ),
  file = file.path(
    OUT_DIR,
    paste0("gamma_frailty_model2_", SCRIPT_VARIANT, "_results_bundle_training.rds")
  )
)

# -----------------------------------------------------------------------------
# 8. MAIN-style forestplots (same appearance and row split as Step_03_1_4)
# -----------------------------------------------------------------------------

MAIN_MODEL2_EXPECTED_ROWS <- 170L
MAIN_MODEL2_SPLIT_ROW <- 84L
mycolors <- cols4all::c4a("friendly13")

prepare_main_forestplot_labels <- function(data) {
  data %>%
    mutate(
      group = as.character(group),
      variable = as.character(variable)
    ) %>%
    mutate(group = if_else(duplicated(group), NA_character_, group))
}

export_main_style_forestplot <- function(
    data,
    pdf_file,
    width,
    height,
    split_text_settings = FALSE
) {
  if (nrow(data) == 0L) {
    grDevices::pdf(file = pdf_file, width = width, height = height)
    plot.new()
    text(0.5, 0.5, "No food groups met the 95% CI significance criterion.")
    grDevices::dev.off()
    return(invisible(NULL))
  }

  forest_data <- data
  model_col_number <- forest_data %>% filter(!is.na(hazard_ratio))

  sig_rows <- which(
    !is.na(model_col_number$hazard_ratio) &
      (model_col_number$ci_low > 1 | model_col_number$ci_high < 1)
  )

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

  tabletext_HR <- cbind(
    c("Food Groups", as.character(forest_data$group)),
    c("Consumption Level", as.character(forest_data$variable)),
    c("Events/Total", as.character(forest_data$Events_Total)),
    c("HR (95% CI)", as.character(forest_data$hr_ci)),
    c("P value", as.character(forest_data$p_value))
  )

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

  if (isTRUE(split_text_settings)) {
    forestplot_args$txt_gp <- fpTxtGp(
      label = grid::gpar(cex = 1.1),
      ticks = grid::gpar(cex = 0.8),
      xlab = grid::gpar(cex = 0.9)
    )
  }

  model_forestplot <- do.call(forestplot, forestplot_args)

  grDevices::pdf(file = pdf_file, width = width, height = height)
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

plot_data_all <- prepare_main_forestplot_labels(gamma_frailty_model2_results)
plot_data_sig <- prepare_main_forestplot_labels(gamma_frailty_model2_results_sig_ci)

plot_specs <- list(
  list(suffix = "_forestplot", data = plot_data_all,
       width = 15, height = 16, split_text = FALSE),
  list(suffix = "_forestplot_sig", data = plot_data_sig,
       width = 15, height = 16, split_text = FALSE),
  list(suffix = "_forestplot_84", data = plot_data_all[seq_len(MAIN_MODEL2_SPLIT_ROW), , drop = FALSE],
       width = 15, height = 20, split_text = TRUE),
  list(suffix = "_forestplot_170", data = plot_data_all[seq.int(MAIN_MODEL2_SPLIT_ROW + 1L, MAIN_MODEL2_EXPECTED_ROWS), , drop = FALSE],
       width = 15, height = 20, split_text = TRUE)
)

plot_prefix <- paste0("food_group_model2_gamma_frailty_", SCRIPT_VARIANT)
plot_files <- character(length(plot_specs))

for (i in seq_along(plot_specs)) {
  plot_files[i] <- paste0(plot_prefix, plot_specs[[i]]$suffix, ".pdf")
  export_main_style_forestplot(
    data = plot_specs[[i]]$data,
    pdf_file = file.path(OUT_DIR, plot_files[i]),
    width = plot_specs[[i]]$width,
    height = plot_specs[[i]]$height,
    split_text_settings = plot_specs[[i]]$split_text
  )
}

missing_plot_files <- plot_files[!file.exists(file.path(OUT_DIR, plot_files))]
if (length(missing_plot_files) > 0L) {
  stop("STOP: One or more forestplot PDFs were not created: ",
       paste(missing_plot_files, collapse = "; "))
}

# -----------------------------------------------------------------------------
# 9. Final run summary
# -----------------------------------------------------------------------------

cat("\n============================================================\n")
cat("GAMMA SHARED-FRAILTY COX COMPLETED: ", SCRIPT_VARIANT, "\n", sep = "")
cat("============================================================\n")
cat("Input cohort RDS: ", TRAIN_RDS, "\n", sep = "")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("Reference rule: second category in the original saved factor-level order\n")
cat("Training N: ", nrow(ukb_data_depression_train), "\n", sep = "")
cat("Training events: ", train_events, "\n", sep = "")
cat("Food groups modelled: ", n_distinct(gamma_frailty_model2_results$group), "\n", sep = "")
cat("Result rows: ", nrow(gamma_frailty_model2_results), "\n", sep = "")
cat("Groups with at least one categorical P < 0.05: ", n_distinct(gamma_frailty_model2_results_sig$group), "\n", sep = "")
cat("Groups with at least one 95% CI excluding 1: ", n_distinct(gamma_frailty_model2_results_sig_ci$group), "\n", sep = "")
cat("Forestplot PDFs: ", length(plot_files), "\n", sep = "")
print(
  reference_category_summary %>%
    select(group, reference_category, n_observed_categories,
           categorical_n, categorical_events, trend_n, trend_events)
)

# =============================================================================
# 10. ADDITIONAL MODEL 1: GAMMA SHARED-FRAILTY COX (REF2)
# =============================================================================
# This section is appended after the original Model 2 workflow.
# The original Model 2 code above is intentionally left unchanged.
#
# Model 1 covariates are taken from the original MAIN analysis:
# age_food + sex + ethnicity + education_attainment + twnsend + career +
# smoking_status + drink_status + bmi_group + physical_activity_proup +
# sedentary_group + household_income + energy_intake
#
# Reference rule:
#   The second category in the original saved factor-level order is used as
#   the reference, exactly as in the Model 2 REF2 analysis above. No rotation
#   or lowest-risk reference selection is performed in this section.
#
# Model:
#   Surv(depression_time, depression_status) ~ food-group category +
#   Model 1 covariates + frailty(assessment_centre, distribution = "gamma")
#   A separate numeric food-intake trend model is fitted for each food group.
#
# Only the frozen training cohort is used for model fitting. The test cohort
# remains untouched. All Model 1 outputs use distinct filenames and therefore
# do not overwrite any Model 2 outputs.
# =============================================================================

cat("\n")
cat("============================================================\n")
cat("ADDITIONAL MODEL 1: GAMMA SHARED-FRAILTY COX (REF2)\n")
cat("============================================================\n")

# -----------------------------------------------------------------------------
# 10.1 Define and validate the original Model 1 covariates
# -----------------------------------------------------------------------------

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

if (length(MODEL1_COVARS) != 13L ||
    anyDuplicated(MODEL1_COVARS) > 0L) {
  stop("STOP: Model 1 must contain exactly 13 unique covariates.")
}

missing_model1_covars <- setdiff(
  MODEL1_COVARS,
  names(ukb_data_depression_train)
)

if (length(missing_model1_covars) > 0L) {
  stop(
    "STOP: The following Model 1 covariates are absent from the frozen ",
    "training cohort:\n",
    paste(missing_model1_covars, collapse = "\n")
  )
}

if (!all(c("depression_time", "depression_status",
           "assessment_centre") %in%
         names(ukb_data_depression_train))) {
  stop(
    "STOP: Model 1 requires depression_time, depression_status, and ",
    "assessment_centre in the frozen training cohort."
  )
}

if (anyNA(ukb_data_depression_train$assessment_centre)) {
  stop(
    "STOP: Missing assessment_centre values were detected before Model 1 ",
    "Gamma-frailty model fitting."
  )
}

# -----------------------------------------------------------------------------
# 10.2 Fit Model 1 categorical and numeric-trend Gamma-frailty models
# -----------------------------------------------------------------------------

model1_gamma_result_list <- list()
model1_reference_summary_list <- list()
model1_fit_diagnostic_list <- list()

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
      "STOP: ", exposure_name,
      " is not a factor in the frozen training cohort."
    )
  }

  if (!is.numeric(ukb_data_depression_train[[numeric_exposure]])) {
    stop(
      "STOP: ", numeric_exposure,
      " is not numeric. The Model 1 numeric trend model cannot be fitted."
    )
  }

  categorical_required_model1 <- unique(c(
    "depression_time",
    "depression_status",
    exposure_name,
    MODEL1_COVARS,
    "assessment_centre"
  ))

  trend_required_model1 <- unique(c(
    "depression_time",
    "depression_status",
    numeric_exposure,
    MODEL1_COVARS,
    "assessment_centre"
  ))

  categorical_data_model1 <- ukb_data_depression_train[
    complete.cases(
      ukb_data_depression_train[
        , categorical_required_model1, drop = FALSE
      ]
    ),
    ,
    drop = FALSE
  ]

  trend_data_model1 <- ukb_data_depression_train[
    complete.cases(
      ukb_data_depression_train[
        , trend_required_model1, drop = FALSE
      ]
    ),
    ,
    drop = FALSE
  ]

  categorical_events_model1 <- sum(
    status_as_character(categorical_data_model1$depression_status) == "1",
    na.rm = TRUE
  )

  trend_events_model1 <- sum(
    status_as_character(trend_data_model1$depression_status) == "1",
    na.rm = TRUE
  )

  if (nrow(categorical_data_model1) < 1L ||
      categorical_events_model1 < 1L) {
    stop(
      "STOP: No usable Model 1 categorical complete-case data/events for ",
      group_name, "."
    )
  }

  if (nrow(trend_data_model1) < 1L ||
      trend_events_model1 < 1L) {
    stop(
      "STOP: No usable Model 1 trend complete-case data/events for ",
      group_name, "."
    )
  }

  # Retain the exact original saved factor-level order.
  original_factor_levels_model1 <- levels(
    ukb_data_depression_train[[exposure_name]]
  )

  if (length(original_factor_levels_model1) < 2L) {
    stop(
      "STOP: The saved factor has fewer than two levels for ",
      group_name, "."
    )
  }

  observed_categories_model1 <- unique(
    as.character(categorical_data_model1[[exposure_name]])
  )

  observed_levels_model1 <- original_factor_levels_model1[
    original_factor_levels_model1 %in% observed_categories_model1
  ]

  if (length(observed_levels_model1) < 2L) {
    stop(
      "STOP: Fewer than two observed intake categories in the Model 1 ",
      "categorical complete-case sample for ", group_name, "."
    )
  }

  # REF2: strictly use the second category in the original saved factor order.
  # If this category is absent from the Model 1 complete-case sample, stop.
  reference_level_model1 <- original_factor_levels_model1[2]
  reference_index_model1 <- match(
    reference_level_model1,
    observed_levels_model1
  )

  if (is.na(reference_index_model1) ||
      is.na(reference_level_model1) ||
      !nzchar(reference_level_model1)) {
    stop(
      "STOP: The second category in the original saved factor-level order ('",
      reference_level_model1,
      "') is absent from the Model 1 categorical complete-case sample for ",
      group_name,
      ". The script will not substitute another reference category."
    )
  }

  categorical_data_model1[[exposure_name]] <- factor(
    as.character(categorical_data_model1[[exposure_name]]),
    levels = observed_levels_model1
  )

  # Explicit treatment contrasts with the REF2 category as the reference.
  attr(categorical_data_model1[[exposure_name]], "contrasts") <-
    stats::contr.treatment(
      n = length(observed_levels_model1),
      base = reference_index_model1
    )

  model1_fixed_part <- paste(MODEL1_COVARS, collapse = " + ")

  categorical_formula_model1 <- as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ ",
      exposure_name,
      " + ",
      model1_fixed_part,
      " + frailty(assessment_centre, distribution = 'gamma')"
    )
  )

  trend_formula_model1 <- as.formula(
    paste0(
      "Surv(depression_time, depression_status) ~ as.numeric(",
      numeric_exposure,
      ") + ",
      model1_fixed_part,
      " + frailty(assessment_centre, distribution = 'gamma')"
    )
  )

  categorical_fit_model1 <- safe_fit_cox(
    formula = categorical_formula_model1,
    data = categorical_data_model1,
    model_label = paste0(
      "gamma shared frailty Model 1 categorical ",
      SCRIPT_VARIANT
    )
  )

  trend_fit_model1 <- safe_fit_cox(
    formula = trend_formula_model1,
    data = trend_data_model1,
    model_label = paste0(
      "gamma shared frailty Model 1 trend ",
      SCRIPT_VARIANT
    )
  )

  if (is.null(categorical_fit_model1$fit)) {
    stop(
      "STOP: Model 1 Gamma-frailty categorical Cox failed for ",
      group_name, ": ",
      categorical_fit_model1$error
    )
  }

  if (is.null(trend_fit_model1$fit)) {
    stop(
      "STOP: Model 1 Gamma-frailty trend Cox failed for ",
      group_name, ": ",
      trend_fit_model1$error
    )
  }

  # Validate positional coefficient extraction against the expected categories.
  extracted_model1_effects <- get_fixed_effect_table(
    categorical_fit_model1$fit,
    exposure_name
  )

  expected_nonreference_levels_model1 <- observed_levels_model1[
    -reference_index_model1
  ]

  if (nrow(extracted_model1_effects) !=
        length(expected_nonreference_levels_model1) ||
      !setequal(
        extracted_model1_effects$variable,
        expected_nonreference_levels_model1
      )) {
    stop(
      "STOP: Model 1 positional coefficient mapping did not recover exactly ",
      "the non-reference categories for ", group_name,
      ". Expected: ",
      paste(expected_nonreference_levels_model1, collapse = " | "),
      "; recovered: ",
      paste(extracted_model1_effects$variable, collapse = " | ")
    )
  }

  model1_label <- paste0(
    "Model 1 Gamma shared-frailty Cox (",
    SCRIPT_VARIANT,
    " reference)"
  )

  model1_food_result <- build_food_result_table(
    categorical_fit = categorical_fit_model1$fit,
    trend_fit = trend_fit_model1$fit,
    data_for_counts = ukb_data_depression_train,
    exposure_name = exposure_name,
    group_name = group_name,
    model_label = model1_label,
    ordered_levels = observed_levels_model1,
    reference_level = reference_level_model1
  ) %>%
    mutate(
      reference_scheme = SCRIPT_VARIANT,
      reference_category = reference_level_model1,
      .before = variable
    )

  model1_gamma_result_list[[group_name]] <- model1_food_result

  model1_reference_summary_list[[group_name]] <- tibble(
    group = group_name,
    exposure = exposure_name,
    reference_scheme = SCRIPT_VARIANT,
    reference_rule = paste(
      "Second category in the original saved factor-level order"
    ),
    reference_category = reference_level_model1,
    factor_level_order = paste(observed_levels_model1, collapse = " | "),
    n_observed_categories = length(observed_levels_model1),
    categorical_n = nrow(categorical_data_model1),
    categorical_events = categorical_events_model1,
    trend_n = nrow(trend_data_model1),
    trend_events = trend_events_model1
  )

  model1_fit_diagnostic_list[[group_name]] <- tibble(
    group = group_name,
    exposure = exposure_name,
    numeric_exposure = numeric_exposure,
    model = "Model 1 Gamma shared-frailty Cox",
    covariate_count = length(MODEL1_COVARS),
    covariates = paste(MODEL1_COVARS, collapse = " + "),
    reference_category = reference_level_model1,
    observed_categories = length(observed_levels_model1),
    categorical_n = extract_fit_n(categorical_fit_model1$fit),
    categorical_events = extract_fit_events(categorical_fit_model1$fit),
    trend_n = extract_fit_n(trend_fit_model1$fit),
    trend_events = extract_fit_events(trend_fit_model1$fit),
    categorical_iterations = extract_fit_iter(
      categorical_fit_model1$fit
    ),
    trend_iterations = extract_fit_iter(
      trend_fit_model1$fit
    ),
    gamma_theta_categorical = extract_frailty_theta(
      categorical_fit_model1$fit
    ),
    gamma_theta_trend = extract_frailty_theta(
      trend_fit_model1$fit
    ),
    categorical_warnings = categorical_fit_model1$warnings,
    trend_warnings = trend_fit_model1$warnings,
    categorical_status = "PASS",
    trend_status = "PASS"
  )

  cat(
    "    REF2: ", reference_level_model1,
    " | categorical N/events: ",
    nrow(categorical_data_model1), "/", categorical_events_model1,
    " | trend N/events: ",
    nrow(trend_data_model1), "/", trend_events_model1,
    "\n",
    sep = ""
  )

  if (nzchar(categorical_fit_model1$warnings)) {
    cat(
      "    Model 1 categorical warning(s): ",
      categorical_fit_model1$warnings,
      "\n",
      sep = ""
    )
  }

  if (nzchar(trend_fit_model1$warnings)) {
    cat(
      "    Model 1 trend warning(s): ",
      trend_fit_model1$warnings,
      "\n",
      sep = ""
    )
  }
}

# -----------------------------------------------------------------------------
# 10.3 Combine Model 1 results and perform table-level QC
# -----------------------------------------------------------------------------

gamma_frailty_model1_results <- bind_rows(model1_gamma_result_list)
model1_reference_category_summary <- bind_rows(
  model1_reference_summary_list
)
model1_fit_diagnostics <- bind_rows(model1_fit_diagnostic_list)

if (nrow(gamma_frailty_model1_results) < 1L) {
  stop("STOP: No Model 1 Gamma shared-frailty results were produced.")
}

if (n_distinct(gamma_frailty_model1_results$group) != nrow(FOOD_GROUPS)) {
  stop(
    "STOP: The Model 1 result table does not contain all 34 food groups."
  )
}

if (nrow(model1_reference_category_summary) != nrow(FOOD_GROUPS) ||
    nrow(model1_fit_diagnostics) != nrow(FOOD_GROUPS)) {
  stop(
    "STOP: Model 1 reference-summary or fit-diagnostic output does not ",
    "contain exactly one row per food group."
  )
}

model1_trend_reference_check <- gamma_frailty_model1_results %>%
  mutate(group = as.character(group)) %>%
  group_by(group) %>%
  summarise(
    n_trend_rows = sum(variable == "P for trend", na.rm = TRUE),
    n_reference_rows = sum(hr_ci == "Ref.", na.rm = TRUE),
    .groups = "drop"
  )

if (any(model1_trend_reference_check$n_trend_rows != 1L) ||
    any(model1_trend_reference_check$n_reference_rows != 1L)) {
  stop(
    "STOP: Each Model 1 food group must have exactly one reference row ",
    "and one P-for-trend row."
  )
}

if (nrow(gamma_frailty_model1_results) != MAIN_MODEL2_EXPECTED_ROWS) {
  stop(
    "STOP: Expected ", MAIN_MODEL2_EXPECTED_ROWS,
    " Model 1 result rows to match the Model 2 table structure, but observed ",
    nrow(gamma_frailty_model1_results), "."
  )
}

# Preserve the original Model 2 significance definitions.
model1_significant_groups_p <- gamma_frailty_model1_results %>%
  filter(
    !is.na(hazard_ratio),
    !is.na(p_value_numeric),
    p_value_numeric < 0.05
  ) %>%
  distinct(group)

gamma_frailty_model1_results_sig <- gamma_frailty_model1_results %>%
  semi_join(model1_significant_groups_p, by = "group")

model1_significant_groups_ci <- gamma_frailty_model1_results %>%
  filter(
    !is.na(hazard_ratio),
    !is.na(ci_low),
    !is.na(ci_high),
    ci_low > 1 | ci_high < 1
  ) %>%
  distinct(group)

gamma_frailty_model1_results_sig_ci <- gamma_frailty_model1_results %>%
  semi_join(model1_significant_groups_ci, by = "group")

# -----------------------------------------------------------------------------
# 10.4 Export Model 1 result tables and reproducibility bundle
# -----------------------------------------------------------------------------

model1_result_files <- c(
  "food_group_model1_gamma_frailty_REF2_training.csv",
  "food_group_model1_gamma_frailty_REF2_sig_P_lt_0_05_training.csv",
  "food_group_model1_gamma_frailty_REF2_sig_CI_excludes_1_training.csv",
  "food_group_model1_gamma_frailty_REF2_reference_categories_training.csv",
  "food_group_model1_gamma_frailty_REF2_fit_diagnostics_training.csv"
)

write.csv(
  gamma_frailty_model1_results,
  file = file.path(OUT_DIR, model1_result_files[1]),
  row.names = FALSE,
  na = ""
)

write.csv(
  gamma_frailty_model1_results_sig,
  file = file.path(OUT_DIR, model1_result_files[2]),
  row.names = FALSE,
  na = ""
)

write.csv(
  gamma_frailty_model1_results_sig_ci,
  file = file.path(OUT_DIR, model1_result_files[3]),
  row.names = FALSE,
  na = ""
)

write.csv(
  model1_reference_category_summary,
  file = file.path(OUT_DIR, model1_result_files[4]),
  row.names = FALSE,
  na = ""
)

write.csv(
  model1_fit_diagnostics,
  file = file.path(OUT_DIR, model1_result_files[5]),
  row.names = FALSE,
  na = ""
)

model1_reproducibility_bundle <- list(
  script_variant = SCRIPT_VARIANT,
  model = "Model 1 Gamma shared-frailty Cox",
  model1_covariates = MODEL1_COVARS,
  reference_rule = paste(
    "Second category in the original saved factor-level order;",
    "the category must be present in the Model 1 categorical complete-case sample"
  ),
  gamma_frailty_model1_results = gamma_frailty_model1_results,
  gamma_frailty_model1_results_sig_P_lt_0_05 =
    gamma_frailty_model1_results_sig,
  gamma_frailty_model1_results_sig_CI_excludes_1 =
    gamma_frailty_model1_results_sig_ci,
  reference_category_summary = model1_reference_category_summary,
  fit_diagnostics = model1_fit_diagnostics,
  food_groups = FOOD_GROUPS,
  split_manifest_md5 = unname(tools::md5sum(SPLIT_MANIFEST_FILE))
)

model1_bundle_file <- paste0(
  "gamma_frailty_model1_REF2_results_bundle_training.rds"
)

saveRDS(
  model1_reproducibility_bundle,
  file = file.path(OUT_DIR, model1_bundle_file)
)

# -----------------------------------------------------------------------------
# 10.5 Export Model 1 forestplots using the existing Model 2 plotting function
# -----------------------------------------------------------------------------

# The plotting function, labels, colors, axes, dimensions, and row split are
# inherited directly from the Model 2 section above. Only the data and filename
# prefixes differ.
model1_plot_data_all <- prepare_main_forestplot_labels(
  gamma_frailty_model1_results
)

model1_plot_data_sig_ci <- prepare_main_forestplot_labels(
  gamma_frailty_model1_results_sig_ci
)

model1_plot_specs <- list(
  list(
    suffix = "_forestplot",
    data = model1_plot_data_all,
    width = 15,
    height = 16,
    split_text = FALSE
  ),
  list(
    suffix = "_forestplot_sig",
    data = model1_plot_data_sig_ci,
    width = 15,
    height = 16,
    split_text = FALSE
  ),
  list(
    suffix = "_forestplot_84",
    data = model1_plot_data_all[
      seq_len(MAIN_MODEL2_SPLIT_ROW),
      ,
      drop = FALSE
    ],
    width = 15,
    height = 20,
    split_text = TRUE
  ),
  list(
    suffix = "_forestplot_170",
    data = model1_plot_data_all[
      seq.int(
        MAIN_MODEL2_SPLIT_ROW + 1L,
        MAIN_MODEL2_EXPECTED_ROWS
      ),
      ,
      drop = FALSE
    ],
    width = 15,
    height = 20,
    split_text = TRUE
  )
)

model1_plot_prefix <- "food_group_model1_gamma_frailty_REF2"
model1_plot_files <- character(length(model1_plot_specs))

for (j in seq_along(model1_plot_specs)) {

  model1_plot_files[j] <- paste0(
    model1_plot_prefix,
    model1_plot_specs[[j]]$suffix,
    ".pdf"
  )

  export_main_style_forestplot(
    data = model1_plot_specs[[j]]$data,
    pdf_file = file.path(OUT_DIR, model1_plot_files[j]),
    width = model1_plot_specs[[j]]$width,
    height = model1_plot_specs[[j]]$height,
    split_text_settings = model1_plot_specs[[j]]$split_text
  )
}

model1_plot_export_qc <- tibble(
  file = model1_plot_files,
  path = file.path(OUT_DIR, model1_plot_files),
  exists = file.exists(file.path(OUT_DIR, model1_plot_files)),
  size_bytes = ifelse(
    file.exists(file.path(OUT_DIR, model1_plot_files)),
    file.info(file.path(OUT_DIR, model1_plot_files))$size,
    NA_real_
  )
) %>%
  mutate(
    status = if_else(
      exists & !is.na(size_bytes) & size_bytes > 0,
      "PASS",
      "FAIL"
    )
  )

write.csv(
  model1_plot_export_qc,
  file = file.path(
    OUT_DIR,
    "food_group_model1_gamma_frailty_REF2_forestplot_export_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

if (nrow(model1_plot_export_qc) != 4L ||
    any(model1_plot_export_qc$status != "PASS")) {
  stop(
    "STOP: Model 1 forestplot export is incomplete. Inspect ",
    "food_group_model1_gamma_frailty_REF2_forestplot_export_QC_training.csv."
  )
}

# -----------------------------------------------------------------------------
# 10.6 Model 1 table and complete-output QC
# -----------------------------------------------------------------------------

model1_table_export_qc <- tibble(
  file = model1_result_files,
  path = file.path(OUT_DIR, model1_result_files),
  exists = file.exists(file.path(OUT_DIR, model1_result_files)),
  size_bytes = ifelse(
    file.exists(file.path(OUT_DIR, model1_result_files)),
    file.info(file.path(OUT_DIR, model1_result_files))$size,
    NA_real_
  )
) %>%
  mutate(
    status = if_else(
      exists & !is.na(size_bytes) & size_bytes > 0,
      "PASS",
      "FAIL"
    )
  )

write.csv(
  model1_table_export_qc,
  file = file.path(
    OUT_DIR,
    "food_group_model1_gamma_frailty_REF2_table_export_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

if (any(model1_table_export_qc$status != "PASS")) {
  stop(
    "STOP: One or more Model 1 result tables are missing or empty. ",
    "Inspect food_group_model1_gamma_frailty_REF2_table_export_QC_training.csv."
  )
}

model1_run_qc <- tibble(
  script_variant = SCRIPT_VARIANT,
  model = "Model 1 Gamma shared-frailty Cox",
  covariate_count = length(MODEL1_COVARS),
  covariates = paste(MODEL1_COVARS, collapse = " + "),
  reference_rule = "Second category in original saved factor-level order",
  training_n = nrow(ukb_data_depression_train),
  training_events = train_events,
  food_groups_expected = nrow(FOOD_GROUPS),
  food_groups_modelled = n_distinct(gamma_frailty_model1_results$group),
  result_rows_expected = MAIN_MODEL2_EXPECTED_ROWS,
  result_rows_observed = nrow(gamma_frailty_model1_results),
  reference_rows = sum(gamma_frailty_model1_results$hr_ci == "Ref.", na.rm = TRUE),
  trend_rows = sum(
    gamma_frailty_model1_results$variable == "P for trend",
    na.rm = TRUE
  ),
  groups_with_P_lt_0_05 = n_distinct(
    gamma_frailty_model1_results_sig$group
  ),
  groups_with_CI_excluding_1 = n_distinct(
    gamma_frailty_model1_results_sig_ci$group
  ),
  forestplots_expected = 4L,
  forestplots_passed = sum(model1_plot_export_qc$status == "PASS"),
  result_tables_expected = length(model1_result_files),
  result_tables_passed = sum(model1_table_export_qc$status == "PASS"),
  overall_status = if_else(
    n_distinct(gamma_frailty_model1_results$group) == nrow(FOOD_GROUPS) &&
      nrow(gamma_frailty_model1_results) == MAIN_MODEL2_EXPECTED_ROWS &&
      all(model1_trend_reference_check$n_trend_rows == 1L) &&
      all(model1_trend_reference_check$n_reference_rows == 1L) &&
      all(model1_plot_export_qc$status == "PASS") &&
      all(model1_table_export_qc$status == "PASS"),
    "PASS",
    "FAIL"
  )
)

write.csv(
  model1_run_qc,
  file = file.path(
    OUT_DIR,
    "gamma_frailty_model1_REF2_run_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

model1_final_expected_files <- c(
  model1_result_files,
  model1_bundle_file,
  model1_plot_files,
  "food_group_model1_gamma_frailty_REF2_forestplot_export_QC_training.csv",
  "food_group_model1_gamma_frailty_REF2_table_export_QC_training.csv",
  "gamma_frailty_model1_REF2_run_QC_training.csv"
)

model1_final_output_qc <- tibble(
  file = model1_final_expected_files,
  path = file.path(OUT_DIR, model1_final_expected_files),
  exists = file.exists(file.path(OUT_DIR, model1_final_expected_files)),
  size_bytes = ifelse(
    file.exists(file.path(OUT_DIR, model1_final_expected_files)),
    file.info(file.path(OUT_DIR, model1_final_expected_files))$size,
    NA_real_
  )
) %>%
  mutate(
    status = if_else(
      exists & !is.na(size_bytes) & size_bytes > 0,
      "PASS",
      "FAIL"
    )
  )

write.csv(
  model1_final_output_qc,
  file = file.path(
    OUT_DIR,
    "gamma_frailty_model1_REF2_complete_output_QC_training.csv"
  ),
  row.names = FALSE,
  na = ""
)

if (any(model1_final_output_qc$status != "PASS") ||
    model1_run_qc$overall_status != "PASS") {
  stop(
    "STOP: Model 1 REF2 output QC failed. Inspect the Model 1 run-level ",
    "and complete-output QC files in: ",
    normalizePath(OUT_DIR, mustWork = FALSE)
  )
}

# -----------------------------------------------------------------------------
# 10.7 Final Model 1 summary
# -----------------------------------------------------------------------------

cat("\n============================================================\n")
cat("ADDITIONAL MODEL 1 GAMMA SHARED-FRAILTY COX COMPLETED: ",
    SCRIPT_VARIANT, "\n", sep = "")
cat("============================================================\n")
cat("Model 1 covariates (n = ", length(MODEL1_COVARS), "): ",
    paste(MODEL1_COVARS, collapse = " + "), "\n", sep = "")
cat("Reference rule: second category in the original saved factor-level order\n")
cat("Training N: ", nrow(ukb_data_depression_train), "\n", sep = "")
cat("Training events: ", train_events, "\n", sep = "")
cat("Food groups modelled: ",
    n_distinct(gamma_frailty_model1_results$group), "\n", sep = "")
cat("Model 1 result rows: ", nrow(gamma_frailty_model1_results), "\n", sep = "")
cat("Groups with at least one categorical P < 0.05: ",
    n_distinct(gamma_frailty_model1_results_sig$group), "\n", sep = "")
cat("Groups with at least one 95% CI excluding 1: ",
    n_distinct(gamma_frailty_model1_results_sig_ci$group), "\n", sep = "")
cat("Model 1 forestplot PDFs: ", length(model1_plot_files), "\n", sep = "")
cat("Model 1 final output QC: ",
    sum(model1_final_output_qc$status == "PASS"), "/",
    nrow(model1_final_output_qc), "\n", sep = "")
cat("Model 1 overall QC: ", model1_run_qc$overall_status, "\n", sep = "")
cat("Output directory: ",
    normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")

print(
  model1_reference_category_summary %>%
    select(
      group,
      reference_category,
      n_observed_categories,
      categorical_n,
      categorical_events,
      trend_n,
      trend_events
    )
)

cat(
  "\nThe original Model 2 REF2 analysis above was not modified. ",
  "Model 1 outputs were appended using separate filenames.\n",
  sep = ""
)
