# =============================================================================
# Step_03_2_1 zero-intake quintile / category boundary / event-count audit v1.0
# V1.0
#
# PURPOSE
#   1. Audit the original 34 food groups, not only fish/olive oil/organ meats.
#   2. Reconstruct the original quintile and final category distributions from
#      ukb_data_food_group.RData (the source cohort on which ntile() categories
#      were created).
#   3. Audit category boundaries, zero-intake allocation, tied values split
#      across categories, and the Q1-Q5 -> final-category mapping.
#   4. Report participant counts and depression events in the frozen eligible
#      cohort, training set, test set, and training Model 1 / Model 2
#      complete-case samples.
#
# IMPORTANT
#   - READ-ONLY AUDIT. This script does NOT modify the source data, redefine
#     categories, refit Cox models, or overwrite the original Step_03_1_1 files.
#   - The original categorization used ntile(intake, 5), then grouped quintiles
#     by median and constructed labels from rounded median/min/max values.
#   - ntile() is rank-based. It does not define explicit left-closed/right-open
#     numeric intervals and can split identical intake values at a rank
#     boundary. The audit reports whether this occurred in the actual data.
#   - "Zero intake" below means the saved derived food-group total is exactly 0.
#     The upstream Step_02_1_1 function replaces all-NA item means with 0;
#     therefore, this audit does not independently determine whether every
#     derived zero arose from an observed non-consumption response versus an
#     all-missing source-item pattern.
#
# RUN FROM THE PROJECT ROOT:
#   source("Step_03_2_1_zero_intake_quintile_boundary_event_audit_v1_0.R")
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
})

options(stringsAsFactors = FALSE, scipen = 999)

# -----------------------------------------------------------------------------
# 0. Paths
# -----------------------------------------------------------------------------

FOOD_GROUP_RDATA <- "./data/ukb_data_food_group.RData"

SPLIT_MAIN_DIR <- "./results/Step_03/ukb_70_30_split/main"
TRAIN_RDS <- file.path(
  SPLIT_MAIN_DIR,
  "ukb_depression_training_cohort.rds"
)
TEST_RDS <- file.path(
  SPLIT_MAIN_DIR,
  "ukb_depression_test_cohort.rds"
)

OUT_DIR <- paste0(
  "./results/Step_03/",
  "Step_03_2_1"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Food-group specification: all 34 groups in Step_02_1_1 / Step_03_1_1
# -----------------------------------------------------------------------------

food_specs <- data.frame(
  food_group = c(
    "Berries",
    "Citrus fruits",
    "Other fruits",
    "Green leafy vegetables",
    "Red/orange vegetables",
    "Other vegetables",
    "Potatoes",
    "Refined grains",
    "Whole grains",
    "Legumes",
    "Nuts",
    "Eggs",
    "High-fat dairy products",
    "Low-fat dairy products",
    "Red meats",
    "Processed meats",
    "Poultry",
    "Fish and other seafood",
    "Organ meats",
    "Butter",
    "Margarine",
    "Olive oil",
    "Other oil",
    "Beer",
    "Coffee",
    "Fruit juices",
    "Liquor",
    "Sweetened beverages",
    "Tea",
    "Water",
    "Wine",
    "Pizza",
    "Snacks and pastries",
    "Fried and fast foods"
  ),
  prefix = c(
    "berries",
    "citrus_fruits",
    "other_fruits",
    "green_leafy_veg",
    "red_orange_veg",
    "other_veg",
    "potatoes",
    "refined_grains",
    "whole_grains",
    "legumes",
    "nuts",
    "eggs",
    "high_fat_dairy",
    "low_fat_dairy",
    "red_meats",
    "processed_meats",
    "poultry",
    "fish_seafood",
    "organ_meats",
    "butter",
    "margarine",
    "olive_oil",
    "other_oil",
    "beer",
    "coffee",
    "fruit_juices",
    "liquor",
    "sweetened_bev",
    "tea",
    "water",
    "wine",
    "pizza",
    "snacks_pastries",
    "fried_fast_foods"
  ),
  stringsAsFactors = FALSE
) %>%
  mutate(
    intake_var = prefix,
    quintile_var = paste0(prefix, "_quintile"),
    original_group_var = paste0(prefix, "_group"),
    category_var = paste0(prefix, "_group_range"),
    category_num_var = paste0(prefix, "_group_range_num")
  )

if (nrow(food_specs) != 34L || dplyr::n_distinct(food_specs$prefix) != 34L) {
  stop("STOP: Food-group specification must contain exactly 34 unique groups.")
}

# -----------------------------------------------------------------------------
# 2. Exact Model 1 / Model 2 covariates from Step_03_1_1
# -----------------------------------------------------------------------------

COVARS_MODEL1 <- c(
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

COVARS_MODEL2 <- c(
  COVARS_MODEL1,
  "central_obesity",
  "triglycerides",
  "hdl_cholesterol",
  "t2diabetes_status_final",
  "hypertension_status_final",
  "dyslipidemia_status_final",
  "cvd_status_final",
  "all_cancer_status_final"
)

# -----------------------------------------------------------------------------
# 3. Utility functions
# -----------------------------------------------------------------------------

stop_now <- function(...) {
  stop(paste0(...), call. = FALSE)
}

normalize_id <- function(x) {
  if (is.numeric(x)) {
    z <- format(x, scientific = FALSE, trim = TRUE, digits = 22)
  } else {
    z <- as.character(x)
  }
  z <- trimws(z)
  z[z == ""] <- NA_character_
  z <- sub("\\.0+$", "", z)
  z
}

as_numeric_safe <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

safe_min <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  min(x)
}

safe_max <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  max(x)
}

safe_median <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  stats::median(x)
}

safe_quantile <- function(x, prob) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(stats::quantile(x, probs = prob, names = FALSE, type = 7))
}

collapse_unique <- function(x, sep = " | ") {
  x <- unique(as.character(x[!is.na(x) & as.character(x) != ""]))
  if (length(x) == 0L) return(NA_character_)
  paste(x, collapse = sep)
}

load_named_rdata <- function(path, object_name) {
  if (!file.exists(path)) {
    stop_now("Required input file not found: ", path)
  }
  e <- new.env(parent = globalenv())
  loaded_names <- load(path, envir = e)
  if (!object_name %in% loaded_names) {
    stop_now(
      "Object '", object_name, "' was not found in ", path,
      ". Objects found: ", paste(loaded_names, collapse = ", ")
    )
  }
  get(object_name, envir = e, inherits = FALSE)
}

check_required_columns <- function(dat, required, label) {
  missing <- setdiff(required, names(dat))
  if (length(missing) > 0L) {
    stop_now(
      label, " is missing required columns: ",
      paste(missing, collapse = ", ")
    )
  }
  invisible(TRUE)
}

make_food_frame <- function(dat, spec) {
  check_required_columns(
    dat,
    c(
      "eid",
      spec$intake_var,
      spec$quintile_var,
      spec$original_group_var,
      spec$category_var
    ),
    paste0("Dataset for ", spec$food_group)
  )

  out <- data.frame(
    eid = normalize_id(dat$eid),
    intake = as_numeric_safe(dat[[spec$intake_var]]),
    quintile = as.character(dat[[spec$quintile_var]]),
    original_group = as.character(dat[[spec$original_group_var]]),
    final_category = as.character(dat[[spec$category_var]]),
    stringsAsFactors = FALSE
  )

  out$quintile[is.na(out$quintile) | out$quintile == ""] <- NA_character_
  out$original_group[
    is.na(out$original_group) | out$original_group == ""
  ] <- NA_character_
  out$final_category[
    is.na(out$final_category) | out$final_category == ""
  ] <- NA_character_

  if ("depression_status" %in% names(dat)) {
    out$depression_status <- as_numeric_safe(dat$depression_status)
  } else {
    out$depression_status <- NA_real_
  }

  out
}

make_category_summary <- function(d, food_group, prefix, sample_name) {
  categories <- unique(d$final_category[!is.na(d$final_category)])
  rows <- vector("list", length(categories))

  for (i in seq_along(categories)) {
    cat_value <- categories[i]
    idx <- which(!is.na(d$final_category) & d$final_category == cat_value)
    x <- d$intake[idx]
    status <- d$depression_status[idx]

    events <- sum(status == 1, na.rm = TRUE)
    non_events <- sum(status == 0, na.rm = TRUE)
    outcome_observed <- events + non_events

    rows[[i]] <- data.frame(
      food_group = food_group,
      prefix = prefix,
      sample = sample_name,
      category_order = NA_integer_,
      final_category = cat_value,
      original_group_codes = collapse_unique(d$original_group[idx]),
      original_quintiles = collapse_unique(d$quintile[idx]),
      n_original_group_codes_merged = length(unique(
        d$original_group[idx][!is.na(d$original_group[idx])]
      )),
      participants_n = length(idx),
      depression_events_n = events,
      non_events_n = non_events,
      outcome_missing_n = sum(is.na(status)),
      event_rate_percent = if (outcome_observed > 0L) {
        100 * events / outcome_observed
      } else {
        NA_real_
      },
      zero_intake_n = sum(x == 0, na.rm = TRUE),
      positive_intake_n = sum(x > 0, na.rm = TRUE),
      negative_intake_n = sum(x < 0, na.rm = TRUE),
      intake_missing_n = sum(is.na(x)),
      minimum_intake = safe_min(x),
      p25_intake = safe_quantile(x, 0.25),
      median_intake = safe_median(x),
      p75_intake = safe_quantile(x, 0.75),
      maximum_intake = safe_max(x),
      unique_intake_values_n = length(unique(x[!is.na(x)])),
      category_is_zero_only = length(x[!is.na(x)]) > 0L &&
        all(x[!is.na(x)] == 0),
      category_contains_zero_and_positive = any(x == 0, na.rm = TRUE) &&
        any(x > 0, na.rm = TRUE),
      assignment_method = paste(
        "ntile(intake, 5), followed by grouping quintiles by median;",
        "final label uses rounded median/minimum/maximum"
      ),
      boundary_rule_in_original_code = paste(
        "No explicit left-closed/right-open cutpoints;",
        "rank-based ntile assignment; tied values may be split"
      ),
      stringsAsFactors = FALSE
    )
  }

  if (length(rows) == 0L) {
    return(data.frame())
  }

  out <- dplyr::bind_rows(rows) %>%
    arrange(
      is.na(median_intake),
      median_intake,
      minimum_intake,
      maximum_intake,
      final_category
    ) %>%
    mutate(category_order = row_number())

  out
}

make_quintile_summary <- function(d, food_group, prefix, sample_name) {
  q_values <- unique(d$quintile[!is.na(d$quintile)])
  if (length(q_values) == 0L) return(data.frame())

  q_num <- suppressWarnings(as.numeric(gsub("[^0-9]", "", q_values)))
  q_values <- q_values[order(q_num, q_values)]

  rows <- lapply(q_values, function(qv) {
    idx <- which(!is.na(d$quintile) & d$quintile == qv)
    x <- d$intake[idx]
    status <- d$depression_status[idx]

    events <- sum(status == 1, na.rm = TRUE)
    non_events <- sum(status == 0, na.rm = TRUE)
    outcome_observed <- events + non_events

    data.frame(
      food_group = food_group,
      prefix = prefix,
      sample = sample_name,
      quintile = qv,
      original_group_codes = collapse_unique(d$original_group[idx]),
      final_categories = collapse_unique(d$final_category[idx]),
      participants_n = length(idx),
      depression_events_n = events,
      non_events_n = non_events,
      outcome_missing_n = sum(is.na(status)),
      event_rate_percent = if (outcome_observed > 0L) {
        100 * events / outcome_observed
      } else {
        NA_real_
      },
      zero_intake_n = sum(x == 0, na.rm = TRUE),
      positive_intake_n = sum(x > 0, na.rm = TRUE),
      intake_missing_n = sum(is.na(x)),
      minimum_intake = safe_min(x),
      median_intake = safe_median(x),
      maximum_intake = safe_max(x),
      quintile_is_zero_only = length(x[!is.na(x)]) > 0L &&
        all(x[!is.na(x)] == 0),
      quintile_contains_zero_and_positive = any(x == 0, na.rm = TRUE) &&
        any(x > 0, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })

  dplyr::bind_rows(rows)
}

make_crosswalk <- function(d, food_group, prefix) {
  keep <- !is.na(d$quintile) &
    !is.na(d$original_group) &
    !is.na(d$final_category)

  if (!any(keep)) return(data.frame())

  x <- unique(d[keep, c("quintile", "original_group", "final_category")])

  rows <- lapply(seq_len(nrow(x)), function(i) {
    idx <- !is.na(d$quintile) &
      d$quintile == x$quintile[i] &
      !is.na(d$original_group) &
      d$original_group == x$original_group[i] &
      !is.na(d$final_category) &
      d$final_category == x$final_category[i]

    data.frame(
      food_group = food_group,
      prefix = prefix,
      quintile = x$quintile[i],
      original_group = x$original_group[i],
      final_category = x$final_category[i],
      participants_n = sum(idx),
      zero_intake_n = sum(d$intake[idx] == 0, na.rm = TRUE),
      positive_intake_n = sum(d$intake[idx] > 0, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })

  dplyr::bind_rows(rows)
}

make_tied_value_audit <- function(d, food_group, prefix, sample_name) {
  keep <- !is.na(d$intake) & !is.na(d$final_category)
  if (!any(keep)) return(data.frame())

  values <- sort(unique(d$intake[keep]))
  rows <- list()
  k <- 0L

  for (v in values) {
    idx <- keep & d$intake == v
    cats <- unique(d$final_category[idx])
    if (length(cats) > 1L) {
      k <- k + 1L
      rows[[k]] <- data.frame(
        food_group = food_group,
        prefix = prefix,
        sample = sample_name,
        intake_value = v,
        categories_n = length(cats),
        categories = collapse_unique(cats),
        participants_n = sum(idx),
        zero_value_split = isTRUE(v == 0),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(rows) == 0L) return(data.frame())
  dplyr::bind_rows(rows)
}

make_overlap_audit <- function(category_summary) {
  if (nrow(category_summary) < 2L) return(data.frame())

  rows <- list()
  k <- 0L

  for (i in seq_len(nrow(category_summary) - 1L)) {
    for (j in (i + 1L):nrow(category_summary)) {
      a <- category_summary[i, ]
      b <- category_summary[j, ]

      if (anyNA(c(
        a$minimum_intake, a$maximum_intake,
        b$minimum_intake, b$maximum_intake
      ))) {
        next
      }

      overlap_low <- max(a$minimum_intake, b$minimum_intake)
      overlap_high <- min(a$maximum_intake, b$maximum_intake)
      has_overlap <- overlap_low <= overlap_high

      if (has_overlap) {
        k <- k + 1L
        rows[[k]] <- data.frame(
          food_group = a$food_group,
          prefix = a$prefix,
          category_1 = a$final_category,
          category_1_min = a$minimum_intake,
          category_1_max = a$maximum_intake,
          category_2 = b$final_category,
          category_2_min = b$minimum_intake,
          category_2_max = b$maximum_intake,
          overlap_min = overlap_low,
          overlap_max = overlap_high,
          overlap_is_single_shared_value = isTRUE(
            abs(overlap_high - overlap_low) < .Machine$double.eps^0.5
          ),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(rows) == 0L) return(data.frame())
  dplyr::bind_rows(rows)
}

make_zero_summary <- function(d, food_group, prefix, sample_name) {
  zero_idx <- !is.na(d$intake) & d$intake == 0
  zero_categories <- unique(d$final_category[zero_idx & !is.na(d$final_category)])
  zero_quintiles <- unique(d$quintile[zero_idx & !is.na(d$quintile)])

  data.frame(
    food_group = food_group,
    prefix = prefix,
    sample = sample_name,
    sample_n = nrow(d),
    intake_missing_n = sum(is.na(d$intake)),
    final_category_missing_n = sum(is.na(d$final_category)),
    zero_intake_n = sum(zero_idx),
    zero_intake_percent_of_sample = if (nrow(d) > 0L) {
      100 * sum(zero_idx) / nrow(d)
    } else {
      NA_real_
    },
    zero_quintile_n = length(zero_quintiles),
    zero_quintiles = collapse_unique(zero_quintiles),
    zero_final_category_n = length(zero_categories),
    zero_final_categories = collapse_unique(zero_categories),
    zero_split_across_final_categories = length(zero_categories) > 1L,
    stringsAsFactors = FALSE
  )
}

# -----------------------------------------------------------------------------
# 4. Load frozen source data and frozen training/test cohorts
# -----------------------------------------------------------------------------

message("[1/7] Loading original food-group derivation data ...")
ukb_data_food_group <- load_named_rdata(
  FOOD_GROUP_RDATA,
  "ukb_data_food_group"
)

message("[2/7] Loading frozen training and test cohorts ...")
if (!file.exists(TRAIN_RDS)) {
  stop_now("Training RDS not found: ", TRAIN_RDS)
}
if (!file.exists(TEST_RDS)) {
  stop_now("Test RDS not found: ", TEST_RDS)
}

ukb_data_depression_train <- readRDS(TRAIN_RDS)
ukb_data_depression_test <- readRDS(TEST_RDS)

check_required_columns(
  ukb_data_food_group,
  c("eid"),
  "ukb_data_food_group"
)
check_required_columns(
  ukb_data_depression_train,
  c("eid", "depression_time", "depression_status"),
  "Training cohort"
)
check_required_columns(
  ukb_data_depression_test,
  c("eid", "depression_time", "depression_status"),
  "Test cohort"
)

# Normalize IDs only in temporary audit copies.
ukb_data_food_group$eid_audit <- normalize_id(ukb_data_food_group$eid)
ukb_data_depression_train$eid_audit <- normalize_id(
  ukb_data_depression_train$eid
)
ukb_data_depression_test$eid_audit <- normalize_id(
  ukb_data_depression_test$eid
)

if (anyNA(ukb_data_food_group$eid_audit) ||
    anyDuplicated(ukb_data_food_group$eid_audit) > 0L) {
  stop_now("STOP: Duplicate or missing EID in ukb_data_food_group.")
}
if (anyNA(ukb_data_depression_train$eid_audit) ||
    anyDuplicated(ukb_data_depression_train$eid_audit) > 0L) {
  stop_now("STOP: Duplicate or missing EID in training RDS.")
}
if (anyNA(ukb_data_depression_test$eid_audit) ||
    anyDuplicated(ukb_data_depression_test$eid_audit) > 0L) {
  stop_now("STOP: Duplicate or missing EID in test RDS.")
}

train_ids <- ukb_data_depression_train$eid_audit
test_ids <- ukb_data_depression_test$eid_audit
food_ids <- ukb_data_food_group$eid_audit

if (length(intersect(train_ids, test_ids)) > 0L) {
  stop_now("STOP: Training/test participant overlap detected.")
}

analysis_ids <- c(train_ids, test_ids)
if (length(setdiff(analysis_ids, food_ids)) > 0L) {
  stop_now(
    "STOP: Some training/test participants are absent from ",
    "ukb_data_food_group.RData. Missing ID count = ",
    length(setdiff(analysis_ids, food_ids))
  )
}

ukb_data_depression_full <- dplyr::bind_rows(
  ukb_data_depression_train,
  ukb_data_depression_test
)

# Cohort-level split summary.
cohort_summary <- data.frame(
  sample = c("food_group_derivation_cohort", "full_eligible_cohort",
             "training_cohort", "test_cohort"),
  participants_n = c(
    nrow(ukb_data_food_group),
    nrow(ukb_data_depression_full),
    nrow(ukb_data_depression_train),
    nrow(ukb_data_depression_test)
  ),
  depression_events_n = c(
    NA_integer_,
    sum(ukb_data_depression_full$depression_status == 1, na.rm = TRUE),
    sum(ukb_data_depression_train$depression_status == 1, na.rm = TRUE),
    sum(ukb_data_depression_test$depression_status == 1, na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  cohort_summary,
  file.path(OUT_DIR, "Cohort_Size_and_Event_Counts.csv"),
  row.names = FALSE,
  na = ""
)

# -----------------------------------------------------------------------------
# 5. Validate that the frozen training/test RDS retain the same food coding
#    as the original food-group derivation file.
# -----------------------------------------------------------------------------

message("[3/7] Validating food-group coding against the source dataset ...")

validation_rows <- list()
v <- 0L

for (i in seq_len(nrow(food_specs))) {
  sp <- food_specs[i, ]

  required_food <- c(
    sp$intake_var,
    sp$quintile_var,
    sp$original_group_var,
    sp$category_var
  )

  check_required_columns(
    ukb_data_food_group,
    required_food,
    paste0("Food derivation cohort: ", sp$food_group)
  )
  check_required_columns(
    ukb_data_depression_train,
    required_food,
    paste0("Training cohort: ", sp$food_group)
  )
  check_required_columns(
    ukb_data_depression_test,
    required_food,
    paste0("Test cohort: ", sp$food_group)
  )

  source_idx_train <- match(train_ids, food_ids)
  source_idx_test <- match(test_ids, food_ids)

  compare_one <- function(analysis_dat, source_idx, split_label) {
    intake_analysis <- as_numeric_safe(analysis_dat[[sp$intake_var]])
    intake_source <- as_numeric_safe(
      ukb_data_food_group[[sp$intake_var]][source_idx]
    )

    category_analysis <- as.character(analysis_dat[[sp$category_var]])
    category_source <- as.character(
      ukb_data_food_group[[sp$category_var]][source_idx]
    )

    quintile_analysis <- as.character(analysis_dat[[sp$quintile_var]])
    quintile_source <- as.character(
      ukb_data_food_group[[sp$quintile_var]][source_idx]
    )

    intake_equal <- (
      (is.na(intake_analysis) & is.na(intake_source)) |
        (!is.na(intake_analysis) & !is.na(intake_source) &
           abs(intake_analysis - intake_source) < 1e-12)
    )
    category_equal <- (
      (is.na(category_analysis) & is.na(category_source)) |
        (!is.na(category_analysis) & !is.na(category_source) &
           category_analysis == category_source)
    )
    quintile_equal <- (
      (is.na(quintile_analysis) & is.na(quintile_source)) |
        (!is.na(quintile_analysis) & !is.na(quintile_source) &
           quintile_analysis == quintile_source)
    )

    data.frame(
      food_group = sp$food_group,
      prefix = sp$prefix,
      split = split_label,
      participants_n = nrow(analysis_dat),
      intake_mismatch_n = sum(!intake_equal),
      quintile_mismatch_n = sum(!quintile_equal),
      final_category_mismatch_n = sum(!category_equal),
      coding_matches_source = all(intake_equal) &&
        all(quintile_equal) && all(category_equal),
      stringsAsFactors = FALSE
    )
  }

  v <- v + 1L
  validation_rows[[v]] <- compare_one(
    ukb_data_depression_train,
    source_idx_train,
    "training"
  )

  v <- v + 1L
  validation_rows[[v]] <- compare_one(
    ukb_data_depression_test,
    source_idx_test,
    "test"
  )
}

coding_validation <- dplyr::bind_rows(validation_rows)

write.csv(
  coding_validation,
  file.path(OUT_DIR, "Frozen_Cohort_Food_Coding_Validation.csv"),
  row.names = FALSE,
  na = ""
)

if (any(!coding_validation$coding_matches_source)) {
  stop_now(
    "STOP: Food-group coding in training/test RDS does not exactly match ",
    "the original food-group derivation data. Inspect ",
    "Frozen_Cohort_Food_Coding_Validation.csv before interpreting the audit."
  )
}

# -----------------------------------------------------------------------------
# 6. Audit all 34 groups
# -----------------------------------------------------------------------------

message("[4/7] Auditing original quintiles and final categories ...")

quintile_results <- list()
boundary_results <- list()
crosswalk_results <- list()
analysis_count_results <- list()
zero_results <- list()
overlap_results <- list()
tie_results <- list()
qc_results <- list()

qk <- bk <- ck <- ak <- zk <- ok <- tk <- qck <- 0L

for (i in seq_len(nrow(food_specs))) {
  sp <- food_specs[i, ]
  message("  Auditing: ", sp$food_group)

  # Original derivation cohort: the data on which ntile() and category labels
  # were created in Step_02_1_1.
  d_derivation <- make_food_frame(ukb_data_food_group, sp)

  # Outcome-eligible full cohort and the frozen split.
  d_full <- make_food_frame(ukb_data_depression_full, sp)
  d_train <- make_food_frame(ukb_data_depression_train, sp)
  d_test <- make_food_frame(ukb_data_depression_test, sp)

  # Add exact Model 1 / Model 2 complete-case samples from the frozen training
  # cohort, using the same complete-case variables as rotation_fit_one_food().
  model1_need <- unique(c(
    "depression_time", "depression_status",
    sp$category_var, COVARS_MODEL1
  ))
  model2_need <- unique(c(
    "depression_time", "depression_status",
    sp$category_var, COVARS_MODEL2
  ))

  check_required_columns(
    ukb_data_depression_train,
    model1_need,
    paste0("Training Model 1 variables for ", sp$food_group)
  )
  check_required_columns(
    ukb_data_depression_train,
    model2_need,
    paste0("Training Model 2 variables for ", sp$food_group)
  )

  keep_model1 <- stats::complete.cases(
    ukb_data_depression_train[, model1_need, drop = FALSE]
  )
  keep_model2 <- stats::complete.cases(
    ukb_data_depression_train[, model2_need, drop = FALSE]
  )

  d_train_model1 <- make_food_frame(
    ukb_data_depression_train[keep_model1, , drop = FALSE],
    sp
  )
  d_train_model2 <- make_food_frame(
    ukb_data_depression_train[keep_model2, , drop = FALSE],
    sp
  )

  # 6A. Original Q1-Q5 distribution in the derivation cohort.
  qk <- qk + 1L
  quintile_results[[qk]] <- make_quintile_summary(
    d_derivation, sp$food_group, sp$prefix,
    "food_group_derivation_cohort"
  )

  # 6B. Final category boundaries in the original derivation cohort.
  boundary_derivation <- make_category_summary(
    d_derivation, sp$food_group, sp$prefix,
    "food_group_derivation_cohort"
  )

  if (nrow(boundary_derivation) > 0L) {
    bk <- bk + 1L
    boundary_results[[bk]] <- boundary_derivation
  }

  # 6C. Q1-Q5 -> original G group -> final label crosswalk.
  ck <- ck + 1L
  crosswalk_results[[ck]] <- make_crosswalk(
    d_derivation, sp$food_group, sp$prefix
  )

  # 6D. Participant/event counts in full eligible, train, test and exact
  #     Model 1 / Model 2 complete-case training samples.
  sample_list <- list(
    full_eligible_cohort = d_full,
    training_cohort = d_train,
    test_cohort = d_test,
    training_model1_complete_case = d_train_model1,
    training_model2_complete_case = d_train_model2
  )

  sample_summaries <- list()

  for (sample_name in names(sample_list)) {
    d_sample <- sample_list[[sample_name]]

    cat_summary <- make_category_summary(
      d_sample, sp$food_group, sp$prefix, sample_name
    )

    if (nrow(cat_summary) > 0L) {
      # Add the derivation-cohort category boundaries alongside the
      # sample-specific observed minimum/maximum.
      deriv_match <- match(
        cat_summary$final_category,
        boundary_derivation$final_category
      )

      cat_summary$derivation_minimum_intake <-
        boundary_derivation$minimum_intake[deriv_match]
      cat_summary$derivation_maximum_intake <-
        boundary_derivation$maximum_intake[deriv_match]
      cat_summary$derivation_median_intake <-
        boundary_derivation$median_intake[deriv_match]

      ak <- ak + 1L
      analysis_count_results[[ak]] <- cat_summary
    }

    zero_summary <- make_zero_summary(
      d_sample, sp$food_group, sp$prefix, sample_name
    )
    zk <- zk + 1L
    zero_results[[zk]] <- zero_summary

    sample_summaries[[sample_name]] <- cat_summary

    # Tied values assigned to more than one final category.
    tie_table <- make_tied_value_audit(
      d_sample, sp$food_group, sp$prefix, sample_name
    )
    if (nrow(tie_table) > 0L) {
      tk <- tk + 1L
      tie_results[[tk]] <- tie_table
    }
  }

  # 6E. Overlap of observed min-max ranges in the derivation cohort.
  overlap_table <- make_overlap_audit(boundary_derivation)
  if (nrow(overlap_table) > 0L) {
    ok <- ok + 1L
    overlap_results[[ok]] <- overlap_table
  }

  # 6F. Core QC indicators based on the original derivation cohort.
  zero_idx <- !is.na(d_derivation$intake) & d_derivation$intake == 0
  zero_q <- unique(d_derivation$quintile[
    zero_idx & !is.na(d_derivation$quintile)
  ])
  zero_cat <- unique(d_derivation$final_category[
    zero_idx & !is.na(d_derivation$final_category)
  ])

  mixed_zero_positive_n <- if (nrow(boundary_derivation) > 0L) {
    sum(boundary_derivation$category_contains_zero_and_positive, na.rm = TRUE)
  } else {
    0L
  }

  zero_only_category_n <- if (nrow(boundary_derivation) > 0L) {
    sum(boundary_derivation$category_is_zero_only, na.rm = TRUE)
  } else {
    0L
  }

  # Number of original G groups represented by the same final rounded label.
  merged_original_groups_n <- if (nrow(boundary_derivation) > 0L) {
    sum(boundary_derivation$n_original_group_codes_merged > 1L, na.rm = TRUE)
  } else {
    0L
  }

  # Count unique intake values assigned to multiple final categories.
  tie_derivation <- make_tied_value_audit(
    d_derivation,
    sp$food_group,
    sp$prefix,
    "food_group_derivation_cohort"
  )

  range_overlap_n <- nrow(overlap_table)
  tie_split_value_n <- nrow(tie_derivation)
  zero_split <- length(zero_cat) > 1L

  category_missing_n <- sum(is.na(d_derivation$final_category))
  intake_missing_n <- sum(is.na(d_derivation$intake))

  status <- if (
    zero_split ||
      range_overlap_n > 0L ||
      tie_split_value_n > 0L ||
      category_missing_n > 0L
  ) {
    "REVIEW_REQUIRED"
  } else {
    "NO_ZERO_SPLIT_OR_RANGE_OVERLAP_DETECTED"
  }

  qck <- qck + 1L
  qc_results[[qck]] <- data.frame(
    food_group = sp$food_group,
    prefix = sp$prefix,
    derivation_cohort_n = nrow(d_derivation),
    derivation_intake_missing_n = intake_missing_n,
    derivation_category_missing_n = category_missing_n,
    derivation_final_category_n = length(unique(
      d_derivation$final_category[!is.na(d_derivation$final_category)]
    )),
    derivation_zero_intake_n = sum(zero_idx),
    derivation_zero_quintile_n = length(zero_q),
    derivation_zero_quintiles = collapse_unique(zero_q),
    derivation_zero_final_category_n = length(zero_cat),
    derivation_zero_final_categories = collapse_unique(zero_cat),
    zero_split_across_final_categories = zero_split,
    zero_only_final_category_n = zero_only_category_n,
    mixed_zero_positive_final_category_n = mixed_zero_positive_n,
    overlapping_final_category_range_pairs_n = range_overlap_n,
    tied_intake_values_split_across_final_categories_n = tie_split_value_n,
    final_labels_merging_multiple_original_G_groups_n =
      merged_original_groups_n,
    qc_status = status,
    stringsAsFactors = FALSE
  )
}

# -----------------------------------------------------------------------------
# 7. Bind and export all audit tables
# -----------------------------------------------------------------------------

message("[5/7] Exporting audit tables ...")

bind_or_empty <- function(x) {
  x <- x[lengths(x) > 0L]
  if (length(x) == 0L) return(data.frame())
  dplyr::bind_rows(x)
}

quintile_audit <- bind_or_empty(quintile_results)
category_boundary_audit <- bind_or_empty(boundary_results)
crosswalk_audit <- bind_or_empty(crosswalk_results)
category_count_event_audit <- bind_or_empty(analysis_count_results)
zero_distribution_audit <- bind_or_empty(zero_results)
range_overlap_audit <- bind_or_empty(overlap_results)
tied_value_audit <- bind_or_empty(tie_results)
qc_summary <- bind_or_empty(qc_results)

write.csv(
  quintile_audit,
  file.path(OUT_DIR, "01_Original_Quintile_Distribution.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  category_boundary_audit,
  file.path(OUT_DIR, "02_Final_Category_Boundaries_Derivation_Cohort.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  category_count_event_audit,
  file.path(OUT_DIR, "03_Final_Category_Participant_and_Event_Counts.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  zero_distribution_audit,
  file.path(OUT_DIR, "04_Zero_Intake_Distribution_Audit.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  crosswalk_audit,
  file.path(OUT_DIR, "05_Quintile_to_Final_Category_Crosswalk.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  range_overlap_audit,
  file.path(OUT_DIR, "06_Overlapping_Category_Range_Pairs.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  tied_value_audit,
  file.path(OUT_DIR, "07_Tied_Intake_Values_Split_Across_Categories.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  qc_summary,
  file.path(OUT_DIR, "08_Zero_Intake_Boundary_QC_Summary.csv"),
  row.names = FALSE,
  na = ""
)

# -----------------------------------------------------------------------------
# 8. Overall QC and reproducibility report
# -----------------------------------------------------------------------------

message("[6/7] Writing QC report ...")

n_food_groups_review <- sum(qc_summary$qc_status == "REVIEW_REQUIRED")
n_zero_split_groups <- sum(
  qc_summary$zero_split_across_final_categories,
  na.rm = TRUE
)
n_overlap_groups <- sum(
  qc_summary$overlapping_final_category_range_pairs_n > 0L,
  na.rm = TRUE
)
n_tie_split_groups <- sum(
  qc_summary$tied_intake_values_split_across_final_categories_n > 0L,
  na.rm = TRUE
)

report_lines <- c(
  "Step_03_2_1 zero-intake quintile / category boundary / event-count audit v1.0",
  "===========================================================================",
  paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Food-group source: ", normalizePath(FOOD_GROUP_RDATA, mustWork = FALSE)),
  paste0("Training source: ", normalizePath(TRAIN_RDS, mustWork = FALSE)),
  paste0("Test source: ", normalizePath(TEST_RDS, mustWork = FALSE)),
  paste0("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE)),
  "",
  "COHORT SIZES",
  paste0("Food-group derivation cohort N: ", nrow(ukb_data_food_group)),
  paste0("Frozen full eligible cohort N: ", nrow(ukb_data_depression_full)),
  paste0("Frozen training cohort N: ", nrow(ukb_data_depression_train)),
  paste0("Frozen test cohort N: ", nrow(ukb_data_depression_test)),
  paste0(
    "Training depression events: ",
    sum(ukb_data_depression_train$depression_status == 1, na.rm = TRUE)
  ),
  paste0(
    "Test depression events: ",
    sum(ukb_data_depression_test$depression_status == 1, na.rm = TRUE)
  ),
  "",
  "FOOD-GROUP AUDIT",
  paste0("Food groups audited: ", nrow(food_specs)),
  paste0("Groups requiring review: ", n_food_groups_review),
  paste0("Groups with zero intake in >1 final category: ", n_zero_split_groups),
  paste0("Groups with overlapping observed category ranges: ", n_overlap_groups),
  paste0("Groups with tied intake values split across categories: ", n_tie_split_groups),
  "",
  "INTERPRETATION OF ORIGINAL CODING",
  paste(
    "Step_02_1_1 used ntile(intake, 5), grouped quintiles by their median,",
    "and formed final labels from rounded median/minimum/maximum values."
  ),
  paste(
    "The original code did not define explicit left-closed/right-open",
    "numeric cutpoints. ntile() is rank-based and may allocate identical",
    "intake values to adjacent quintiles."
  ),
  paste(
    "Each participant has one saved final category value, but observed",
    "minimum-maximum ranges can overlap when tied intake values occur in",
    "more than one category. The CSV audit tables identify these cases."
  ),
  "",
  "ZERO-INTAKE DEFINITION / LIMITATION",
  paste(
    "Zero intake in this audit means the saved derived food-group total",
    "is exactly 0. The upstream Step_02_1_1 function replaces NA item means",
    "with 0. This audit does not independently distinguish true non-consumption",
    "from an all-missing source-item pattern."
  ),
  "",
  "NO DATA OR MODEL MODIFICATION",
  paste(
    "This script is read-only with respect to source data. It does not",
    "redefine food categories, refit Cox models, or overwrite Step_03_1_1 outputs."
  ),
  "",
  "OUTPUT FILES",
  "01_Original_Quintile_Distribution.csv",
  "02_Final_Category_Boundaries_Derivation_Cohort.csv",
  "03_Final_Category_Participant_and_Event_Counts.csv",
  "04_Zero_Intake_Distribution_Audit.csv",
  "05_Quintile_to_Final_Category_Crosswalk.csv",
  "06_Overlapping_Category_Range_Pairs.csv",
  "07_Tied_Intake_Values_Split_Across_Categories.csv",
  "08_Zero_Intake_Boundary_QC_Summary.csv",
  "Cohort_Size_and_Event_Counts.csv",
  "Frozen_Cohort_Food_Coding_Validation.csv"
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "09_Audit_QC_Report.txt")
)

# -----------------------------------------------------------------------------
# 9. Console summary
# -----------------------------------------------------------------------------

message("[7/7] AUDIT COMPLETED")

cat("\n============================================================\n")
cat("Step_03_2_1 zero-intake audit completed\n")
cat("============================================================\n")
cat("Food groups audited: ", nrow(food_specs), "\n", sep = "")
cat("Groups requiring review: ", n_food_groups_review, "\n", sep = "")
cat("Groups with zero intake split across final categories: ",
    n_zero_split_groups, "\n", sep = "")
cat("Groups with overlapping category ranges: ",
    n_overlap_groups, "\n", sep = "")
cat("Groups with tied intake values split across categories: ",
    n_tie_split_groups, "\n", sep = "")
cat("Output directory: ",
    normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("\nQC summary:\n")

qc_show <- qc_summary %>%
  dplyr::select(
    food_group,
    derivation_zero_intake_n,
    derivation_zero_quintile_n,
    derivation_zero_final_category_n,
    zero_split_across_final_categories,
    mixed_zero_positive_final_category_n,
    overlapping_final_category_range_pairs_n,
    qc_status
  )

utils::write.table(
  qc_show,
  file = "",
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE,
  quote = FALSE,
  na = "NA"
)

cat("\n============================================================\n")
cat("READ-ONLY AUDIT ONLY: no reclassification and no Cox refitting.\n")
cat("============================================================\n")
