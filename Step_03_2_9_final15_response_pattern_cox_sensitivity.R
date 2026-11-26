# =============================================================================
# Step_03_2_9
# FINAL 15 RWDID COMPONENTS: RESPONSE-PATTERN COX SENSITIVITY ANALYSIS
# V1.0.1
#
# PURPOSE
#   Evaluate whether the original-source response pattern underlying each of
#   the frozen 15 RWDID food-group scores is associated with incident depression.
#   This is a separate sensitivity analysis; it does NOT redefine the primary
#   RWDID scores or the original zero-intake categories.
#
# STRICT ANALYSIS BOUNDARIES
#   1. Uses only the final 15 RWDID food groups and the validated Step_03_2_7
#      85-row mapping / 82 effective components (81 direct Field IDs plus the
#      final Bread roll pseudo-component p101160 selected by p20094).
#   2. Uses original dietary instances i0-i4 only.
#   3. Does NOT use questionnaire Gate fields, p20082, other food groups,
#      additional dietary indices, or external variables.
#   4. Uses the frozen Step_03 MAIN training/test RDS files; no new split.
#   5. Uses the exact 21-variable Model 3 adjustment set from
#      Step_04_1_1_4_RCS_analysis_between_food_and_depression_FINAL_...
#   6. Uses conventional Cox regression with Efron ties, matching the RCS
#      Model 3 approach. No shared-frailty term is added.
#   7. Training is the primary inferential cohort; Test is held-out validation;
#      Full is supplementary. BH-FDR is applied to the 15 Training global LRTs.
#   8. No original food scores, quintiles, categories, beta weights, diet_score,
#      frozen cohorts, or prior Cox models are modified.
#   9. No participant-level EID data are exported.
#
# EXPOSURE DEFINITIONS
#   Fourteen non-Refined-grains groups:
#     - ALL_SOURCE_FIELDS_UNOBSERVED: every effective direct source item is
#       unobserved in all five instances and the saved group score is zero.
#     - OBSERVED_ZERO: at least one source cell is observed, but the saved group
#       score is zero.
#     - OBSERVED_POSITIVE: saved group score is > 0.
#     Reference category: OBSERVED_POSITIVE.
#   Refined grains:
#     - DIRECT_ITEMS_POSITIVE: ten direct Field-ID components sum to > 0.
#     - DIRECT_ITEMS_ALL_UNOBSERVED_BREAD_ROLL_POSITIVE: all ten direct items
#       are unobserved across i0-i4, but the final Bread roll pseudo-component
#       contributes > 0.
#     - DIRECT_ITEMS_ALL_UNOBSERVED_BREAD_ROLL_NO_POSITIVE: all ten direct items
#       are unobserved across i0-i4 and Bread roll contributes no positive value.
#     - Additional observed-zero direct-item categories are retained separately
#       if they occur; they are not silently merged with all-unobserved cases.
#     Reference category: DIRECT_ITEMS_POSITIVE.
#
# IMPORTANT INTERPRETATION
#   ALL_SOURCE_FIELDS_UNOBSERVED is an operational source-response state, not
#   proof of true non-consumption. Similarly, no positive Bread roll contribution
#   is not asserted to be a confirmed zero-consumption response.
# =============================================================================

rm(list = ls())
options(stringsAsFactors = FALSE, scipen = 999, max.print = 1000)

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(ggplot2)
})

# -----------------------------------------------------------------------------
# 0. Paths and frozen constants
# -----------------------------------------------------------------------------

RAW_RDATA <- "./data/ukb_data_dietary_org.RData"
# The actual object stored inside this RData file is named `ukb_data`.
RAW_OBJECT_NAME <- "ukb_data"
FOOD_GROUP_RDATA <- "./data/ukb_data_food_group.RData"
FOOD_GROUP_OBJECT_NAME <- "ukb_data_food_group"

STEP13_DIR <- paste0(
  "./results/Step_03/",
  "Step_03_2_7"
)
MAPPING_FILE <- file.path(
  STEP13_DIR,
  "02_attachment_85_item_mapping_and_metadata_validation.csv"
)

SPLIT_MAIN_DIR <- "./results/Step_03/ukb_70_30_split/main"
TRAIN_RDS <- file.path(SPLIT_MAIN_DIR, "ukb_depression_training_cohort.rds")
TEST_RDS <- file.path(SPLIT_MAIN_DIR, "ukb_depression_test_cohort.rds")

OUT_DIR <- paste0(
  "./results/Step_03/",
  "Step_03_2_9"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

INSTANCES <- 0:4
INSTANCE_LABELS <- paste0("i", INSTANCES)
N_INSTANCES <- length(INSTANCES)
TOL <- 1e-8
MIN_MODEL_N <- 100L
MIN_MODEL_EVENTS <- 20L

EXPECTED_COUNTS <- data.frame(
  sample = c("Full", "Training", "Test"),
  participants_n = c(109397L, 76578L, 32819L),
  depression_events_n = c(2997L, 2122L, 875L),
  stringsAsFactors = FALSE
)

# Exact 21-variable Model 3 adjustment set from Step_04_1_1_4.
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

FOOD_SPECS <- data.frame(
  group_order = seq_len(15L),
  food_group = c(
    "Citrus fruits", "Red/Orange vegetables", "Other vegetables",
    "Potatoes", "Refined grains", "Eggs", "Low-fat dairy products",
    "Red meats", "Processed meats", "Fish and other seafood", "Coffee",
    "Fruit juices", "Sweetened beverages", "Water", "Wine"
  ),
  prefix = c(
    "citrus_fruits", "red_orange_veg", "other_veg", "potatoes",
    "refined_grains", "eggs", "low_fat_dairy", "red_meats",
    "processed_meats", "fish_seafood", "coffee", "fruit_juices",
    "sweetened_bev", "water", "wine"
  ),
  stringsAsFactors = FALSE
)

# -----------------------------------------------------------------------------
# 1. Utility functions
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

as_numeric_checked <- function(x, column_name) {
  if (is.numeric(x)) return(as.numeric(x))
  original_nonmissing <- !is.na(x)
  converted <- suppressWarnings(as.numeric(as.character(x)))
  bad <- original_nonmissing & is.na(converted)
  if (any(bad)) {
    stop_now(
      "Non-numeric values in raw dietary column ", column_name,
      ". Examples: ",
      paste(utils::head(unique(as.character(x[bad])), 10L), collapse = " | ")
    )
  }
  converted
}

as_flag <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes")
}

load_named_rdata <- function(path, object_name) {
  if (!file.exists(path)) stop_now("Required file not found: ", path)
  e <- new.env(parent = globalenv())
  loaded_names <- load(path, envir = e)
  if (!object_name %in% loaded_names) {
    stop_now(
      "Object '", object_name, "' not found in ", path,
      ". Objects found: ", paste(loaded_names, collapse = ", ")
    )
  }
  get(object_name, envir = e, inherits = FALSE)
}

get_instance_columns <- function(data, field_id) {
  expected <- paste0("p", field_id, "_i", INSTANCES)
  missing <- setdiff(expected, names(data))
  if (length(missing) > 0L) {
    stop_now(
      "Missing required i0-i4 raw columns for Field ID ", field_id, ": ",
      paste(missing, collapse = " | ")
    )
  }
  expected
}

transform_field_block <- function(raw_data, field_id, encoding_id, portion_grams) {
  cols <- get_instance_columns(raw_data, field_id)
  out <- matrix(
    NA_real_, nrow = nrow(raw_data), ncol = N_INSTANCES,
    dimnames = list(NULL, INSTANCE_LABELS)
  )
  for (j in seq_len(N_INSTANCES)) {
    col <- cols[j]
    x <- as_numeric_checked(raw_data[[col]], col)
    if (!(encoding_id %in% c(0, 80))) {
      x[x == 444] <- 0.25
      x[x == 555] <- 0.5
      x[x == 200] <- 2
      x[x == 300] <- 3
      x[x == 400] <- 4
      x[x == 500] <- 5
      x[x == 600] <- 6
    } else if (encoding_id == 0) {
      if (length(portion_grams) != 1L || !is.finite(portion_grams) ||
          is.na(portion_grams) || portion_grams <= 0) {
        stop_now("Invalid portion_grams for encoding_id 0, Field ID ", field_id)
      }
      x <- x / portion_grams
    }
    # encoding_id == 80 is intentionally unchanged, matching Step_02_1_1.
    out[, j] <- x
  }
  out
}

component_mean_original <- function(x) {
  z <- rowMeans(x, na.rm = TRUE)
  z[is.na(z)] <- 0
  z
}

calculate_event_rate <- function(events, non_events) {
  den <- events + non_events
  ifelse(den > 0, 100 * events / den, NA_real_)
}

write_csv_safe <- function(x, filename) {
  x <- as.data.frame(x)
  if (ncol(x) == 0L) {
    x <- data.frame(note = "No records generated for this output.",
                    stringsAsFactors = FALSE)
  }
  utils::write.csv(
    x, file.path(OUT_DIR, filename),
    row.names = FALSE, na = "", fileEncoding = "UTF-8"
  )
}

# -----------------------------------------------------------------------------
# 2. Validate inputs and frozen MAIN cohorts
# -----------------------------------------------------------------------------

message("[1/8] Loading source mapping, dietary data, and frozen MAIN cohorts ...")

required_files <- c(RAW_RDATA, FOOD_GROUP_RDATA, MAPPING_FILE, TRAIN_RDS, TEST_RDS)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop_now(
    "Required input file(s) not found:\n", paste(missing_files, collapse = "\n"),
    "\nRun Step_03_2_7 / Step_03_2_8 first and retain the frozen MAIN files."
  )
}

raw_data <- load_named_rdata(RAW_RDATA, RAW_OBJECT_NAME)
food_data <- load_named_rdata(FOOD_GROUP_RDATA, FOOD_GROUP_OBJECT_NAME)

if (!is.data.frame(raw_data)) {
  stop_now("Object `", RAW_OBJECT_NAME, "` in ", RAW_RDATA,
           " must be a data.frame; recovered class: ",
           paste(class(raw_data), collapse = ", "))
}
if (!is.data.frame(food_data)) {
  stop_now("Object `", FOOD_GROUP_OBJECT_NAME, "` in ", FOOD_GROUP_RDATA,
           " must be a data.frame; recovered class: ",
           paste(class(food_data), collapse = ", "))
}
message("[INPUT OBJECT QC] ", RAW_RDATA, " -> ", RAW_OBJECT_NAME)
message("[INPUT OBJECT QC] ", FOOD_GROUP_RDATA, " -> ", FOOD_GROUP_OBJECT_NAME)
mapping_all <- utils::read.csv(MAPPING_FILE, stringsAsFactors = FALSE,
                               check.names = FALSE)
train_raw <- readRDS(TRAIN_RDS)
test_raw <- readRDS(TEST_RDS)

required_mapping_columns <- c(
  "item_order", "group_order", "food_group", "food_item",
  "attachment_field_id", "source_field_id", "item_type",
  "pseudo_selector_field_id", "encoding_id", "source_portion_grams",
  "effective_in_final_step02_score"
)
missing_mapping_columns <- setdiff(required_mapping_columns, names(mapping_all))
if (length(missing_mapping_columns) > 0L) {
  stop_now("Step_03_2_7 mapping lacks columns: ",
           paste(missing_mapping_columns, collapse = ", "))
}
if (nrow(mapping_all) != 85L) stop_now("Mapping must contain exactly 85 rows.")

mapping_all$effective_in_final_step02_score <-
  as_flag(mapping_all$effective_in_final_step02_score)
mapping_all$source_field_id <- as.character(mapping_all$source_field_id)
mapping_all$item_type <- as.character(mapping_all$item_type)
mapping_all$food_group <- as.character(mapping_all$food_group)

effective_map <- mapping_all %>%
  filter(effective_in_final_step02_score) %>%
  arrange(item_order)
direct_map <- effective_map %>%
  filter(item_type == "original_field") %>%
  arrange(item_order)
bread_map <- effective_map %>%
  filter(item_type == "white_bread_pseudo") %>%
  arrange(item_order)

if (nrow(effective_map) != 82L || nrow(direct_map) != 81L ||
    nrow(bread_map) != 1L ||
    !identical(bread_map$source_field_id, "101160") ||
    !identical(as.character(bread_map$pseudo_selector_field_id), "20094")) {
  stop_now("Effective mapping must be exactly 81 direct fields + Bread roll p101160 selected by p20094.")
}
if (!identical(unique(effective_map$food_group), FOOD_SPECS$food_group)) {
  stop_now("Effective mapping does not match the frozen final-15 order.")
}

if (!all(c("eid") %in% names(raw_data)) ||
    !all(c("eid") %in% names(food_data)) ||
    !all(c("eid", "depression_time", "depression_status") %in% names(train_raw)) ||
    !all(c("eid", "depression_time", "depression_status") %in% names(test_raw))) {
  stop_now("Raw/derived/cohort objects lack required ID or survival fields.")
}

missing_model3 <- setdiff(MODEL3_COVARIATES,
                          intersect(names(train_raw), names(test_raw)))
if (length(missing_model3) > 0L) {
  stop_now("Frozen cohort RDS files lack Model 3 covariates: ",
           paste(missing_model3, collapse = ", "))
}

for (nm in c("raw_data", "food_data", "train_raw", "test_raw")) {
  obj <- get(nm)
  if (!"eid" %in% names(obj)) stop_now(nm, " has no eid column.")
  obj$eid_audit <- normalize_id(obj$eid)
  if (anyNA(obj$eid_audit) || anyDuplicated(obj$eid_audit) > 0L) {
    stop_now(nm, " contains missing or duplicated EIDs.")
  }
  assign(nm, obj)
}

train_raw$depression_time <- as.numeric(as.character(train_raw$depression_time))
test_raw$depression_time <- as.numeric(as.character(test_raw$depression_time))
train_raw$depression_status <- as.integer(as.character(train_raw$depression_status))
test_raw$depression_status <- as.integer(as.character(test_raw$depression_status))

if (anyNA(train_raw$depression_status) || anyNA(test_raw$depression_status) ||
    any(!train_raw$depression_status %in% c(0L, 1L)) ||
    any(!test_raw$depression_status %in% c(0L, 1L))) {
  stop_now("Frozen depression_status must be complete and coded 0/1.")
}
if (anyNA(train_raw$depression_time) || anyNA(test_raw$depression_time) ||
    any(!is.finite(train_raw$depression_time)) ||
    any(!is.finite(test_raw$depression_time)) ||
    any(train_raw$depression_time <= 0) || any(test_raw$depression_time <= 0)) {
  stop_now("Frozen depression_time must be finite and strictly positive.")
}
if (length(intersect(train_raw$eid_audit, test_raw$eid_audit)) > 0L) {
  stop_now("Training and Test EIDs overlap.")
}

full_raw <- bind_rows(train_raw, test_raw)
if (anyDuplicated(full_raw$eid_audit) > 0L) stop_now("Full cohort EIDs are duplicated.")

cohort_list <- list(Full = full_raw, Training = train_raw, Test = test_raw)
cohort_qc <- bind_rows(lapply(names(cohort_list), function(s) {
  d <- cohort_list[[s]]
  data.frame(
    sample = s,
    participants_n = nrow(d),
    depression_events_n = sum(d$depression_status == 1L),
    non_events_n = sum(d$depression_status == 0L),
    stringsAsFactors = FALSE
  )
})) %>%
  left_join(EXPECTED_COUNTS, by = "sample", suffix = c("", "_expected")) %>%
  mutate(counts_match = participants_n == participants_n_expected &
           depression_events_n == depression_events_n_expected)

if (any(!cohort_qc$counts_match)) {
  stop_now("Frozen MAIN cohort/event counts do not match expected values.")
}

# -----------------------------------------------------------------------------
# 3. Align only the raw source columns required by the effective 82 components
# -----------------------------------------------------------------------------

message("[2/8] Aligning raw i0-i4 source columns to the derived dietary cohort ...")

direct_source_cols <- unlist(lapply(
  direct_map$source_field_id,
  function(fid) get_instance_columns(raw_data, fid)
), use.names = FALSE)
bread_amount_cols <- get_instance_columns(raw_data, bread_map$source_field_id[1])
bread_selector_cols <- paste0(
  "p", bread_map$pseudo_selector_field_id[1], "_i", INSTANCES
)
missing_selector_cols <- setdiff(bread_selector_cols, names(raw_data))
if (length(missing_selector_cols) > 0L) {
  stop_now("Missing final Bread roll selector columns: ",
           paste(missing_selector_cols, collapse = " | "))
}

needed_raw_cols <- unique(c("eid", direct_source_cols,
                            bread_amount_cols, bread_selector_cols))
raw_small <- raw_data[, needed_raw_cols, drop = FALSE]
raw_small$eid_audit <- normalize_id(raw_small$eid)
raw_idx <- match(food_data$eid_audit, raw_small$eid_audit)
if (anyNA(raw_idx)) {
  stop_now("Some derived-food respondents are absent from the original raw dietary data.")
}
raw_food <- raw_small[raw_idx, , drop = FALSE]
if (!identical(raw_food$eid_audit, food_data$eid_audit)) {
  stop_now("Raw/derived dietary EID order reconciliation failed.")
}

# -----------------------------------------------------------------------------
# 4. Reconstruct original scores and derive source-response status per person
# -----------------------------------------------------------------------------

message("[3/8] Reconstructing the 15 original scores and source-response states ...")

status_data <- data.frame(eid_audit = food_data$eid_audit,
                          stringsAsFactors = FALSE)
reconstruction_rows <- list()
exposure_qc_rows <- list()

for (g in seq_len(nrow(FOOD_SPECS))) {
  sp <- FOOD_SPECS[g, ]
  rows_g <- effective_map %>% filter(food_group == sp$food_group) %>% arrange(item_order)
  direct_g <- rows_g %>% filter(item_type == "original_field") %>% arrange(item_order)
  bread_g <- rows_g %>% filter(item_type == "white_bread_pseudo") %>% arrange(item_order)

  if (nrow(direct_g) == 0L) stop_now("No direct components for ", sp$food_group)

  direct_score <- rep(0, nrow(raw_food))
  direct_any_observed <- rep(FALSE, nrow(raw_food))

  for (j in seq_len(nrow(direct_g))) {
    row <- direct_g[j, ]
    x <- transform_field_block(
      raw_food,
      field_id = row$source_field_id,
      encoding_id = as.numeric(row$encoding_id),
      portion_grams = as.numeric(row$source_portion_grams)
    )
    direct_score <- direct_score + component_mean_original(x)
    direct_any_observed <- direct_any_observed | rowSums(!is.na(x)) > 0L
  }

  direct_all_missing <- !direct_any_observed
  bread_score <- rep(0, nrow(raw_food))
  reconstructed_score <- direct_score

  if (sp$food_group == "Refined grains") {
    if (nrow(direct_g) != 10L || nrow(bread_g) != 1L) {
      stop_now("Refined grains must have ten direct items and one final Bread roll component.")
    }
    amount_matrix <- transform_field_block(
      raw_food,
      field_id = bread_g$source_field_id[1],
      encoding_id = as.numeric(bread_g$encoding_id[1]),
      portion_grams = as.numeric(bread_g$source_portion_grams[1])
    )
    selector_matrix <- matrix(
      NA_character_, nrow = nrow(raw_food), ncol = N_INSTANCES,
      dimnames = list(NULL, INSTANCE_LABELS)
    )
    for (j in seq_len(N_INSTANCES)) {
      selector_matrix[, j] <- as.character(raw_food[[bread_selector_cols[j]]])
    }
    selected_flag <- !is.na(selector_matrix) & selector_matrix == "[1]"
    selected_amount <- matrix(
      NA_real_, nrow = nrow(raw_food), ncol = N_INSTANCES,
      dimnames = list(NULL, INSTANCE_LABELS)
    )
    selected_amount[selected_flag] <- amount_matrix[selected_flag]
    bread_score <- component_mean_original(selected_amount)
    reconstructed_score <- direct_score + bread_score
  }

  saved_score <- suppressWarnings(as.numeric(as.character(food_data[[sp$prefix]])))
  if (length(saved_score) != length(reconstructed_score) || anyNA(saved_score)) {
    stop_now("Saved derived score is missing or has the wrong length for ", sp$food_group)
  }
  delta <- reconstructed_score - saved_score
  mismatch <- !is.finite(delta) | abs(delta) > TOL
  reconstruction_rows[[g]] <- data.frame(
    group_order = sp$group_order,
    food_group = sp$food_group,
    prefix = sp$prefix,
    direct_items_n = nrow(direct_g),
    bread_roll_components_n = nrow(bread_g),
    participants_n = length(saved_score),
    reconstruction_mismatch_n = sum(mismatch),
    max_absolute_difference = if (length(delta)) max(abs(delta), na.rm = TRUE) else NA_real_,
    reconstruction_status = if (all(!mismatch)) "PASS" else "FAIL",
    stringsAsFactors = FALSE
  )
  if (any(mismatch)) {
    stop_now("Original Step_02_1_1 reconstruction mismatch for ",
             sp$food_group, ": ", sum(mismatch), " participant(s).")
  }

  if (sp$food_group == "Refined grains") {
    direct_positive <- direct_score > TOL
    direct_zero_observed <- !direct_all_missing & !direct_positive & direct_score >= -TOL
    status <- rep(NA_character_, length(saved_score))
    status[direct_positive] <- "DIRECT_ITEMS_POSITIVE"
    status[direct_all_missing & bread_score > TOL] <-
      "DIRECT_ITEMS_ALL_UNOBSERVED_BREAD_ROLL_POSITIVE"
    status[direct_all_missing & bread_score <= TOL] <-
      "DIRECT_ITEMS_ALL_UNOBSERVED_BREAD_ROLL_NO_POSITIVE"
    status[direct_zero_observed & bread_score > TOL] <-
      "DIRECT_ITEMS_OBSERVED_ZERO_BREAD_ROLL_POSITIVE"
    status[direct_zero_observed & bread_score <= TOL] <-
      "DIRECT_ITEMS_OBSERVED_ZERO_BREAD_ROLL_NO_POSITIVE"
    if (anyNA(status)) stop_now("Unclassified Refined-grains response state detected.")
    status_data[[paste0("status_", sp$prefix)]] <- status
    exposure_qc_rows[[g]] <- data.frame(
      group_order = sp$group_order,
      food_group = sp$food_group,
      all_direct_items_all_five_instances_missing_n = sum(direct_all_missing),
      direct_score_positive_n = sum(direct_positive),
      direct_observed_zero_n = sum(direct_zero_observed),
      bread_roll_positive_n = sum(bread_score > TOL),
      final_group_score_zero_n = sum(saved_score <= TOL),
      final_group_score_positive_n = sum(saved_score > TOL),
      category_count = length(unique(status)),
      stringsAsFactors = FALSE
    )
  } else {
    status <- ifelse(
      direct_all_missing & saved_score <= TOL,
      "ALL_SOURCE_FIELDS_UNOBSERVED",
      ifelse(saved_score > TOL, "OBSERVED_POSITIVE", "OBSERVED_ZERO")
    )
    if (any(direct_all_missing & saved_score > TOL)) {
      stop_now("Non-Refined-grains group has positive score despite all source fields missing: ",
               sp$food_group)
    }
    if (any(saved_score < -TOL)) stop_now("Negative derived food score: ", sp$food_group)
    status_data[[paste0("status_", sp$prefix)]] <- status
    exposure_qc_rows[[g]] <- data.frame(
      group_order = sp$group_order,
      food_group = sp$food_group,
      all_direct_items_all_five_instances_missing_n = sum(direct_all_missing),
      observed_zero_n = sum(status == "OBSERVED_ZERO"),
      observed_positive_n = sum(status == "OBSERVED_POSITIVE"),
      all_source_unobserved_n = sum(status == "ALL_SOURCE_FIELDS_UNOBSERVED"),
      category_count = length(unique(status)),
      stringsAsFactors = FALSE
    )
  }
}

# -----------------------------------------------------------------------------
# 5. Merge response states with frozen survival cohorts and create summaries
# -----------------------------------------------------------------------------

message("[4/8] Merging derived response states with frozen survival cohorts ...")

status_columns <- paste0("status_", FOOD_SPECS$prefix)
if (anyNA(status_data[, status_columns, drop = FALSE])) {
  stop_now("One or more participant-level response status values are missing.")
}
if (anyDuplicated(status_data$eid_audit) > 0L) stop_now("Response status data contain duplicate EIDs.")

prepare_cohort <- function(d, sample_name) {
  keep_vars <- unique(c(
    "eid_audit", "depression_time", "depression_status", MODEL3_COVARIATES
  ))
  missing <- setdiff(keep_vars, names(d))
  if (length(missing) > 0L) {
    stop_now(sample_name, " cohort lacks required variables: ", paste(missing, collapse = ", "))
  }
  out <- d[, keep_vars, drop = FALSE]
  out <- out %>% left_join(status_data, by = "eid_audit")
  if (nrow(out) != nrow(d) || anyNA(out[, status_columns, drop = FALSE])) {
    stop_now(sample_name, " response-status merge changed row count or created missing statuses.")
  }
  out$sample <- sample_name
  out
}

analysis_cohorts <- list(
  Full = prepare_cohort(full_raw, "Full"),
  Training = prepare_cohort(train_raw, "Training"),
  Test = prepare_cohort(test_raw, "Test")
)

# Category order and reference definitions are fixed before model fitting.
category_specs <- list()
for (sp in seq_len(nrow(FOOD_SPECS))) {
  prefix <- FOOD_SPECS$prefix[sp]
  if (prefix == "refined_grains") {
    category_specs[[prefix]] <- list(
      reference = "DIRECT_ITEMS_POSITIVE",
      levels = c(
        "DIRECT_ITEMS_POSITIVE",
        "DIRECT_ITEMS_ALL_UNOBSERVED_BREAD_ROLL_POSITIVE",
        "DIRECT_ITEMS_ALL_UNOBSERVED_BREAD_ROLL_NO_POSITIVE",
        "DIRECT_ITEMS_OBSERVED_ZERO_BREAD_ROLL_POSITIVE",
        "DIRECT_ITEMS_OBSERVED_ZERO_BREAD_ROLL_NO_POSITIVE"
      )
    )
  } else {
    category_specs[[prefix]] <- list(
      reference = "OBSERVED_POSITIVE",
      levels = c(
        "OBSERVED_POSITIVE",
        "ALL_SOURCE_FIELDS_UNOBSERVED",
        "OBSERVED_ZERO"
      )
    )
  }
}

summarise_exposure_distribution <- function(d, sample_name, use_model_complete_case = FALSE) {
  out <- list()
  k <- 0L
  for (sp in seq_len(nrow(FOOD_SPECS))) {
    prefix <- FOOD_SPECS$prefix[sp]
    exp_var <- paste0("response_", prefix)
    status_var <- paste0("status_", prefix)
    spec <- category_specs[[prefix]]
    x <- d
    if (use_model_complete_case) {
      need <- c("depression_time", "depression_status", MODEL3_COVARIATES, status_var)
      x <- x[complete.cases(x[, need, drop = FALSE]), , drop = FALSE]
    }
    x[[exp_var]] <- factor(as.character(x[[status_var]]), levels = spec$levels)
    x[[exp_var]] <- droplevels(x[[exp_var]])
    tab <- x %>%
      group_by(.data[[exp_var]]) %>%
      summarise(
        participants_n = n(),
        depression_events_n = sum(depression_status == 1L),
        non_events_n = sum(depression_status == 0L),
        event_rate_percent = calculate_event_rate(depression_events_n, non_events_n),
        .groups = "drop"
      )
    names(tab)[1] <- "exposure_category"
    tab$sample <- sample_name
    tab$group_order <- FOOD_SPECS$group_order[sp]
    tab$food_group <- FOOD_SPECS$food_group[sp]
    tab$reference_category <- spec$reference
    tab$model_complete_case <- use_model_complete_case
    k <- k + 1L
    out[[k]] <- tab
  }
  bind_rows(out) %>%
    select(sample, group_order, food_group, model_complete_case,
           reference_category, exposure_category, everything())
}

exposure_distribution <- bind_rows(lapply(names(analysis_cohorts), function(s) {
  summarise_exposure_distribution(analysis_cohorts[[s]], s, FALSE)
}))

# -----------------------------------------------------------------------------
# 6. Fit adjusted Cox models: Training primary, Test validation, Full support
# -----------------------------------------------------------------------------

message("[5/8] Fitting Model 3 Cox sensitivity models (15 groups x 3 cohorts) ...")

capture_cox_fit <- function(formula, data, tag) {
  warning_text <- character(0)
  fit <- withCallingHandlers(
    tryCatch(
      survival::coxph(
        formula,
        data = data,
        ties = "efron",
        x = TRUE,
        model = TRUE,
        control = survival::coxph.control(iter.max = 50, eps = 1e-09)
      ),
      error = function(e) e
    ),
    warning = function(w) {
      warning_text <<- c(warning_text, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, warnings = unique(warning_text), tag = tag)
}

extract_global_lrt <- function(null_fit, full_fit) {
  ll0 <- tryCatch(stats::logLik(null_fit), error = function(e) NULL)
  ll1 <- tryCatch(stats::logLik(full_fit), error = function(e) NULL)
  if (is.null(ll0) || is.null(ll1)) {
    return(list(chisq = NA_real_, df = NA_real_, p = NA_real_, status = "LOG_LIK_FAILED"))
  }
  chisq <- 2 * (as.numeric(ll1) - as.numeric(ll0))
  df0 <- attr(ll0, "df")
  df1 <- attr(ll1, "df")
  df <- as.numeric(df1) - as.numeric(df0)
  if (!is.finite(chisq) || !is.finite(df) || df <= 0 || chisq < -1e-6) {
    return(list(chisq = chisq, df = df, p = NA_real_, status = "LRT_NOT_ESTIMABLE"))
  }
  chisq <- max(0, chisq)
  list(chisq = chisq, df = df,
       p = stats::pchisq(chisq, df = df, lower.tail = FALSE),
       status = "OK")
}

extract_coefficient_table <- function(fit, exposure_var, sample_name,
                                      group_order, food_group, reference_category,
                                      model_n, model_events) {
  sm <- summary(fit)
  cm <- sm$coefficients
  if (is.null(cm) || nrow(cm) == 0L) return(data.frame())
  terms <- rownames(cm)
  idx <- startsWith(terms, exposure_var)
  if (!any(idx)) return(data.frame())
  selected <- cm[idx, , drop = FALSE]
  out <- data.frame(
    sample = sample_name,
    group_order = group_order,
    food_group = food_group,
    exposure_term = rownames(selected),
    exposure_category = substring(rownames(selected), nchar(exposure_var) + 1L),
    reference_category = reference_category,
    beta = as.numeric(selected[, "coef"]),
    standard_error = as.numeric(selected[, "se(coef)"]),
    HR = exp(as.numeric(selected[, "coef"])),
    CI_lower = exp(as.numeric(selected[, "coef"]) - 1.96 * as.numeric(selected[, "se(coef)"])),
    CI_upper = exp(as.numeric(selected[, "coef"]) + 1.96 * as.numeric(selected[, "se(coef)"])),
    p_wald = as.numeric(selected[, "Pr(>|z|)"]),
    model_n = model_n,
    model_events = model_events,
    stringsAsFactors = FALSE
  )
  out
}

extract_ph_rows <- function(fit, exposure_var, sample_name, food_group) {
  z <- tryCatch(survival::cox.zph(fit, transform = "km"), error = function(e) e)
  if (inherits(z, "error")) {
    return(data.frame(
      sample = sample_name, food_group = food_group,
      term = c(exposure_var, "GLOBAL"), chisq = NA_real_, df = NA_real_,
      p = NA_real_, ph_status = paste0("FAILED: ", conditionMessage(z)),
      stringsAsFactors = FALSE
    ))
  }
  tab <- as.data.frame(z$table)
  tab$term <- rownames(z$table)
  rownames(tab) <- NULL
  names(tab)[names(tab) == "chisq"] <- "chisq"
  names(tab)[names(tab) == "df"] <- "df"
  names(tab)[names(tab) == "p"] <- "p"
  tab <- tab %>% filter(term == exposure_var | term == "GLOBAL")
  if (nrow(tab) == 0L) {
    return(data.frame(
      sample = sample_name, food_group = food_group,
      term = c(exposure_var, "GLOBAL"), chisq = NA_real_, df = NA_real_,
      p = NA_real_, ph_status = "TERM_NOT_RETURNED",
      stringsAsFactors = FALSE
    ))
  }
  tab$sample <- sample_name
  tab$food_group <- food_group
  tab$ph_status <- "OK"
  tab %>% select(sample, food_group, term, chisq, df, p, ph_status)
}

model_result_rows <- list()
coefficient_rows <- list()
ph_rows <- list()
warning_rows <- list()
model_complete_distribution_rows <- list()
model_objects_summary <- list()
model_k <- 0L
coef_k <- 0L
ph_k <- 0L
warn_k <- 0L

for (sample_name in c("Training", "Test", "Full")) {
  dat_sample <- analysis_cohorts[[sample_name]]

  # Every response-state variable is complete by construction, so the Model 3
  # complete-case sample is identical across the 15 exposure models. Fit the
  # common covariate-only null model once per cohort and reuse it for all 15 LRTs.
  base_need <- c("depression_time", "depression_status", MODEL3_COVARIATES)
  base_keep <- stats::complete.cases(dat_sample[, base_need, drop = FALSE])
  base_model_data <- dat_sample[base_keep, , drop = FALSE]
  base_model_n <- nrow(base_model_data)
  base_model_events <- if (base_model_n > 0L) {
    sum(base_model_data$depression_status == 1L)
  } else 0L

  null_formula_common <- stats::as.formula(paste(
    "survival::Surv(depression_time, depression_status) ~",
    paste(MODEL3_COVARIATES, collapse = " + ")
  ))
  null_cap_common <- NULL
  if (base_model_n >= MIN_MODEL_N && base_model_events >= MIN_MODEL_EVENTS) {
    null_cap_common <- capture_cox_fit(
      null_formula_common, base_model_data,
      paste(sample_name, "MODEL3_NULL_COMMON", sep = "__")
    )
  }

  for (g in seq_len(nrow(FOOD_SPECS))) {
    sp <- FOOD_SPECS[g, ]
    prefix <- sp$prefix
    status_var <- paste0("status_", prefix)
    exposure_var <- paste0("response_", prefix)
    spec <- category_specs[[prefix]]

    d_model <- base_model_data
    d_model[[exposure_var]] <- factor(
      as.character(d_model[[status_var]]), levels = spec$levels
    )
    d_model[[exposure_var]] <- droplevels(d_model[[exposure_var]])

    # Model-sample category counts/events are exported even if a model is not estimable.
    if (nrow(d_model) > 0L) {
      cat_tab <- d_model %>%
        group_by(.data[[exposure_var]]) %>%
        summarise(
          participants_n = n(),
          depression_events_n = sum(depression_status == 1L),
          non_events_n = sum(depression_status == 0L),
          event_rate_percent = calculate_event_rate(depression_events_n, non_events_n),
          .groups = "drop"
        )
      names(cat_tab)[1] <- "exposure_category"
      cat_tab$sample <- sample_name
      cat_tab$group_order <- sp$group_order
      cat_tab$food_group <- sp$food_group
      cat_tab$reference_category <- spec$reference
      model_complete_distribution_rows[[length(model_complete_distribution_rows) + 1L]] <- cat_tab
    }

    model_n <- nrow(d_model)
    model_events <- if (model_n > 0L) sum(d_model$depression_status == 1L) else 0L
    n_categories <- if (model_n > 0L) nlevels(d_model[[exposure_var]]) else 0L
    reference_present <- model_n > 0L && spec$reference %in% as.character(d_model[[exposure_var]])

    fit_status <- "NOT_FITTED"
    global_chisq <- NA_real_
    global_df <- NA_real_
    global_p <- NA_real_
    lrt_status <- NA_character_
    ph_exposure_p <- NA_real_
    ph_global_p <- NA_real_
    warnings_text <- character(0)
    fit_full <- NULL

    if (model_n < MIN_MODEL_N || model_events < MIN_MODEL_EVENTS) {
      fit_status <- "INSUFFICIENT_MODEL_N_OR_EVENTS"
    } else if (n_categories < 2L || !reference_present) {
      fit_status <- "NOT_ESTIMABLE_CATEGORY_OR_REFERENCE"
    } else {
      full_formula <- stats::as.formula(paste(
        "survival::Surv(depression_time, depression_status) ~",
        exposure_var, "+", paste(MODEL3_COVARIATES, collapse = " + ")
      ))

      full_cap <- capture_cox_fit(
        full_formula, d_model,
        paste(sample_name, prefix, "FULL", sep = "__")
      )
      warnings_text <- unique(c(
        if (!is.null(null_cap_common)) null_cap_common$warnings else character(0),
        full_cap$warnings
      ))

      if (is.null(null_cap_common) || inherits(null_cap_common$fit, "error") ||
          inherits(full_cap$fit, "error")) {
        fit_status <- "COX_FIT_ERROR"
        err_msg <- c(
          if (is.null(null_cap_common)) "Common Model 3 null model was not fitted",
          if (!is.null(null_cap_common) && inherits(null_cap_common$fit, "error")) conditionMessage(null_cap_common$fit),
          if (inherits(full_cap$fit, "error")) conditionMessage(full_cap$fit)
        )
        warnings_text <- unique(c(warnings_text, paste("ERROR:", err_msg)))
      } else {
        fit_null <- null_cap_common$fit
        fit_full <- full_cap$fit
        lrt <- extract_global_lrt(fit_null, fit_full)
        global_chisq <- lrt$chisq
        global_df <- lrt$df
        global_p <- lrt$p
        lrt_status <- lrt$status
        fit_status <- if (lrt$status == "OK") "FITTED" else lrt$status

        if (fit_status == "FITTED") {
          coef_tab <- extract_coefficient_table(
            fit_full, exposure_var, sample_name,
            sp$group_order, sp$food_group, spec$reference,
            model_n, model_events
          )
          if (nrow(coef_tab) > 0L) {
            coef_k <- coef_k + 1L
            coefficient_rows[[coef_k]] <- coef_tab
          }
          ph_tab <- extract_ph_rows(fit_full, exposure_var,
                                    sample_name, sp$food_group)
          ph_k <- ph_k + 1L
          ph_rows[[ph_k]] <- ph_tab
          exp_ph <- ph_tab %>% filter(term == exposure_var)
          glob_ph <- ph_tab %>% filter(term == "GLOBAL")
          if (nrow(exp_ph) > 0L) ph_exposure_p <- exp_ph$p[1]
          if (nrow(glob_ph) > 0L) ph_global_p <- glob_ph$p[1]
        }
      }
      if (length(warnings_text) > 0L) {
        warn_k <- warn_k + 1L
        warning_rows[[warn_k]] <- data.frame(
          sample = sample_name, group_order = sp$group_order,
          food_group = sp$food_group,
          warnings = paste(warnings_text, collapse = " | "),
          stringsAsFactors = FALSE
        )
      }
    }

    model_k <- model_k + 1L
    model_result_rows[[model_k]] <- data.frame(
      sample = sample_name,
      analysis_role = ifelse(sample_name == "Training", "PRIMARY", ifelse(sample_name == "Test", "HELD_OUT_VALIDATION", "SUPPLEMENTARY_FULL")),
      group_order = sp$group_order,
      food_group = sp$food_group,
      exposure_variable = exposure_var,
      reference_category = spec$reference,
      model_n = model_n,
      model_events = model_events,
      model_non_events = model_n - model_events,
      exposure_categories_n = n_categories,
      global_LRT_chisq = global_chisq,
      global_LRT_df = global_df,
      global_LRT_p = global_p,
      exposure_PH_p = ph_exposure_p,
      global_PH_p = ph_global_p,
      model_fit_status = fit_status,
      lrt_status = lrt_status,
      stringsAsFactors = FALSE
    )
  }
}

cox_global_results <- bind_rows(model_result_rows)
cox_coefficients <- bind_rows(coefficient_rows)
cox_ph_diagnostics <- bind_rows(ph_rows)
cox_warnings <- bind_rows(warning_rows)
if (ncol(cox_warnings) == 0L) {
  cox_warnings <- data.frame(
    sample = character(0), group_order = integer(0),
    food_group = character(0), warnings = character(0),
    stringsAsFactors = FALSE
  )
}
model_complete_distribution <- bind_rows(model_complete_distribution_rows)

# -----------------------------------------------------------------------------
# 7. Primary 15-test Training FDR family and forest plot
# -----------------------------------------------------------------------------

message("[6/8] Applying BH-FDR to the 15 prespecified Training global tests ...")

training_fdr <- cox_global_results %>%
  filter(sample == "Training") %>%
  arrange(group_order) %>%
  mutate(
    primary_test_family = "15 final RWDID food-group response-pattern global LRTs",
    BH_q_value = stats::p.adjust(global_LRT_p, method = "BH"),
    FDR_significant_0_05 = !is.na(BH_q_value) & BH_q_value < 0.05
  )

if (nrow(training_fdr) != 15L || anyDuplicated(training_fdr$food_group) > 0L) {
  stop_now("Training primary FDR family must contain exactly 15 unique food groups.")
}

forest_data <- cox_coefficients %>%
  filter(sample == "Training", is.finite(HR), is.finite(CI_lower),
         is.finite(CI_upper), HR > 0, CI_lower > 0, CI_upper > 0) %>%
  mutate(
    contrast_label = paste0(food_group, " | ", exposure_category, " vs ", reference_category),
    contrast_label = factor(contrast_label, levels = rev(unique(contrast_label)))
  )

if (nrow(forest_data) > 0L) {
  p_forest <- ggplot(forest_data, aes(x = HR, y = contrast_label)) +
    geom_vline(xintercept = 1, linetype = 2, linewidth = 0.45) +
    geom_errorbar(aes(xmin = CI_lower, xmax = CI_upper),
                  width = 0.18, orientation = "y", linewidth = 0.55) +
    geom_point(size = 2.1) +
    scale_x_log10() +
    labs(
      title = "Response-pattern Cox sensitivity analysis",
      subtitle = "Training cohort; Model 3 adjusted; reference categories shown in labels",
      x = "Hazard ratio (log scale)", y = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(axis.text.y = element_text(size = 8),
          plot.title = element_text(face = "bold"))
  ggsave(file.path(OUT_DIR, "Figure_Step_03_2_9_training_cox_forestplot.pdf"),
         p_forest, width = 11, height = max(7, 0.34 * nrow(forest_data) + 2.5))
  ggsave(file.path(OUT_DIR, "Figure_Step_03_2_9_training_cox_forestplot.png"),
         p_forest, width = 11, height = max(7, 0.34 * nrow(forest_data) + 2.5),
         dpi = 400)
}

# -----------------------------------------------------------------------------
# 8. QC, outputs, and run report
# -----------------------------------------------------------------------------

message("[7/8] Writing aggregate outputs and final QC ...")

reconstruction_summary <- bind_rows(reconstruction_rows)
exposure_classification_qc <- bind_rows(exposure_qc_rows)

model3_qc <- data.frame(
  covariate_n = length(MODEL3_COVARIATES),
  covariates = paste(MODEL3_COVARIATES, collapse = " | "),
  all_present_training = all(MODEL3_COVARIATES %in% names(train_raw)),
  all_present_test = all(MODEL3_COVARIATES %in% names(test_raw)),
  assessment_centre_added = "assessment_centre" %in% MODEL3_COVARIATES,
  stringsAsFactors = FALSE
)

# Verify that the response states partition every frozen cohort for every group.
partition_qc <- exposure_distribution %>%
  group_by(sample, food_group) %>%
  summarise(participants_n = sum(participants_n), .groups = "drop") %>%
  left_join(
    cohort_qc %>% select(sample, participants_n_expected),
    by = "sample"
  ) %>%
  mutate(partition_matches_cohort = participants_n == participants_n_expected)

qc_summary <- data.frame(
  check = c(
    "Validated Step_03_2_7 85-row mapping loaded",
    "Effective mapping equals 82 components",
    "Direct Field-ID components equal 81",
    "Only pseudo-component is final Bread roll p101160 selected by p20094",
    "All required source i0-i4 columns available",
    "All 15 original Step_02_1_1 group scores reconstructed within tolerance",
    "Frozen Full / Training / Test N and event counts match",
    "Exact 21 Model 3 covariates available in Training and Test",
    "No assessment_centre or additional covariates added to Model 3",
    "All 15 exposure states classified without missing values",
    "All 15 exposure-state distributions partition each frozen cohort",
    "Training primary FDR family contains exactly 15 global tests",
    "No participant EID-level output exported"
  ),
  result = c(
    ifelse(nrow(mapping_all) == 85L, "PASS", "FAIL"),
    ifelse(nrow(effective_map) == 82L, "PASS", "FAIL"),
    ifelse(nrow(direct_map) == 81L, "PASS", "FAIL"),
    ifelse(nrow(bread_map) == 1L && bread_map$source_field_id[1] == "101160" &&
             as.character(bread_map$pseudo_selector_field_id[1]) == "20094", "PASS", "FAIL"),
    ifelse(length(setdiff(needed_raw_cols, names(raw_data))) == 0L, "PASS", "FAIL"),
    ifelse(sum(reconstruction_summary$reconstruction_mismatch_n) == 0L, "PASS", "FAIL"),
    ifelse(all(cohort_qc$counts_match), "PASS", "FAIL"),
    ifelse(model3_qc$covariate_n == 21L && model3_qc$all_present_training && model3_qc$all_present_test, "PASS", "FAIL"),
    ifelse(!model3_qc$assessment_centre_added, "PASS", "FAIL"),
    ifelse(!anyNA(status_data[, status_columns, drop = FALSE]), "PASS", "FAIL"),
    ifelse(all(partition_qc$partition_matches_cohort), "PASS", "FAIL"),
    ifelse(nrow(training_fdr) == 15L, "PASS", "FAIL"),
    "PASS"
  ),
  stringsAsFactors = FALSE
)

if (any(qc_summary$result != "PASS")) {
  write_csv_safe(qc_summary, "12_Step_03_2_9_qc_summary.csv")
  stop_now("One or more Step_03_2_9 QC checks failed. See 12_Step_03_2_9_qc_summary.csv.")
}

write_csv_safe(cohort_qc, "01_frozen_cohort_event_reconciliation.csv")
write_csv_safe(exposure_distribution, "02_response_status_distribution_by_cohort.csv")
write_csv_safe(model_complete_distribution, "03_model_complete_case_category_event_distribution.csv")
write_csv_safe(cox_global_results, "04_cox_global_model_results_full_training_test.csv")
write_csv_safe(cox_coefficients, "05_cox_category_specific_HR_results.csv")
write_csv_safe(training_fdr, "06_training_primary_15_test_BH_FDR.csv")
write_csv_safe(cox_ph_diagnostics, "07_cox_proportional_hazards_diagnostics.csv")
write_csv_safe(cox_warnings, "08_cox_model_warnings.csv")
write_csv_safe(reconstruction_summary, "09_original_15_group_reconstruction_QC.csv")
write_csv_safe(exposure_classification_qc, "10_exposure_classification_QC.csv")
write_csv_safe(model3_qc, "11_frozen_model3_specification_QC.csv")
write_csv_safe(qc_summary, "12_Step_03_2_9_qc_summary.csv")
write_csv_safe(partition_qc, "13_exposure_category_partition_QC.csv")

model_specification <- data.frame(
  model = "Model 3 adjusted conventional Cox proportional hazards model",
  formula = paste(
    "Surv(depression_time, depression_status) ~ response_status +",
    paste(MODEL3_COVARIATES, collapse = " + ")
  ),
  covariate_n = length(MODEL3_COVARIATES),
  ties = "Efron",
  Training_role = "Primary inferential cohort",
  Test_role = "Held-out validation cohort; independently refitted sensitivity estimate",
  Full_role = "Supplementary combined-cohort estimate",
  primary_FDR = "BH across 15 Training global exposure LRTs",
  stringsAsFactors = FALSE
)
write_csv_safe(model_specification, "14_model_specification.csv")

report_lines <- c(
  "Step_03_2_9 final15 response-pattern Cox sensitivity analysis V1.0.1",
  "====================================================================",
  paste0("Full N/events: ", nrow(full_raw), "/", sum(full_raw$depression_status == 1L)),
  paste0("Training N/events: ", nrow(train_raw), "/", sum(train_raw$depression_status == 1L)),
  paste0("Test N/events: ", nrow(test_raw), "/", sum(test_raw$depression_status == 1L)),
  paste0("Effective source components: ", nrow(effective_map), " (81 direct + final Bread roll)"),
  paste0("Model 3 covariates: ", length(MODEL3_COVARIATES)),
  "Cox model: conventional Cox proportional hazards regression, Efron ties.",
  "Primary inferential cohort: Training. Test is held-out validation. Full is supplementary.",
  "Primary multiplicity family: 15 Training global likelihood-ratio tests; BH adjustment.",
  "No assessment_centre frailty or additional covariates were added.",
  "No original RWDID score, quintile, category, beta weight, diet_score, cohort, or prior Cox model was changed.",
  "ALL_SOURCE_FIELDS_UNOBSERVED is an operational raw-source response state, not proof of true non-consumption.",
  "Refined grains uses ten direct items plus the final Bread roll pseudo-component p101160 selected by p20094.",
  "No participant EID-level data were exported.",
  "Model-fit warnings and PH diagnostics must be reviewed before interpreting estimates."
)
writeLines(report_lines, file.path(OUT_DIR, "15_Step_03_2_9_run_report.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))

cat("\n============================================================\n")
cat("Step_03_2_9 final15 response-pattern Cox sensitivity analysis V1.0.1 completed\n")
cat("Full N/events: ", nrow(full_raw), "/", sum(full_raw$depression_status == 1L), "\n", sep = "")
cat("Training N/events: ", nrow(train_raw), "/", sum(train_raw$depression_status == 1L), "\n", sep = "")
cat("Test N/events: ", nrow(test_raw), "/", sum(test_raw$depression_status == 1L), "\n", sep = "")
cat("Original reconstruction mismatches: ", sum(reconstruction_summary$reconstruction_mismatch_n), "\n", sep = "")
cat("Model 3 covariates: ", length(MODEL3_COVARIATES), "\n", sep = "")
cat("Training global tests: ", nrow(training_fdr), "\n", sep = "")
cat("Training models fitted: ", sum(cox_global_results$sample == "Training" & cox_global_results$model_fit_status == "FITTED"), "/15\n", sep = "")
cat("Test models fitted: ", sum(cox_global_results$sample == "Test" & cox_global_results$model_fit_status == "FITTED"), "/15\n", sep = "")
cat("Full models fitted: ", sum(cox_global_results$sample == "Full" & cox_global_results$model_fit_status == "FITTED"), "/15\n", sep = "")
cat("QC: all PASS\n")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("============================================================\n")
