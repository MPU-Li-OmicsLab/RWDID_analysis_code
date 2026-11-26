# =============================================================================
# Step_03_2_8 final15 instance-level response pattern and mean-denominator audit
# V1.0.1 (FULL CORRECTED VERSION)
#
# PURPOSE
#   1. Audit the five original dietary instances (i0-i4) for the 82 effective
#      Step_02_1_1 components belonging to the final 15 RWDID food groups.
#   2. Describe observed / missing / zero / positive response patterns by
#      component, instance, participant, and frozen analysis cohort.
#   3. Reproduce the exact original available-instance rowMeans calculation.
#   4. Compare it with a clearly labelled hypothetical fixed-five-slot
#      missing-as-zero diagnostic. This is NOT assumed to be the correct
#      denominator and is NOT used to replace the primary RWDID exposure.
#   5. Audit within-group, within-instance response patterns and the final
#      Bread roll selector logic used by the confirmed Step_02_1_1 script.
#   6. Confirm that the reconstructed original 15 group totals match the
#      saved Step_02_1_1 variables and frozen MAIN cohorts.
#   7. Correct the V1.0 05a response-overview aggregation bug and reconcile
#      the overview against the underlying 03 observed-instance count table.
#   8. Add participant-aggregated Refined-grains crosswalks between the ten
#      direct items and the final Bread roll pseudo-component, without
#      exporting participant-level EIDs.
#
# STRICT SCOPE
#   - Only the final 15 RWDID components and the 85-row original-table subset
#     already validated in Step_03_2_7 are used.
#   - Effective score components are exactly 81 direct Field IDs plus the
#     final Bread roll pseudo-component (source p101160 selected by p20094).
#   - The three overwritten white-bread pseudo-rows are not treated as
#     effective score components.
#   - The five source instances i0-i4 are inspected directly.
#   - p20094 is used ONLY to reproduce the final Bread roll pseudo-component
#     exactly as in Step_02_1_1. It is not a new dietary exposure.
#   - No other selector, Gate, questionnaire-completion, or external dietary
#     variables are used.
#   - The fixed-five-slot diagnostic is purely arithmetic:
#       sum(observed transformed values) / 5
#     and therefore treats missing slots as zero. It is NOT claimed to be a
#     valid alternative intake estimate because the source fields alone do
#     not establish why an instance cell is missing.
#   - No reclassification, quintile recalculation, beta-weight estimation,
#     diet_score recalculation, cohort modification, or Cox refitting.
#   - No participant EID-level output is written.
#   - This remains a read-only measurement audit. No Cox model is fitted here.
#
# INPUTS (run from the UKB project root)
#   ./data/ukb_data_dietary_org.RData
#   ./data/ukb_data_food_group.RData
#   ./results/Step_03/Step_03_2_7_final15_original_table_item_level_portion_audit_v1_0/
#       02_attachment_85_item_mapping_and_metadata_validation.csv
#   ./results/Step_03/ukb_70_30_split/main/ukb_depression_training_cohort.rds
#   ./results/Step_03/ukb_70_30_split/main/ukb_depression_test_cohort.rds
#
# OUTPUT
#   ./results/Step_03/Step_03_2_8_final15_instance_level_response_pattern_mean_denominator_audit_v1_0_1/
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
})

options(stringsAsFactors = FALSE, scipen = 999)

# -----------------------------------------------------------------------------
# 0. Paths and frozen constants
# -----------------------------------------------------------------------------

RAW_RDATA <- "./data/ukb_data_dietary_org.RData"
FOOD_GROUP_RDATA <- "./data/ukb_data_food_group.RData"

PREVIOUS_STEP_DIR <- paste0(
  "./results/Step_03/",
  "Step_03_2_7"
)
MAPPING_FILE <- file.path(
  PREVIOUS_STEP_DIR,
  "02_attachment_85_item_mapping_and_metadata_validation.csv"
)

SPLIT_MAIN_DIR <- "./results/Step_03/ukb_70_30_split/main"
TRAIN_RDS <- file.path(SPLIT_MAIN_DIR, "ukb_depression_training_cohort.rds")
TEST_RDS <- file.path(SPLIT_MAIN_DIR, "ukb_depression_test_cohort.rds")

OUT_DIR <- paste0(
  "./results/Step_03/",
  "Step_03_2_8"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

INSTANCES <- 0:4
INSTANCE_LABELS <- paste0("i", INSTANCES)
N_INSTANCES <- length(INSTANCES)
TOL <- 1e-8

EXPECTED_COUNTS <- data.frame(
  sample = c("Full", "Training", "Test"),
  participants_n = c(109397L, 76578L, 32819L),
  depression_events_n = c(2997L, 2122L, 875L),
  stringsAsFactors = FALSE
)

food_specs <- data.frame(
  order = seq_len(15L),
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
    examples <- unique(as.character(x[bad]))
    stop_now(
      "Non-numeric values in raw dietary column ", column_name,
      ". Examples: ", paste(utils::head(examples, 10L), collapse = " | ")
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

  all_prefix <- names(data)[startsWith(names(data), paste0("p", field_id))]
  unexpected <- setdiff(all_prefix, expected)
  if (length(unexpected) > 0L) {
    stop_now(
      "Unexpected raw columns beginning with p", field_id, ": ",
      paste(unexpected, collapse = " | ")
    )
  }
  expected
}

get_selector_columns <- function(data, field_id) {
  expected <- paste0("p", field_id, "_i", INSTANCES)
  missing <- setdiff(expected, names(data))
  if (length(missing) > 0L) {
    stop_now(
      "Missing final Bread roll selector columns: ",
      paste(missing, collapse = " | ")
    )
  }
  expected
}

transform_field_block <- function(raw_data, field_id, encoding_id, portion_grams) {
  cols <- get_instance_columns(raw_data, field_id)
  raw_block <- raw_data[, cols, drop = FALSE]

  transformed <- matrix(
    NA_real_,
    nrow = nrow(raw_data),
    ncol = N_INSTANCES,
    dimnames = list(NULL, INSTANCE_LABELS)
  )

  for (j in seq_len(N_INSTANCES)) {
    col <- cols[j]
    x <- as_numeric_checked(raw_block[[col]], col)

    # Exact recoding used in the confirmed Step_02_1_1 script.
    if (!(encoding_id %in% c(0, 80))) {
      x[x == 444] <- 0.25
      x[x == 555] <- 0.5
      x[x == 200] <- 2
      x[x == 300] <- 3
      x[x == 400] <- 4
      x[x == 500] <- 5
      x[x == 600] <- 6
    } else if (encoding_id == 0) {
      if (length(portion_grams) != 1L ||
          is.na(portion_grams) ||
          !is.finite(portion_grams) ||
          portion_grams <= 0) {
        stop_now(
          "Invalid first-distinct portion_grams for encoding_id 0, Field ID ",
          field_id
        )
      }
      x <- x / portion_grams
    }
    # encoding_id == 80 is intentionally unchanged, as in Step_02_1_1.

    transformed[, j] <- x
  }

  transformed
}

component_mean_original <- function(x) {
  z <- rowMeans(x, na.rm = TRUE)
  z[is.na(z)] <- 0
  z
}

# Hypothetical diagnostic only: all five instance slots form the denominator.
# Missing slots are treated as zero; this is not asserted to be the correct
# intake estimate when the reason for a missing cell is unknown.
component_mean_fixed5 <- function(x) {
  rowSums(x, na.rm = TRUE) / N_INSTANCES
}

make_direct_state_matrix <- function(x) {
  out <- matrix("M", nrow = nrow(x), ncol = ncol(x))
  observed <- !is.na(x)
  out[observed & x == 0] <- "Z"
  out[observed & x > 0] <- "P"
  out[observed & x < 0] <- "X"
  colnames(out) <- INSTANCE_LABELS
  out
}

pattern_from_matrix <- function(x) {
  apply(x, 1L, paste0, collapse = "")
}

calculate_event_rate <- function(events, non_events) {
  den <- events + non_events
  ifelse(den > 0, 100 * events / den, NA_real_)
}

mean_or_na <- function(x) {
  if (length(x) == 0L || all(is.na(x))) return(NA_real_)
  mean(x, na.rm = TRUE)
}

median_or_na <- function(x) {
  if (length(x) == 0L || all(is.na(x))) return(NA_real_)
  median(x, na.rm = TRUE)
}

cor_or_na <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L) return(NA_real_)
  if (stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) return(NA_real_)
  stats::cor(x[ok], y[ok])
}

compare_numeric <- function(a, b, tolerance = TOL) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  (is.na(a) & is.na(b)) |
    (!is.na(a) & !is.na(b) & abs(a - b) <= tolerance)
}

write_tsv_console <- function(x) {
  utils::write.table(
    as.data.frame(x),
    file = "",
    sep = "\t",
    row.names = FALSE,
    col.names = TRUE,
    quote = FALSE,
    na = "NA"
  )
}

# Summarise a categorical vector aligned to food_data rows in each frozen cohort.
summarise_status_by_sample <- function(status_vec, status_name,
                                       cohort_list, index_list) {
  out <- list()
  k <- 0L

  for (sample_name in names(cohort_list)) {
    cohort <- cohort_list[[sample_name]]
    idx <- index_list[[sample_name]]

    d <- data.frame(
      response_status = as.character(status_vec[idx]),
      depression_status = cohort$depression_status,
      stringsAsFactors = FALSE
    )
    d$response_status[is.na(d$response_status)] <- "UNCLASSIFIED"

    tab <- d %>%
      group_by(response_status) %>%
      summarise(
        participants_n = n(),
        depression_events_n = sum(depression_status == 1, na.rm = TRUE),
        non_events_n = sum(depression_status == 0, na.rm = TRUE),
        outcome_missing_n = sum(is.na(depression_status)),
        event_rate_percent = calculate_event_rate(
          depression_events_n, non_events_n
        ),
        .groups = "drop"
      )

    names(tab)[names(tab) == "response_status"] <- status_name
    tab$sample <- sample_name
    k <- k + 1L
    out[[k]] <- tab
  }

  bind_rows(out) %>%
    select(sample, all_of(status_name), everything())
}

# Summarise a numeric observed-instance count (0..5) with event counts.
summarise_count_by_sample <- function(count_vec, count_name,
                                      cohort_list, index_list) {
  out <- list()
  k <- 0L

  for (sample_name in names(cohort_list)) {
    cohort <- cohort_list[[sample_name]]
    idx <- index_list[[sample_name]]

    d <- data.frame(
      observed_instance_n = as.integer(count_vec[idx]),
      depression_status = cohort$depression_status
    )

    tab <- d %>%
      group_by(observed_instance_n) %>%
      summarise(
        participants_n = n(),
        depression_events_n = sum(depression_status == 1, na.rm = TRUE),
        non_events_n = sum(depression_status == 0, na.rm = TRUE),
        outcome_missing_n = sum(is.na(depression_status)),
        event_rate_percent = calculate_event_rate(
          depression_events_n, non_events_n
        ),
        .groups = "drop"
      )

    names(tab)[names(tab) == "observed_instance_n"] <- count_name
    tab$sample <- sample_name
    k <- k + 1L
    out[[k]] <- tab
  }

  bind_rows(out) %>%
    select(sample, all_of(count_name), everything())
}

# Compare available-instance rowMeans with the hypothetical fixed-five-slot
# calculation, stratified by the number of observed component instances.
summarise_mean_denominator_by_sample <- function(
    original_mean, fixed5_mean, observed_n,
    cohort_list, index_list,
    selector_observed_n = NULL,
    selector_selected_n = NULL,
    selector_missing_n = NULL) {

  out <- list()
  k <- 0L

  for (sample_name in names(cohort_list)) {
    cohort <- cohort_list[[sample_name]]
    idx <- index_list[[sample_name]]

    d <- data.frame(
      observed_instance_n = as.integer(observed_n[idx]),
      fixed5_evaluable = !is.na(fixed5_mean[idx]),
      original_available_instance_mean = original_mean[idx],
      fixed5_missing_as_zero_diagnostic = fixed5_mean[idx],
      depression_status = cohort$depression_status
    )

    if (!is.null(selector_observed_n)) {
      d$selector_observed_n <- selector_observed_n[idx]
      d$selector_selected_n <- selector_selected_n[idx]
      d$selector_missing_n <- selector_missing_n[idx]
    }

    tab <- d %>%
      group_by(observed_instance_n, fixed5_evaluable) %>%
      summarise(
        participants_n = n(),
        depression_events_n = sum(depression_status == 1, na.rm = TRUE),
        non_events_n = sum(depression_status == 0, na.rm = TRUE),
        original_mean = mean_or_na(original_available_instance_mean),
        fixed5_mean = mean_or_na(fixed5_missing_as_zero_diagnostic),
        mean_difference_fixed5_minus_original = mean_or_na(
          fixed5_missing_as_zero_diagnostic -
            original_available_instance_mean
        ),
        mean_absolute_difference = mean_or_na(abs(
          fixed5_missing_as_zero_diagnostic -
            original_available_instance_mean
        )),
        median_absolute_difference = median_or_na(abs(
          fixed5_missing_as_zero_diagnostic -
            original_available_instance_mean
        )),
        selector_observed_n_mean = if ("selector_observed_n" %in% names(d)) {
          mean_or_na(selector_observed_n)
        } else NA_real_,
        selector_selected_n_mean = if ("selector_selected_n" %in% names(d)) {
          mean_or_na(selector_selected_n)
        } else NA_real_,
        selector_missing_n_mean = if ("selector_missing_n" %in% names(d)) {
          mean_or_na(selector_missing_n)
        } else NA_real_,
        event_rate_percent = calculate_event_rate(
          depression_events_n, non_events_n
        ),
        .groups = "drop"
      )

    tab$sample <- sample_name
    k <- k + 1L
    out[[k]] <- tab
  }

  bind_rows(out) %>%
    select(sample, everything())
}


# Summarise the Bread roll selected-amount count and selector states by cohort.
summarise_bread_count_by_sample <- function(
    selected_amount_observed_n,
    selector_observed_n,
    selector_selected_n,
    selector_missing_n,
    selected_amount_missing_n,
    cohort_list, index_list) {

  out <- list()
  k <- 0L

  for (sample_name in names(cohort_list)) {
    cohort <- cohort_list[[sample_name]]
    idx <- index_list[[sample_name]]

    d <- data.frame(
      observed_instance_n =
        as.integer(selected_amount_observed_n[idx]),
      selector_observed_instance_n =
        as.integer(selector_observed_n[idx]),
      selector_selected_instance_n =
        as.integer(selector_selected_n[idx]),
      selector_missing_instance_n =
        as.integer(selector_missing_n[idx]),
      selected_amount_missing_instance_n =
        as.integer(selected_amount_missing_n[idx]),
      depression_status = cohort$depression_status
    )

    tab <- d %>%
      group_by(observed_instance_n) %>%
      summarise(
        participants_n = n(),
        depression_events_n = sum(depression_status == 1, na.rm = TRUE),
        non_events_n = sum(depression_status == 0, na.rm = TRUE),
        mean_selector_observed_instance_n =
          mean_or_na(selector_observed_instance_n),
        mean_selector_selected_instance_n =
          mean_or_na(selector_selected_instance_n),
        mean_selector_missing_instance_n =
          mean_or_na(selector_missing_instance_n),
        mean_selected_amount_missing_instance_n =
          mean_or_na(selected_amount_missing_instance_n),
        event_rate_percent = calculate_event_rate(
          depression_events_n, non_events_n
        ),
        .groups = "drop"
      )

    tab$sample <- sample_name
    k <- k + 1L
    out[[k]] <- tab
  }

  bind_rows(out) %>%
    select(sample, everything())
}

# -----------------------------------------------------------------------------
# 2. Load raw/derived data, previous-step mapping, and frozen cohorts
# -----------------------------------------------------------------------------

message("[1/8] Loading source data, Step_03_2_7 mapping, and frozen cohorts ...")

required_files <- c(
  RAW_RDATA, FOOD_GROUP_RDATA, MAPPING_FILE, TRAIN_RDS, TEST_RDS
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop_now(
    "Required input file(s) not found:\n",
    paste(missing_files, collapse = "\n"),
    "\nRun Step_03_2_7 first and keep its output directory unchanged."
  )
}

raw_data <- load_named_rdata(RAW_RDATA, "ukb_data")
food_data <- load_named_rdata(FOOD_GROUP_RDATA, "ukb_data_food_group")
mapping_all <- read.csv(
  MAPPING_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
train_data <- readRDS(TRAIN_RDS)
test_data <- readRDS(TEST_RDS)

required_mapping_columns <- c(
  "item_order", "group_order", "food_group", "food_item",
  "attachment_field_id", "source_field_id", "item_type",
  "pseudo_selector_field_id", "encoding_id", "source_portion_grams",
  "effective_in_final_step02_score"
)
missing_mapping_columns <- setdiff(required_mapping_columns, names(mapping_all))
if (length(missing_mapping_columns) > 0L) {
  stop_now(
    "Step_03_2_7 mapping file lacks required columns: ",
    paste(missing_mapping_columns, collapse = ", ")
  )
}

mapping_all$effective_in_final_step02_score <-
  as_flag(mapping_all$effective_in_final_step02_score)
mapping_all$source_field_id <- as.character(mapping_all$source_field_id)
mapping_all$item_type <- as.character(mapping_all$item_type)
mapping_all$food_group <- as.character(mapping_all$food_group)

if (nrow(mapping_all) != 85L) {
  stop_now("Step_03_2_7 mapping file must contain exactly 85 attachment rows.")
}

effective_map <- mapping_all %>%
  filter(effective_in_final_step02_score) %>%
  arrange(item_order)

direct_map <- effective_map %>%
  filter(item_type == "original_field") %>%
  arrange(item_order)

bread_map <- effective_map %>%
  filter(item_type == "white_bread_pseudo") %>%
  arrange(item_order)

if (nrow(effective_map) != 82L ||
    nrow(direct_map) != 81L ||
    nrow(bread_map) != 1L ||
    !identical(bread_map$source_field_id, "101160") ||
    !identical(as.character(bread_map$pseudo_selector_field_id), "20094")) {
  stop_now(
    "Effective mapping must be exactly 81 direct Field IDs plus final ",
    "Bread roll p101160 selected by p20094."
  )
}

if (!identical(unique(effective_map$food_group), food_specs$food_group)) {
  stop_now("Effective mapping food-group order does not match frozen final-15 order.")
}

if (!all(c("eid") %in% names(raw_data)) ||
    !all(c("eid") %in% names(food_data)) ||
    !all(c("eid", "depression_status") %in% names(train_data)) ||
    !all(c("eid", "depression_status") %in% names(test_data))) {
  stop_now("One or more input objects lack required EID/depression_status fields.")
}

raw_data$eid_audit <- normalize_id(raw_data$eid)
food_data$eid_audit <- normalize_id(food_data$eid)
train_data$eid_audit <- normalize_id(train_data$eid)
test_data$eid_audit <- normalize_id(test_data$eid)

train_data$depression_status <- as.numeric(as.character(train_data$depression_status))
test_data$depression_status <- as.numeric(as.character(test_data$depression_status))

for (object_name in c("raw_data", "food_data", "train_data", "test_data")) {
  x <- get(object_name)
  if (anyNA(x$eid_audit) || anyDuplicated(x$eid_audit) > 0L) {
    stop_now(object_name, " contains missing or duplicated EIDs.")
  }
}

if (length(intersect(train_data$eid_audit, test_data$eid_audit)) > 0L) {
  stop_now("Training and test EIDs overlap.")
}

full_data <- bind_rows(
  train_data %>% select(eid_audit, depression_status),
  test_data %>% select(eid_audit, depression_status)
)

if (anyDuplicated(full_data$eid_audit) > 0L) {
  stop_now("Full cohort contains duplicated EIDs.")
}

if (any(!is.na(full_data$depression_status) &
        !(full_data$depression_status %in% c(0, 1)))) {
  stop_now("depression_status contains values other than 0, 1, or NA.")
}

raw_index <- match(food_data$eid_audit, raw_data$eid_audit)
if (anyNA(raw_index)) stop_now("Food respondent EIDs are not all present in raw dietary data.")
raw_cohort <- raw_data[raw_index, , drop = FALSE]

if (!identical(raw_cohort$eid_audit, food_data$eid_audit)) {
  stop_now("Raw/derived food-data EID ordering validation failed.")
}

if (length(setdiff(full_data$eid_audit, food_data$eid_audit)) > 0L) {
  stop_now("Some frozen MAIN cohort EIDs are absent from derived food data.")
}

cohort_list <- list(
  Full = full_data,
  Training = train_data %>% select(eid_audit, depression_status),
  Test = test_data %>% select(eid_audit, depression_status)
)

index_list <- lapply(
  cohort_list,
  function(x) match(x$eid_audit, food_data$eid_audit)
)
if (any(vapply(index_list, anyNA, logical(1)))) {
  stop_now("At least one frozen cohort EID could not be matched to food_data.")
}

cohort_event_summary <- bind_rows(lapply(names(cohort_list), function(nm) {
  x <- cohort_list[[nm]]
  data.frame(
    sample = nm,
    participants_n = nrow(x),
    depression_events_n = sum(x$depression_status == 1, na.rm = TRUE),
    non_events_n = sum(x$depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(x$depression_status)),
    event_rate_percent = calculate_event_rate(
      sum(x$depression_status == 1, na.rm = TRUE),
      sum(x$depression_status == 0, na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  )
}))

cohort_check <- cohort_event_summary %>%
  left_join(EXPECTED_COUNTS, by = "sample", suffix = c("", "_expected")) %>%
  mutate(
    counts_match =
      participants_n == participants_n_expected &
      depression_events_n == depression_events_n_expected &
      outcome_missing_n == 0L
  )

if (any(!cohort_check$counts_match)) {
  stop_now("Frozen MAIN cohort/event counts do not match the established 70/30 split.")
}

# Validate source columns for all effective direct items.
raw_column_check <- lapply(seq_len(nrow(direct_map)), function(i) {
  row <- direct_map[i, ]
  cols <- get_instance_columns(raw_cohort, row$source_field_id)
  data.frame(
    item_order = row$item_order,
    food_group = row$food_group,
    food_item = row$food_item,
    source_field_id = row$source_field_id,
    raw_instance_columns_n = length(cols),
    raw_instance_columns = paste(cols, collapse = " | "),
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

bread_selector_cols <- get_selector_columns(
  raw_cohort,
  as.character(bread_map$pseudo_selector_field_id[1])
)
bread_amount_cols <- get_instance_columns(raw_cohort, bread_map$source_field_id[1])

bread_raw_column_check <- data.frame(
  item_order = bread_map$item_order[1],
  food_group = bread_map$food_group[1],
  food_item = bread_map$food_item[1],
  source_field_id = bread_map$source_field_id[1],
  raw_instance_columns_n = length(bread_amount_cols),
  raw_instance_columns = paste(bread_amount_cols, collapse = " | "),
  item_type = "white_bread_pseudo",
  stringsAsFactors = FALSE
)
raw_column_check <- bind_rows(
  raw_column_check %>% mutate(item_type = "original_field"),
  bread_raw_column_check
)

if (any(raw_column_check$raw_instance_columns_n != N_INSTANCES) ||
    length(bread_selector_cols) != N_INSTANCES ||
    length(bread_amount_cols) != N_INSTANCES) {
  stop_now("One or more effective item or Bread roll selector i0-i4 columns are incomplete.")
}

# -----------------------------------------------------------------------------
# 3. Prepare response-pattern and mean-denominator audit containers
# -----------------------------------------------------------------------------

message("[2/8] Preparing component-level response and denominator audits ...")

item_cell_rows <- list()
item_count_rows <- list()
item_pattern_rows <- list()
item_mean_rows <- list()

group_instance_rows <- list()
group_pattern_rows <- list()
group_denominator_rows <- list()
bread_selector_cell_rows <- list()
bread_selector_pattern_rows <- list()
refined_bread_instance_crosswalk_rows <- list()
refined_bread_pattern_crosswalk_rows <- list()
refined_component_contribution_rows <- list()
refined_component_key_summary_rows <- list()
reconstruction_rows <- list()

item_cell_k <- 0L
item_count_k <- 0L
item_pattern_k <- 0L
item_mean_k <- 0L
group_instance_k <- 0L
group_pattern_k <- 0L
group_denominator_k <- 0L
bread_cell_k <- 0L
bread_pattern_k <- 0L
refined_bread_instance_crosswalk_k <- 0L
refined_bread_pattern_crosswalk_k <- 0L
refined_component_contribution_k <- 0L
refined_component_key_summary_k <- 0L
reconstruction_k <- 0L

# -----------------------------------------------------------------------------
# 4. Process one final food group at a time to limit memory use
# -----------------------------------------------------------------------------

message("[3/8] Auditing all effective components and reconstructing group scores ...")

for (g in seq_len(nrow(food_specs))) {
  sp <- food_specs[g, ]
  rows_g <- effective_map %>%
    filter(food_group == sp$food_group) %>%
    arrange(item_order)

  direct_g <- rows_g %>% filter(item_type == "original_field")
  bread_g <- rows_g %>% filter(item_type == "white_bread_pseudo")

  n_direct <- nrow(direct_g)
  n_effective <- nrow(rows_g)

  if (n_effective == 0L) {
    stop_now("No effective components mapped to ", sp$food_group)
  }

  # Group-local component matrices (n participants x n effective components).
  original_component_matrix <- matrix(
    0, nrow = nrow(food_data), ncol = n_effective
  )
  fixed5_component_matrix <- matrix(
    NA_real_, nrow = nrow(food_data), ncol = n_effective
  )

  # Direct-item response counts by participant and instance.
  direct_observed_by_instance <- matrix(
    0L, nrow = nrow(food_data), ncol = N_INSTANCES
  )
  direct_zero_by_instance <- matrix(
    0L, nrow = nrow(food_data), ncol = N_INSTANCES
  )
  direct_positive_by_instance <- matrix(
    0L, nrow = nrow(food_data), ncol = N_INSTANCES
  )
  direct_negative_by_instance <- matrix(
    0L, nrow = nrow(food_data), ncol = N_INSTANCES
  )

  # Process the direct Field ID items in the original item order.
  for (j in seq_len(n_direct)) {
    row <- direct_g[j, ]
    x <- transform_field_block(
      raw_data = raw_cohort,
      field_id = row$source_field_id,
      encoding_id = as.numeric(row$encoding_id),
      portion_grams = as.numeric(row$source_portion_grams)
    )

    original_mean <- component_mean_original(x)
    fixed5_mean <- component_mean_fixed5(x)
    observed_n <- rowSums(!is.na(x))
    state_matrix <- make_direct_state_matrix(x)
    pattern <- pattern_from_matrix(state_matrix)

    original_component_matrix[, j] <- original_mean
    fixed5_component_matrix[, j] <- fixed5_mean

    direct_observed_by_instance <- direct_observed_by_instance +
      (!is.na(x)) * 1L
    direct_zero_by_instance <- direct_zero_by_instance +
      (!is.na(x) & x == 0) * 1L
    direct_positive_by_instance <- direct_positive_by_instance +
      (!is.na(x) & x > 0) * 1L
    direct_negative_by_instance <- direct_negative_by_instance +
      (!is.na(x) & x < 0) * 1L

    item_meta <- data.frame(
      item_order = row$item_order,
      group_order = row$group_order,
      food_group = row$food_group,
      food_item = row$food_item,
      attachment_field_id = row$attachment_field_id,
      source_field_id = row$source_field_id,
      item_type = row$item_type,
      encoding_id = as.numeric(row$encoding_id),
      portion_grams = as.numeric(row$source_portion_grams),
      observed_instance_count_definition =
        "Number of i0-i4 transformed direct Field ID cells that are nonmissing",
      stringsAsFactors = FALSE
    )

    # Cell status by instance and cohort.
    for (inst in seq_len(N_INSTANCES)) {
      tab <- summarise_status_by_sample(
        state_matrix[, inst],
        "instance_cell_status",
        cohort_list,
        index_list
      )
      tab$instance <- INSTANCE_LABELS[inst]
      item_cell_k <- item_cell_k + 1L
      item_cell_rows[[item_cell_k]] <- cbind(item_meta, tab)
    }

    tab_count <- summarise_count_by_sample(
      observed_n, "observed_instance_n", cohort_list, index_list
    )
    item_count_k <- item_count_k + 1L
    item_count_rows[[item_count_k]] <- cbind(item_meta, tab_count)

    tab_pattern <- summarise_status_by_sample(
      pattern, "five_instance_pattern_M_Z_P_X",
      cohort_list, index_list
    )
    item_pattern_k <- item_pattern_k + 1L
    item_pattern_rows[[item_pattern_k]] <- cbind(item_meta, tab_pattern)

    tab_mean <- summarise_mean_denominator_by_sample(
      original_mean, fixed5_mean, observed_n,
      cohort_list, index_list
    )
    item_mean_k <- item_mean_k + 1L
    item_mean_rows[[item_mean_k]] <- cbind(item_meta, tab_mean)
  }

  # The only effective white-bread component is Bread roll (p101160) selected
  # by the final p20094 selector assignment in Step_02_1_1.
  bread_original_mean <- NULL
  bread_fixed5_mean <- NULL
  bread_selected_n <- NULL
  bread_selector_observed_n <- NULL
  bread_selector_selected_n <- NULL
  bread_selector_missing_n <- NULL
  bread_state_matrix <- NULL

  if (nrow(bread_g) == 1L) {
    row <- bread_g[1, ]
    amount_matrix <- transform_field_block(
      raw_data = raw_cohort,
      field_id = row$source_field_id,
      encoding_id = as.numeric(row$encoding_id),
      portion_grams = as.numeric(row$source_portion_grams)
    )

    selector_cols <- get_selector_columns(
      raw_cohort, as.character(row$pseudo_selector_field_id)
    )
    selector_block <- raw_cohort[, selector_cols, drop = FALSE]
    selector_matrix <- matrix(
      NA_character_,
      nrow = nrow(raw_cohort),
      ncol = N_INSTANCES,
      dimnames = list(NULL, INSTANCE_LABELS)
    )
    for (j in seq_len(N_INSTANCES)) {
      selector_matrix[, j] <- as.character(selector_block[[j]])
    }

    selected_flag <- !is.na(selector_matrix) & selector_matrix == "[1]"
    selected_matrix <- matrix(
      NA_real_,
      nrow = nrow(raw_cohort),
      ncol = N_INSTANCES,
      dimnames = list(NULL, INSTANCE_LABELS)
    )
    selected_matrix[selected_flag] <- amount_matrix[selected_flag]

    # Exact original Step_02_1_1 available-selected-instance mean.
    bread_original_mean <- component_mean_original(selected_matrix)
    bread_selected_n <- rowSums(!is.na(selected_matrix))
    bread_selector_observed_n <- rowSums(!is.na(selector_matrix))
    bread_selector_selected_n <- rowSums(selected_flag)
    bread_selector_missing_n <- rowSums(is.na(selector_matrix))
    selected_amount_missing_n <- rowSums(
      selected_flag & is.na(amount_matrix)
    )

    # Fixed-five diagnostic is evaluable only when all five selector states
    # are observed and every selected amount is itself observed.
    bread_fixed5_evaluable <- bread_selector_observed_n == N_INSTANCES &
      selected_amount_missing_n == 0L
    bread_fixed5_mean <- rowSums(selected_matrix, na.rm = TRUE) / N_INSTANCES
    bread_fixed5_mean[!bread_fixed5_evaluable] <- NA_real_

    # Compact selector/amount state codes:
    # U = selector missing; N = selector observed but not "[1]";
    # A = selected but amount missing; Z = selected amount zero;
    # P = selected amount positive; X = selected amount negative.
    bread_state_matrix <- matrix(
      "U",
      nrow = nrow(raw_cohort),
      ncol = N_INSTANCES,
      dimnames = list(NULL, INSTANCE_LABELS)
    )
    bread_state_matrix[!is.na(selector_matrix) & !selected_flag] <- "N"
    bread_state_matrix[selected_flag & is.na(amount_matrix)] <- "A"
    bread_state_matrix[selected_flag & !is.na(amount_matrix) & amount_matrix == 0] <- "Z"
    bread_state_matrix[selected_flag & !is.na(amount_matrix) & amount_matrix > 0] <- "P"
    bread_state_matrix[selected_flag & !is.na(amount_matrix) & amount_matrix < 0] <- "X"

    bread_pattern <- pattern_from_matrix(bread_state_matrix)

    # Append Bread roll to the Refined grains component matrices.
    bread_col <- n_direct + 1L
    original_component_matrix[, bread_col] <- bread_original_mean
    fixed5_component_matrix[, bread_col] <- bread_fixed5_mean

    bread_meta <- data.frame(
      item_order = row$item_order,
      group_order = row$group_order,
      food_group = row$food_group,
      food_item = row$food_item,
      attachment_field_id = row$attachment_field_id,
      source_field_id = row$source_field_id,
      item_type = row$item_type,
      encoding_id = as.numeric(row$encoding_id),
      portion_grams = as.numeric(row$source_portion_grams),
      observed_instance_count_definition =
        "Number of i0-i4 instances with p20094 == '[1]' and transformed p101160 amount observed",
      stringsAsFactors = FALSE
    )

    for (inst in seq_len(N_INSTANCES)) {
      tab <- summarise_status_by_sample(
        bread_state_matrix[, inst],
        "bread_roll_instance_state",
        cohort_list,
        index_list
      )
      tab$instance <- INSTANCE_LABELS[inst]
      bread_cell_k <- bread_cell_k + 1L
      bread_selector_cell_rows[[bread_cell_k]] <- cbind(bread_meta, tab)
    }

    tab_bread_pattern <- summarise_status_by_sample(
      bread_pattern,
      "bread_roll_five_instance_pattern_U_N_A_Z_P_X",
      cohort_list,
      index_list
    )
    bread_pattern_k <- bread_pattern_k + 1L
    bread_selector_pattern_rows[[bread_pattern_k]] <-
      cbind(bread_meta, tab_bread_pattern)

    tab_bread_count <- summarise_bread_count_by_sample(
      selected_amount_observed_n = bread_selected_n,
      selector_observed_n = bread_selector_observed_n,
      selector_selected_n = bread_selector_selected_n,
      selector_missing_n = bread_selector_missing_n,
      selected_amount_missing_n = selected_amount_missing_n,
      cohort_list = cohort_list,
      index_list = index_list
    )

    # Denominator comparison for the effective Bread roll pseudo-component.
    tab_bread_mean <- summarise_mean_denominator_by_sample(
      bread_original_mean,
      bread_fixed5_mean,
      bread_selected_n,
      cohort_list,
      index_list,
      selector_observed_n = bread_selector_observed_n,
      selector_selected_n = bread_selector_selected_n,
      selector_missing_n = bread_selector_missing_n
    )
    item_mean_k <- item_mean_k + 1L
    item_mean_rows[[item_mean_k]] <- cbind(bread_meta, tab_bread_mean)
    item_count_k <- item_count_k + 1L
    item_count_rows[[item_count_k]] <- cbind(bread_meta, tab_bread_count)
  }

  # Original group total must be identical to the saved Step_02_1_1 group value.
  original_group_score <- rowSums(original_component_matrix)
  fixed5_group_score <- rowSums(fixed5_component_matrix, na.rm = FALSE)

  saved_group_score <- suppressWarnings(
    as.numeric(as.character(food_data[[sp$prefix]]))
  )
  if (length(saved_group_score) != length(original_group_score)) {
    stop_now("Saved group score length mismatch for ", sp$food_group)
  }

  match_flag <- compare_numeric(original_group_score, saved_group_score)
  difference <- original_group_score - saved_group_score

  reconstruction_k <- reconstruction_k + 1L
  reconstruction_rows[[reconstruction_k]] <- data.frame(
    group_order = sp$order,
    food_group = sp$food_group,
    prefix = sp$prefix,
    effective_components_n = n_effective,
    direct_field_components_n = n_direct,
    final_bread_roll_component_n = nrow(bread_g),
    participants_n = length(saved_group_score),
    reconstruction_match_n = sum(match_flag),
    reconstruction_mismatch_n = sum(!match_flag),
    max_absolute_difference = if (any(is.finite(difference))) {
      max(abs(difference[is.finite(difference)]))
    } else NA_real_,
    reconstruction_status = if (all(match_flag)) "PASS" else "FAIL",
    stringsAsFactors = FALSE
  )

  if (any(!match_flag)) {
    stop_now(
      "Original group reconstruction mismatch for ", sp$food_group,
      ". No downstream summaries are accepted."
    )
  }

  # Within-group, within-instance response status uses direct source items
  # only. For Refined grains, the selected Bread roll pseudo-item is reported
  # separately because selector non-selection is not equivalent to a missing
  # direct amount field.
  direct_state_by_instance <- matrix(
    "M",
    nrow = nrow(food_data),
    ncol = N_INSTANCES,
    dimnames = list(NULL, INSTANCE_LABELS)
  )
  if (n_direct > 0L) {
    direct_state_by_instance[
      direct_observed_by_instance == 0L
    ] <- "M"
    direct_state_by_instance[
      direct_observed_by_instance > 0L &
        direct_observed_by_instance < n_direct
    ] <- "P"
    direct_state_by_instance[
      direct_observed_by_instance == n_direct
    ] <- "A"
  }
  group_pattern <- pattern_from_matrix(direct_state_by_instance)

  for (inst in seq_len(N_INSTANCES)) {
    status <- direct_state_by_instance[, inst]
    for (sample_name in names(cohort_list)) {
      cohort <- cohort_list[[sample_name]]
      idx <- index_list[[sample_name]]

      d <- data.frame(
        response_status = status[idx],
        direct_items_observed_n = direct_observed_by_instance[idx, inst],
        direct_items_missing_n = n_direct - direct_observed_by_instance[idx, inst],
        direct_items_zero_n = direct_zero_by_instance[idx, inst],
        direct_items_positive_n = direct_positive_by_instance[idx, inst],
        direct_items_negative_n = direct_negative_by_instance[idx, inst],
        depression_status = cohort$depression_status
      )

      tab <- d %>%
        group_by(response_status) %>%
        summarise(
          participants_n = n(),
          depression_events_n = sum(depression_status == 1, na.rm = TRUE),
          non_events_n = sum(depression_status == 0, na.rm = TRUE),
          mean_direct_items_observed_n = mean_or_na(direct_items_observed_n),
          mean_direct_items_missing_n = mean_or_na(direct_items_missing_n),
          mean_direct_items_zero_n = mean_or_na(direct_items_zero_n),
          mean_direct_items_positive_n = mean_or_na(direct_items_positive_n),
          event_rate_percent = calculate_event_rate(
            depression_events_n, non_events_n
          ),
          .groups = "drop"
        )
      tab$sample <- sample_name
      tab$group_order <- sp$order
      tab$food_group <- sp$food_group
      tab$instance <- INSTANCE_LABELS[inst]
      tab$direct_items_in_group_n <- n_direct

      group_instance_k <- group_instance_k + 1L
      group_instance_rows[[group_instance_k]] <- tab
    }
  }

  tab_group_pattern <- summarise_status_by_sample(
    group_pattern,
    "five_instance_direct_item_response_pattern_M_P_A",
    cohort_list,
    index_list
  )
  tab_group_pattern$group_order <- sp$order
  tab_group_pattern$food_group <- sp$food_group
  tab_group_pattern$direct_items_in_group_n <- n_direct
  group_pattern_k <- group_pattern_k + 1L
  group_pattern_rows[[group_pattern_k]] <- tab_group_pattern

  # ---------------------------------------------------------------------------
  # Refined-grains-specific crosswalk:
  # ten direct source items versus the final Bread roll pseudo-component.
  # All outputs are aggregated by cohort; no participant EID is exported.
  # ---------------------------------------------------------------------------
  if (sp$food_group == "Refined grains") {
    if (is.null(bread_state_matrix) || is.null(bread_original_mean) ||
        n_direct != 10L || nrow(bread_g) != 1L) {
      stop_now(
        "Refined-grains crosswalk requires exactly 10 direct items and one ",
        "final Bread roll pseudo-component."
      )
    }

    direct_group_score <- rowSums(
      original_component_matrix[, seq_len(n_direct), drop = FALSE]
    )
    bread_roll_group_component <- as.numeric(bread_original_mean)
    refined_final_reconstructed_score <- as.numeric(original_group_score)

    score_status <- function(x) {
      ifelse(
        is.na(x), "UNCLASSIFIED",
        ifelse(x > TOL, "POSITIVE",
               ifelse(abs(x) <= TOL, "ZERO", "NEGATIVE_OR_OTHER"))
      )
    }

    direct_score_status <- score_status(direct_group_score)
    bread_score_status <- score_status(bread_roll_group_component)
    final_score_status <- score_status(refined_final_reconstructed_score)
    direct_all_ten_items_all_five_instances_missing <-
      rowSums(direct_observed_by_instance) == 0L

    # 10a: direct-item response status (M/P/A) x Bread roll state (U/N/A/Z/P/X)
    # within each individual instance and frozen cohort.
    for (inst in seq_len(N_INSTANCES)) {
      for (sample_name in names(cohort_list)) {
        cohort <- cohort_list[[sample_name]]
        idx <- index_list[[sample_name]]
        d_cross <- data.frame(
          direct_item_response_status = direct_state_by_instance[idx, inst],
          bread_roll_instance_state = bread_state_matrix[idx, inst],
          depression_status = cohort$depression_status,
          stringsAsFactors = FALSE
        )
        tab_cross <- d_cross %>%
          group_by(direct_item_response_status, bread_roll_instance_state) %>%
          summarise(
            participants_n = n(),
            depression_events_n = sum(depression_status == 1, na.rm = TRUE),
            non_events_n = sum(depression_status == 0, na.rm = TRUE),
            outcome_missing_n = sum(is.na(depression_status)),
            event_rate_percent = calculate_event_rate(
              depression_events_n, non_events_n
            ),
            .groups = "drop"
          ) %>%
          mutate(
            sample = sample_name,
            instance = INSTANCE_LABELS[inst],
            direct_items_in_group_n = n_direct,
            .before = 1
          )
        refined_bread_instance_crosswalk_k <-
          refined_bread_instance_crosswalk_k + 1L
        refined_bread_instance_crosswalk_rows[[refined_bread_instance_crosswalk_k]] <-
          tab_cross
      }
    }

    # 10b: participant-level five-instance pattern crosswalk.
    for (sample_name in names(cohort_list)) {
      cohort <- cohort_list[[sample_name]]
      idx <- index_list[[sample_name]]
      d_pattern <- data.frame(
        direct_item_five_instance_pattern_M_P_A = group_pattern[idx],
        bread_roll_five_instance_pattern_U_N_A_Z_P_X = bread_pattern[idx],
        depression_status = cohort$depression_status,
        stringsAsFactors = FALSE
      )
      tab_pattern_cross <- d_pattern %>%
        group_by(
          direct_item_five_instance_pattern_M_P_A,
          bread_roll_five_instance_pattern_U_N_A_Z_P_X
        ) %>%
        summarise(
          participants_n = n(),
          depression_events_n = sum(depression_status == 1, na.rm = TRUE),
          non_events_n = sum(depression_status == 0, na.rm = TRUE),
          outcome_missing_n = sum(is.na(depression_status)),
          event_rate_percent = calculate_event_rate(
            depression_events_n, non_events_n
          ),
          .groups = "drop"
        ) %>%
        mutate(sample = sample_name, .before = 1)
      refined_bread_pattern_crosswalk_k <-
        refined_bread_pattern_crosswalk_k + 1L
      refined_bread_pattern_crosswalk_rows[[refined_bread_pattern_crosswalk_k]] <-
        tab_pattern_cross

      # 10c: contribution status cross-tab for direct group, Bread roll, and
      # final Refined-grains total. This explicitly identifies cases where
      # Bread roll is positive while the ten direct items sum to zero.
      d_contrib <- data.frame(
        direct_group_score_status = direct_score_status[idx],
        bread_roll_component_status = bread_score_status[idx],
        final_refined_grains_score_status = final_score_status[idx],
        depression_status = cohort$depression_status,
        stringsAsFactors = FALSE
      )
      tab_contrib <- d_contrib %>%
        group_by(
          direct_group_score_status,
          bread_roll_component_status,
          final_refined_grains_score_status
        ) %>%
        summarise(
          participants_n = n(),
          depression_events_n = sum(depression_status == 1, na.rm = TRUE),
          non_events_n = sum(depression_status == 0, na.rm = TRUE),
          outcome_missing_n = sum(is.na(depression_status)),
          event_rate_percent = calculate_event_rate(
            depression_events_n, non_events_n
          ),
          .groups = "drop"
        ) %>%
        mutate(sample = sample_name, .before = 1)
      refined_component_contribution_k <-
        refined_component_contribution_k + 1L
      refined_component_contribution_rows[[refined_component_contribution_k]] <-
        tab_contrib

      # 10d: key counts requested by the prior audit, including the exact
      # subset whose direct-item subtotal is zero but Bread roll is positive.
      key_status <- data.frame(
        audit_group = rep(
          c(
            "ALL_PARTICIPANTS",
            "DIRECT_TEN_ITEM_SCORE_ZERO",
            "BREAD_ROLL_COMPONENT_POSITIVE",
            "DIRECT_SCORE_ZERO_BREAD_ROLL_POSITIVE_FINAL_SCORE_POSITIVE",
            "ALL_TEN_DIRECT_ITEMS_ALL_FIVE_INSTANCES_MISSING",
            "ALL_TEN_DIRECT_ITEMS_ALL_FIVE_INSTANCES_MISSING_AND_BREAD_ROLL_POSITIVE"
          ),
          each = length(idx)
        ),
        flag = c(
          rep(TRUE, length(idx)),
          direct_score_status[idx] == "ZERO",
          bread_score_status[idx] == "POSITIVE",
          direct_score_status[idx] == "ZERO" &
            bread_score_status[idx] == "POSITIVE" &
            final_score_status[idx] == "POSITIVE",
          direct_all_ten_items_all_five_instances_missing[idx],
          direct_all_ten_items_all_five_instances_missing[idx] &
            bread_score_status[idx] == "POSITIVE"
        ),
        depression_status = rep(cohort$depression_status, 6L),
        stringsAsFactors = FALSE
      )
      tab_key <- key_status %>%
        group_by(audit_group) %>%
        summarise(
          participants_n = sum(flag, na.rm = TRUE),
          depression_events_n = sum(flag & depression_status == 1, na.rm = TRUE),
          non_events_n = sum(flag & depression_status == 0, na.rm = TRUE),
          outcome_missing_n = sum(flag & is.na(depression_status)),
          event_rate_percent = calculate_event_rate(
            depression_events_n, non_events_n
          ),
          .groups = "drop"
        ) %>%
        mutate(sample = sample_name, .before = 1)
      refined_component_key_summary_k <-
        refined_component_key_summary_k + 1L
      refined_component_key_summary_rows[[refined_component_key_summary_k]] <-
        tab_key
    }
  }

  # Group-level comparison of original available-instance means vs fixed-five
  # missing-as-zero diagnostic. This does not generate replacement scores.
  for (sample_name in names(cohort_list)) {
    cohort <- cohort_list[[sample_name]]
    idx <- index_list[[sample_name]]
    original_v <- original_group_score[idx]
    fixed5_v <- fixed5_group_score[idx]
    eval <- !is.na(fixed5_v)
    paired_delta <- fixed5_v[eval] - original_v[eval]

    group_denominator_k <- group_denominator_k + 1L
    group_denominator_rows[[group_denominator_k]] <- data.frame(
      sample = sample_name,
      group_order = sp$order,
      food_group = sp$food_group,
      participants_n = length(idx),
      original_group_zero_n = sum(original_v == 0, na.rm = TRUE),
      original_group_positive_n = sum(original_v > 0, na.rm = TRUE),
      fixed5_diagnostic_evaluable_n = sum(eval),
      fixed5_diagnostic_missing_n = sum(!eval),
      fixed5_diagnostic_evaluable_events_n = sum(
        cohort$depression_status[eval] == 1, na.rm = TRUE
      ),
      fixed5_diagnostic_evaluable_non_events_n = sum(
        cohort$depression_status[eval] == 0, na.rm = TRUE
      ),
      original_mean_all_participants = mean_or_na(original_v),
      original_mean_among_fixed5_evaluable = mean_or_na(original_v[eval]),
      fixed5_diagnostic_mean = mean_or_na(fixed5_v),
      mean_difference_fixed5_minus_original = mean_or_na(paired_delta),
      median_absolute_difference = median_or_na(abs(paired_delta)),
      participants_with_changed_value_n = sum(abs(paired_delta) > TOL, na.rm = TRUE),
      changed_value_percent_among_evaluable = if (sum(eval) > 0L) {
        100 * mean(abs(paired_delta) > TOL)
      } else NA_real_,
      paired_score_correlation = cor_or_na(original_v[eval], fixed5_v[eval]),
      fixed5_diagnostic_event_rate_percent = calculate_event_rate(
        sum(cohort$depression_status[eval] == 1, na.rm = TRUE),
        sum(cohort$depression_status[eval] == 0, na.rm = TRUE)
      ),
      stringsAsFactors = FALSE
    )
  }
}

# -----------------------------------------------------------------------------
# 5. Bind summaries and validate reconstruction
# -----------------------------------------------------------------------------

message("[4/8] Binding summaries and validating all 15 reconstructed totals ...")

item_cell_summary <- bind_rows(item_cell_rows) %>%
  arrange(item_order, sample, match(instance, INSTANCE_LABELS), instance_cell_status)

item_count_summary <- bind_rows(item_count_rows) %>%
  arrange(item_order, sample, observed_instance_n)

item_pattern_summary <- bind_rows(item_pattern_rows) %>%
  arrange(item_order, sample, desc(participants_n))

item_mean_summary <- bind_rows(item_mean_rows) %>%
  arrange(item_order, sample, observed_instance_n, fixed5_evaluable)

group_instance_summary <- bind_rows(group_instance_rows) %>%
  arrange(group_order, sample, match(instance, INSTANCE_LABELS), response_status)

group_pattern_summary <- bind_rows(group_pattern_rows) %>%
  arrange(group_order, sample, desc(participants_n))

group_denominator_summary <- bind_rows(group_denominator_rows) %>%
  arrange(group_order, match(sample, c("Full", "Training", "Test")))

bread_selector_cell_summary <- bind_rows(bread_selector_cell_rows) %>%
  arrange(sample, match(instance, INSTANCE_LABELS), bread_roll_instance_state)

bread_selector_pattern_summary <- bind_rows(bread_selector_pattern_rows) %>%
  arrange(sample, desc(participants_n))

refined_bread_instance_crosswalk_summary <-
  bind_rows(refined_bread_instance_crosswalk_rows) %>%
  arrange(sample, match(instance, INSTANCE_LABELS),
          direct_item_response_status, bread_roll_instance_state)

refined_bread_pattern_crosswalk_summary <-
  bind_rows(refined_bread_pattern_crosswalk_rows) %>%
  arrange(sample, desc(participants_n))

refined_component_contribution_summary <-
  bind_rows(refined_component_contribution_rows) %>%
  arrange(sample, direct_group_score_status,
          bread_roll_component_status, final_refined_grains_score_status)

refined_component_key_summary <-
  bind_rows(refined_component_key_summary_rows) %>%
  arrange(sample, audit_group)

reconstruction_summary <- bind_rows(reconstruction_rows) %>%
  arrange(group_order)

if (nrow(reconstruction_summary) != 15L ||
    any(reconstruction_summary$reconstruction_status != "PASS") ||
    sum(reconstruction_summary$reconstruction_mismatch_n) != 0L) {
  stop_now("Final 15 original group totals did not all reproduce exactly.")
}

# -----------------------------------------------------------------------------
# 6. Cohort-level QC and output summaries
# -----------------------------------------------------------------------------

message("[5/8] Creating QC summary and output tables ...")

effective_mapping_export <- effective_map %>%
  select(
    item_order, group_order, food_group, food_item,
    attachment_field_id, source_field_id, item_type,
    encoding_id, source_portion_grams,
    pseudo_selector_field_id, effective_step02_slot
  ) %>%
  arrange(item_order)

raw_instance_column_summary <- raw_column_check %>%
  mutate(sample = "Food respondent cohort")

qc_summary <- data.frame(
  check = c(
    "Step_03_2_7 validated 85-row mapping file available",
    "Effective final-15 components equal 82",
    "Effective direct Field ID components equal 81",
    "Only effective pseudo-component is Bread roll p101160",
    "Final Bread roll selector is p20094",
    "All effective source amount fields have exactly i0-i4",
    "Bread roll source amount has exactly i0-i4",
    "Bread roll selector has exactly i0-i4",
    "Frozen Full / Training / Test cohort and event counts match",
    "All 15 reconstructed original group totals match saved Step_02_1_1 totals",
    "No quintiles, categories, beta weights, diet_score, cohorts, or Cox models modified"
  ),
  result = c(
    ifelse(file.exists(MAPPING_FILE) && nrow(mapping_all) == 85L, "PASS", "FAIL"),
    ifelse(nrow(effective_map) == 82L, "PASS", "FAIL"),
    ifelse(nrow(direct_map) == 81L, "PASS", "FAIL"),
    ifelse(nrow(bread_map) == 1L && bread_map$source_field_id[1] == "101160", "PASS", "FAIL"),
    ifelse(as.character(bread_map$pseudo_selector_field_id[1]) == "20094", "PASS", "FAIL"),
    ifelse(all(raw_column_check$raw_instance_columns_n == 5L), "PASS", "FAIL"),
    ifelse(length(bread_amount_cols) == 5L, "PASS", "FAIL"),
    ifelse(length(bread_selector_cols) == 5L, "PASS", "FAIL"),
    ifelse(all(cohort_check$counts_match), "PASS", "FAIL"),
    ifelse(all(reconstruction_summary$reconstruction_status == "PASS"), "PASS", "FAIL"),
    "PASS_BY_READ_ONLY_DESIGN"
  ),
  stringsAsFactors = FALSE
)

if (any(qc_summary$result == "FAIL")) {
  stop_now("One or more Step_03_2_8 QC checks failed.")
}

# Corrected 05a overview. IMPORTANT: do not create `participants_n` before
# using the source `participants_n` column in the same dplyr::summarise(),
# because dplyr's data mask can make later expressions resolve to the newly
# created summary scalar. Use a distinct total name and explicit .data access.
component_response_overview <- item_count_summary %>%
  group_by(item_order, food_group, food_item, attachment_field_id,
           item_type, sample) %>%
  summarise(
    participants_total_n = sum(.data$participants_n),
    participants_with_0_observed_instances_n = sum(
      ifelse(.data$observed_instance_n == 0L, .data$participants_n, 0L)
    ),
    participants_with_1_to_4_observed_instances_n = sum(
      ifelse(.data$observed_instance_n %in% 1:4, .data$participants_n, 0L)
    ),
    participants_with_5_observed_instances_n = sum(
      ifelse(.data$observed_instance_n == 5L, .data$participants_n, 0L)
    ),
    .groups = "drop"
  ) %>%
  rename(participants_n = participants_total_n)

# Independent reconciliation of 05a against the 03 distribution table.
component_response_overview_source_recalc <- item_count_summary %>%
  group_by(item_order, food_group, food_item, attachment_field_id,
           item_type, sample) %>%
  summarise(
    source_participants_n = sum(.data$participants_n),
    source_zero_n = sum(ifelse(.data$observed_instance_n == 0L,
                               .data$participants_n, 0L)),
    source_one_to_four_n = sum(ifelse(.data$observed_instance_n %in% 1:4,
                                      .data$participants_n, 0L)),
    source_five_n = sum(ifelse(.data$observed_instance_n == 5L,
                               .data$participants_n, 0L)),
    .groups = "drop"
  )

component_response_overview_reconciliation <-
  component_response_overview %>%
  left_join(
    component_response_overview_source_recalc,
    by = c("item_order", "food_group", "food_item",
           "attachment_field_id", "item_type", "sample")
  ) %>%
  mutate(
    total_matches_source = participants_n == source_participants_n,
    zero_matches_source =
      participants_with_0_observed_instances_n == source_zero_n,
    one_to_four_matches_source =
      participants_with_1_to_4_observed_instances_n == source_one_to_four_n,
    five_matches_source =
      participants_with_5_observed_instances_n == source_five_n,
    category_partition_matches =
      participants_with_0_observed_instances_n +
      participants_with_1_to_4_observed_instances_n +
      participants_with_5_observed_instances_n == participants_n,
    cohort_total_matches = participants_n ==
      EXPECTED_COUNTS$participants_n[match(sample, EXPECTED_COUNTS$sample)],
    all_checks_pass = total_matches_source & zero_matches_source &
      one_to_four_matches_source & five_matches_source &
      category_partition_matches & cohort_total_matches
  )

refined_crosswalk_instance_check <-
  refined_bread_instance_crosswalk_summary %>%
  group_by(sample, instance) %>%
  summarise(participants_n = sum(participants_n), .groups = "drop") %>%
  mutate(
    expected_n = EXPECTED_COUNTS$participants_n[match(sample, EXPECTED_COUNTS$sample)],
    check_pass = participants_n == expected_n
  )

refined_crosswalk_pattern_check <-
  refined_bread_pattern_crosswalk_summary %>%
  group_by(sample) %>%
  summarise(participants_n = sum(participants_n), .groups = "drop") %>%
  mutate(
    expected_n = EXPECTED_COUNTS$participants_n[match(sample, EXPECTED_COUNTS$sample)],
    check_pass = participants_n == expected_n
  )

refined_contribution_check <-
  refined_component_contribution_summary %>%
  group_by(sample) %>%
  summarise(participants_n = sum(participants_n), .groups = "drop") %>%
  mutate(
    expected_n = EXPECTED_COUNTS$participants_n[match(sample, EXPECTED_COUNTS$sample)],
    check_pass = participants_n == expected_n
  )

qc_summary <- bind_rows(
  qc_summary,
  data.frame(
    check = c(
      "05a response overview reconciles with 03 observed-instance distribution",
      "05a zero / 1-4 / five-instance categories partition each frozen cohort",
      "Refined-grains direct-item x Bread roll instance crosswalk reconciles to cohort N",
      "Refined-grains five-instance pattern crosswalk reconciles to cohort N",
      "Refined-grains direct/Bread roll contribution crosswalk reconciles to cohort N"
    ),
    result = c(
      ifelse(all(component_response_overview_reconciliation$all_checks_pass), "PASS", "FAIL"),
      ifelse(all(component_response_overview_reconciliation$category_partition_matches), "PASS", "FAIL"),
      ifelse(all(refined_crosswalk_instance_check$check_pass), "PASS", "FAIL"),
      ifelse(all(refined_crosswalk_pattern_check$check_pass), "PASS", "FAIL"),
      ifelse(all(refined_contribution_check$check_pass), "PASS", "FAIL")
    ),
    stringsAsFactors = FALSE
  )
)

if (any(qc_summary$result == "FAIL")) {
  stop_now("One or more corrected V1.0.1 response-overview / Refined-grains crosswalk QC checks failed.")
}

# -----------------------------------------------------------------------------
# 7. Export files and run report
# -----------------------------------------------------------------------------

message("[6/8] Writing Step_03_2_8 audit files ...")

write.csv(
  effective_mapping_export,
  file.path(OUT_DIR, "01_effective_82_component_mapping.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  raw_instance_column_summary,
  file.path(OUT_DIR, "01a_effective_source_field_instance_column_check.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  item_cell_summary,
  file.path(OUT_DIR, "02_effective_component_instance_cell_event_summary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  item_count_summary,
  file.path(OUT_DIR, "03_effective_component_observed_instance_count_event_summary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  item_pattern_summary,
  file.path(OUT_DIR, "04_effective_component_five_instance_pattern_event_summary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  item_mean_summary,
  file.path(OUT_DIR, "05_effective_component_mean_denominator_comparison.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  component_response_overview,
  file.path(OUT_DIR, "05a_effective_component_response_overview.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  component_response_overview_reconciliation,
  file.path(OUT_DIR, "05b_effective_component_response_overview_reconciliation.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  group_instance_summary,
  file.path(OUT_DIR, "06_final15_group_within_instance_response_summary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  group_pattern_summary,
  file.path(OUT_DIR, "07_final15_group_five_instance_response_pattern_event_summary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  group_denominator_summary,
  file.path(OUT_DIR, "08_final15_group_original_vs_fixed5_denominator_diagnostic.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  bread_selector_cell_summary,
  file.path(OUT_DIR, "09_refined_grains_bread_roll_selector_instance_event_summary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  bread_selector_pattern_summary,
  file.path(OUT_DIR, "10_refined_grains_bread_roll_selector_pattern_event_summary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  refined_bread_instance_crosswalk_summary,
  file.path(OUT_DIR, "10a_refined_grains_direct_item_vs_bread_roll_instance_crosswalk.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  refined_bread_pattern_crosswalk_summary,
  file.path(OUT_DIR, "10b_refined_grains_direct_item_vs_bread_roll_five_instance_pattern_crosswalk.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  refined_component_contribution_summary,
  file.path(OUT_DIR, "10c_refined_grains_direct_vs_bread_roll_contribution_event_summary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  refined_component_key_summary,
  file.path(OUT_DIR, "10d_refined_grains_key_direct_zero_bread_roll_positive_summary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  bind_rows(
    refined_crosswalk_instance_check %>% mutate(check = "instance_crosswalk", .before = 1),
    refined_crosswalk_pattern_check %>% mutate(instance = NA_character_, check = "five_instance_pattern_crosswalk", .before = 1),
    refined_contribution_check %>% mutate(instance = NA_character_, check = "component_contribution_crosswalk", .before = 1)
  ),
  file.path(OUT_DIR, "10e_refined_grains_crosswalk_qc.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  component_response_overview_reconciliation,
  file.path(OUT_DIR, "10f_05a_vs_03_response_overview_reconciliation.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  reconstruction_summary,
  file.path(OUT_DIR, "11_final15_original_group_reconstruction_check.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  cohort_check,
  file.path(OUT_DIR, "12_frozen_main_cohort_event_reconciliation.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  qc_summary,
  file.path(OUT_DIR, "13_Step_03_2_8_qc_summary.csv"),
  row.names = FALSE, na = ""
)

report_lines <- c(
  "Step_03_2_8 final15 instance-level response pattern and mean-denominator audit V1.0.1 (FULL CORRECTED)",
  "===================================================================================",
  paste0("Raw dietary data N: ", nrow(raw_data)),
  paste0("Derived food respondent cohort N: ", nrow(food_data)),
  paste0("Final-15 attachment rows inherited from Step_03_2_7: ", nrow(mapping_all)),
  paste0("Effective Step_02_1_1 components: ", nrow(effective_map)),
  paste0("Direct Field ID components: ", nrow(direct_map)),
  paste0("Effective final Bread roll pseudo-component: ", nrow(bread_map)),
  paste0("Instances audited: ", paste(INSTANCE_LABELS, collapse = ", ")),
  paste0(
    "Full eligible N/events: ",
    nrow(full_data), "/",
    sum(full_data$depression_status == 1, na.rm = TRUE)
  ),
  paste0(
    "Training N/events: ",
    nrow(train_data), "/",
    sum(train_data$depression_status == 1, na.rm = TRUE)
  ),
  paste0(
    "Test N/events: ",
    nrow(test_data), "/",
    sum(test_data$depression_status == 1, na.rm = TRUE)
  ),
  paste0(
    "Original group reconstruction mismatches: ",
    sum(reconstruction_summary$reconstruction_mismatch_n)
  ),
  "",
  "Interpretation constraints:",
  "- Original component means reproduce rowMeans(..., na.rm=TRUE), followed by NA-to-zero.",
  "- Fixed-five diagnostic is sum(observed values)/5 and treats missing instance cells as zero.",
  "- The fixed-five diagnostic is hypothetical and is not assumed to be a valid alternative intake estimate.",
  "- No source field alone identifies why a missing instance cell is missing.",
  "- For Refined grains, p20094 is used only to reproduce the final Bread roll pseudo-component from p101160.",
  "- Three overwritten white-bread pseudo rows do not enter the effective 82 components.",
  "- Within-group direct-item response patterns exclude the Bread roll pseudo-component; its selector pattern is reported separately.",
  "- V1.0.1 fixes the 05a response-overview aggregation bug and adds an explicit reconciliation to the 03 count distribution.",
  "- V1.0.1 adds Refined-grains crosswalks between the ten direct items and the final Bread roll component, summarized by instance, five-instance pattern, and component contribution.",
  "- No new food groups, Gate fields, questionnaire completion variables, or external dietary indicators are used.",
  "- No quintiles, categories, beta weights, diet_score, cohorts, or Cox models are changed; no Cox model is fitted in this audit step.",
  "- No participant EID-level data are exported."
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "14_Step_03_2_8_run_report.txt"),
  useBytes = TRUE
)

# -----------------------------------------------------------------------------
# 8. Console report
# -----------------------------------------------------------------------------

message("[7/8] Printing concise console summaries ...")

cat("\n============================================================\n")
cat("Step_03_2_8 final15 instance-level response pattern and mean-denominator audit V1.0.1 completed\n")
cat("============================================================\n")
cat("Raw dietary N: ", nrow(raw_data), "\n", sep = "")
cat("Food respondent cohort N: ", nrow(food_data), "\n", sep = "")
cat("Effective components: ", nrow(effective_map), "\n", sep = "")
cat("Direct Field ID components: ", nrow(direct_map), "\n", sep = "")
cat("Final Bread roll pseudo-component: ", nrow(bread_map), "\n", sep = "")
cat("Full eligible N/events: ", nrow(full_data), "/",
    sum(full_data$depression_status == 1, na.rm = TRUE), "\n", sep = "")
cat("Original reconstruction mismatches: ",
    sum(reconstruction_summary$reconstruction_mismatch_n), "\n", sep = "")
cat("Output directory: ",
    normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")

cat("\nFrozen cohort/event reconciliation:\n")
write_tsv_console(cohort_check)

cat("\nQC summary:\n")
write_tsv_console(qc_summary)

cat("\n05a response overview reconciliation:\n")
write_tsv_console(
  component_response_overview_reconciliation %>%
    select(item_order, food_group, food_item, sample,
           participants_n,
           participants_with_0_observed_instances_n,
           participants_with_1_to_4_observed_instances_n,
           participants_with_5_observed_instances_n,
           all_checks_pass)
)

cat("\nRefined-grains key direct-item / Bread roll counts:\n")
write_tsv_console(refined_component_key_summary)

cat("\nGroup denominator diagnostic (Full cohort):\n")
write_tsv_console(
  group_denominator_summary %>%
    filter(sample == "Full") %>%
    select(
      food_group, participants_n, fixed5_diagnostic_evaluable_n,
      fixed5_diagnostic_missing_n,
      mean_difference_fixed5_minus_original,
      changed_value_percent_among_evaluable,
      paired_score_correlation
    )
)

cat("\nREAD-ONLY AUDIT: original scores, quintiles, categories, beta weights, diet_score, cohorts, and Cox models were not modified.\n")
cat("The fixed-five-slot calculation is a hypothetical denominator diagnostic only.\n")
cat("============================================================\n")

message("[8/8] Step_03_2_8 completed.")
