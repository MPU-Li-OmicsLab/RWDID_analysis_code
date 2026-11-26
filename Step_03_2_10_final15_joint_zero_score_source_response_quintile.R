# =============================================================================
# Step_03_2_10
# FINAL 15 RWDID: JOINT ZERO-SCORE / SOURCE-RECORD / QUINTILE-CATEGORY AUDIT
# V1.0
#
# PURPOSE
#   1. Identify participants with at least one positive score among the frozen
#      final 15 RWDID food groups versus participants whose 15 group scores are
#      all zero.
#   2. Among participants with all 15 scores equal to zero, distinguish:
#        a) at least one nonmissing direct source-field cell;
#        b) no nonmissing direct source-field cell, but at least one nonmissing
#           final Bread roll selector (p20094) cell;
#        c) all 81 direct source fields and all five p20094 selector cells
#           missing.
#   3. Reproduce and validate the saved final-15 food-group scores using only
#      the 81 direct Field IDs plus the final Bread roll pseudo-component
#      (p101160 selected by p20094), exactly as in Step_02_1_1.
#   4. Audit the ORIGINAL saved quintile, group, group_range and group_range_num
#      allocations. No quintiles, cut-points, group labels or categories are
#      recalculated or changed.
#   5. Quantify participants/events/event rates by joint score status, source
#      record detail, number of positive components, and each food group's
#      original quintile/final category.
#   6. Specifically test whether zero-valued food-group scores are all assigned
#      to the first saved final category (minimum saved group_range_num), while
#      separately showing their original Q1-Q5 ntile allocation.
#
# STRICT ANALYSIS BOUNDARIES
#   - Only the user's frozen final 15 RWDID food groups are used, in the
#     established order.
#   - Uses the validated Step_03_2_7 mapping: 85 attachment rows, of which
#     exactly 81 direct Field IDs plus one final Bread roll pseudo-component
#     (82 effective score components) contribute to the score.
#   - The three overwritten white-bread pseudo-rows are not treated as score
#     components.
#   - Uses dietary instances i0-i4 only.
#   - p20094 is used ONLY to reproduce the final Bread roll pseudo-component
#     from p101160 as in the confirmed Step_02_1_1 script. It is not a new
#     dietary exposure, covariate or additional food group.
#   - No p20082, questionnaire Gate fields, other food groups, other dietary
#     indices, or external indicators are introduced.
#   - Source-cell NONMISSING status is an operational data-record indicator;
#     it is NOT proof that a valid dietary answer was provided or that a person
#     truly consumed / did not consume a food. Negative/special codes remain
#     nonmissing under the original source-field rule and are counted
#     separately for transparency.
#   - Uses the frozen MAIN 70/30 Training/Test cohorts. Full is their union.
#   - No Cox model is fitted in this step. This is a descriptive/audit step
#     before deciding whether a joint-status Cox model is estimable and
#     scientifically defensible in Step_03_1_17.
#   - No original food score, quintile, group, final category, cohort, split,
#     beta weight, diet_score or existing Cox model is modified.
#   - No participant-level EID is exported.
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
})

options(stringsAsFactors = FALSE, scipen = 999, max.print = 1000)

# -----------------------------------------------------------------------------
# 0. Paths and frozen constants
# -----------------------------------------------------------------------------

RAW_RDATA <- "./data/ukb_data_dietary_org.RData"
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
  "Step_03_2_10"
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
) %>%
  mutate(
    intake_var = prefix,
    quintile_var = paste0(prefix, "_quintile"),
    group_var = paste0(prefix, "_group"),
    category_var = paste0(prefix, "_group_range"),
    group_range_num_var = paste0(prefix, "_group_range_num")
  )

EXPECTED_PREFIX_ORDER <- c(
  "citrus_fruits", "red_orange_veg", "other_veg", "potatoes",
  "refined_grains", "eggs", "low_fat_dairy", "red_meats",
  "processed_meats", "fish_seafood", "coffee", "fruit_juices",
  "sweetened_bev", "water", "wine"
)

if (nrow(FOOD_SPECS) != 15L ||
    !identical(FOOD_SPECS$prefix, EXPECTED_PREFIX_ORDER) ||
    anyDuplicated(FOOD_SPECS$prefix) > 0L) {
  stop("STOP: Frozen final-15 food-group specification is invalid.", call. = FALSE)
}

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
      "Non-numeric values in ", column_name, ". Examples: ",
      paste(utils::head(examples, 10L), collapse = " | ")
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
  obj <- get(object_name, envir = e, inherits = FALSE)
  if (!is.data.frame(obj)) {
    stop_now("Object '", object_name, "' in ", path, " is not a data.frame.")
  }
  obj
}

get_instance_columns <- function(data, field_id) {
  expected <- paste0("p", field_id, "_i", INSTANCES)
  missing <- setdiff(expected, names(data))
  if (length(missing) > 0L) {
    stop_now(
      "Missing required i0-i4 source columns for Field ID ", field_id,
      ": ", paste(missing, collapse = " | ")
    )
  }
  expected
}

transform_field_block <- function(data, row_index, field_id,
                                  encoding_id, portion_grams) {
  cols <- get_instance_columns(data, field_id)
  block <- data[row_index, cols, drop = FALSE]
  out <- matrix(
    NA_real_, nrow = length(row_index), ncol = N_INSTANCES,
    dimnames = list(NULL, INSTANCE_LABELS)
  )

  for (j in seq_len(N_INSTANCES)) {
    col <- cols[j]
    x <- as_numeric_checked(block[[col]], col)

    # Exact recoding used by the confirmed Step_02_1_1 implementation.
    if (!(encoding_id %in% c(0, 80))) {
      x[x == 444] <- 0.25
      x[x == 555] <- 0.5
      x[x == 200] <- 2
      x[x == 300] <- 3
      x[x == 400] <- 4
      x[x == 500] <- 5
      x[x == 600] <- 6
    } else if (encoding_id == 0) {
      if (length(portion_grams) != 1L || is.na(portion_grams) ||
          !is.finite(portion_grams) || portion_grams <= 0) {
        stop_now(
          "Invalid portion_grams for encoding_id 0, Field ID ", field_id
        )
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

compare_numeric <- function(a, b, tolerance = TOL) {
  a <- as.numeric(a)
  b <- as.numeric(b)
  (is.na(a) & is.na(b)) |
    (!is.na(a) & !is.na(b) & abs(a - b) <= tolerance)
}

write_csv_safe <- function(x, filename) {
  x <- as.data.frame(x)
  if (ncol(x) == 0L) {
    x <- data.frame(note = "No rows generated for this output.",
                    stringsAsFactors = FALSE)
  }
  utils::write.csv(
    x,
    file.path(OUT_DIR, filename),
    row.names = FALSE,
    na = "",
    fileEncoding = "UTF-8"
  )
}

summarise_event_groups <- function(d, group_vars) {
  d %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      participants_n = n(),
      depression_events_n = sum(depression_status == 1L, na.rm = TRUE),
      non_events_n = sum(depression_status == 0L, na.rm = TRUE),
      outcome_missing_n = sum(is.na(depression_status)),
      event_rate_percent = calculate_event_rate(
        depression_events_n, non_events_n
      ),
      .groups = "drop"
    )
}

# -----------------------------------------------------------------------------
# 2. Load and validate mapping, source data, saved food variables and cohorts
# -----------------------------------------------------------------------------

message("[1/8] Loading frozen source mapping, dietary data and MAIN cohorts ...")

required_files <- c(RAW_RDATA, FOOD_GROUP_RDATA, MAPPING_FILE, TRAIN_RDS, TEST_RDS)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop_now(
    "Required input file(s) not found:\n",
    paste(missing_files, collapse = "\n")
  )
}

raw_data <- load_named_rdata(RAW_RDATA, RAW_OBJECT_NAME)
food_data <- load_named_rdata(FOOD_GROUP_RDATA, FOOD_GROUP_OBJECT_NAME)
mapping_all <- utils::read.csv(
  MAPPING_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("", "NA")
)
train_raw <- readRDS(TRAIN_RDS)
test_raw <- readRDS(TEST_RDS)

if (!is.data.frame(train_raw) || !is.data.frame(test_raw)) {
  stop_now("Frozen Training/Test RDS objects must be data.frames.")
}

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
if (nrow(mapping_all) != 85L) {
  stop_now("Step_03_2_7 mapping must contain exactly 85 attachment rows.")
}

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
  stop_now(
    "Effective mapping must be exactly 81 direct Field IDs plus the final ",
    "Bread roll p101160 pseudo-component selected by p20094."
  )
}
if (!identical(unique(effective_map$food_group), FOOD_SPECS$food_group)) {
  stop_now("Effective mapping does not match the frozen final-15 food-group order.")
}

required_food_vars <- unique(c(
  FOOD_SPECS$intake_var,
  FOOD_SPECS$quintile_var,
  FOOD_SPECS$group_var,
  FOOD_SPECS$category_var,
  FOOD_SPECS$group_range_num_var
))
missing_food_vars <- setdiff(required_food_vars, names(food_data))
if (length(missing_food_vars) > 0L) {
  stop_now(
    "ukb_data_food_group.RData lacks required saved final-15 score/quintile/category variables: ",
    paste(missing_food_vars, collapse = ", ")
  )
}

if (!"eid" %in% names(raw_data) || !"eid" %in% names(food_data) ||
    !all(c("eid", "depression_status") %in% names(train_raw)) ||
    !all(c("eid", "depression_status") %in% names(test_raw))) {
  stop_now("One or more input objects lack required EID/depression_status columns.")
}

normalize_object_ids <- function(x, object_name) {
  x$eid_audit <- normalize_id(x$eid)
  if (anyNA(x$eid_audit) || anyDuplicated(x$eid_audit) > 0L) {
    stop_now(object_name, " contains missing or duplicated EIDs.")
  }
  x
}

raw_data <- normalize_object_ids(raw_data, "raw_data")
food_data <- normalize_object_ids(food_data, "food_data")
train_raw <- normalize_object_ids(train_raw, "train_raw")
test_raw <- normalize_object_ids(test_raw, "test_raw")

train_raw$depression_status <- as.integer(as.character(train_raw$depression_status))
test_raw$depression_status <- as.integer(as.character(test_raw$depression_status))

if (anyNA(train_raw$depression_status) || anyNA(test_raw$depression_status) ||
    any(!train_raw$depression_status %in% c(0L, 1L)) ||
    any(!test_raw$depression_status %in% c(0L, 1L))) {
  stop_now("Frozen depression_status must be complete and coded 0/1.")
}
if (length(intersect(train_raw$eid_audit, test_raw$eid_audit)) > 0L) {
  stop_now("Training and Test EIDs overlap.")
}

full_raw <- bind_rows(train_raw, test_raw)
if (anyDuplicated(full_raw$eid_audit) > 0L) {
  stop_now("Full cohort contains duplicated EIDs.")
}

cohort_list <- list(Full = full_raw, Training = train_raw, Test = test_raw)
cohort_event_summary <- bind_rows(lapply(names(cohort_list), function(sample_name) {
  d <- cohort_list[[sample_name]]
  events <- sum(d$depression_status == 1L)
  non_events <- sum(d$depression_status == 0L)
  data.frame(
    sample = sample_name,
    participants_n = nrow(d),
    depression_events_n = events,
    non_events_n = non_events,
    event_rate_percent = calculate_event_rate(events, non_events),
    stringsAsFactors = FALSE
  )
}))

cohort_check <- cohort_event_summary %>%
  left_join(EXPECTED_COUNTS, by = "sample", suffix = c("", "_expected")) %>%
  mutate(
    counts_match = participants_n == participants_n_expected &
      depression_events_n == depression_events_n_expected
  )
if (any(!cohort_check$counts_match)) {
  stop_now("Frozen MAIN cohort/event counts do not match the established 70/30 split.")
}

raw_index <- match(food_data$eid_audit, raw_data$eid_audit)
if (anyNA(raw_index)) {
  stop_now("Some derived-food respondents are absent from original raw dietary data.")
}
if (length(setdiff(full_raw$eid_audit, food_data$eid_audit)) > 0L) {
  stop_now("Some frozen MAIN cohort EIDs are absent from ukb_data_food_group.")
}
cohort_index <- lapply(
  cohort_list,
  function(d) match(d$eid_audit, food_data$eid_audit)
)
if (any(vapply(cohort_index, anyNA, logical(1)))) {
  stop_now("At least one frozen cohort EID could not be matched to food_data.")
}

# -----------------------------------------------------------------------------
# 3. Read the saved final-15 scores and validate all saved quintile/category data
# -----------------------------------------------------------------------------

message("[2/8] Validating the saved final-15 scores, quintiles and categories ...")

n_food <- nrow(food_data)
score_matrix <- matrix(
  NA_real_, nrow = n_food, ncol = nrow(FOOD_SPECS),
  dimnames = list(NULL, FOOD_SPECS$prefix)
)
category_variable_check_rows <- list()

for (g in seq_len(nrow(FOOD_SPECS))) {
  sp <- FOOD_SPECS[g, ]
  score_matrix[, g] <- as_numeric_checked(food_data[[sp$intake_var]], sp$intake_var)

  q <- as.character(food_data[[sp$quintile_var]])
  grp <- as.character(food_data[[sp$group_var]])
  cat <- as.character(food_data[[sp$category_var]])
  cat_num <- suppressWarnings(as.numeric(as.character(food_data[[sp$group_range_num_var]])))

  category_variable_check_rows[[g]] <- data.frame(
    group_order = sp$group_order,
    food_group = sp$food_group,
    score_missing_n = sum(is.na(score_matrix[, g])),
    quintile_missing_n = sum(is.na(q)),
    original_group_missing_n = sum(is.na(grp)),
    final_category_missing_n = sum(is.na(cat)),
    final_category_num_missing_n = sum(is.na(cat_num)),
    observed_quintile_levels = paste(sort(unique(q[!is.na(q)])), collapse = " | "),
    observed_final_category_num_levels = paste(
      sort(unique(cat_num[is.finite(cat_num)])), collapse = " | "
    ),
    stringsAsFactors = FALSE
  )
}

category_variable_check <- bind_rows(category_variable_check_rows)
if (any(!is.finite(score_matrix))) {
  stop_now("One or more saved final-15 scores are missing or non-finite.")
}
if (any(score_matrix < -TOL)) {
  stop_now("One or more saved final-15 scores are negative beyond tolerance.")
}
if (any(category_variable_check$quintile_missing_n > 0L) ||
    any(category_variable_check$original_group_missing_n > 0L) ||
    any(category_variable_check$final_category_missing_n > 0L) ||
    any(category_variable_check$final_category_num_missing_n > 0L)) {
  stop_now("One or more saved final-15 quintile/group/category variables contain missing values.")
}

positive_component_n <- rowSums(score_matrix > TOL)
zero_component_n <- rowSums(abs(score_matrix) <= TOL)
if (any(positive_component_n + zero_component_n != 15L)) {
  stop_now("Final-15 component zero/positive count partition failed.")
}

# -----------------------------------------------------------------------------
# 4. Reconstruct the original 15 scores and audit source-cell nonmissingness
# -----------------------------------------------------------------------------

message("[3/8] Reconstructing original scores and auditing 81 direct fields + Bread roll ...")

# Validate exact i0-i4 source columns for every direct item and the final Bread roll.
for (fid in direct_map$source_field_id) {
  get_instance_columns(raw_data, fid)
}
bread_amount_cols <- get_instance_columns(raw_data, bread_map$source_field_id[1])
bread_selector_cols <- paste0(
  "p", bread_map$pseudo_selector_field_id[1], "_i", INSTANCES
)
missing_selector_cols <- setdiff(bread_selector_cols, names(raw_data))
if (length(missing_selector_cols) > 0L) {
  stop_now("Missing final Bread roll selector columns: ",
           paste(missing_selector_cols, collapse = " | "))
}

reconstruction_rows <- list()
group_source_rows <- list()
group_direct_any_matrix <- matrix(
  FALSE, nrow = n_food, ncol = nrow(FOOD_SPECS),
  dimnames = list(NULL, FOOD_SPECS$prefix)
)
group_selector_any <- rep(FALSE, n_food)
group_bread_selector_observed_n <- rep(0L, n_food)
group_bread_selected_amount_observed_n <- rep(0L, n_food)
group_bread_pattern <- rep(NA_character_, n_food)

global_direct_any <- rep(FALSE, n_food)
global_direct_fields_with_any_nonmissing_n <- integer(n_food)
global_direct_nonmissing_cells_n <- integer(n_food)
global_direct_negative_cells_n <- integer(n_food)

for (g in seq_len(nrow(FOOD_SPECS))) {
  sp <- FOOD_SPECS[g, ]
  rows_g <- effective_map %>%
    filter(food_group == sp$food_group) %>%
    arrange(item_order)
  direct_g <- rows_g %>%
    filter(item_type == "original_field") %>%
    arrange(item_order)
  bread_g <- rows_g %>%
    filter(item_type == "white_bread_pseudo") %>%
    arrange(item_order)

  if (nrow(direct_g) < 1L) {
    stop_now("No direct source Field IDs mapped to ", sp$food_group)
  }

  reconstructed_group_score <- rep(0, n_food)
  direct_any_group <- rep(FALSE, n_food)
  direct_fields_nonmissing_group_n <- integer(n_food)
  direct_cells_nonmissing_group_n <- integer(n_food)
  direct_negative_cells_group_n <- integer(n_food)

  for (j in seq_len(nrow(direct_g))) {
    row <- direct_g[j, ]
    x <- transform_field_block(
      data = raw_data,
      row_index = raw_index,
      field_id = row$source_field_id,
      encoding_id = as.numeric(row$encoding_id),
      portion_grams = as.numeric(row$source_portion_grams)
    )
    reconstructed_group_score <- reconstructed_group_score +
      component_mean_original(x)

    observed_cells <- !is.na(x)
    observed_instances_n <- rowSums(observed_cells)
    field_any <- observed_instances_n > 0L
    direct_any_group <- direct_any_group | field_any
    direct_fields_nonmissing_group_n <-
      direct_fields_nonmissing_group_n + as.integer(field_any)
    direct_cells_nonmissing_group_n <-
      direct_cells_nonmissing_group_n + observed_instances_n
    direct_negative_cells_group_n <-
      direct_negative_cells_group_n + rowSums(observed_cells & x < 0)

    global_direct_any <- global_direct_any | field_any
    global_direct_fields_with_any_nonmissing_n <-
      global_direct_fields_with_any_nonmissing_n + as.integer(field_any)
    global_direct_nonmissing_cells_n <-
      global_direct_nonmissing_cells_n + observed_instances_n
    global_direct_negative_cells_n <-
      global_direct_negative_cells_n + rowSums(observed_cells & x < 0)
  }

  selector_any_group <- rep(FALSE, n_food)
  selector_observed_n <- rep(0L, n_food)
  selected_amount_observed_n <- rep(0L, n_food)
  bread_pattern <- rep(NA_character_, n_food)
  bread_component_score <- rep(0, n_food)

  if (sp$food_group == "Refined grains") {
    if (nrow(direct_g) != 10L || nrow(bread_g) != 1L) {
      stop_now("Refined grains must contain ten direct items plus one Bread roll component.")
    }

    amount_matrix <- transform_field_block(
      data = raw_data,
      row_index = raw_index,
      field_id = bread_g$source_field_id[1],
      encoding_id = as.numeric(bread_g$encoding_id[1]),
      portion_grams = as.numeric(bread_g$source_portion_grams[1])
    )

    selector_block <- raw_data[raw_index, bread_selector_cols, drop = FALSE]
    selector_matrix <- matrix(
      NA_character_, nrow = n_food, ncol = N_INSTANCES,
      dimnames = list(NULL, INSTANCE_LABELS)
    )
    for (j in seq_len(N_INSTANCES)) {
      selector_matrix[, j] <- as.character(selector_block[[j]])
    }

    selected_flag <- !is.na(selector_matrix) & selector_matrix == "[1]"
    selected_amount <- matrix(
      NA_real_, nrow = n_food, ncol = N_INSTANCES,
      dimnames = list(NULL, INSTANCE_LABELS)
    )
    selected_amount[selected_flag] <- amount_matrix[selected_flag]
    bread_component_score <- component_mean_original(selected_amount)

    selector_observed_n <- rowSums(!is.na(selector_matrix))
    selected_amount_observed_n <- rowSums(
      selected_flag & !is.na(amount_matrix)
    )
    selector_any_group <- selector_observed_n > 0L
    bread_pattern_matrix <- matrix(
      "U", nrow = n_food, ncol = N_INSTANCES,
      dimnames = list(NULL, INSTANCE_LABELS)
    )
    bread_pattern_matrix[!is.na(selector_matrix) & !selected_flag] <- "N"
    bread_pattern_matrix[selected_flag & is.na(amount_matrix)] <- "A"
    bread_pattern_matrix[selected_flag & !is.na(amount_matrix) & amount_matrix == 0] <- "Z"
    bread_pattern_matrix[selected_flag & !is.na(amount_matrix) & amount_matrix > 0] <- "P"
    bread_pattern_matrix[selected_flag & !is.na(amount_matrix) & amount_matrix < 0] <- "X"
    bread_pattern <- apply(bread_pattern_matrix, 1L, paste0, collapse = "")

    reconstructed_group_score <- reconstructed_group_score + bread_component_score
    group_selector_any <- selector_any_group
    group_bread_selector_observed_n <- selector_observed_n
    group_bread_selected_amount_observed_n <- selected_amount_observed_n
    group_bread_pattern <- bread_pattern
  } else if (nrow(bread_g) != 0L) {
    stop_now("Bread roll pseudo-component appears outside Refined grains.")
  }

  saved_score <- score_matrix[, g]
  mismatch <- !compare_numeric(reconstructed_group_score, saved_score)
  reconstruction_rows[[g]] <- data.frame(
    group_order = sp$group_order,
    food_group = sp$food_group,
    prefix = sp$prefix,
    direct_field_ids_n = nrow(direct_g),
    bread_roll_pseudo_components_n = nrow(bread_g),
    effective_components_n = nrow(rows_g),
    participants_n = n_food,
    reconstruction_mismatch_n = sum(mismatch),
    max_absolute_difference = max(abs(reconstructed_group_score - saved_score)),
    reconstruction_status = if (all(!mismatch)) "PASS" else "FAIL",
    stringsAsFactors = FALSE
  )
  if (any(mismatch)) {
    stop_now("Original Step_02_1_1 reconstruction mismatch for ", sp$food_group,
             ": ", sum(mismatch), " participant(s).")
  }

  group_direct_any_matrix[, g] <- direct_any_group
  group_source_any <- direct_any_group | selector_any_group
  group_source_rows[[g]] <- data.frame(
    group_order = sp$group_order,
    food_group = sp$food_group,
    prefix = sp$prefix,
    direct_field_ids_n = nrow(direct_g),
    effective_components_n = nrow(rows_g),
    stringsAsFactors = FALSE
  )
}

reconstruction_summary <- bind_rows(reconstruction_rows)
if (nrow(reconstruction_summary) != 15L ||
    any(reconstruction_summary$reconstruction_mismatch_n != 0L)) {
  stop_now("Final-15 reconstruction audit did not pass all 15 groups.")
}

# p20094 is the selector for the final Bread roll pseudo-component. A
# nonmissing selector is retained as a nonmissing effective source record even
# when its value is not '[1]'; this is not interpreted as a completed food diary.
selector_any_global <- group_selector_any
any_effective_source_nonmissing <- global_direct_any | selector_any_global
all_effective_sources_missing <- !any_effective_source_nonmissing

# Three mutually exclusive primary joint states. The second state combines
# direct-field and selector-only nonmissing records; a separate detail variable
# retains that distinction.
joint_status <- ifelse(
  positive_component_n > 0L,
  "ANY_POSITIVE_FINAL15_COMPONENT",
  ifelse(
    any_effective_source_nonmissing,
    "ALL_15_SCORES_ZERO_WITH_ANY_NONMISSING_SOURCE_RECORD",
    "ALL_15_SCORES_ZERO_WITH_ALL_EFFECTIVE_SOURCE_RECORDS_MISSING"
  )
)

joint_source_detail <- ifelse(
  positive_component_n > 0L,
  "NOT_APPLICABLE_ANY_POSITIVE_COMPONENT",
  ifelse(
    global_direct_any,
    "ALL_15_ZERO_WITH_AT_LEAST_ONE_DIRECT_FIELD_NONMISSING",
    ifelse(
      selector_any_global,
      "ALL_15_ZERO_WITH_BREAD_SELECTOR_NONMISSING_ONLY",
      "ALL_15_ZERO_WITH_ALL_DIRECT_FIELDS_AND_BREAD_SELECTOR_MISSING"
    )
  )
)

# -----------------------------------------------------------------------------
# 5. Build frozen cohort-aligned joint-status vectors and descriptive tables
# -----------------------------------------------------------------------------

message("[4/8] Summarizing joint score states, source records and events ...")

cohort_joint_rows <- list()
cohort_detail_rows <- list()
positive_count_rows <- list()
source_coverage_rows <- list()

for (sample_name in names(cohort_list)) {
  cohort <- cohort_list[[sample_name]]
  idx <- cohort_index[[sample_name]]

  d <- data.frame(
    joint_status = joint_status[idx],
    joint_source_detail = joint_source_detail[idx],
    positive_component_n = positive_component_n[idx],
    zero_component_n = zero_component_n[idx],
    direct_fields_with_any_nonmissing_n =
      global_direct_fields_with_any_nonmissing_n[idx],
    direct_nonmissing_source_cells_n = global_direct_nonmissing_cells_n[idx],
    direct_negative_source_cells_n = global_direct_negative_cells_n[idx],
    bread_selector_nonmissing_instances_n = group_bread_selector_observed_n[idx],
    bread_selected_amount_nonmissing_instances_n =
      group_bread_selected_amount_observed_n[idx],
    bread_roll_five_instance_pattern = group_bread_pattern[idx],
    depression_status = cohort$depression_status,
    stringsAsFactors = FALSE
  )

  tab_joint <- summarise_event_groups(d, "joint_status")
  tab_joint$sample <- sample_name
  cohort_joint_rows[[length(cohort_joint_rows) + 1L]] <- tab_joint

  tab_detail <- summarise_event_groups(d, c("joint_status", "joint_source_detail"))
  tab_detail$sample <- sample_name
  cohort_detail_rows[[length(cohort_detail_rows) + 1L]] <- tab_detail

  tab_positive_n <- summarise_event_groups(d, "positive_component_n")
  tab_positive_n$sample <- sample_name
  positive_count_rows[[length(positive_count_rows) + 1L]] <- tab_positive_n

  tab_coverage <- d %>%
    group_by(joint_status) %>%
    summarise(
      participants_n = n(),
      mean_direct_fields_with_any_nonmissing_n =
        mean(direct_fields_with_any_nonmissing_n),
      median_direct_fields_with_any_nonmissing_n =
        median(direct_fields_with_any_nonmissing_n),
      mean_direct_nonmissing_source_cells_n =
        mean(direct_nonmissing_source_cells_n),
      median_direct_nonmissing_source_cells_n =
        median(direct_nonmissing_source_cells_n),
      participants_with_any_negative_source_cell_n =
        sum(direct_negative_source_cells_n > 0L),
      mean_bread_selector_nonmissing_instances_n =
        mean(bread_selector_nonmissing_instances_n),
      mean_bread_selected_amount_nonmissing_instances_n =
        mean(bread_selected_amount_nonmissing_instances_n),
      .groups = "drop"
    )
  tab_coverage$sample <- sample_name
  source_coverage_rows[[length(source_coverage_rows) + 1L]] <- tab_coverage
}

joint_status_distribution <- bind_rows(cohort_joint_rows) %>%
  select(sample, everything())
joint_source_detail_distribution <- bind_rows(cohort_detail_rows) %>%
  select(sample, everything())
positive_component_count_distribution <- bind_rows(positive_count_rows) %>%
  select(sample, everything())
source_coverage_by_joint_status <- bind_rows(source_coverage_rows) %>%
  select(sample, everything())

# -----------------------------------------------------------------------------
# 6. Audit saved quintile / group / final-category allocation without recoding
# -----------------------------------------------------------------------------

message("[5/8] Auditing original saved Q1-Q5 and final category allocations ...")

quintile_by_joint_rows <- list()
category_by_joint_rows <- list()
joint_zero_category_rows <- list()
all_group_zero_quintile_rows <- list()
all_group_zero_category_rows <- list()
zero_first_category_rows <- list()

for (sample_name in names(cohort_list)) {
  cohort <- cohort_list[[sample_name]]
  idx <- cohort_index[[sample_name]]
  cohort_joint <- joint_status[idx]

  for (g in seq_len(nrow(FOOD_SPECS))) {
    sp <- FOOD_SPECS[g, ]
    score <- score_matrix[idx, g]
    quintile <- as.character(food_data[[sp$quintile_var]][idx])
    original_group <- as.character(food_data[[sp$group_var]][idx])
    final_category <- as.character(food_data[[sp$category_var]][idx])
    final_category_num <- suppressWarnings(
      as.numeric(as.character(food_data[[sp$group_range_num_var]][idx]))
    )

    d <- data.frame(
      sample = sample_name,
      group_order = sp$group_order,
      food_group = sp$food_group,
      joint_status = cohort_joint,
      food_group_score_status = ifelse(score > TOL, "POSITIVE", "ZERO"),
      quintile = quintile,
      original_group = original_group,
      final_category = final_category,
      final_category_num = final_category_num,
      depression_status = cohort$depression_status,
      stringsAsFactors = FALSE
    )

    qtab <- summarise_event_groups(
      d,
      c("sample", "group_order", "food_group", "joint_status", "quintile")
    )
    quintile_by_joint_rows[[length(quintile_by_joint_rows) + 1L]] <- qtab

    ctab <- summarise_event_groups(
      d,
      c("sample", "group_order", "food_group", "joint_status",
        "original_group", "final_category", "final_category_num")
    )
    category_by_joint_rows[[length(category_by_joint_rows) + 1L]] <- ctab

    # Participants with all 15 saved scores equal to zero: all 15 group scores
    # are zero by definition, but their saved Q1-Q5 and final-category labels
    # are still read and reported exactly as stored.
    d_joint_zero <- d %>%
      filter(joint_status != "ANY_POSITIVE_FINAL15_COMPONENT")
    if (nrow(d_joint_zero) > 0L) {
      jtab <- summarise_event_groups(
        d_joint_zero,
        c("sample", "group_order", "food_group", "joint_status", "quintile",
          "original_group", "final_category", "final_category_num")
      )
      joint_zero_category_rows[[length(joint_zero_category_rows) + 1L]] <- jtab
    }

    # All participants with a zero score in this individual food group,
    # regardless of their scores in the other 14 groups.
    d_group_zero <- d %>% filter(food_group_score_status == "ZERO")
    if (nrow(d_group_zero) > 0L) {
      qzero <- summarise_event_groups(
        d_group_zero,
        c("sample", "group_order", "food_group", "quintile")
      )
      all_group_zero_quintile_rows[[length(all_group_zero_quintile_rows) + 1L]] <- qzero

      czero <- summarise_event_groups(
        d_group_zero,
        c("sample", "group_order", "food_group", "original_group",
          "final_category", "final_category_num")
      )
      all_group_zero_category_rows[[length(all_group_zero_category_rows) + 1L]] <- czero
    }

    all_saved_category_num <- suppressWarnings(
      as.numeric(as.character(food_data[[sp$group_range_num_var]]))
    )
    min_saved_category_num <- min(all_saved_category_num, na.rm = TRUE)
    zero_num <- final_category_num[score <= TOL]
    zero_cat <- final_category[score <= TOL]
    zero_q <- quintile[score <= TOL]
    zero_n <- sum(score <= TOL)
    in_first <- !is.na(zero_num) & zero_num == min_saved_category_num

    zero_first_category_rows[[length(zero_first_category_rows) + 1L]] <- data.frame(
      sample = sample_name,
      group_order = sp$group_order,
      food_group = sp$food_group,
      zero_score_participants_n = zero_n,
      minimum_saved_final_category_num = min_saved_category_num,
      zero_score_in_first_final_category_n = sum(in_first),
      zero_score_not_in_first_final_category_n = sum(!in_first),
      zero_score_final_category_missing_n = sum(is.na(zero_num)),
      zero_score_in_first_final_category_percent =
        if (zero_n > 0L) 100 * mean(in_first) else NA_real_,
      distinct_final_category_num_among_zero_scores_n =
        length(unique(zero_num[!is.na(zero_num)])),
      distinct_final_category_labels_among_zero_scores_n =
        length(unique(zero_cat[!is.na(zero_cat)])),
      distinct_quintile_labels_among_zero_scores_n =
        length(unique(zero_q[!is.na(zero_q)])),
      zero_score_quintile_labels = paste(
        sort(unique(zero_q[!is.na(zero_q)])), collapse = " | "
      ),
      zero_score_final_category_labels = paste(
        sort(unique(zero_cat[!is.na(zero_cat)])), collapse = " | "
      ),
      zero_score_all_assigned_to_first_final_category =
        zero_n > 0L && all(in_first),
      zero_score_category_check_status = if (zero_n == 0L) {
        "NOT_APPLICABLE_NO_ZERO_SCORE"
      } else if (all(in_first)) {
        "PASS_ALL_ZERO_SCORES_IN_FIRST_FINAL_CATEGORY"
      } else {
        "REVIEW_REQUIRED_ZERO_SCORES_SPAN_MULTIPLE_FINAL_CATEGORIES"
      },
      stringsAsFactors = FALSE
    )
  }
}

quintile_allocation_by_joint_status <- bind_rows(quintile_by_joint_rows)
final_category_allocation_by_joint_status <- bind_rows(category_by_joint_rows)
joint_zero_quintile_category_allocation <- bind_rows(joint_zero_category_rows)
individual_group_zero_quintile_allocation <- bind_rows(all_group_zero_quintile_rows)
individual_group_zero_category_allocation <- bind_rows(all_group_zero_category_rows)
zero_score_first_category_check <- bind_rows(zero_first_category_rows)

# -----------------------------------------------------------------------------
# 7. Joint-zero source detail and component-level status crosswalks
# -----------------------------------------------------------------------------

message("[6/8] Building joint-zero source detail and component crosswalks ...")

joint_zero_source_detail_rows <- list()
component_status_by_joint_rows <- list()
bread_selector_pattern_rows <- list()

for (sample_name in names(cohort_list)) {
  cohort <- cohort_list[[sample_name]]
  idx <- cohort_index[[sample_name]]

  d_detail <- data.frame(
    joint_status = joint_status[idx],
    joint_source_detail = joint_source_detail[idx],
    direct_fields_with_any_nonmissing_n =
      global_direct_fields_with_any_nonmissing_n[idx],
    direct_nonmissing_source_cells_n = global_direct_nonmissing_cells_n[idx],
    direct_negative_source_cells_n = global_direct_negative_cells_n[idx],
    bread_selector_nonmissing_instances_n = group_bread_selector_observed_n[idx],
    bread_selected_amount_nonmissing_instances_n =
      group_bread_selected_amount_observed_n[idx],
    depression_status = cohort$depression_status,
    stringsAsFactors = FALSE
  ) %>%
    filter(joint_status != "ANY_POSITIVE_FINAL15_COMPONENT")

  if (nrow(d_detail) > 0L) {
    tab <- d_detail %>%
      group_by(joint_status, joint_source_detail,
               direct_fields_with_any_nonmissing_n,
               bread_selector_nonmissing_instances_n) %>%
      summarise(
        participants_n = n(),
        depression_events_n = sum(depression_status == 1L),
        non_events_n = sum(depression_status == 0L),
        mean_direct_nonmissing_source_cells_n =
          mean(direct_nonmissing_source_cells_n),
        participants_with_negative_source_cells_n =
          sum(direct_negative_source_cells_n > 0L),
        mean_bread_selected_amount_nonmissing_instances_n =
          mean(bread_selected_amount_nonmissing_instances_n),
        event_rate_percent = calculate_event_rate(
          depression_events_n, non_events_n
        ),
        .groups = "drop"
      )
    tab$sample <- sample_name
    joint_zero_source_detail_rows[[length(joint_zero_source_detail_rows) + 1L]] <- tab
  }

  # Summarize Bread roll selector five-instance patterns only within the joint
  # zero-score population. U/N/A/Z/P/X retain the Step_03_1_14 definitions.
  bread_d <- data.frame(
    joint_status = joint_status[idx],
    bread_roll_five_instance_pattern = group_bread_pattern[idx],
    depression_status = cohort$depression_status,
    stringsAsFactors = FALSE
  ) %>%
    filter(joint_status != "ANY_POSITIVE_FINAL15_COMPONENT")
  if (nrow(bread_d) > 0L) {
    btab <- summarise_event_groups(
      bread_d,
      c("joint_status", "bread_roll_five_instance_pattern")
    )
    btab$sample <- sample_name
    bread_selector_pattern_rows[[length(bread_selector_pattern_rows) + 1L]] <- btab
  }

  # Group-level source coverage crosswalk among the three joint statuses.
  for (g in seq_len(nrow(FOOD_SPECS))) {
    sp <- FOOD_SPECS[g, ]
    score <- score_matrix[idx, g]
    direct_any <- group_direct_any_matrix[idx, g]
    selector_any <- if (sp$prefix == "refined_grains") {
      group_selector_any[idx]
    } else {
      rep(FALSE, length(idx))
    }
    source_detail <- ifelse(
      direct_any,
      "DIRECT_SOURCE_FIELD_NONMISSING",
      ifelse(selector_any, "BREAD_SELECTOR_NONMISSING_ONLY", "NO_EFFECTIVE_SOURCE_RECORD_NONMISSING")
    )
    d_group <- data.frame(
      sample = sample_name,
      group_order = sp$group_order,
      food_group = sp$food_group,
      joint_status = joint_status[idx],
      food_group_score_status = ifelse(score > TOL, "POSITIVE", "ZERO"),
      group_source_detail = source_detail,
      depression_status = cohort$depression_status,
      stringsAsFactors = FALSE
    )
    ctab <- summarise_event_groups(
      d_group,
      c("sample", "group_order", "food_group", "joint_status",
        "food_group_score_status", "group_source_detail")
    )
    component_status_by_joint_rows[[length(component_status_by_joint_rows) + 1L]] <- ctab
  }
}

joint_zero_source_detail_by_cohort <- bind_rows(joint_zero_source_detail_rows)
refined_bread_pattern_among_joint_zero <- bind_rows(bread_selector_pattern_rows)
component_source_status_by_joint_status <- bind_rows(component_status_by_joint_rows)

# -----------------------------------------------------------------------------
# 8. Automated QC, outputs and run report
# -----------------------------------------------------------------------------

message("[7/8] Running final cohort, reconstruction, partition and category QC ...")

joint_partition_qc <- bind_rows(lapply(names(cohort_list), function(sample_name) {
  d <- cohort_list[[sample_name]]
  idx <- cohort_index[[sample_name]]
  n <- nrow(d)
  n_positive <- sum(joint_status[idx] == "ANY_POSITIVE_FINAL15_COMPONENT")
  n_zero_any_source <- sum(
    joint_status[idx] == "ALL_15_SCORES_ZERO_WITH_ANY_NONMISSING_SOURCE_RECORD"
  )
  n_zero_all_missing <- sum(
    joint_status[idx] == "ALL_15_SCORES_ZERO_WITH_ALL_EFFECTIVE_SOURCE_RECORDS_MISSING"
  )
  data.frame(
    sample = sample_name,
    participants_n = n,
    any_positive_component_n = n_positive,
    all_15_zero_any_nonmissing_source_record_n = n_zero_any_source,
    all_15_zero_all_effective_source_records_missing_n = n_zero_all_missing,
    joint_status_partition_sum_n = n_positive + n_zero_any_source + n_zero_all_missing,
    partition_matches_cohort_n =
      (n_positive + n_zero_any_source + n_zero_all_missing) == n,
    all_joint_zero_have_15_zero_components = all(
      zero_component_n[idx][joint_status[idx] != "ANY_POSITIVE_FINAL15_COMPONENT"] == 15L
    ),
    all_positive_status_have_at_least_one_positive_component = all(
      positive_component_n[idx][joint_status[idx] == "ANY_POSITIVE_FINAL15_COMPONENT"] >= 1L
    ),
    stringsAsFactors = FALSE
  )
}))

zero_first_category_qc <- zero_score_first_category_check %>%
  group_by(sample) %>%
  summarise(
    food_groups_audited_n = n(),
    food_groups_all_zero_scores_in_first_final_category_n = sum(
      zero_score_category_check_status == "PASS_ALL_ZERO_SCORES_IN_FIRST_FINAL_CATEGORY"
    ),
    food_groups_requiring_category_review_n = sum(
      zero_score_category_check_status ==
        "REVIEW_REQUIRED_ZERO_SCORES_SPAN_MULTIPLE_FINAL_CATEGORIES"
    ),
    .groups = "drop"
  )

qc_summary <- data.frame(
  check = c(
    "Original attachment mapping contains 85 rows",
    "Effective score mapping is exactly 81 direct + 1 Bread roll component",
    "Final-15 food-group order matches frozen specification",
    "All 15 saved score variables are present and finite",
    "All 15 saved quintile/group/final-category variables are present",
    "All required direct i0-i4 source columns are present",
    "Final Bread roll p101160 and p20094 i0-i4 columns are present",
    "All 15 reconstructed group scores match saved Step_02_1_1 scores",
    "Frozen MAIN cohort/event counts match",
    "Joint status categories partition each cohort exactly",
    "All joint-zero participants have exactly 15 zero group scores",
    "All positive-status participants have at least one positive group score",
    "Saved quintile/category values are read-only; no recoding performed",
    "No participant-level EID output is written",
    "Zero-score first-category allocation is reported descriptively, not forced"
  ),
  status = c(
    ifelse(nrow(mapping_all) == 85L, "PASS", "FAIL"),
    ifelse(nrow(effective_map) == 82L && nrow(direct_map) == 81L && nrow(bread_map) == 1L, "PASS", "FAIL"),
    ifelse(identical(unique(effective_map$food_group), FOOD_SPECS$food_group), "PASS", "FAIL"),
    ifelse(all(is.finite(score_matrix)), "PASS", "FAIL"),
    ifelse(all(category_variable_check$quintile_missing_n == 0L) &&
             all(category_variable_check$original_group_missing_n == 0L) &&
             all(category_variable_check$final_category_missing_n == 0L) &&
             all(category_variable_check$final_category_num_missing_n == 0L), "PASS", "FAIL"),
    ifelse(nrow(direct_map) == 81L, "PASS", "FAIL"),
    ifelse(length(bread_amount_cols) == 5L && length(bread_selector_cols) == 5L, "PASS", "FAIL"),
    ifelse(sum(reconstruction_summary$reconstruction_mismatch_n) == 0L, "PASS", "FAIL"),
    ifelse(all(cohort_check$counts_match), "PASS", "FAIL"),
    ifelse(all(joint_partition_qc$partition_matches_cohort_n), "PASS", "FAIL"),
    ifelse(all(joint_partition_qc$all_joint_zero_have_15_zero_components), "PASS", "FAIL"),
    ifelse(all(joint_partition_qc$all_positive_status_have_at_least_one_positive_component), "PASS", "FAIL"),
    "PASS",
    "PASS",
    "PASS"
  ),
  stringsAsFactors = FALSE
)

if (any(qc_summary$status == "FAIL")) {
  stop_now("One or more Step_03_2_10 QC checks failed. Review qc_summary before interpretation.")
}

# Write all output tables. No EID or participant-level row data are exported.
write_csv_safe(cohort_event_summary, "01_frozen_main_cohort_event_summary.csv")
write_csv_safe(joint_status_distribution, "02_joint_15_score_status_by_cohort.csv")
write_csv_safe(joint_source_detail_distribution, "03_joint_zero_source_detail_by_cohort.csv")
write_csv_safe(positive_component_count_distribution, "04_number_of_positive_components_by_cohort.csv")
write_csv_safe(source_coverage_by_joint_status, "05_source_record_coverage_by_joint_status.csv")
write_csv_safe(reconstruction_summary, "06_final15_original_score_reconstruction_qc.csv")
write_csv_safe(category_variable_check, "07_saved_final15_quintile_category_variable_qc.csv")
write_csv_safe(quintile_allocation_by_joint_status, "08_original_quintile_allocation_by_joint_status.csv")
write_csv_safe(final_category_allocation_by_joint_status, "09_original_final_category_allocation_by_joint_status.csv")
write_csv_safe(joint_zero_quintile_category_allocation, "10_joint_zero_participant_quintile_final_category_allocation.csv")
write_csv_safe(individual_group_zero_quintile_allocation, "11_individual_food_group_zero_score_quintile_allocation.csv")
write_csv_safe(individual_group_zero_category_allocation, "12_individual_food_group_zero_score_final_category_allocation.csv")
write_csv_safe(zero_score_first_category_check, "13_zero_score_first_final_category_check.csv")
write_csv_safe(zero_first_category_qc, "14_zero_score_first_category_cohort_summary.csv")
write_csv_safe(joint_zero_source_detail_by_cohort, "15_joint_zero_source_record_detail_event_summary.csv")
write_csv_safe(refined_bread_pattern_among_joint_zero, "16_refined_grains_bread_roll_pattern_among_joint_zero.csv")
write_csv_safe(component_source_status_by_joint_status, "17_component_source_status_by_joint_status.csv")
write_csv_safe(joint_partition_qc, "18_joint_status_partition_qc.csv")
write_csv_safe(cohort_check, "19_frozen_main_cohort_count_qc.csv")
write_csv_safe(qc_summary, "20_Step_03_2_10_qc_summary.csv")

run_report <- c(
  "Step_03_2_10 V1.0 completed.",
  "Purpose: joint zero-score / source-record / saved quintile-category audit for the frozen final 15 RWDID groups.",
  paste0("Original dietary RData object: ", RAW_OBJECT_NAME),
  paste0("Food-group RData object: ", FOOD_GROUP_OBJECT_NAME),
  "Mapping: 85 original-table rows; 81 direct Field IDs + final Bread roll p101160 selected by p20094 = 82 effective components.",
  "Only dietary instances i0-i4 are used.",
  "Saved quintiles, group labels, final categories and category numbers are read as stored; none are recalculated or modified.",
  "Source-cell nonmissingness is an operational record indicator, not proof of a valid response or true consumption status.",
  "p20094 is used only to reproduce the final Bread roll pseudo-component and to report its selector record pattern.",
  "No questionnaire Gate, p20082, other food groups, other dietary indices or external indicators are used.",
  "No Cox model is fitted in this step. Step_03_1_10 should be considered only after reviewing joint-group sizes, events, and source-detail interpretation.",
  "No original score, quintile, category, cohort, beta weight, diet_score or prior Cox result was modified.",
  "No participant-level EID was exported.",
  paste0("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE))
)
writeLines(run_report, file.path(OUT_DIR, "21_Step_03_2_10_run_report.txt"), useBytes = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"), useBytes = TRUE)

cat("\n============================================================\n")
cat("Step_03_2_10 final15 joint zero-score/source/quintile audit V1.0 completed\n")
cat("Full N/events: ", nrow(full_raw), "/", sum(full_raw$depression_status == 1L), "\n", sep = "")
cat("Training N/events: ", nrow(train_raw), "/", sum(train_raw$depression_status == 1L), "\n", sep = "")
cat("Test N/events: ", nrow(test_raw), "/", sum(test_raw$depression_status == 1L), "\n", sep = "")
cat("Final-15 reconstruction mismatches: ", sum(reconstruction_summary$reconstruction_mismatch_n), "\n", sep = "")
cat("Effective components: ", nrow(effective_map), " (81 direct + 1 final Bread roll)\n", sep = "")
cat("Joint status categories: ", length(unique(joint_status)), "\n", sep = "")
cat("QC: all required checks PASS\n")
cat("Note: zero-score first-category allocation is reported as a result, not enforced as a pass criterion.\n")
cat("No Cox model fitted; review outputs before planning Step_03_1_17.\n")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("============================================================\n")
