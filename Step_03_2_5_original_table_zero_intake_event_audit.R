# =============================================================================
# Step_03_2_5 original-table-based zero-intake classification and event audit
# V1.0
#
# PURPOSE
#   1. Audit zero/positive intake and depression-event counts for all 34
#      original food groups already derived in ukb_data_food_group.RData.
#   2. Split event counts by zero vs positive intake within each original
#      quintile and final category, so Q1 event counts are not misinterpreted
#      as zero-intake event counts when Q1 contains positive consumers.
#   3. For the three reviewer-focused groups (fish/seafood, organ meats,
#      olive oil), reconstruct raw item responses using ONLY Field IDs in the
#      user's original food classification table.
#   4. Classify target-group derived zeros by observed raw-field pattern:
#        - all mapped raw fields/instances missing;
#        - observed raw values are all zero;
#        - observed raw values include non-zero/special values;
#        - positive, missing, or negative derived total.
#   5. Use only original-table food groups as contextual cross-audit evidence:
#        - breaded/battered fish remain in Fried and fast foods;
#        - red meats, processed meats, and Poultry remain separate groups.
#   6. Report participant counts, events, non-events, missing outcomes, and
#      event rates in the frozen full eligible, training, and test cohorts.
#
# STRICT SCOPE
#   - No questionnaire Gate fields or fields outside the original food table.
#   - No dietary field outside the user's original food classification table.
#   - No food-group reclassification or changes to the frozen 70/30 split.
#   - No changes to source data, original quintiles/categories, or Cox models.
#   - No Cox model refitting. Model-specific complete-case subsets are not
#     reconstructed here; event counts are reported in Full/Training/Test.
#
# ORIGINAL DERIVATION REPRODUCED FOR THE 7 RAW-AUDIT GROUPS
#   - Non-continuous fields (encoding_id not 0 or 80):
#       444 -> 0.25; 555 -> 0.5; 200 -> 2; 300 -> 3;
#       400 -> 4; 500 -> 5; 600 -> 6
#   - Continuous fields (encoding_id == 0): divide by portion_grams only when
#     exactly one valid portion_grams value is available.
#   - Item component = rowMeans(all columns beginning p<FieldID>, na.rm=TRUE),
#     with all-missing component means replaced by zero.
#   - Food-group total = rowSums(components belonging to that exact group).
#
# INPUTS (run from project root)
#   ./data/ukb_data_dietary_org.RData
#   ./data/ukb_data_food_group.RData
#   ./data/Step_01_1_file_id_and_description_dietary.csv
#   ./data/Step_01_1_file_id_and_description_dietary_portion_data.csv
#   ./data/field.csv
#   ./results/Step_03/ukb_70_30_split/main/ukb_depression_training_cohort.rds
#   ./results/Step_03/ukb_70_30_split/main/ukb_depression_test_cohort.rds
#
# OUTPUT
#   ./results/Step_03/Step_03_2_5_original_table_zero_intake_event_audit_v1_0/
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
})

options(stringsAsFactors = FALSE, scipen = 999)

# -----------------------------------------------------------------------------
# 0. Paths
# -----------------------------------------------------------------------------

RAW_RDATA <- "./data/ukb_data_dietary_org.RData"
FOOD_GROUP_RDATA <- "./data/ukb_data_food_group.RData"
DIETARY_METADATA <- "./data/Step_01_1_file_id_and_description_dietary.csv"
PORTION_METADATA <- "./data/Step_01_1_file_id_and_description_dietary_portion_data.csv"
FIELD_METADATA <- "./data/field.csv"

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
  "Step_03_2_5"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. The same 34 derived food groups audited in Step_03_2_1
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
    category_var = paste0(prefix, "_group_range")
  )

if (nrow(food_specs) != 34L ||
    dplyr::n_distinct(food_specs$prefix) != 34L) {
  stop("STOP: Expected exactly 34 unique original food groups.")
}

# Final 15 RWDID components, in the frozen manuscript order.
# These are a subset of the 34 original food groups above.
final_rwdid_15 <- c(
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

if (length(final_rwdid_15) != 15L ||
    !all(final_rwdid_15 %in% food_specs$prefix)) {
  stop("STOP: Final RWDID 15-component specification is inconsistent with the 34 original groups.")
}

food_specs$is_final_rwdid_component <- food_specs$prefix %in% final_rwdid_15

# -----------------------------------------------------------------------------
# 2. Exact original-table Field ID mapping for the 7 raw-audit/context groups
# -----------------------------------------------------------------------------

expected_map <- tibble::tribble(
  ~food_group,               ~field_id, ~description,
  "Fish and other seafood",  "103150",  "Tinned tuna intake",
  "Fish and other seafood",  "103160",  "Oily fish intake",
  "Fish and other seafood",  "103190",  "White fish intake",
  "Fish and other seafood",  "103230",  "Other fish intake",
  "Fish and other seafood",  "103200",  "Prawns intake",
  "Fish and other seafood",  "103210",  "Lobster/crab intake",
  "Fish and other seafood",  "103220",  "Shellfish intake",

  "Organ meats",             "103090",  "Liver intake",
  "Organ meats",             "103100",  "Other meat intake",

  "Olive oil",               "26110",   "Olive oil (drizzling/dunking)",

  "Fried and fast foods",    "104020",  "Fried potatoes intake",
  "Fried and fast foods",    "103050",  "Crumbed or deep-fried poultry intake",
  "Fried and fast foods",    "103170",  "Breaded fish intake",
  "Fried and fast foods",    "103180",  "Battered fish intake",
  "Fried and fast foods",    "102460",  "Crisp intake",

  "Red meats",               "103020",  "Beef intake",
  "Red meats",               "103030",  "Pork intake",
  "Red meats",               "103040",  "Lamb intake",

  "Processed meats",         "103010",  "Sausage intake",
  "Processed meats",         "103070",  "Bacon intake",
  "Processed meats",         "103080",  "Ham intake",

  "Poultry",                 "103060",  "Poultry intake"
) %>%
  mutate(field_id_chr = as.character(field_id))

primary_groups <- c(
  "Fish and other seafood",
  "Organ meats",
  "Olive oil"
)

context_groups <- c(
  "Fried and fast foods",
  "Red meats",
  "Processed meats",
  "Poultry"
)

all_raw_audit_groups <- c(primary_groups, context_groups)

group_prefix <- c(
  "Fish and other seafood" = "fish_seafood",
  "Organ meats" = "organ_meats",
  "Olive oil" = "olive_oil",
  "Fried and fast foods" = "fried_fast_foods",
  "Red meats" = "red_meats",
  "Processed meats" = "processed_meats",
  "Poultry" = "poultry"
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

to_numeric_checked <- function(x, column_name) {
  if (is.numeric(x)) {
    return(as.numeric(x))
  }

  original_nonmissing <- !is.na(x)
  converted <- suppressWarnings(as.numeric(as.character(x)))
  bad <- original_nonmissing & is.na(converted)

  if (any(bad)) {
    examples <- unique(as.character(x[bad]))
    stop_now(
      "Non-numeric values encountered in raw column ",
      column_name, ". Examples: ",
      paste(utils::head(examples, 10), collapse = " | ")
    )
  }

  converted
}

load_named_rdata <- function(path, object_name) {
  if (!file.exists(path)) {
    stop_now("Required file not found: ", path)
  }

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

get_original_prefix_columns <- function(data, field_id) {
  prefix <- paste0("p", field_id)
  names(data)[startsWith(names(data), prefix)]
}

collapse_unique <- function(x, sep = " | ") {
  z <- unique(as.character(x[!is.na(x) & as.character(x) != ""]))
  if (length(z) == 0L) return(NA_character_)
  paste(z, collapse = sep)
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

event_rate <- function(events, non_events) {
  denom <- events + non_events
  ifelse(denom > 0, 100 * events / denom, NA_real_)
}

# -----------------------------------------------------------------------------
# 4. Load source data and validate EIDs / frozen split
# -----------------------------------------------------------------------------

message("[1/10] Loading original dietary, derived food-group, and split data ...")

raw_data <- load_named_rdata(RAW_RDATA, "ukb_data")
food_data <- load_named_rdata(FOOD_GROUP_RDATA, "ukb_data_food_group")

if (!file.exists(TRAIN_RDS)) stop_now("Training RDS not found: ", TRAIN_RDS)
if (!file.exists(TEST_RDS)) stop_now("Test RDS not found: ", TEST_RDS)

train_data <- readRDS(TRAIN_RDS)
test_data <- readRDS(TEST_RDS)

# Keep the audit outcome coding numeric and local to these in-memory objects.
if ("depression_status" %in% names(train_data)) {
  train_data$depression_status <- as_numeric_safe(train_data$depression_status)
}
if ("depression_status" %in% names(test_data)) {
  test_data$depression_status <- as_numeric_safe(test_data$depression_status)
}

if (!"eid" %in% names(raw_data) || !"eid" %in% names(food_data)) {
  stop_now("Raw and derived food-group data must both contain eid.")
}
if (!all(c("eid", "depression_status") %in% names(train_data))) {
  stop_now("Training RDS must contain eid and depression_status.")
}
if (!all(c("eid", "depression_status") %in% names(test_data))) {
  stop_now("Test RDS must contain eid and depression_status.")
}

raw_data$eid_audit <- normalize_id(raw_data$eid)
food_data$eid_audit <- normalize_id(food_data$eid)
train_data$eid_audit <- normalize_id(train_data$eid)
test_data$eid_audit <- normalize_id(test_data$eid)

if (anyNA(raw_data$eid_audit) || anyDuplicated(raw_data$eid_audit) > 0L) {
  stop_now("Raw dietary data contain missing or duplicated EIDs.")
}
if (anyNA(food_data$eid_audit) || anyDuplicated(food_data$eid_audit) > 0L) {
  stop_now("Derived food-group data contain missing or duplicated EIDs.")
}
if (anyNA(train_data$eid_audit) || anyDuplicated(train_data$eid_audit) > 0L) {
  stop_now("Training RDS contains missing or duplicated EIDs.")
}
if (anyNA(test_data$eid_audit) || anyDuplicated(test_data$eid_audit) > 0L) {
  stop_now("Test RDS contains missing or duplicated EIDs.")
}
if (length(intersect(train_data$eid_audit, test_data$eid_audit)) > 0L) {
  stop_now("Training and test EIDs overlap.")
}

full_data <- bind_rows(train_data, test_data)

if (anyDuplicated(full_data$eid_audit) > 0L) {
  stop_now("Full eligible cohort has duplicated EIDs after combining train/test.")
}

if (length(setdiff(full_data$eid_audit, food_data$eid_audit)) > 0L) {
  stop_now(
    "Some eligible participants are absent from ukb_data_food_group.RData: ",
    length(setdiff(full_data$eid_audit, food_data$eid_audit))
  )
}
if (length(setdiff(food_data$eid_audit, raw_data$eid_audit)) > 0L) {
  stop_now(
    "Some derived food-group participants are absent from raw dietary data: ",
    length(setdiff(food_data$eid_audit, raw_data$eid_audit))
  )
}

if (any(!is.na(full_data$depression_status) &
        !(full_data$depression_status %in% c(0, 1)))) {
  stop_now("depression_status contains values other than 0, 1, or NA.")
}

raw_index <- match(food_data$eid_audit, raw_data$eid_audit)
if (anyNA(raw_index)) stop_now("Raw/derived EID matching failed.")
raw_cohort <- raw_data[raw_index, , drop = FALSE]

if (!identical(raw_cohort$eid_audit, food_data$eid_audit)) {
  stop_now("Raw/derived EID order validation failed.")
}

food_index_full <- match(full_data$eid_audit, food_data$eid_audit)
if (anyNA(food_index_full)) stop_now("Eligible/derived EID matching failed.")

message("  Raw dietary N: ", nrow(raw_data))
message("  Original food-group derivation N: ", nrow(food_data))
message("  Training N: ", nrow(train_data))
message("  Test N: ", nrow(test_data))
message("  Full eligible N: ", nrow(full_data))

# -----------------------------------------------------------------------------
# 5. Validate the 34 original derived food-group variables and split retention
# -----------------------------------------------------------------------------

message("[2/10] Validating all 34 original food-group variables ...")

required_derived <- unique(c(
  food_specs$intake_var,
  food_specs$quintile_var,
  food_specs$original_group_var,
  food_specs$category_var
))

missing_derived <- setdiff(required_derived, names(food_data))
if (length(missing_derived) > 0L) {
  stop_now(
    "Derived food-group source is missing original variables: ",
    paste(missing_derived, collapse = ", ")
  )
}

validate_split_coding <- function(split_data, split_name) {
  ids <- split_data$eid_audit
  src_idx <- match(ids, food_data$eid_audit)
  if (anyNA(src_idx)) stop_now(split_name, " EID matching failed.")

  result <- vector("list", nrow(food_specs))

  for (i in seq_len(nrow(food_specs))) {
    sp <- food_specs[i, ]

    needed <- c(
      sp$intake_var,
      sp$quintile_var,
      sp$original_group_var,
      sp$category_var
    )

    missing_split <- setdiff(needed, names(split_data))
    if (length(missing_split) > 0L) {
      stop_now(
        split_name, " RDS is missing food variables for ",
        sp$food_group, ": ", paste(missing_split, collapse = ", ")
      )
    }

    compare_numeric <- function(a, b) {
      a <- as_numeric_safe(a)
      b <- as_numeric_safe(b)
      (is.na(a) & is.na(b)) |
        (!is.na(a) & !is.na(b) & abs(a - b) <= 1e-12)
    }

    compare_character <- function(a, b) {
      a <- as.character(a)
      b <- as.character(b)
      (is.na(a) & is.na(b)) |
        (!is.na(a) & !is.na(b) & a == b)
    }

    intake_equal <- compare_numeric(
      split_data[[sp$intake_var]],
      food_data[[sp$intake_var]][src_idx]
    )
    quintile_equal <- compare_character(
      split_data[[sp$quintile_var]],
      food_data[[sp$quintile_var]][src_idx]
    )
    group_equal <- compare_character(
      split_data[[sp$original_group_var]],
      food_data[[sp$original_group_var]][src_idx]
    )
    category_equal <- compare_character(
      split_data[[sp$category_var]],
      food_data[[sp$category_var]][src_idx]
    )

    result[[i]] <- data.frame(
      split = split_name,
      food_group = sp$food_group,
      participants_n = nrow(split_data),
      intake_mismatch_n = sum(!intake_equal),
      quintile_mismatch_n = sum(!quintile_equal),
      original_group_mismatch_n = sum(!group_equal),
      final_category_mismatch_n = sum(!category_equal),
      coding_matches_source = all(intake_equal) &&
        all(quintile_equal) && all(group_equal) && all(category_equal),
      stringsAsFactors = FALSE
    )
  }

  bind_rows(result)
}

split_coding_validation <- bind_rows(
  validate_split_coding(train_data, "training"),
  validate_split_coding(test_data, "test")
)

write.csv(
  split_coding_validation,
  file.path(OUT_DIR, "01_frozen_split_food_coding_validation.csv"),
  row.names = FALSE,
  na = ""
)

if (any(!split_coding_validation$coding_matches_source)) {
  stop_now(
    "Training/test food coding differs from the original food-group source. ",
    "Inspect 01_frozen_split_food_coding_validation.csv before proceeding."
  )
}

# -----------------------------------------------------------------------------
# 6. Build long data for all 34 original food groups and audit zero/positive
#    event counts in Full, Training, and Test.
# -----------------------------------------------------------------------------

message("[3/10] Auditing zero/positive intake and events for all 34 groups ...")

make_sample_long <- function(outcome_data, sample_name) {
  ids <- outcome_data$eid_audit
  src_idx <- match(ids, food_data$eid_audit)

  rows <- vector("list", nrow(food_specs))

  for (i in seq_len(nrow(food_specs))) {
    sp <- food_specs[i, ]

    intake <- as_numeric_safe(food_data[[sp$intake_var]][src_idx])
    quintile <- as.character(food_data[[sp$quintile_var]][src_idx])
    original_group <- as.character(
      food_data[[sp$original_group_var]][src_idx]
    )
    final_category <- as.character(
      food_data[[sp$category_var]][src_idx]
    )

    intake_status <- dplyr::case_when(
      is.na(intake) ~ "INTAKE_MISSING",
      intake == 0 ~ "ZERO_INTAKE",
      intake > 0 ~ "POSITIVE_INTAKE",
      intake < 0 ~ "NEGATIVE_INTAKE",
      TRUE ~ "UNCLASSIFIED"
    )

    rows[[i]] <- data.frame(
      eid = ids,
      sample = sample_name,
      food_group = sp$food_group,
      prefix = sp$prefix,
      is_final_rwdid_component = sp$is_final_rwdid_component,
      intake = intake,
      intake_status = intake_status,
      quintile = quintile,
      original_group = original_group,
      final_category = final_category,
      depression_status = as_numeric_safe(
        outcome_data$depression_status
      ),
      stringsAsFactors = FALSE
    )
  }

  bind_rows(rows)
}

sample_long <- bind_rows(
  make_sample_long(full_data, "full_eligible_cohort"),
  make_sample_long(train_data, "training_cohort"),
  make_sample_long(test_data, "test_cohort")
)

event_summary_34 <- sample_long %>%
  group_by(sample, food_group, prefix, intake_status) %>%
  summarise(
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    outcome_observed_n = depression_events_n + non_events_n,
    event_rate_percent = event_rate(
      depression_events_n,
      non_events_n
    ),
    .groups = "drop"
  ) %>%
  arrange(food_group, sample, intake_status)

quintile_event_summary_34 <- sample_long %>%
  filter(!is.na(quintile) & quintile != "") %>%
  group_by(sample, food_group, prefix, quintile, intake_status) %>%
  summarise(
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    event_rate_percent = event_rate(
      depression_events_n,
      non_events_n
    ),
    .groups = "drop"
  ) %>%
  arrange(food_group, sample, quintile, intake_status)

category_event_summary_34 <- sample_long %>%
  filter(!is.na(final_category) & final_category != "") %>%
  group_by(
    sample, food_group, prefix, final_category, intake_status
  ) %>%
  summarise(
    original_group_codes = collapse_unique(original_group),
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    event_rate_percent = event_rate(
      depression_events_n,
      non_events_n
    ),
    .groups = "drop"
  ) %>%
  arrange(food_group, sample, final_category, intake_status)

zero_allocation_summary_34 <- sample_long %>%
  group_by(sample, food_group, prefix) %>%
  summarise(
    sample_n = n(),
    zero_intake_n = sum(intake_status == "ZERO_INTAKE"),
    positive_intake_n = sum(intake_status == "POSITIVE_INTAKE"),
    negative_intake_n = sum(intake_status == "NEGATIVE_INTAKE"),
    intake_missing_n = sum(intake_status == "INTAKE_MISSING"),
    zero_intake_percent = ifelse(
      sample_n > 0,
      100 * zero_intake_n / sample_n,
      NA_real_
    ),
    zero_quintile_n = n_distinct(
      quintile[intake_status == "ZERO_INTAKE" &
                 !is.na(quintile) & quintile != ""]
    ),
    zero_quintiles = collapse_unique(
      quintile[intake_status == "ZERO_INTAKE"]
    ),
    zero_quintile_missing_n = sum(
      intake_status == "ZERO_INTAKE" & is.na(quintile)
    ),
    zero_final_category_n = n_distinct(
      final_category[intake_status == "ZERO_INTAKE" &
                       !is.na(final_category) & final_category != ""]
    ),
    zero_final_categories = collapse_unique(
      final_category[intake_status == "ZERO_INTAKE"]
    ),
    zero_final_category_missing_n = sum(
      intake_status == "ZERO_INTAKE" & is.na(final_category)
    ),
    zero_in_Q1_n = sum(
      intake_status == "ZERO_INTAKE" & quintile == "Q1",
      na.rm = TRUE
    ),
    zero_outside_Q1_n = sum(
      intake_status == "ZERO_INTAKE" &
        !is.na(quintile) & quintile != "Q1"
    ),
    positive_in_Q1_n = sum(
      intake_status == "POSITIVE_INTAKE" & quintile == "Q1",
      na.rm = TRUE
    ),
    Q1_contains_zero_and_positive = any(
      intake_status == "ZERO_INTAKE" & quintile == "Q1",
      na.rm = TRUE
    ) && any(
      intake_status == "POSITIVE_INTAKE" & quintile == "Q1",
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(food_group, sample)

# Dedicated outputs for the frozen 15-component RWDID definition.
final15_event_summary <- event_summary_34 %>%
  filter(prefix %in% final_rwdid_15)
final15_quintile_event_summary <- quintile_event_summary_34 %>%
  filter(prefix %in% final_rwdid_15)
final15_category_event_summary <- category_event_summary_34 %>%
  filter(prefix %in% final_rwdid_15)
final15_zero_allocation_summary <- zero_allocation_summary_34 %>%
  filter(prefix %in% final_rwdid_15)

# -----------------------------------------------------------------------------
# 7. Load metadata and validate the exact original-table mapping for the
#    three target groups plus the four original-table context groups.
# -----------------------------------------------------------------------------

message("[4/10] Validating the exact original-table Field ID mapping ...")

required_metadata_files <- c(
  DIETARY_METADATA,
  PORTION_METADATA,
  FIELD_METADATA
)
missing_metadata_files <- required_metadata_files[
  !file.exists(required_metadata_files)
]
if (length(missing_metadata_files) > 0L) {
  stop_now(
    "Required metadata file(s) not found: ",
    paste(missing_metadata_files, collapse = "; ")
  )
}

dietary_id_raw <- read.csv(
  DIETARY_METADATA,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
portion_data <- read.csv(
  PORTION_METADATA,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
field_data <- read.csv(
  FIELD_METADATA,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!all(c("field_id", "description", "category", "food_group") %in%
         names(dietary_id_raw))) {
  stop_now("Dietary metadata must contain field_id, description, category, food_group.")
}
if (!all(c("field_id", "portion_grams") %in% names(portion_data))) {
  stop_now("Portion metadata must contain field_id and portion_grams.")
}
if (!all(c("field_id", "encoding_id") %in% names(field_data))) {
  stop_now("field.csv must contain field_id and encoding_id.")
}

dietary_id <- dietary_id_raw %>%
  filter(
    !is.na(food_group),
    food_group != "",
    food_group != "FFQ",
    food_group != "date"
  ) %>%
  mutate(field_id_chr = normalize_id(field_id)) %>%
  select(field_id, field_id_chr, description, category, food_group)

field_data_selected <- field_data %>%
  mutate(
    field_id_chr = normalize_id(field_id),
    encoding_id_num = suppressWarnings(
      as.numeric(as.character(encoding_id))
    )
  ) %>%
  distinct(field_id_chr, .keep_all = TRUE) %>%
  select(field_id_chr, encoding_id = encoding_id_num)

dietary_id <- dietary_id %>%
  left_join(field_data_selected, by = "field_id_chr")

metadata_subset <- dietary_id %>%
  filter(food_group %in% all_raw_audit_groups) %>%
  distinct(food_group, field_id_chr, .keep_all = TRUE)

expected_key <- paste(
  expected_map$food_group,
  expected_map$field_id_chr,
  sep = "||"
)
metadata_key <- paste(
  metadata_subset$food_group,
  metadata_subset$field_id_chr,
  sep = "||"
)

expected_not_in_metadata <- expected_map %>%
  filter(!paste(food_group, field_id_chr, sep = "||") %in% metadata_key)

metadata_not_in_expected <- metadata_subset %>%
  filter(!paste(food_group, field_id_chr, sep = "||") %in% expected_key)

mapping_validation <- expected_map %>%
  left_join(
    metadata_subset %>%
      select(
        food_group,
        field_id_chr,
        metadata_description = description,
        category,
        encoding_id
      ),
    by = c("food_group", "field_id_chr")
  ) %>%
  mutate(
    mapping_status = ifelse(
      !is.na(metadata_description),
      "MATCHED_TO_PROJECT_METADATA",
      "NOT_FOUND_IN_PROJECT_METADATA"
    ),
    description_matches = !is.na(metadata_description) &
      metadata_description == description
  )

if (nrow(expected_not_in_metadata) > 0L ||
    nrow(metadata_not_in_expected) > 0L) {
  write.csv(
    expected_not_in_metadata,
    file.path(OUT_DIR, "02a_original_table_fields_missing_from_metadata.csv"),
    row.names = FALSE,
    na = ""
  )
  write.csv(
    metadata_not_in_expected,
    file.path(OUT_DIR, "02b_metadata_fields_not_in_original_table_map.csv"),
    row.names = FALSE,
    na = ""
  )
  stop_now(
    "The original-table mapping and project metadata do not match exactly. ",
    "Review 02a/02b. No raw reconstruction was performed."
  )
}

if (anyNA(mapping_validation$encoding_id)) {
  stop_now("Some original-table mapped fields have missing encoding_id.")
}

write.csv(
  mapping_validation,
  file.path(OUT_DIR, "02_original_table_field_mapping_validation.csv"),
  row.names = FALSE,
  na = ""
)

audit_mapping <- metadata_subset %>%
  inner_join(
    expected_map %>% select(food_group, field_id_chr),
    by = c("food_group", "field_id_chr")
  ) %>%
  arrange(match(food_group, all_raw_audit_groups), field_id_chr)

# Explicitly protect the original table's fish boundary.
if (!all(c("103170", "103180") %in%
         audit_mapping$field_id_chr[
           audit_mapping$food_group == "Fried and fast foods"
         ])) {
  stop_now("Original-table mapping does not retain 103170/103180 in Fried and fast foods.")
}
if (any(c("103170", "103180") %in%
        audit_mapping$field_id_chr[
          audit_mapping$food_group == "Fish and other seafood"
        ])) {
  stop_now("Classification error: 103170/103180 cannot be included in Fish and other seafood.")
}

# -----------------------------------------------------------------------------
# 8. Reconstruct the 7 mapped groups from their original raw Field IDs.
#    No additional dietary or questionnaire fields are selected.
# -----------------------------------------------------------------------------

message("[5/10] Reconstructing original raw-field components and group totals ...")

audit_raw <- raw_cohort
all_field_ids <- unique(audit_mapping$field_id_chr)

portion_data <- portion_data %>%
  mutate(field_id_chr = normalize_id(field_id)) %>%
  distinct(field_id_chr, .keep_all = TRUE)

component_values <- data.frame(
  eid = food_data$eid_audit,
  stringsAsFactors = FALSE
)
field_response_values <- data.frame(
  eid = food_data$eid_audit,
  stringsAsFactors = FALSE
)

field_summary_rows <- list()
fk <- 0L

for (fid in all_field_ids) {
  meta_row <- audit_mapping %>%
    filter(field_id_chr == fid) %>%
    slice(1)

  encoding_value <- as.numeric(meta_row$encoding_id[1])
  cols <- get_original_prefix_columns(audit_raw, fid)

  if (length(cols) == 0L) {
    stop_now(
      "No raw columns match starts_with('p", fid,
      "') for original-table field ", fid, "."
    )
  }

  # Match the original Step_02_1_1 non-continuous recoding.
  if (!is.na(encoding_value) && !(encoding_value %in% c(0, 80))) {
    for (col in cols) {
      x <- to_numeric_checked(audit_raw[[col]], col)
      x[x == 444] <- 0.25
      x[x == 555] <- 0.5
      x[x == 200] <- 2
      x[x == 300] <- 3
      x[x == 400] <- 4
      x[x == 500] <- 5
      x[x == 600] <- 6
      audit_raw[[col]] <- x
    }
  }

  # Match the original continuous-field portion conversion.
  if (!is.na(encoding_value) && encoding_value == 0) {
    portion <- portion_data %>%
      filter(field_id_chr == fid) %>%
      pull(portion_grams)

    if (length(portion) == 1L &&
        !is.na(portion[1]) &&
        is.finite(suppressWarnings(as.numeric(portion[1])))) {
      for (col in cols) {
        x <- to_numeric_checked(audit_raw[[col]], col)
        audit_raw[[col]] <- x / as.numeric(portion[1])
      }
    }
  }

  raw_block <- audit_raw[, cols, drop = FALSE]
  numeric_block <- lapply(
    seq_along(cols),
    function(j) to_numeric_checked(raw_block[[j]], cols[j])
  )
  names(numeric_block) <- cols
  numeric_block <- as.data.frame(
    numeric_block,
    check.names = FALSE
  )

  component_mean <- rowMeans(numeric_block, na.rm = TRUE)
  component_mean[is.na(component_mean)] <- 0

  observed_n <- rowSums(!is.na(numeric_block))
  positive_n <- rowSums(as.matrix(numeric_block) > 0, na.rm = TRUE)
  zero_n <- rowSums(as.matrix(numeric_block) == 0, na.rm = TRUE)
  negative_n <- rowSums(as.matrix(numeric_block) < 0, na.rm = TRUE)

  component_values[[paste0("component_", fid)]] <- component_mean
  field_response_values[[paste0("observed_cells_", fid)]] <- observed_n
  field_response_values[[paste0("positive_cells_", fid)]] <- positive_n
  field_response_values[[paste0("zero_cells_", fid)]] <- zero_n
  field_response_values[[paste0("negative_cells_", fid)]] <- negative_n

  fk <- fk + 1L
  field_summary_rows[[fk]] <- data.frame(
    food_group = meta_row$food_group[1],
    field_id = fid,
    description = meta_row$description[1],
    raw_instance_columns_n = length(cols),
    raw_instance_columns = paste(cols, collapse = " | "),
    participants_n = nrow(audit_raw),
    participants_any_raw_response_n = sum(observed_n > 0L),
    participants_all_instances_missing_n = sum(observed_n == 0L),
    participants_component_zero_n = sum(component_mean == 0),
    participants_component_positive_n = sum(component_mean > 0),
    raw_cells_observed_n = sum(observed_n),
    raw_cells_missing_n = nrow(audit_raw) * length(cols) - sum(observed_n),
    raw_positive_cells_n = sum(positive_n),
    raw_zero_cells_n = sum(zero_n),
    raw_negative_cells_n = sum(negative_n),
    stringsAsFactors = FALSE
  )
}

field_level_summary <- bind_rows(field_summary_rows)

# Reconstruct all seven groups using only their exact original-table membership.
participant_group_audit <- data.frame(
  eid = food_data$eid_audit,
  stringsAsFactors = FALSE
)
group_summary_rows <- list()
gk <- 0L

for (g in all_raw_audit_groups) {
  fids <- audit_mapping %>%
    filter(food_group == g) %>%
    pull(field_id_chr) %>%
    unique()

  component_cols <- paste0("component_", fids)
  observed_cols <- paste0("observed_cells_", fids)
  positive_cols <- paste0("positive_cells_", fids)
  zero_cols <- paste0("zero_cells_", fids)
  negative_cols <- paste0("negative_cells_", fids)

  component_matrix <- as.matrix(
    component_values[, component_cols, drop = FALSE]
  )
  observed_matrix <- as.matrix(
    field_response_values[, observed_cols, drop = FALSE]
  )
  positive_matrix <- as.matrix(
    field_response_values[, positive_cols, drop = FALSE]
  )
  zero_matrix <- as.matrix(
    field_response_values[, zero_cols, drop = FALSE]
  )
  negative_matrix <- as.matrix(
    field_response_values[, negative_cols, drop = FALSE]
  )

  reconstructed_total <- rowSums(component_matrix, na.rm = TRUE)
  observed_cells_n <- rowSums(observed_matrix)
  positive_cells_n <- rowSums(positive_matrix)
  zero_cells_n <- rowSums(zero_matrix)
  negative_cells_n <- rowSums(negative_matrix)
  fields_with_response_n <- rowSums(observed_matrix > 0)
  fields_all_missing_n <- length(fids) - fields_with_response_n

  prefix <- unname(group_prefix[g])
  if (!prefix %in% names(food_data)) {
    stop_now("Saved derived food-group variable is missing: ", prefix)
  }

  saved_total <- as_numeric_safe(food_data[[prefix]])
  difference <- reconstructed_total - saved_total
  match_flag <- !is.na(difference) & abs(difference) <= 1e-8

  participant_group_audit[[paste0(prefix, "_reconstructed_total")]] <-
    reconstructed_total
  participant_group_audit[[paste0(prefix, "_saved_total")]] <- saved_total
  participant_group_audit[[paste0(prefix, "_observed_cells_n")]] <-
    observed_cells_n
  participant_group_audit[[paste0(prefix, "_positive_cells_n")]] <-
    positive_cells_n
  participant_group_audit[[paste0(prefix, "_zero_cells_n")]] <- zero_cells_n
  participant_group_audit[[paste0(prefix, "_negative_cells_n")]] <-
    negative_cells_n
  participant_group_audit[[paste0(prefix, "_fields_with_response_n")]] <-
    fields_with_response_n
  participant_group_audit[[paste0(prefix, "_all_fields_all_instances_missing")]] <-
    fields_with_response_n == 0L
  participant_group_audit[[paste0(prefix, "_reconstruction_match")]] <-
    match_flag

  gk <- gk + 1L
  group_summary_rows[[gk]] <- data.frame(
    food_group = g,
    prefix = prefix,
    mapped_field_ids_n = length(fids),
    mapped_field_ids = paste(fids, collapse = ";"),
    participants_n = nrow(food_data),
    saved_zero_n = sum(saved_total == 0, na.rm = TRUE),
    saved_positive_n = sum(saved_total > 0, na.rm = TRUE),
    saved_missing_n = sum(is.na(saved_total)),
    reconstructed_zero_n = sum(reconstructed_total == 0, na.rm = TRUE),
    all_mapped_fields_all_instances_missing_n = sum(fields_with_response_n == 0L),
    any_mapped_field_response_n = sum(fields_with_response_n > 0L),
    reconstruction_match_n = sum(match_flag),
    reconstruction_mismatch_n = sum(!match_flag),
    max_absolute_difference = if (any(!is.na(difference))) {
      max(abs(difference), na.rm = TRUE)
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )
}

group_reconstruction_summary <- bind_rows(group_summary_rows)

if (any(group_reconstruction_summary$reconstruction_mismatch_n > 0L)) {
  write.csv(
    group_reconstruction_summary,
    file.path(OUT_DIR, "05_original_table_group_reconstruction_summary.csv"),
    row.names = FALSE,
    na = ""
  )
  stop_now(
    "Raw reconstruction did not reproduce all seven saved food-group totals. ",
    "Inspect 05_original_table_group_reconstruction_summary.csv."
  )
}

# Target-group zero-source classification.
target_status_rows <- list()
tk <- 0L

for (g in primary_groups) {
  prefix <- unname(group_prefix[g])
  saved_total <- participant_group_audit[[paste0(prefix, "_saved_total")]]
  observed_cells <- participant_group_audit[[paste0(prefix, "_observed_cells_n")]]
  positive_cells <- participant_group_audit[[paste0(prefix, "_positive_cells_n")]]
  zero_cells <- participant_group_audit[[paste0(prefix, "_zero_cells_n")]]
  negative_cells <- participant_group_audit[[paste0(prefix, "_negative_cells_n")]]
  all_missing <- participant_group_audit[[
    paste0(prefix, "_all_fields_all_instances_missing")
  ]]

  raw_zero_class <- dplyr::case_when(
    is.na(saved_total) ~ "DERIVED_TOTAL_MISSING",
    saved_total > 0 ~ "POSITIVE_INTAKE",
    saved_total < 0 ~ "NEGATIVE_INTAKE",
    saved_total == 0 & all_missing ~
      "ZERO_ALL_SOURCE_FIELDS_ALL_INSTANCES_MISSING",
    saved_total == 0 & observed_cells > 0 &
      positive_cells == 0 & negative_cells == 0 & zero_cells > 0 ~
      "ZERO_WITH_OBSERVED_RAW_ZERO_ONLY",
    saved_total == 0 & observed_cells > 0 ~
      "ZERO_WITH_OBSERVED_RAW_NONZERO_OR_SPECIAL_VALUES",
    TRUE ~ "UNCLASSIFIED"
  )

  tk <- tk + 1L
  target_status_rows[[tk]] <- data.frame(
    eid = participant_group_audit$eid,
    food_group = g,
    prefix = prefix,
    saved_derived_total = saved_total,
    raw_observed_cells_n = observed_cells,
    raw_positive_cells_n = positive_cells,
    raw_zero_cells_n = zero_cells,
    raw_negative_cells_n = negative_cells,
    all_source_fields_all_instances_missing = all_missing,
    raw_zero_class = raw_zero_class,
    stringsAsFactors = FALSE
  )
}

target_raw_status <- bind_rows(target_status_rows)

target_all_source_missing_zero_overlap <- target_raw_status %>%
  filter(
    raw_zero_class ==
      "ZERO_ALL_SOURCE_FIELDS_ALL_INSTANCES_MISSING"
  ) %>%
  distinct(eid, food_group) %>%
  group_by(eid) %>%
  summarise(
    target_groups_with_all_source_fields_missing_zero_n = n(),
    target_groups_with_all_source_fields_missing_zero =
      paste(food_group, collapse = " | "),
    .groups = "drop"
  )

target_all_source_missing_zero_overlap_summary <-
  target_all_source_missing_zero_overlap %>%
  count(
    target_groups_with_all_source_fields_missing_zero_n,
    name = "unique_participants_n"
  ) %>%
  arrange(target_groups_with_all_source_fields_missing_zero_n)

# -----------------------------------------------------------------------------
# 9. Attach outcome status and report target-group source classes / events.
# -----------------------------------------------------------------------------

message("[6/10] Summarizing target-group raw-zero classes and depression events ...")

make_target_status_sample <- function(outcome_data, sample_name) {
  outcome_small <- outcome_data %>%
    transmute(
      eid = eid_audit,
      sample = sample_name,
      depression_status = as_numeric_safe(depression_status)
    )

  target_raw_status %>%
    inner_join(outcome_small, by = "eid") %>%
    mutate(sample = sample_name)
}

target_status_by_sample <- bind_rows(
  make_target_status_sample(full_data, "full_eligible_cohort"),
  make_target_status_sample(train_data, "training_cohort"),
  make_target_status_sample(test_data, "test_cohort")
)

target_raw_event_summary <- target_status_by_sample %>%
  group_by(sample, food_group, prefix, raw_zero_class) %>%
  summarise(
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    event_rate_percent = event_rate(
      depression_events_n,
      non_events_n
    ),
    mean_raw_observed_cells_n = mean(raw_observed_cells_n),
    .groups = "drop"
  ) %>%
  arrange(food_group, sample, raw_zero_class)

# -----------------------------------------------------------------------------
# 10. Cross-audit using ONLY original-table food groups, then export.
# -----------------------------------------------------------------------------

message("[7/10] Cross-auditing original-table food-group context ...")

component_lookup <- component_values
field_response_lookup <- field_response_values

# Fish: breaded/battered fish remain in Fried and fast foods.
fish_context <- participant_group_audit %>%
  filter(
    fish_seafood_saved_total == 0,
    fish_seafood_all_fields_all_instances_missing
  ) %>%
  transmute(
    eid,
    fish_zero_all_source_fields_missing = TRUE,
    breaded_fish_component = component_lookup$component_103170[
      match(eid, component_lookup$eid)
    ],
    battered_fish_component = component_lookup$component_103180[
      match(eid, component_lookup$eid)
    ],
    breaded_fish_observed_cells = field_response_lookup$observed_cells_103170[
      match(eid, field_response_lookup$eid)
    ],
    battered_fish_observed_cells = field_response_lookup$observed_cells_103180[
      match(eid, field_response_lookup$eid)
    ],
    fried_fast_foods_total = fried_fast_foods_saved_total
  ) %>%
  mutate(
    breaded_or_battered_positive =
      breaded_fish_component > 0 | battered_fish_component > 0,
    breaded_or_battered_any_raw_response =
      breaded_fish_observed_cells > 0 | battered_fish_observed_cells > 0,
    fried_fast_foods_positive = fried_fast_foods_total > 0
  )

fish_context_by_sample <- bind_rows(
  make_target_status_sample(full_data, "full_eligible_cohort") %>%
    filter(food_group == "Fish and other seafood",
           raw_zero_class == "ZERO_ALL_SOURCE_FIELDS_ALL_INSTANCES_MISSING") %>%
    select(eid, sample, depression_status) %>%
    inner_join(fish_context, by = "eid"),
  make_target_status_sample(train_data, "training_cohort") %>%
    filter(food_group == "Fish and other seafood",
           raw_zero_class == "ZERO_ALL_SOURCE_FIELDS_ALL_INSTANCES_MISSING") %>%
    select(eid, sample, depression_status) %>%
    inner_join(fish_context, by = "eid"),
  make_target_status_sample(test_data, "test_cohort") %>%
    filter(food_group == "Fish and other seafood",
           raw_zero_class == "ZERO_ALL_SOURCE_FIELDS_ALL_INSTANCES_MISSING") %>%
    select(eid, sample, depression_status) %>%
    inner_join(fish_context, by = "eid")
)

fish_context_summary <- fish_context_by_sample %>%
  group_by(sample) %>%
  summarise(
    fish_zero_all_source_fields_missing_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    breaded_or_battered_positive_n = sum(
      breaded_or_battered_positive, na.rm = TRUE
    ),
    breaded_or_battered_any_raw_response_n = sum(
      breaded_or_battered_any_raw_response, na.rm = TRUE
    ),
    fried_fast_foods_positive_n = sum(
      fried_fast_foods_positive, na.rm = TRUE
    ),
    event_rate_percent = event_rate(
      depression_events_n,
      non_events_n
    ),
    .groups = "drop"
  )

# Organ meats: red meats, processed meats, and Poultry are context groups only.
organ_context <- participant_group_audit %>%
  filter(
    organ_meats_saved_total == 0,
    organ_meats_all_fields_all_instances_missing
  ) %>%
  transmute(
    eid,
    organ_zero_all_source_fields_missing = TRUE,
    red_meats_positive = red_meats_saved_total > 0,
    processed_meats_positive = processed_meats_saved_total > 0,
    poultry_positive = poultry_saved_total > 0,
    any_other_meat_group_positive =
      red_meats_saved_total > 0 |
      processed_meats_saved_total > 0 |
      poultry_saved_total > 0,
    other_meat_pattern = dplyr::case_when(
      red_meats_saved_total > 0 &
        processed_meats_saved_total > 0 &
        poultry_saved_total > 0 ~ "RED_PROCESSED_POULTRY_ALL_POSITIVE",
      red_meats_saved_total > 0 &
        processed_meats_saved_total > 0 &
        poultry_saved_total == 0 ~ "RED_AND_PROCESSED_POSITIVE",
      red_meats_saved_total > 0 &
        processed_meats_saved_total == 0 &
        poultry_saved_total > 0 ~ "RED_AND_POULTRY_POSITIVE",
      red_meats_saved_total == 0 &
        processed_meats_saved_total > 0 &
        poultry_saved_total > 0 ~ "PROCESSED_AND_POULTRY_POSITIVE",
      red_meats_saved_total > 0 &
        processed_meats_saved_total == 0 &
        poultry_saved_total == 0 ~ "RED_MEATS_ONLY_POSITIVE",
      red_meats_saved_total == 0 &
        processed_meats_saved_total > 0 &
        poultry_saved_total == 0 ~ "PROCESSED_MEATS_ONLY_POSITIVE",
      red_meats_saved_total == 0 &
        processed_meats_saved_total == 0 &
        poultry_saved_total > 0 ~ "POULTRY_ONLY_POSITIVE",
      TRUE ~ "NO_OTHER_MEAT_GROUP_POSITIVE"
    )
  )

organ_context_by_sample <- bind_rows(
  make_target_status_sample(full_data, "full_eligible_cohort") %>%
    filter(food_group == "Organ meats",
           raw_zero_class == "ZERO_ALL_SOURCE_FIELDS_ALL_INSTANCES_MISSING") %>%
    select(eid, sample, depression_status) %>%
    inner_join(organ_context, by = "eid"),
  make_target_status_sample(train_data, "training_cohort") %>%
    filter(food_group == "Organ meats",
           raw_zero_class == "ZERO_ALL_SOURCE_FIELDS_ALL_INSTANCES_MISSING") %>%
    select(eid, sample, depression_status) %>%
    inner_join(organ_context, by = "eid"),
  make_target_status_sample(test_data, "test_cohort") %>%
    filter(food_group == "Organ meats",
           raw_zero_class == "ZERO_ALL_SOURCE_FIELDS_ALL_INSTANCES_MISSING") %>%
    select(eid, sample, depression_status) %>%
    inner_join(organ_context, by = "eid")
)

organ_context_summary <- organ_context_by_sample %>%
  group_by(sample, other_meat_pattern) %>%
  summarise(
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    event_rate_percent = event_rate(
      depression_events_n,
      non_events_n
    ),
    .groups = "drop"
  ) %>%
  arrange(sample, desc(participants_n))

# Cohort-level event totals for reconciliation.
cohort_event_summary <- bind_rows(
  full_data %>% mutate(sample = "full_eligible_cohort"),
  train_data %>% mutate(sample = "training_cohort"),
  test_data %>% mutate(sample = "test_cohort")
) %>%
  group_by(sample) %>%
  summarise(
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    event_rate_percent = event_rate(
      depression_events_n,
      non_events_n
    ),
    .groups = "drop"
  )

# -----------------------------------------------------------------------------
# 11. Export audit outputs and report
# -----------------------------------------------------------------------------

message("[8/10] Exporting audit tables ...")

write.csv(
  field_level_summary,
  file.path(OUT_DIR, "03_target_and_context_field_level_raw_response_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  group_reconstruction_summary,
  file.path(OUT_DIR, "04_original_table_group_reconstruction_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  participant_group_audit,
  file.path(OUT_DIR, "05_participant_level_seven_group_reconstruction.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  target_raw_status,
  file.path(OUT_DIR, "06_target_three_group_raw_zero_classification_by_eid.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  event_summary_34,
  file.path(OUT_DIR, "07_all34_zero_positive_event_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  quintile_event_summary_34,
  file.path(OUT_DIR, "08_all34_quintile_zero_positive_event_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  category_event_summary_34,
  file.path(OUT_DIR, "09_all34_final_category_zero_positive_event_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  zero_allocation_summary_34,
  file.path(OUT_DIR, "10_all34_zero_intake_allocation_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  target_raw_event_summary,
  file.path(OUT_DIR, "11_target_three_group_raw_zero_class_event_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  fish_context_by_sample,
  file.path(OUT_DIR, "12_fish_zero_all_missing_original_table_context_by_eid.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  fish_context_summary,
  file.path(OUT_DIR, "13_fish_zero_all_missing_original_table_context_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  organ_context_by_sample,
  file.path(OUT_DIR, "14_organ_zero_all_missing_original_table_context_by_eid.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  organ_context_summary,
  file.path(OUT_DIR, "15_organ_zero_all_missing_original_table_context_event_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  cohort_event_summary,
  file.path(OUT_DIR, "16_frozen_cohort_event_count_reconciliation.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  target_all_source_missing_zero_overlap,
  file.path(OUT_DIR, "17_target_three_group_all_source_missing_zero_eid_overlap.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  target_all_source_missing_zero_overlap_summary,
  file.path(OUT_DIR, "18_target_three_group_all_source_missing_zero_eid_overlap_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  final15_event_summary,
  file.path(OUT_DIR, "19_final_rwdid15_zero_positive_event_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  final15_quintile_event_summary,
  file.path(OUT_DIR, "20_final_rwdid15_quintile_zero_positive_event_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  final15_category_event_summary,
  file.path(OUT_DIR, "21_final_rwdid15_final_category_zero_positive_event_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  final15_zero_allocation_summary,
  file.path(OUT_DIR, "22_final_rwdid15_zero_allocation_summary.csv"),
  row.names = FALSE,
  na = ""
)

report_lines <- c(
  "Step_03_2_5 original-table-based zero-intake classification and event audit V1.0",
  "=================================================================================",
  paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE)),
  "",
  "STRICT SOURCE SCOPE",
  "All dietary variables are restricted to the user's original food classification table.",
  "No questionnaire Gate fields or fields outside the original food table were used.",
  "The 34 derived food groups are the same 34 groups audited in Step_03_2_1.",
  paste0("The frozen 15-component RWDID subset is: ", paste(final_rwdid_15, collapse = ", "), "."),
  "Raw-field reconstruction is limited to the 3 reviewer-focused groups and",
  "the 4 original-table context groups specified in the script.",
  "",
  "ORIGINAL FOOD-GROUP CLASSIFICATION PRESERVED",
  "Fish and other seafood: 103150, 103160, 103190, 103230, 103200, 103210, 103220.",
  "Organ meats: 103090, 103100.",
  "Olive oil: 26110.",
  "Breaded/battered fish (103170/103180) remain in Fried and fast foods.",
  "Red meats, processed meats, and Poultry remain separate original-table groups.",
  "103050 remains in Fried and fast foods; it is not reclassified as Poultry.",
  "",
  "ZERO-INTAKE DEFINITIONS",
  "ZERO_ALL_SOURCE_FIELDS_ALL_INSTANCES_MISSING means every mapped source",
  "Field ID and every available instance column were missing.",
  "ZERO_WITH_OBSERVED_RAW_ZERO_ONLY means at least one source response was",
  "observed and all observed transformed raw cells were zero.",
  "ZERO_WITH_OBSERVED_RAW_NONZERO_OR_SPECIAL_VALUES is a QC category requiring",
  "inspection; it is not automatically interpreted as non-consumption.",
  "These observed data patterns do not establish questionnaire skip logic.",
  "",
  "EVENT COUNT DEFINITIONS",
  "Events = depression_status == 1.",
  "Non-events = depression_status == 0.",
  "Event rate = events / (events + non-events) among participants with observed outcome.",
  "Outcome-missing participants are reported separately.",
  "",
  "COHORT EVENT COUNTS",
  paste(capture.output(print(cohort_event_summary)), collapse = "\n"),
  "",
  "TARGET RAW-ZERO EVENT SUMMARY",
  paste(capture.output(print(target_raw_event_summary)), collapse = "\n"),
  "",
  "FINAL 15-COMPONENT RWDID ZERO/POSITIVE EVENT SUMMARY",
  paste(capture.output(print(final15_event_summary)), collapse = "\n"),
  "",
  "TARGET ALL-SOURCE-MISSING ZERO EID OVERLAP",
  paste(capture.output(print(target_all_source_missing_zero_overlap_summary)), collapse = "\n"),
  "",
  "RECONSTRUCTION QC",
  paste(capture.output(print(group_reconstruction_summary)), collapse = "\n"),
  "",
  "LIMITATIONS",
  "An all-source-fields-missing zero cannot be proven to be true non-consumption",
  "using the listed food variables alone. Cross-food-group positive intake is",
  "contextual evidence only and does not establish why a target field is missing.",
  "No food groups, exposure categories, cohort memberships, or Cox models were changed.",
  "",
  "OUTPUT FILES",
  "01_frozen_split_food_coding_validation.csv",
  "02_original_table_field_mapping_validation.csv",
  "03_target_and_context_field_level_raw_response_summary.csv",
  "04_original_table_group_reconstruction_summary.csv",
  "05_participant_level_seven_group_reconstruction.csv",
  "06_target_three_group_raw_zero_classification_by_eid.csv",
  "07_all34_zero_positive_event_summary.csv",
  "08_all34_quintile_zero_positive_event_summary.csv",
  "09_all34_final_category_zero_positive_event_summary.csv",
  "10_all34_zero_intake_allocation_summary.csv",
  "11_target_three_group_raw_zero_class_event_summary.csv",
  "12_fish_zero_all_missing_original_table_context_by_eid.csv",
  "13_fish_zero_all_missing_original_table_context_summary.csv",
  "14_organ_zero_all_missing_original_table_context_by_eid.csv",
  "15_organ_zero_all_missing_original_table_context_event_summary.csv",
  "16_frozen_cohort_event_count_reconciliation.csv",
  "17_target_three_group_all_source_missing_zero_eid_overlap.csv",
  "18_target_three_group_all_source_missing_zero_eid_overlap_summary.csv",
  "19_final_rwdid15_zero_positive_event_summary.csv",
  "20_final_rwdid15_quintile_zero_positive_event_summary.csv",
  "21_final_rwdid15_final_category_zero_positive_event_summary.csv",
  "22_final_rwdid15_zero_allocation_summary.csv",
  "23_Step_03_2_5_audit_report.txt"
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "23_Step_03_2_5_audit_report.txt")
)

message("[9/10] Printing concise summaries ...")

cat("\n============================================================\n")
cat("Step_03_2_5 original-table zero-intake/event audit completed\n")
cat("============================================================\n")
cat("Original food groups audited: ", nrow(food_specs), "\n", sep = "")
cat("Original-table raw fields reconstructed: ", nrow(audit_mapping), "\n", sep = "")
cat("Training N: ", nrow(train_data), "\n", sep = "")
cat("Test N: ", nrow(test_data), "\n", sep = "")
cat("Full eligible N: ", nrow(full_data), "\n", sep = "")
cat("Seven-group reconstruction mismatches: ",
    sum(group_reconstruction_summary$reconstruction_mismatch_n), "\n", sep = "")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")

cat("\n========== FROZEN COHORT EVENT COUNTS ==========\n")
write_tsv_console(cohort_event_summary)

cat("\n========== ALL 34 GROUPS: ZERO/POSITIVE EVENT COUNTS ==========\n")
write_tsv_console(event_summary_34)

cat("\n========== ALL 34 GROUPS: ZERO ALLOCATION ==========\n")
write_tsv_console(zero_allocation_summary_34)

cat("\n========== TARGET 3 GROUPS: RAW ZERO CLASS EVENT COUNTS ==========\n")
write_tsv_console(target_raw_event_summary)

cat("\n========== FINAL 15 RWDID COMPONENTS: ZERO/POSITIVE EVENT COUNTS ==========\n")
write_tsv_console(final15_event_summary)

cat("\n========== ORIGINAL-TABLE GROUP RECONSTRUCTION ==========\n")
write_tsv_console(group_reconstruction_summary)

cat("\n========== FISH CROSS-AUDIT ==========\n")
write_tsv_console(fish_context_summary)

cat("\n========== ORGAN-MEAT CROSS-AUDIT ==========\n")
write_tsv_console(organ_context_summary)

cat("\n============================================================\n")
cat("READ-ONLY: original-table variables only; no reclassification; no Cox refitting.\n")
cat("============================================================\n")

message("[10/10] Step_03_2_5 finished.")
