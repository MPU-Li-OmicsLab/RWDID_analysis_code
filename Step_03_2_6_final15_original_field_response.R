# =============================================================================
# Step_03_2_6 final 15-component RWDID original-field response audit
# V1.0
#
# PURPOSE
#   Audit the original dietary Field IDs used by the FROZEN final 15 RWDID
#   components only. Distinguish:
#     1. positive derived intake;
#     2. zero derived intake with all original source fields/instances missing;
#     3. zero derived intake with observed raw values that are all zero;
#     4. zero derived intake with observed non-zero / negative / special values;
#     5. missing or negative derived totals.
#
#   For each final component, report source-field response patterns, derived
#   intake reconstruction, depression events/non-events, quintile allocation,
#   and final-category allocation in Full / Training / Test cohorts.
#
# STRICT USER-DEFINED SCOPE
#   - Only the user's original dietary classification table is used to define
#     the 15 food groups and their Field IDs.
#   - No additional food groups, dietary scores, lifestyle variables,
#     questionnaire Gate fields, or external indicators are introduced.
#   - Field.csv and the portion dictionary are used only as the same metadata
#     required by the original Step_02_1_1 transformations.
#   - The p20094 field is used ONLY to reproduce the existing final
#     Step_02_1_1 refined-grains custom component (pw100950), whose final
#     sequential assignment is the Bread roll mapping. It is not added as a
#     separate food group, exposure, or covariate.
#   - Breaded/battered fish remain outside Fish and other seafood; no food
#     group is reclassified.
#   - No original intake, quintile, group, category, score, cohort, split,
#     beta weight, or Cox model is changed.
#   - Read-only audit; no Cox refitting.
#
# ORIGINAL TRANSFORMATIONS REPRODUCED FROM Step_02_1_1
#   - Non-continuous fields (encoding_id not 0 or 80):
#       444 -> 0.25; 555 -> 0.5; 200 -> 2; 300 -> 3;
#       400 -> 4; 500 -> 5; 600 -> 6.
#   - p20090, if present in the selected 15 groups: count comma-separated
#     selections as str_count(value, ',') + 1.
#   - Continuous fields (encoding_id == 0): divide by portion_grams only
#     when exactly one valid portion_grams value is available.
#   - Each original Field ID component: rowMeans(all columns beginning
#     p<FieldID>, na.rm=TRUE), then replace NA/NaN with zero.
#   - Group total: rowSums(all components in the exact original food group).
#   - Refined grains: reproduce the exact Step_02_1_1 field_ids extension
#     c(original Field IDs, 'w100950','w101020','w101090','w101160').
#     The four sequential assignments in Step_02_1_1 overwrite pw100950;
#     the final surviving assignment is p20094 == '[1]' ? p101160 : NA.
#     Other pw* pseudo-components are used only if those columns actually
#     exist; otherwise their contribution is zero and this is explicitly
#     recorded in the custom-component audit.
#
# INPUTS (run from the UKB project root)
#   ./data/ukb_data_dietary_org.RData
#   ./data/ukb_data_food_group.RData
#   ./data/Step_01_1_file_id_and_description_dietary.csv
#   ./data/Step_01_1_file_id_and_description_dietary_portion_data.csv
#   ./data/field.csv
#   ./results/Step_03/ukb_70_30_split/main/ukb_depression_training_cohort.rds
#   ./results/Step_03/ukb_70_30_split/main/ukb_depression_test_cohort.rds
#
# OUTPUT
#   ./results/Step_03/Step_03_2_6_final15_original_field_response_audit_v1_0/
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
TRAIN_RDS <- file.path(SPLIT_MAIN_DIR, "ukb_depression_training_cohort.rds")
TEST_RDS <- file.path(SPLIT_MAIN_DIR, "ukb_depression_test_cohort.rds")

OUT_DIR <- paste0(
  "./results/Step_03/",
  "Step_03_2_6"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

INSTANCES <- 0:4
TOL <- 1e-8

# -----------------------------------------------------------------------------
# 1. Frozen final 15 RWDID components and original food-group labels
# -----------------------------------------------------------------------------

food_specs <- data.frame(
  order = seq_len(15L),
  food_group = c(
    "Citrus fruits",
    "Red/Orange vegetables",
    "Other vegetables",
    "Potatoes",
    "Refined grains",
    "Eggs",
    "Low-fat dairy products",
    "Red meats",
    "Processed meats",
    "Fish and other seafood",
    "Coffee",
    "Fruit juices",
    "Sweetened beverages",
    "Water",
    "Wine"
  ),
  prefix = c(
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

EXPECTED_FINAL15 <- c(
  "citrus_fruits", "red_orange_veg", "other_veg", "potatoes",
  "refined_grains", "eggs", "low_fat_dairy", "red_meats",
  "processed_meats", "fish_seafood", "coffee", "fruit_juices",
  "sweetened_bev", "water", "wine"
)

if (nrow(food_specs) != 15L ||
    !identical(food_specs$prefix, EXPECTED_FINAL15) ||
    anyDuplicated(food_specs$prefix) > 0L) {
  stop("STOP: Frozen final 15 RWDID component order/specification is invalid.", call. = FALSE)
}

# -----------------------------------------------------------------------------
# 2. Utility functions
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
  if (is.numeric(x)) return(as.numeric(x))
  original_nonmissing <- !is.na(x)
  converted <- suppressWarnings(as.numeric(as.character(x)))
  bad <- original_nonmissing & is.na(converted)
  if (any(bad)) {
    examples <- unique(as.character(x[bad]))
    stop_now(
      "Non-numeric source values encountered in ", column_name,
      ". Examples: ", paste(utils::head(examples, 10L), collapse = " | ")
    )
  }
  converted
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

get_original_prefix_columns <- function(data, field_id) {
  prefix <- paste0("p", field_id)
  names(data)[startsWith(names(data), prefix)]
}

get_custom_prefix_columns <- function(data, pseudo_id) {
  prefix <- paste0("p", pseudo_id)
  names(data)[startsWith(names(data), prefix)]
}

collapse_unique <- function(x, sep = " | ") {
  z <- unique(as.character(x[!is.na(x) & as.character(x) != ""]))
  if (length(z) == 0L) return(NA_character_)
  paste(z, collapse = sep)
}

event_rate <- function(events, non_events) {
  denom <- events + non_events
  ifelse(denom > 0, 100 * events / denom, NA_real_)
}

compare_numeric <- function(a, b, tolerance = TOL) {
  a <- as_numeric_safe(a)
  b <- as_numeric_safe(b)
  (is.na(a) & is.na(b)) |
    (!is.na(a) & !is.na(b) & abs(a - b) <= tolerance)
}

# Same comma-count logic as Step_02_1_1's p20090 conversion.
count_comma_selections <- function(x) {
  z <- as.character(x)
  out <- rep(NA_real_, length(z))
  keep <- !is.na(z)
  out[keep] <- vapply(
    z[keep],
    function(one) {
      m <- gregexpr(",", one, fixed = TRUE)[[1]]
      if (length(m) == 1L && m[1] == -1L) 1 else length(m) + 1
    },
    numeric(1)
  )
  out
}

# -----------------------------------------------------------------------------
# 3. Load source files and frozen cohorts
# -----------------------------------------------------------------------------

message("[1/9] Loading original dietary data, derived food groups, and frozen cohorts ...")

raw_data <- load_named_rdata(RAW_RDATA, "ukb_data")
food_data <- load_named_rdata(FOOD_GROUP_RDATA, "ukb_data_food_group")

if (!file.exists(TRAIN_RDS)) stop_now("Training RDS not found: ", TRAIN_RDS)
if (!file.exists(TEST_RDS)) stop_now("Test RDS not found: ", TEST_RDS)

train_data <- readRDS(TRAIN_RDS)
test_data <- readRDS(TEST_RDS)

required_eid <- "eid"
if (!all(c(required_eid) %in% names(raw_data)) ||
    !all(c(required_eid) %in% names(food_data)) ||
    !all(c("eid", "depression_status") %in% names(train_data)) ||
    !all(c("eid", "depression_status") %in% names(test_data))) {
  stop_now("One or more source files do not contain the required EID/outcome columns.")
}

raw_data$eid_audit <- normalize_id(raw_data$eid)
food_data$eid_audit <- normalize_id(food_data$eid)
train_data$eid_audit <- normalize_id(train_data$eid)
test_data$eid_audit <- normalize_id(test_data$eid)

train_data$depression_status <- as_numeric_safe(train_data$depression_status)
test_data$depression_status <- as_numeric_safe(test_data$depression_status)

for (obj_name in c("raw_data", "food_data", "train_data", "test_data")) {
  obj <- get(obj_name)
  if (anyNA(obj$eid_audit) || anyDuplicated(obj$eid_audit) > 0L) {
    stop_now(obj_name, " contains missing or duplicated EIDs.")
  }
}

if (length(intersect(train_data$eid_audit, test_data$eid_audit)) > 0L) {
  stop_now("Training and test EIDs overlap.")
}

full_data <- bind_rows(train_data, test_data)
if (anyDuplicated(full_data$eid_audit) > 0L) {
  stop_now("Full eligible cohort has duplicated EIDs.")
}
if (length(setdiff(full_data$eid_audit, food_data$eid_audit)) > 0L) {
  stop_now("Eligible participants are missing from ukb_data_food_group.RData.")
}
if (length(setdiff(food_data$eid_audit, raw_data$eid_audit)) > 0L) {
  stop_now("Derived food-group participants are missing from raw dietary data.")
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

# Frozen cohort counts from the established MAIN 70/30 split.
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
    event_rate_percent = event_rate(depression_events_n, non_events_n),
    .groups = "drop"
  )

expected_cohort <- data.frame(
  sample = c("full_eligible_cohort", "training_cohort", "test_cohort"),
  participants_n = c(109397L, 76578L, 32819L),
  depression_events_n = c(2997L, 2122L, 875L),
  stringsAsFactors = FALSE
)
cohort_check <- cohort_event_summary %>%
  left_join(expected_cohort, by = "sample", suffix = c("", "_expected")) %>%
  mutate(
    cohort_counts_match = participants_n == participants_n_expected &
      depression_events_n == depression_events_n_expected
  )

if (any(!cohort_check$cohort_counts_match) ||
    any(cohort_event_summary$outcome_missing_n != 0L)) {
  write.csv(
    cohort_check,
    file.path(OUT_DIR, "00_frozen_cohort_count_check.csv"),
    row.names = FALSE,
    na = ""
  )
  stop_now("Frozen cohort participant/event counts do not match the established MAIN split.")
}

# -----------------------------------------------------------------------------
# 4. Load the user's original food dictionary and exact encoding/portion metadata
# -----------------------------------------------------------------------------

message("[2/9] Reading original food-group metadata and validating the final 15 mappings ...")

required_metadata_files <- c(DIETARY_METADATA, PORTION_METADATA, FIELD_METADATA)
missing_metadata <- required_metadata_files[!file.exists(required_metadata_files)]
if (length(missing_metadata) > 0L) {
  stop_now("Required metadata file(s) not found: ", paste(missing_metadata, collapse = "; "))
}

dietary_id_raw <- read.csv(
  DIETARY_METADATA,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
portion_data_raw <- read.csv(
  PORTION_METADATA,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
field_data_raw <- read.csv(
  FIELD_METADATA,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!all(c("field_id", "description", "category", "food_group") %in% names(dietary_id_raw))) {
  stop_now("Original dietary dictionary must contain field_id, description, category, food_group.")
}
if (!all(c("field_id", "portion_grams") %in% names(portion_data_raw))) {
  stop_now("Portion metadata must contain field_id and portion_grams.")
}
if (!all(c("field_id", "encoding_id") %in% names(field_data_raw))) {
  stop_now("field.csv must contain field_id and encoding_id.")
}

dietary_id <- dietary_id_raw %>%
  mutate(
    field_id_chr = normalize_id(field_id),
    food_group = trimws(as.character(food_group))
  ) %>%
  filter(
    !is.na(food_group),
    food_group != "",
    food_group != "FFQ",
    food_group != "date"
  )

field_data <- field_data_raw %>%
  mutate(
    field_id_chr = normalize_id(field_id),
    encoding_id_num = suppressWarnings(as.numeric(as.character(encoding_id)))
  ) %>%
  distinct(field_id_chr, .keep_all = TRUE) %>%
  select(field_id_chr, encoding_id = encoding_id_num)

portion_data <- portion_data_raw %>%
  mutate(field_id_chr = normalize_id(field_id)) %>%
  distinct(field_id_chr, .keep_all = TRUE)

portion_data$portion_grams_num <- suppressWarnings(
  as.numeric(as.character(portion_data$portion_grams))
)

final15_mapping <- dietary_id %>%
  filter(food_group %in% food_specs$food_group) %>%
  distinct(food_group, field_id_chr, .keep_all = TRUE) %>%
  left_join(field_data, by = "field_id_chr") %>%
  left_join(
    portion_data %>% select(field_id_chr, portion_grams_num),
    by = "field_id_chr"
  ) %>%
  mutate(
    prefix = food_specs$prefix[match(food_group, food_specs$food_group)],
    raw_columns = vapply(
      field_id_chr,
      function(fid) paste(get_original_prefix_columns(raw_cohort, fid), collapse = " | "),
      character(1)
    ),
    raw_columns_n = vapply(
      field_id_chr,
      function(fid) length(get_original_prefix_columns(raw_cohort, fid)),
      integer(1)
    )
  ) %>%
  arrange(match(prefix, EXPECTED_FINAL15), field_id_chr)

missing_groups <- setdiff(food_specs$food_group, unique(final15_mapping$food_group))
if (length(missing_groups) > 0L) {
  stop_now("Original dietary dictionary has no Field ID mapping for: ",
           paste(missing_groups, collapse = "; "))
}

if (anyNA(final15_mapping$field_id_chr) || anyNA(final15_mapping$encoding_id)) {
  stop_now("Final 15 mapping contains missing Field ID or encoding_id values.")
}
if (any(final15_mapping$raw_columns_n == 0L)) {
  bad <- final15_mapping %>% filter(raw_columns_n == 0L)
  write.csv(
    bad,
    file.path(OUT_DIR, "01a_final15_mapping_fields_without_raw_columns.csv"),
    row.names = FALSE,
    na = ""
  )
  stop_now("One or more final 15 original Field IDs have no matching raw columns. See 01a.")
}

# Each original table Field ID should belong to one food group in this mapping.
field_group_overlap <- final15_mapping %>%
  count(field_id_chr, name = "food_groups_n") %>%
  filter(food_groups_n > 1L)
if (nrow(field_group_overlap) > 0L) {
  write.csv(
    field_group_overlap,
    file.path(OUT_DIR, "01b_final15_field_id_multiple_group_review.csv"),
    row.names = FALSE
  )
  stop_now("One or more Field IDs are assigned to multiple final RWDID groups.")
}

# Validate all required saved variables in the original derived food-group data.
required_food_vars <- unique(c(
  food_specs$intake_var,
  food_specs$quintile_var,
  food_specs$group_var,
  food_specs$category_var,
  food_specs$group_range_num_var
))
missing_food_vars <- setdiff(required_food_vars, names(food_data))
if (length(missing_food_vars) > 0L) {
  stop_now("ukb_data_food_group.RData is missing final 15 variables: ",
           paste(missing_food_vars, collapse = ", "))
}

# -----------------------------------------------------------------------------
# 5. Reproduce Step_02_1_1 raw-field transformations for final 15 Field IDs
# -----------------------------------------------------------------------------

message("[3/9] Reproducing original Step_02_1_1 transformations for the final 15 fields ...")

working_raw <- raw_cohort
field_ids_to_transform <- unique(c(final15_mapping$field_id_chr, "101160"))

for (fid in field_ids_to_transform) {
  cols <- get_original_prefix_columns(working_raw, fid)
  if (length(cols) == 0L) {
    if (fid == "101160") {
      stop_now("Required original Step_02_1_1 refined-grains amount field p101160 is absent.")
    }
    next
  }

  encoding_value <- field_data$encoding_id[match(fid, field_data$field_id_chr)]
  if (length(encoding_value) != 1L || is.na(encoding_value)) {
    stop_now("Missing encoding_id metadata for Field ID ", fid, ".")
  }

  if (fid == "20090") {
    for (col in cols) {
      working_raw[[col]] <- count_comma_selections(working_raw[[col]])
    }
  } else if (!(encoding_value %in% c(0, 80))) {
    for (col in cols) {
      x <- to_numeric_checked(working_raw[[col]], col)
      x[x == 444] <- 0.25
      x[x == 555] <- 0.5
      x[x == 200] <- 2
      x[x == 300] <- 3
      x[x == 400] <- 4
      x[x == 500] <- 5
      x[x == 600] <- 6
      working_raw[[col]] <- x
    }
  } else if (encoding_value == 0) {
    portion <- portion_data$portion_grams_num[
      match(fid, portion_data$field_id_chr)
    ]
    if (length(portion) == 1L && !is.na(portion) && is.finite(portion)) {
      for (col in cols) {
        working_raw[[col]] <- to_numeric_checked(working_raw[[col]], col) / portion
      }
    } else {
      for (col in cols) {
        working_raw[[col]] <- to_numeric_checked(working_raw[[col]], col)
      }
    }
  } else {
    # encoding_id == 80 is left unchanged in Step_02_1_1 except p20090.
    # Numeric conversion is required only when the field is used in rowMeans.
    for (col in cols) {
      working_raw[[col]] <- to_numeric_checked(working_raw[[col]], col)
    }
  }
}

# -----------------------------------------------------------------------------
# 6. Reproduce the final refined-grains pseudo-component assignment exactly
# -----------------------------------------------------------------------------

message("[4/9] Reproducing the existing refined-grains custom component ...")

# The supplied final Step_02_1_1 script performs four sequential mutate()
# calls that overwrite pw100950_i0-i4. The last assignment (Bread roll) is
# therefore the surviving mapping. Earlier sliced-bread/baguette/bap writes
# are intentionally NOT substituted here.
refined_dependency_rows <- list()
refined_dependency_k <- 0L

if ("refined_grains" %in% food_specs$prefix) {
  amount_cols <- paste0("p101160_i", INSTANCES)
  type_cols <- paste0("p20094_i", INSTANCES)
  missing_bread_cols <- c(
    setdiff(amount_cols, names(working_raw)),
    setdiff(type_cols, names(working_raw))
  )
  if (length(missing_bread_cols) > 0L) {
    stop_now(
      "Cannot reproduce the final Step_02_1_1 Bread roll pseudo-component. Missing: ",
      paste(missing_bread_cols, collapse = ", ")
    )
  }

  for (inst in INSTANCES) {
    amount_col <- paste0("p101160_i", inst)
    type_col <- paste0("p20094_i", inst)
    pseudo_col <- paste0("pw100950_i", inst)
    selector <- as.character(working_raw[[type_col]])
    amount <- to_numeric_checked(working_raw[[amount_col]], amount_col)
    working_raw[[pseudo_col]] <- ifelse(selector == "[1]", amount, NA_real_)
  }

  refined_dependency_k <- refined_dependency_k + 1L
  refined_dependency_rows[[refined_dependency_k]] <- data.frame(
    pseudo_field_id = "w100950",
    final_step02_mapping = "Bread roll amount p101160 when p20094 == '[1]'",
    selector_field_id = "20094",
    amount_field_id = "101160",
    source_columns = paste(c(type_cols, amount_cols), collapse = " | "),
    custom_columns_found_n = length(get_custom_prefix_columns(working_raw, "w100950")),
    component_contribution_n = sum(
      rowMeans(as.data.frame(working_raw[, get_custom_prefix_columns(working_raw, "w100950"), drop = FALSE]), na.rm = TRUE) > 0,
      na.rm = TRUE
    ),
    stringsAsFactors = FALSE
  )
}

# The original Step_02_1_1 passes all four pseudo IDs to process_food_group().
# Use matching pw* columns if present. If a pseudo column set is absent, its
# rowMeans(empty selection) is treated as an all-zero contribution after the
# original replace_na(..., 0) step; absence is reported explicitly.
refined_pseudo_ids <- c("w100950", "w101020", "w101090", "w101160")
pseudo_component_values <- list()
pseudo_component_rows <- list()

for (pseudo_id in refined_pseudo_ids) {
  cols <- get_custom_prefix_columns(working_raw, pseudo_id)
  if (length(cols) == 0L) {
    component <- rep(0, nrow(working_raw))
    source_status <- "NO_MATCHING_PW_COLUMNS_ZERO_COMPONENT"
  } else {
    block <- lapply(seq_along(cols), function(j) {
      to_numeric_checked(working_raw[[cols[j]]], cols[j])
    })
    names(block) <- cols
    block <- as.data.frame(block, check.names = FALSE)
    component <- rowMeans(block, na.rm = TRUE)
    component[is.na(component)] <- 0
    source_status <- "PW_COLUMNS_FOUND_AND_USED"
  }
  pseudo_component_values[[pseudo_id]] <- component
  pseudo_component_rows[[length(pseudo_component_rows) + 1L]] <- data.frame(
    pseudo_field_id = pseudo_id,
    source_columns_n = length(cols),
    source_columns = if (length(cols)) paste(cols, collapse = " | ") else NA_character_,
    source_status = source_status,
    participants_component_zero_n = sum(component == 0, na.rm = TRUE),
    participants_component_positive_n = sum(component > 0, na.rm = TRUE),
    participants_component_negative_n = sum(component < 0, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

pseudo_component_audit_extra <- bind_rows(pseudo_component_rows) %>%
  mutate(
    final_step02_mapping = NA_character_,
    selector_field_id = NA_character_,
    amount_field_id = NA_character_,
    component_contribution_n = NA_real_
  )

refined_pseudo_component_audit <- bind_rows(
  bind_rows(refined_dependency_rows),
  pseudo_component_audit_extra
)

# -----------------------------------------------------------------------------
# 7. Reconstruct each of the final 15 groups and classify original responses
# -----------------------------------------------------------------------------

message("[5/9] Reconstructing the final 15 groups and classifying raw response patterns ...")

field_component_values <- data.frame(eid_audit = food_data$eid_audit, stringsAsFactors = FALSE)
field_response_values <- data.frame(eid_audit = food_data$eid_audit, stringsAsFactors = FALSE)
field_level_rows <- list()
field_level_k <- 0L

unique_field_ids <- unique(final15_mapping$field_id_chr)

for (fid in unique_field_ids) {
  meta <- final15_mapping %>% filter(field_id_chr == fid) %>% slice(1)
  cols <- get_original_prefix_columns(working_raw, fid)
  raw_block <- raw_cohort[, cols, drop = FALSE]
  transformed_block <- working_raw[, cols, drop = FALSE]

  raw_observed <- rowSums(!is.na(raw_block))
  transformed_matrix <- as.matrix(transformed_block)
  transformed_observed <- rowSums(!is.na(transformed_matrix))
  transformed_positive <- rowSums(transformed_matrix > 0, na.rm = TRUE)
  transformed_zero <- rowSums(transformed_matrix == 0, na.rm = TRUE)
  transformed_negative <- rowSums(transformed_matrix < 0, na.rm = TRUE)

  raw_numeric_matrix <- suppressWarnings(
    apply(as.matrix(raw_block), 2, function(x) as.numeric(as.character(x)))
  )
  if (is.null(dim(raw_numeric_matrix))) {
    raw_numeric_matrix <- matrix(raw_numeric_matrix, ncol = length(cols))
  }
  raw_non_numeric <- !is.na(as.matrix(raw_block)) & is.na(raw_numeric_matrix)
  raw_special_cells <- sum(raw_non_numeric, na.rm = TRUE)

  component <- rowMeans(transformed_block, na.rm = TRUE)
  component[is.na(component)] <- 0

  field_component_values[[paste0("component_", fid)]] <- component
  field_response_values[[paste0("observed_cells_", fid)]] <- raw_observed
  field_response_values[[paste0("positive_cells_", fid)]] <- transformed_positive
  field_response_values[[paste0("zero_cells_", fid)]] <- transformed_zero
  field_response_values[[paste0("negative_cells_", fid)]] <- transformed_negative
  field_response_values[[paste0("special_cells_", fid)]] <- rowSums(raw_non_numeric, na.rm = TRUE)

  field_level_k <- field_level_k + 1L
  field_level_rows[[field_level_k]] <- data.frame(
    food_group = meta$food_group[1],
    prefix = meta$prefix[1],
    field_id = fid,
    description = meta$description[1],
    category = meta$category[1],
    encoding_id = meta$encoding_id[1],
    portion_grams = meta$portion_grams_num[1],
    raw_instance_columns_n = length(cols),
    raw_instance_columns = paste(cols, collapse = " | "),
    participants_n = nrow(raw_cohort),
    participants_any_raw_response_n = sum(raw_observed > 0L),
    participants_all_instances_missing_n = sum(raw_observed == 0L),
    participants_component_zero_n = sum(component == 0, na.rm = TRUE),
    participants_component_positive_n = sum(component > 0, na.rm = TRUE),
    raw_cells_observed_n = sum(raw_observed),
    raw_cells_missing_n = nrow(raw_cohort) * length(cols) - sum(raw_observed),
    transformed_positive_cells_n = sum(transformed_positive),
    transformed_zero_cells_n = sum(transformed_zero),
    transformed_negative_cells_n = sum(transformed_negative),
    raw_non_numeric_special_cells_n = raw_special_cells,
    stringsAsFactors = FALSE
  )
}

field_level_summary <- bind_rows(field_level_rows)

participant_group_audit <- data.frame(
  eid_audit = food_data$eid_audit,
  stringsAsFactors = FALSE
)
group_reconstruction_rows <- list()

for (i in seq_len(nrow(food_specs))) {
  sp <- food_specs[i, ]
  fids <- final15_mapping %>%
    filter(prefix == sp$prefix) %>%
    pull(field_id_chr) %>%
    unique()

  component_cols <- paste0("component_", fids)
  observed_cols <- paste0("observed_cells_", fids)
  positive_cols <- paste0("positive_cells_", fids)
  zero_cols <- paste0("zero_cells_", fids)
  negative_cols <- paste0("negative_cells_", fids)
  special_cols <- paste0("special_cells_", fids)

  reconstructed_total <- rowSums(
    as.matrix(field_component_values[, component_cols, drop = FALSE]),
    na.rm = TRUE
  )

  # Add the exact Step_02_1_1 pseudo-components only for Refined grains.
  if (sp$prefix == "refined_grains") {
    for (pseudo_id in refined_pseudo_ids) {
      reconstructed_total <- reconstructed_total + pseudo_component_values[[pseudo_id]]
    }
  }

  observed_cells_n <- rowSums(as.matrix(field_response_values[, observed_cols, drop = FALSE]))
  positive_cells_n <- rowSums(as.matrix(field_response_values[, positive_cols, drop = FALSE]))
  zero_cells_n <- rowSums(as.matrix(field_response_values[, zero_cols, drop = FALSE]))
  negative_cells_n <- rowSums(as.matrix(field_response_values[, negative_cols, drop = FALSE]))
  special_cells_n <- rowSums(as.matrix(field_response_values[, special_cols, drop = FALSE]))
  fields_with_response_n <- rowSums(
    as.matrix(field_response_values[, observed_cols, drop = FALSE]) > 0
  )
  fields_all_instances_missing_n <- length(fids) - fields_with_response_n

  saved_total <- as_numeric_safe(food_data[[sp$intake_var]])
  difference <- reconstructed_total - saved_total
  match_flag <- compare_numeric(reconstructed_total, saved_total)

  source_response_class <- ifelse(
    observed_cells_n == 0L,
    "ALL_ORIGINAL_TABLE_FIELDS_ALL_INSTANCES_MISSING",
    ifelse(
      fields_with_response_n == length(fids),
      "ALL_ORIGINAL_TABLE_FIELDS_HAVE_AT_LEAST_ONE_RESPONSE",
      "PARTIAL_ORIGINAL_TABLE_FIELD_RESPONSE"
    )
  )

  raw_zero_class <- dplyr::case_when(
    is.na(saved_total) ~ "DERIVED_TOTAL_MISSING",
    saved_total > 0 ~ "POSITIVE_DERIVED_INTAKE",
    saved_total < 0 ~ "NEGATIVE_DERIVED_TOTAL_QC",
    saved_total == 0 & observed_cells_n == 0L ~
      "ZERO_ALL_ORIGINAL_TABLE_FIELDS_ALL_INSTANCES_MISSING",
    saved_total == 0 & observed_cells_n > 0L &
      positive_cells_n == 0L & negative_cells_n == 0L &
      special_cells_n == 0L & zero_cells_n > 0L ~
      "ZERO_WITH_OBSERVED_TRANSFORMED_RAW_ZERO_ONLY",
    saved_total == 0 & observed_cells_n > 0L ~
      "ZERO_WITH_OBSERVED_NONZERO_OR_SPECIAL_RAW_VALUES",
    TRUE ~ "UNCLASSIFIED_QC"
  )

  participant_group_audit[[paste0(sp$prefix, "_saved_total")]] <- saved_total
  participant_group_audit[[paste0(sp$prefix, "_reconstructed_total")]] <- reconstructed_total
  participant_group_audit[[paste0(sp$prefix, "_reconstruction_match")]] <- match_flag
  participant_group_audit[[paste0(sp$prefix, "_reconstruction_difference")]] <- difference
  participant_group_audit[[paste0(sp$prefix, "_raw_observed_cells_n")]] <- observed_cells_n
  participant_group_audit[[paste0(sp$prefix, "_raw_positive_cells_n")]] <- positive_cells_n
  participant_group_audit[[paste0(sp$prefix, "_raw_zero_cells_n")]] <- zero_cells_n
  participant_group_audit[[paste0(sp$prefix, "_raw_negative_cells_n")]] <- negative_cells_n
  participant_group_audit[[paste0(sp$prefix, "_raw_special_cells_n")]] <- special_cells_n
  participant_group_audit[[paste0(sp$prefix, "_fields_with_response_n")]] <- fields_with_response_n
  participant_group_audit[[paste0(sp$prefix, "_fields_all_instances_missing_n")]] <- fields_all_instances_missing_n
  participant_group_audit[[paste0(sp$prefix, "_source_response_class")]] <- source_response_class
  participant_group_audit[[paste0(sp$prefix, "_raw_zero_class")]] <- raw_zero_class

  group_reconstruction_rows[[i]] <- data.frame(
    order = sp$order,
    food_group = sp$food_group,
    prefix = sp$prefix,
    original_table_field_ids_n = length(fids),
    original_table_field_ids = paste(fids, collapse = ";"),
    refined_grains_pseudo_components_added = ifelse(
      sp$prefix == "refined_grains",
      paste(refined_pseudo_ids, collapse = ";"),
      NA_character_
    ),
    participants_n = nrow(food_data),
    saved_derived_zero_n = sum(saved_total == 0, na.rm = TRUE),
    saved_derived_positive_n = sum(saved_total > 0, na.rm = TRUE),
    saved_derived_missing_n = sum(is.na(saved_total)),
    raw_all_original_fields_missing_n = sum(observed_cells_n == 0L),
    raw_any_original_field_response_n = sum(observed_cells_n > 0L),
    zero_all_original_fields_missing_n = sum(
      raw_zero_class == "ZERO_ALL_ORIGINAL_TABLE_FIELDS_ALL_INSTANCES_MISSING"
    ),
    zero_observed_raw_zero_only_n = sum(
      raw_zero_class == "ZERO_WITH_OBSERVED_TRANSFORMED_RAW_ZERO_ONLY"
    ),
    zero_observed_nonzero_or_special_n = sum(
      raw_zero_class == "ZERO_WITH_OBSERVED_NONZERO_OR_SPECIAL_RAW_VALUES"
    ),
    reconstruction_match_n = sum(match_flag),
    reconstruction_mismatch_n = sum(!match_flag),
    max_absolute_difference = if (any(is.finite(difference))) {
      max(abs(difference[is.finite(difference)]))
    } else {
      NA_real_
    },
    reconstruction_status = ifelse(
      all(match_flag), "PASS", "REVIEW_REQUIRED"
    ),
    stringsAsFactors = FALSE
  )
}

group_reconstruction_summary <- bind_rows(group_reconstruction_rows)

# -----------------------------------------------------------------------------
# 8. Validate frozen Training/Test food variables against the original source
# -----------------------------------------------------------------------------

message("[6/9] Validating frozen Training/Test food variables ...")

validate_split_food_coding <- function(split_data, split_name) {
  idx <- match(split_data$eid_audit, food_data$eid_audit)
  if (anyNA(idx)) stop_now(split_name, " EID matching to food-group source failed.")
  out <- vector("list", nrow(food_specs))

  for (i in seq_len(nrow(food_specs))) {
    sp <- food_specs[i, ]
    vars <- c(
      sp$intake_var, sp$quintile_var, sp$group_var,
      sp$category_var, sp$group_range_num_var
    )
    absent <- setdiff(vars, names(split_data))
    if (length(absent) > 0L) {
      stop_now(split_name, " cohort is missing ", paste(absent, collapse = ", "))
    }

    numeric_equal <- compare_numeric(
      split_data[[sp$intake_var]], food_data[[sp$intake_var]][idx]
    )
    range_num_equal <- compare_numeric(
      split_data[[sp$group_range_num_var]],
      food_data[[sp$group_range_num_var]][idx]
    )
    character_equal <- function(a, b) {
      a <- as.character(a); b <- as.character(b)
      (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)
    }

    out[[i]] <- data.frame(
      split = split_name,
      food_group = sp$food_group,
      participants_n = nrow(split_data),
      intake_mismatch_n = sum(!numeric_equal),
      quintile_mismatch_n = sum(!character_equal(
        split_data[[sp$quintile_var]], food_data[[sp$quintile_var]][idx]
      )),
      group_mismatch_n = sum(!character_equal(
        split_data[[sp$group_var]], food_data[[sp$group_var]][idx]
      )),
      category_mismatch_n = sum(!character_equal(
        split_data[[sp$category_var]], food_data[[sp$category_var]][idx]
      )),
      group_range_num_mismatch_n = sum(!range_num_equal),
      coding_matches_source = all(numeric_equal) && all(range_num_equal) &&
        all(character_equal(split_data[[sp$quintile_var]], food_data[[sp$quintile_var]][idx])) &&
        all(character_equal(split_data[[sp$group_var]], food_data[[sp$group_var]][idx])) &&
        all(character_equal(split_data[[sp$category_var]], food_data[[sp$category_var]][idx])),
      stringsAsFactors = FALSE
    )
  }
  bind_rows(out)
}

split_coding_validation <- bind_rows(
  validate_split_food_coding(train_data, "training"),
  validate_split_food_coding(test_data, "test")
)

# -----------------------------------------------------------------------------
# 9. Event counts, source-response classes, quintile/category allocation
# -----------------------------------------------------------------------------

message("[7/9] Summarizing source response patterns and depression events ...")

make_final15_long <- function(sample_data, sample_name) {
  ids <- sample_data$eid_audit
  food_idx <- match(ids, food_data$eid_audit)
  audit_idx <- match(ids, participant_group_audit$eid_audit)
  if (anyNA(food_idx) || anyNA(audit_idx)) {
    stop_now("EID matching failed while creating ", sample_name, " long data.")
  }

  rows <- vector("list", nrow(food_specs))
  for (i in seq_len(nrow(food_specs))) {
    sp <- food_specs[i, ]
    rows[[i]] <- data.frame(
      eid = ids,
      sample = sample_name,
      order = sp$order,
      food_group = sp$food_group,
      prefix = sp$prefix,
      depression_status = as_numeric_safe(sample_data$depression_status),
      saved_derived_total = as_numeric_safe(food_data[[sp$intake_var]][food_idx]),
      reconstructed_total = participant_group_audit[[paste0(sp$prefix, "_reconstructed_total")]][audit_idx],
      reconstruction_match = participant_group_audit[[paste0(sp$prefix, "_reconstruction_match")]][audit_idx],
      raw_observed_cells_n = participant_group_audit[[paste0(sp$prefix, "_raw_observed_cells_n")]][audit_idx],
      raw_positive_cells_n = participant_group_audit[[paste0(sp$prefix, "_raw_positive_cells_n")]][audit_idx],
      raw_zero_cells_n = participant_group_audit[[paste0(sp$prefix, "_raw_zero_cells_n")]][audit_idx],
      raw_negative_cells_n = participant_group_audit[[paste0(sp$prefix, "_raw_negative_cells_n")]][audit_idx],
      raw_special_cells_n = participant_group_audit[[paste0(sp$prefix, "_raw_special_cells_n")]][audit_idx],
      fields_with_response_n = participant_group_audit[[paste0(sp$prefix, "_fields_with_response_n")]][audit_idx],
      fields_all_instances_missing_n = participant_group_audit[[paste0(sp$prefix, "_fields_all_instances_missing_n")]][audit_idx],
      source_response_class = participant_group_audit[[paste0(sp$prefix, "_source_response_class")]][audit_idx],
      raw_zero_class = participant_group_audit[[paste0(sp$prefix, "_raw_zero_class")]][audit_idx],
      quintile = as.character(food_data[[sp$quintile_var]][food_idx]),
      original_group = as.character(food_data[[sp$group_var]][food_idx]),
      final_category = as.character(food_data[[sp$category_var]][food_idx]),
      final_category_num = as_numeric_safe(food_data[[sp$group_range_num_var]][food_idx]),
      stringsAsFactors = FALSE
    )
  }
  bind_rows(rows)
}

full_long <- make_final15_long(full_data, "full_eligible_cohort")
training_long <- make_final15_long(train_data, "training_cohort")
test_long <- make_final15_long(test_data, "test_cohort")
sample_long <- bind_rows(full_long, training_long, test_long)

raw_zero_event_summary <- sample_long %>%
  group_by(sample, order, food_group, prefix, raw_zero_class) %>%
  summarise(
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    event_rate_percent = event_rate(depression_events_n, non_events_n),
    .groups = "drop"
  ) %>%
  arrange(sample, order, raw_zero_class)

source_response_event_summary <- sample_long %>%
  group_by(sample, order, food_group, prefix, source_response_class) %>%
  summarise(
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    event_rate_percent = event_rate(depression_events_n, non_events_n),
    .groups = "drop"
  ) %>%
  arrange(sample, order, source_response_class)

quintile_event_summary <- sample_long %>%
  filter(!is.na(quintile), quintile != "") %>%
  group_by(sample, order, food_group, prefix, quintile, raw_zero_class) %>%
  summarise(
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    event_rate_percent = event_rate(depression_events_n, non_events_n),
    .groups = "drop"
  ) %>%
  arrange(sample, order, quintile, raw_zero_class)

category_event_summary <- sample_long %>%
  filter(!is.na(final_category), final_category != "") %>%
  group_by(sample, order, food_group, prefix, final_category, raw_zero_class) %>%
  summarise(
    original_group_codes = collapse_unique(original_group),
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    event_rate_percent = event_rate(depression_events_n, non_events_n),
    .groups = "drop"
  ) %>%
  arrange(sample, order, final_category, raw_zero_class)

zero_allocation_summary <- sample_long %>%
  group_by(sample, order, food_group, prefix) %>%
  summarise(
    participants_n = n(),
    derived_zero_n = sum(saved_derived_total == 0, na.rm = TRUE),
    derived_positive_n = sum(saved_derived_total > 0, na.rm = TRUE),
    derived_missing_n = sum(is.na(saved_derived_total)),
    zero_all_original_fields_missing_n = sum(
      saved_derived_total == 0 &
        raw_zero_class == "ZERO_ALL_ORIGINAL_TABLE_FIELDS_ALL_INSTANCES_MISSING",
      na.rm = TRUE
    ),
    zero_observed_raw_zero_only_n = sum(
      saved_derived_total == 0 &
        raw_zero_class == "ZERO_WITH_OBSERVED_TRANSFORMED_RAW_ZERO_ONLY",
      na.rm = TRUE
    ),
    zero_observed_nonzero_or_special_n = sum(
      saved_derived_total == 0 &
        raw_zero_class == "ZERO_WITH_OBSERVED_NONZERO_OR_SPECIAL_RAW_VALUES",
      na.rm = TRUE
    ),
    zero_quintiles_n = n_distinct(
      quintile[saved_derived_total == 0 & !is.na(quintile) & quintile != ""]
    ),
    zero_quintiles = collapse_unique(
      quintile[saved_derived_total == 0]
    ),
    zero_final_categories_n = n_distinct(
      final_category[saved_derived_total == 0 &
                       !is.na(final_category) & final_category != ""]
    ),
    zero_final_categories = collapse_unique(
      final_category[saved_derived_total == 0]
    ),
    zero_in_Q1_n = sum(saved_derived_total == 0 & quintile == "Q1", na.rm = TRUE),
    zero_outside_Q1_n = sum(
      saved_derived_total == 0 & !is.na(quintile) & quintile != "Q1",
      na.rm = TRUE
    ),
    positive_in_Q1_n = sum(saved_derived_total > 0 & quintile == "Q1", na.rm = TRUE),
    Q1_contains_zero_and_positive =
      any(saved_derived_total == 0 & quintile == "Q1", na.rm = TRUE) &&
      any(saved_derived_total > 0 & quintile == "Q1", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(sample, order)

# Unique participant overlap among final 15 groups whose zero total arose with
# all original table fields/instances missing.
all_missing_zero_overlap <- full_long %>%
  filter(
    saved_derived_total == 0,
    raw_zero_class == "ZERO_ALL_ORIGINAL_TABLE_FIELDS_ALL_INSTANCES_MISSING"
  ) %>%
  distinct(eid, food_group) %>%
  group_by(eid) %>%
  summarise(
    final15_groups_with_all_source_missing_zero_n = n(),
    final15_groups_with_all_source_missing_zero = paste(food_group, collapse = " | "),
    .groups = "drop"
  )

overlap_summary <- all_missing_zero_overlap %>%
  count(
    final15_groups_with_all_source_missing_zero_n,
    name = "unique_participants_n"
  ) %>%
  arrange(final15_groups_with_all_source_missing_zero_n)

# Full eligible participant-level long audit (EID is retained for traceability).
full_participant_status <- full_long %>%
  select(
    eid, order, food_group, prefix, depression_status,
    saved_derived_total, reconstructed_total, reconstruction_match,
    raw_observed_cells_n, raw_positive_cells_n, raw_zero_cells_n,
    raw_negative_cells_n, raw_special_cells_n,
    fields_with_response_n, fields_all_instances_missing_n,
    source_response_class, raw_zero_class,
    quintile, original_group, final_category, final_category_num
  ) %>%
  arrange(order, eid)

# -----------------------------------------------------------------------------
# 10. Final quality-control status and output export
# -----------------------------------------------------------------------------

message("[8/9] Exporting final 15-component audit tables ...")

mapping_output <- final15_mapping %>%
  select(
    food_group, prefix, field_id = field_id_chr, description, category,
    encoding_id, portion_grams = portion_grams_num,
    raw_columns_n, raw_columns
  )

qc_summary <- data.frame(
  check = c(
    "Final 15 component count",
    "Final 15 food-group mappings present",
    "Original dietary Field IDs with raw columns",
    "Training/test frozen food coding matches source",
    "Cohort participant/event counts match frozen MAIN",
    "Final 15 group reconstructions all match saved totals"
  ),
  result = c(
    as.character(nrow(food_specs)),
    ifelse(all(food_specs$food_group %in% unique(final15_mapping$food_group)), "PASS", "FAIL"),
    ifelse(all(final15_mapping$raw_columns_n > 0L), "PASS", "FAIL"),
    ifelse(all(split_coding_validation$coding_matches_source), "PASS", "REVIEW_REQUIRED"),
    ifelse(all(cohort_check$cohort_counts_match), "PASS", "FAIL"),
    ifelse(all(group_reconstruction_summary$reconstruction_status == "PASS"), "PASS", "REVIEW_REQUIRED")
  ),
  stringsAsFactors = FALSE
)

write.csv(mapping_output,
          file.path(OUT_DIR, "01_final15_original_table_field_mapping.csv"),
          row.names = FALSE, na = "")
write.csv(field_level_summary,
          file.path(OUT_DIR, "02_final15_field_level_raw_response_summary.csv"),
          row.names = FALSE, na = "")
write.csv(group_reconstruction_summary,
          file.path(OUT_DIR, "03_final15_group_reconstruction_summary.csv"),
          row.names = FALSE, na = "")
write.csv(split_coding_validation,
          file.path(OUT_DIR, "04_frozen_training_test_food_coding_validation.csv"),
          row.names = FALSE, na = "")
write.csv(source_response_event_summary,
          file.path(OUT_DIR, "05_final15_source_response_event_summary.csv"),
          row.names = FALSE, na = "")
write.csv(full_participant_status,
          file.path(OUT_DIR, "06_final15_participant_level_raw_status_full_eligible.csv"),
          row.names = FALSE, na = "")
write.csv(raw_zero_event_summary,
          file.path(OUT_DIR, "07_final15_raw_zero_class_event_summary.csv"),
          row.names = FALSE, na = "")
write.csv(quintile_event_summary,
          file.path(OUT_DIR, "08_final15_quintile_by_raw_zero_class_event_summary.csv"),
          row.names = FALSE, na = "")
write.csv(category_event_summary,
          file.path(OUT_DIR, "09_final15_category_by_raw_zero_class_event_summary.csv"),
          row.names = FALSE, na = "")
write.csv(zero_allocation_summary,
          file.path(OUT_DIR, "10_final15_zero_intake_allocation_summary.csv"),
          row.names = FALSE, na = "")
write.csv(all_missing_zero_overlap,
          file.path(OUT_DIR, "11_final15_all_source_missing_zero_eid_overlap.csv"),
          row.names = FALSE, na = "")
write.csv(overlap_summary,
          file.path(OUT_DIR, "12_final15_all_source_missing_zero_overlap_summary.csv"),
          row.names = FALSE, na = "")
write.csv(refined_pseudo_component_audit,
          file.path(OUT_DIR, "13_refined_grains_original_step02_custom_component_audit.csv"),
          row.names = FALSE, na = "")
write.csv(cohort_event_summary,
          file.path(OUT_DIR, "14_frozen_cohort_event_count_reconciliation.csv"),
          row.names = FALSE, na = "")
write.csv(qc_summary,
          file.path(OUT_DIR, "15_Step_03_2_6_qc_summary.csv"),
          row.names = FALSE, na = "")

# A concise report records any reconstruction discrepancies without silently
# changing or replacing the original derived values.
report_lines <- c(
  "Step_03_2_6 final 15-component RWDID original-field response audit V1.0",
  "=========================================================================",
  paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE)),
  "",
  "STRICT SOURCE SCOPE",
  "Only the original dietary classification table's 15 RWDID food groups and Field IDs define the audited components.",
  "No Gate fields, external indicators, additional dietary scores, or new food groups were added.",
  "Field.csv and portion metadata were used only to reproduce Step_02_1_1 transformations.",
  "The existing Step_02_1_1 refined-grains Bread roll pseudo-component was reproduced using p20094 and p101160; p20094 was not treated as an exposure or covariate.",
  "No food-group membership, original derived intake, quintile/category, cohort, split, beta weight, diet_score, or Cox model was changed.",
  "",
  "FROZEN FINAL 15 ORDER",
  paste(EXPECTED_FINAL15, collapse = ", "),
  "",
  "COHORT COUNTS",
  paste(capture.output(print(cohort_event_summary)), collapse = "\n"),
  "",
  "GROUP RECONSTRUCTION SUMMARY",
  paste(capture.output(print(group_reconstruction_summary)), collapse = "\n"),
  "",
  "ZERO-CLASS DEFINITIONS",
  "ZERO_ALL_ORIGINAL_TABLE_FIELDS_ALL_INSTANCES_MISSING: saved derived total is zero and every original table Field ID/instance is missing.",
  "ZERO_WITH_OBSERVED_TRANSFORMED_RAW_ZERO_ONLY: saved derived total is zero; original fields have observed values; all observed transformed values are zero.",
  "ZERO_WITH_OBSERVED_NONZERO_OR_SPECIAL_RAW_VALUES: saved derived total is zero but observed transformed source cells include non-zero/negative/special patterns.",
  "POSITIVE_DERIVED_INTAKE: saved derived group total is positive.",
  "These source patterns do not prove questionnaire skip logic or establish true non-consumption when all fields are missing.",
  "",
  "LIMITATIONS",
  "All-source-fields-missing zeros cannot be distinguished from non-response using these dietary variables alone.",
  "Cross-group or other-item evidence is not used to reclassify the 15 components.",
  "A reconstruction mismatch is reported for review; saved original values are never overwritten.",
  "",
  "QC SUMMARY",
  paste(capture.output(print(qc_summary)), collapse = "\n"),
  "",
  "OUTPUT FILES",
  paste(list.files(OUT_DIR), collapse = "\n")
)

writeLines(report_lines, con = file.path(OUT_DIR, "16_Step_03_2_6_audit_report.txt"))

# -----------------------------------------------------------------------------
# 11. Console summary
# -----------------------------------------------------------------------------

message("[9/9] Step_03_2_6 completed.")

cat("\n============================================================\n")
cat("Step_03_2_6 final 15-component original-field response audit completed\n")
cat("============================================================\n")
cat("Final RWDID components audited: ", nrow(food_specs), "\n", sep = "")
cat("Original-table Field ID rows: ", nrow(final15_mapping), "\n", sep = "")
cat("Unique original-table Field IDs: ", length(unique(final15_mapping$field_id_chr)), "\n", sep = "")
cat("Training N: ", nrow(train_data), " | Events: ", sum(train_data$depression_status == 1, na.rm = TRUE), "\n", sep = "")
cat("Test N: ", nrow(test_data), " | Events: ", sum(test_data$depression_status == 1, na.rm = TRUE), "\n", sep = "")
cat("Full eligible N: ", nrow(full_data), " | Events: ", sum(full_data$depression_status == 1, na.rm = TRUE), "\n", sep = "")
cat("Group reconstruction mismatches: ", sum(group_reconstruction_summary$reconstruction_mismatch_n), "\n", sep = "")
cat("Frozen split coding mismatches: ",
    sum(split_coding_validation$intake_mismatch_n +
          split_coding_validation$quintile_mismatch_n +
          split_coding_validation$group_mismatch_n +
          split_coding_validation$category_mismatch_n +
          split_coding_validation$group_range_num_mismatch_n),
    "\n", sep = "")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")

cat("\n========== FINAL 15 GROUP RECONSTRUCTION ==========" )
write_tsv_console <- function(x) {
  utils::write.table(
    as.data.frame(x), file = "", sep = "\t", row.names = FALSE,
    col.names = TRUE, quote = FALSE, na = "NA"
  )
}
write_tsv_console(group_reconstruction_summary)

cat("\n========== FINAL 15 ZERO-CLASS EVENT SUMMARY ==========" )
write_tsv_console(raw_zero_event_summary)

cat("\n========== FINAL 15 ZERO-ALLOCATION SUMMARY ==========" )
write_tsv_console(zero_allocation_summary)

cat("\n========== FROZEN COHORT EVENT COUNTS ==========" )
write_tsv_console(cohort_event_summary)

cat("\n============================================================\n")
cat("READ-ONLY AUDIT: original final-15 dietary variables only; no reclassification; no Cox refitting.\n")
cat("============================================================\n")
