# =============================================================================
# Step_03_2_4
# Original-table-based zero-intake and cross-food-group audit
# V1.0
#
# SOURCE OF FOOD-GROUP DEFINITIONS
#   The user's original complete food classification table.
#
# IMPORTANT ORIGINAL CLASSIFICATION RULES
#   Fish and other seafood:
#     103150, 103160, 103190, 103230, 103200, 103210, 103220
#
#   Organ meats:
#     103090, 103100
#
#   Olive oil:
#     26110
#
#   Breaded fish and battered fish are NOT members of Fish and other seafood.
#   They remain in Fried and fast foods:
#     103170, 103180
#
#   Other meat groups used only as cross-audit context:
#     Red meats:       103020, 103030, 103040
#     Processed meats: 103010, 103070, 103080
#     Poultry:         103060
#
# PURPOSE
#   1. Validate the exact original table-to-metadata food-group mapping.
#   2. Reconstruct the original field-level rowMeans and group-level rowSums.
#   3. Confirm reconstruction against the saved food-group variables.
#   4. Among fish-group all-source-missing zeros, inspect 103170/103180
#      WITHOUT adding them to the fish group.
#   5. Among organ-meat all-source-missing zeros, inspect red meat,
#      processed meat, and poultry intake as contextual evidence.
#   6. Audit raw olive-oil responses separately.
#   7. Report participant-level overlap using unique EIDs.
#
# NO ASSUMED GATE FIELDS
#   This script does not assume that 103000 or 103140 are present in the
#   current extracted dietary dataset. It does not infer gate responses.
#
# READ-ONLY
#   No source data are overwritten; no food group is reclassified;
#   no cohort/split is changed; no Cox model is refitted.
#
# INPUTS (run from project root)
#   ./data/ukb_data_dietary_org.RData
#   ./data/ukb_data_food_group.RData
#   ./data/Step_01_1_file_id_and_description_dietary.csv
#   ./data/Step_01_1_file_id_and_description_dietary_portion_data.csv
#   ./data/field.csv
#
# OUTPUT
#   ./results/Step_03/Step_03_2_4_original_table_zero_intake_cross_audit_v1_0/
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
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

OUT_DIR <- paste0(
  "./results/Step_03/",
  "Step_03_2_4"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Exact food-group mapping from the user's original complete table
# -----------------------------------------------------------------------------

expected_map <- tibble::tribble(
  ~food_group,                ~field_id, ~description,
  "Fish and other seafood",   "103150",  "Tinned tuna intake",
  "Fish and other seafood",   "103160",  "Oily fish intake",
  "Fish and other seafood",   "103190",  "White fish intake",
  "Fish and other seafood",   "103230",  "Other fish intake",
  "Fish and other seafood",   "103200",  "Prawns intake",
  "Fish and other seafood",   "103210",  "Lobster/crab intake",
  "Fish and other seafood",   "103220",  "Shellfish intake",

  "Organ meats",              "103090",  "Liver intake",
  "Organ meats",              "103100",  "Other meat intake",

  "Olive oil",                "26110",   "Olive oil (drizzling/dunking)",

  "Fried and fast foods",     "104020",  "Fried potatoes intake",
  "Fried and fast foods",     "103050",  "Crumbed or deep-fried poultry intake",
  "Fried and fast foods",     "103170",  "Breaded fish intake",
  "Fried and fast foods",     "103180",  "Battered fish intake",
  "Fried and fast foods",     "102460",  "Crisp intake",

  "Red meats",                "103020",  "Beef intake",
  "Red meats",                "103030",  "Pork intake",
  "Red meats",                "103040",  "Lamb intake",

  "Processed meats",          "103010",  "Sausage intake",
  "Processed meats",          "103070",  "Bacon intake",
  "Processed meats",          "103080",  "Ham intake",

  "Poultry",                  "103060",  "Poultry intake"
)

group_prefix <- c(
  "Fish and other seafood" = "fish_seafood",
  "Organ meats" = "organ_meats",
  "Olive oil" = "olive_oil",
  "Fried and fast foods" = "fried_fast_foods",
  "Red meats" = "red_meats",
  "Processed meats" = "processed_meats",
  "Poultry" = "poultry"
)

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

all_groups <- c(primary_groups, context_groups)

# -----------------------------------------------------------------------------
# 2. Utilities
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

# Mirrors starts_with(paste0("p", fid)) from the original data-preparation code.
get_original_prefix_columns <- function(data, field_id) {
  prefix <- paste0("p", field_id)
  names(data)[startsWith(names(data), prefix)]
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
      "Non-numeric values in raw field column ", column_name,
      ". Examples: ", paste(utils::head(examples, 10), collapse = " | ")
    )
  }

  converted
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

# -----------------------------------------------------------------------------
# 3. Load source data and match participants by EID
# -----------------------------------------------------------------------------

message("[1/9] Loading raw and derived data ...")

raw_data <- load_named_rdata(RAW_RDATA, "ukb_data")
food_data <- load_named_rdata(FOOD_GROUP_RDATA, "ukb_data_food_group")

if (!"eid" %in% names(raw_data) || !"eid" %in% names(food_data)) {
  stop_now("Both raw and food-group data must contain eid.")
}

raw_data$eid_audit <- normalize_id(raw_data$eid)
food_data$eid_audit <- normalize_id(food_data$eid)

if (anyNA(raw_data$eid_audit) ||
    anyDuplicated(raw_data$eid_audit) > 0L) {
  stop_now("Raw data has missing or duplicated EIDs.")
}
if (anyNA(food_data$eid_audit) ||
    anyDuplicated(food_data$eid_audit) > 0L) {
  stop_now("Food-group data has missing or duplicated EIDs.")
}

raw_index <- match(food_data$eid_audit, raw_data$eid_audit)

if (anyNA(raw_index)) {
  stop_now(
    "Food-group EIDs absent from raw data: ",
    sum(is.na(raw_index))
  )
}

raw_cohort <- raw_data[raw_index, , drop = FALSE]

if (!identical(raw_cohort$eid_audit, food_data$eid_audit)) {
  stop_now("EID matching validation failed.")
}

message("  Raw source N: ", nrow(raw_data))
message("  Food-group cohort N: ", nrow(food_data))
message("  Matched raw cohort N: ", nrow(raw_cohort))

# -----------------------------------------------------------------------------
# 4. Load metadata and validate the original table mapping
# -----------------------------------------------------------------------------

message("[2/9] Validating original table against project metadata ...")

required_files <- c(
  DIETARY_METADATA,
  PORTION_METADATA,
  FIELD_METADATA
)

missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop_now(
    "Required metadata file(s) not found:\n",
    paste(missing_files, collapse = "\n")
  )
}

dietary_id_raw <- read.csv(
  DIETARY_METADATA,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

dietary_portion_id <- read.csv(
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
  stop_now(
    "Dietary metadata must contain field_id, description, category, food_group."
  )
}
if (!all(c("field_id", "portion_grams") %in%
         names(dietary_portion_id))) {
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
  select(field_id, description, category, food_group) %>%
  mutate(field_id_chr = normalize_id(field_id))

field_data_selected <- field_data %>%
  select(field_id, encoding_id) %>%
  mutate(field_id_chr = normalize_id(field_id)) %>%
  distinct(field_id_chr, .keep_all = TRUE) %>%
  select(field_id_chr, encoding_id)

dietary_id <- dietary_id %>%
  left_join(field_data_selected, by = "field_id_chr")

metadata_subset <- dietary_id %>%
  filter(food_group %in% all_groups) %>%
  distinct(food_group, field_id_chr, .keep_all = TRUE)

expected_map <- expected_map %>%
  mutate(field_id_chr = normalize_id(field_id))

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
    )
  )

if (nrow(expected_not_in_metadata) > 0L ||
    nrow(metadata_not_in_expected) > 0L) {
  write.csv(
    mapping_validation,
    file.path(OUT_DIR, "01_original_table_mapping_validation.csv"),
    row.names = FALSE,
    na = ""
  )
  write.csv(
    expected_not_in_metadata,
    file.path(OUT_DIR, "01a_original_table_fields_missing_from_metadata.csv"),
    row.names = FALSE,
    na = ""
  )
  write.csv(
    metadata_not_in_expected,
    file.path(OUT_DIR, "01b_metadata_fields_not_in_original_audit_map.csv"),
    row.names = FALSE,
    na = ""
  )

  stop_now(
    "Original-table mapping does not exactly match project metadata. ",
    "Review 01a and 01b before proceeding. No audit totals were calculated."
  )
}

if (anyNA(mapping_validation$encoding_id)) {
  stop_now(
    "Some mapped fields have no encoding_id in field.csv. ",
    "Review 01_original_table_mapping_validation.csv."
  )
}

write.csv(
  mapping_validation,
  file.path(OUT_DIR, "01_original_table_mapping_validation.csv"),
  row.names = FALSE,
  na = ""
)

# Use metadata order but keep the original table's exact group assignment.
audit_mapping <- metadata_subset %>%
  inner_join(
    expected_map %>% select(food_group, field_id_chr),
    by = c("food_group", "field_id_chr")
  ) %>%
  arrange(match(food_group, all_groups), field_id_chr)

# Confirm the exact primary group field IDs.
expected_primary <- list(
  "Fish and other seafood" = c(
    "103150", "103160", "103190", "103230",
    "103200", "103210", "103220"
  ),
  "Organ meats" = c("103090", "103100"),
  "Olive oil" = c("26110")
)

for (g in primary_groups) {
  actual_ids <- sort(unique(
    audit_mapping$field_id_chr[audit_mapping$food_group == g]
  ))
  expected_ids <- sort(expected_primary[[g]])

  if (!identical(actual_ids, expected_ids)) {
    stop_now(
      "Primary mapping mismatch for ", g,
      ". Actual: ", paste(actual_ids, collapse = ", "),
      ". Expected: ", paste(expected_ids, collapse = ", ")
    )
  }
}

# Explicitly protect the fish classification boundary.
if (!all(c("103170", "103180") %in%
         audit_mapping$field_id_chr[
           audit_mapping$food_group == "Fried and fast foods"
         ])) {
  stop_now(
    "Fields 103170 and/or 103180 are not mapped to Fried and fast foods ",
    "as specified in the user's original table."
  )
}

if (any(c("103170", "103180") %in%
        audit_mapping$field_id_chr[
          audit_mapping$food_group == "Fish and other seafood"
        ])) {
  stop_now(
    "Classification error: 103170/103180 must not be included in ",
    "Fish and other seafood."
  )
}

# -----------------------------------------------------------------------------
# 5. Reproduce original transformations for all audit fields
# -----------------------------------------------------------------------------

message("[3/9] Reproducing original field transformations ...")

audit_raw <- raw_cohort
all_field_ids <- unique(audit_mapping$field_id_chr)

dietary_portion_id <- dietary_portion_id %>%
  mutate(field_id_chr = normalize_id(field_id)) %>%
  distinct(field_id_chr, .keep_all = TRUE)

for (fid in all_field_ids) {
  meta_row <- audit_mapping %>%
    filter(field_id_chr == fid) %>%
    slice(1)

  encoding_value <- suppressWarnings(
    as.numeric(as.character(meta_row$encoding_id[1]))
  )

  cols <- get_original_prefix_columns(audit_raw, fid)

  if (length(cols) == 0L) {
    stop_now(
      "No raw columns match starts_with('p", fid,
      "') for mapped field ", fid, "."
    )
  }

  # Original non-continuous recoding.
  if (!is.na(encoding_value) &&
      !(encoding_value %in% c(0, 80))) {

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

  # Original continuous-field portion conversion:
  # divide only when exactly one portion_grams value is available.
  if (!is.na(encoding_value) && encoding_value == 0) {

    portion <- dietary_portion_id %>%
      filter(field_id_chr == fid) %>%
      pull(portion_grams)

    if (length(portion) == 1L &&
        !is.na(portion[1]) &&
        suppressWarnings(is.finite(as.numeric(portion[1])))) {

      for (col in cols) {
        x <- to_numeric_checked(audit_raw[[col]], col)
        audit_raw[[col]] <- x / as.numeric(portion[1])
      }
    }
  }
}

# -----------------------------------------------------------------------------
# 6. Reconstruct each mapped field component and each complete food group
# -----------------------------------------------------------------------------

message("[4/9] Reconstructing original field components and group totals ...")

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

  cols <- get_original_prefix_columns(audit_raw, fid)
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

  raw_observed_n <- rowSums(!is.na(numeric_block))
  raw_positive_n <- rowSums(
    as.matrix(numeric_block) > 0,
    na.rm = TRUE
  )
  raw_zero_n <- rowSums(
    as.matrix(numeric_block) == 0,
    na.rm = TRUE
  )

  component_mean <- rowMeans(numeric_block, na.rm = TRUE)
  component_mean[is.na(component_mean)] <- 0

  component_col <- paste0("component_", fid)
  observed_col <- paste0("raw_observed_cells_", fid)
  positive_col <- paste0("raw_positive_cells_", fid)
  zero_col <- paste0("raw_zero_cells_", fid)

  component_values[[component_col]] <- component_mean
  field_response_values[[observed_col]] <- raw_observed_n
  field_response_values[[positive_col]] <- raw_positive_n
  field_response_values[[zero_col]] <- raw_zero_n

  map_row <- audit_mapping %>%
    filter(field_id_chr == fid) %>%
    slice(1)

  fk <- fk + 1L
  field_summary_rows[[fk]] <- data.frame(
    food_group = map_row$food_group[1],
    field_id = fid,
    description = map_row$description[1],
    category = map_row$category[1],
    encoding_id = map_row$encoding_id[1],
    raw_instance_columns_n = length(cols),
    raw_instance_columns = paste(cols, collapse = " | "),
    participants_n = nrow(audit_raw),
    participants_any_raw_response_n = sum(raw_observed_n > 0L),
    participants_all_raw_instances_missing_n = sum(raw_observed_n == 0L),
    participants_component_zero_n = sum(component_mean == 0),
    participants_component_positive_n = sum(component_mean > 0),
    raw_cells_observed_n = sum(raw_observed_n),
    raw_cells_missing_n = nrow(audit_raw) * length(cols) - sum(raw_observed_n),
    raw_positive_cells_n = sum(raw_positive_n),
    raw_zero_cells_n = sum(raw_zero_n),
    stringsAsFactors = FALSE
  )
}

field_level_summary <- bind_rows(field_summary_rows)

# Reconstruct all seven groups using exactly their original table membership.
participant_group_audit <- data.frame(
  eid = food_data$eid_audit,
  stringsAsFactors = FALSE
)

group_summary_rows <- list()
gk <- 0L

for (g in all_groups) {

  fids <- audit_mapping %>%
    filter(food_group == g) %>%
    pull(field_id_chr) %>%
    unique()

  component_cols <- paste0("component_", fids)
  observed_cols <- paste0("raw_observed_cells_", fids)

  component_matrix <- as.matrix(
    component_values[, component_cols, drop = FALSE]
  )
  observed_matrix <- as.matrix(
    field_response_values[, observed_cols, drop = FALSE]
  )

  group_total <- rowSums(component_matrix, na.rm = TRUE)
  fields_with_any_response_n <- rowSums(observed_matrix > 0)
  fields_all_instances_missing_n <- length(fids) -
    fields_with_any_response_n
  raw_cells_observed_n <- rowSums(observed_matrix)

  group_prefix_value <- unname(group_prefix[g])

  participant_group_audit[[paste0(group_prefix_value, "_reconstructed_total")]] <-
    group_total
  participant_group_audit[[paste0(group_prefix_value, "_fields_with_response_n")]] <-
    fields_with_any_response_n
  participant_group_audit[[paste0(group_prefix_value, "_fields_all_missing_n")]] <-
    fields_all_instances_missing_n
  participant_group_audit[[paste0(group_prefix_value, "_raw_cells_observed_n")]] <-
    raw_cells_observed_n
  participant_group_audit[[paste0(group_prefix_value, "_all_fields_all_instances_missing")]] <-
    fields_with_any_response_n == 0L
  participant_group_audit[[paste0(group_prefix_value, "_any_component_positive")]] <-
    group_total > 0

  saved_exists <- group_prefix_value %in% names(food_data)
  if (saved_exists) {
    saved_total <- suppressWarnings(
      as.numeric(food_data[[group_prefix_value]])
    )
    difference <- group_total - saved_total
    match_flag <- !is.na(difference) & abs(difference) <= 1e-8
  } else {
    saved_total <- rep(NA_real_, length(group_total))
    difference <- rep(NA_real_, length(group_total))
    match_flag <- rep(NA, length(group_total))
  }

  participant_group_audit[[paste0(group_prefix_value, "_saved_total")]] <-
    saved_total
  participant_group_audit[[paste0(group_prefix_value, "_reconstruction_difference")]] <-
    difference
  participant_group_audit[[paste0(group_prefix_value, "_matches_saved")]] <-
    match_flag

  gk <- gk + 1L
  group_summary_rows[[gk]] <- data.frame(
    food_group = g,
    prefix = group_prefix_value,
    mapped_field_ids_n = length(fids),
    mapped_field_ids = paste(fids, collapse = ";"),
    participants_n = nrow(food_data),
    reconstructed_zero_n = sum(group_total == 0, na.rm = TRUE),
    reconstructed_positive_n = sum(group_total > 0, na.rm = TRUE),
    all_mapped_fields_all_instances_missing_n = sum(
      fields_with_any_response_n == 0L
    ),
    at_least_one_mapped_field_response_n = sum(
      fields_with_any_response_n > 0L
    ),
    saved_variable_present = saved_exists,
    reconstruction_match_n = if (saved_exists) sum(match_flag, na.rm = TRUE) else NA_integer_,
    reconstruction_mismatch_n = if (saved_exists) sum(!match_flag, na.rm = TRUE) else NA_integer_,
    max_absolute_difference = if (saved_exists &&
                                  any(!is.na(difference))) {
      max(abs(difference), na.rm = TRUE)
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )
}

group_reconstruction_summary <- bind_rows(group_summary_rows)

# Primary group saved variables must exist and reproduce exactly.
for (g in primary_groups) {
  prefix <- unname(group_prefix[g])
  if (!prefix %in% names(food_data)) {
    stop_now("Saved primary food-group variable is missing: ", prefix)
  }

  mismatch_col <- paste0(prefix, "_matches_saved")
  mismatch_n <- sum(!participant_group_audit[[mismatch_col]], na.rm = TRUE)

  if (mismatch_n > 0L) {
    stop_now(
      "Reconstruction mismatch for primary group ", g,
      ": ", mismatch_n, " participants."
    )
  }
}

# -----------------------------------------------------------------------------
# 7. Cross-food-group audits using the original classifications
# -----------------------------------------------------------------------------

message("[5/9] Performing fish, organ-meat, and olive-oil cross-audits ...")

# 7A. Fish group all-fields-missing zero participants.
fish_zero_all_missing <- participant_group_audit %>%
  filter(
    fish_seafood_reconstructed_total == 0,
    fish_seafood_all_fields_all_instances_missing
  ) %>%
  mutate(
    breaded_fish_component = component_values$component_103170[
      match(eid, component_values$eid)
    ],
    battered_fish_component = component_values$component_103180[
      match(eid, component_values$eid)
    ],
    breaded_fish_raw_observed_cells =
      field_response_values$raw_observed_cells_103170[
        match(eid, field_response_values$eid)
      ],
    battered_fish_raw_observed_cells =
      field_response_values$raw_observed_cells_103180[
        match(eid, field_response_values$eid)
      ],
    breaded_or_battered_fish_positive =
      breaded_fish_component > 0 | battered_fish_component > 0,
    breaded_or_battered_fish_any_raw_response =
      breaded_fish_raw_observed_cells > 0 |
      battered_fish_raw_observed_cells > 0,
    fried_fast_foods_total =
      fried_fast_foods_reconstructed_total
  )

fish_cross_summary <- fish_zero_all_missing %>%
  summarise(
    fish_zero_all_seven_fields_all_instances_missing_n = n(),
    any_breaded_or_battered_fish_raw_response_n = sum(
      breaded_or_battered_fish_any_raw_response,
      na.rm = TRUE
    ),
    breaded_fish_raw_response_n = sum(
      breaded_fish_raw_observed_cells > 0,
      na.rm = TRUE
    ),
    battered_fish_raw_response_n = sum(
      battered_fish_raw_observed_cells > 0,
      na.rm = TRUE
    ),
    breaded_or_battered_fish_positive_n = sum(
      breaded_or_battered_fish_positive,
      na.rm = TRUE
    ),
    breaded_fish_positive_n = sum(
      breaded_fish_component > 0,
      na.rm = TRUE
    ),
    battered_fish_positive_n = sum(
      battered_fish_component > 0,
      na.rm = TRUE
    ),
    fried_fast_foods_total_positive_n = sum(
      fried_fast_foods_total > 0,
      na.rm = TRUE
    )
  )

fish_cross_pattern <- fish_zero_all_missing %>%
  mutate(
    breaded_battered_raw_pattern = case_when(
      breaded_fish_raw_observed_cells == 0 &
        battered_fish_raw_observed_cells == 0 ~
        "BOTH_FIELDS_ALL_INSTANCES_MISSING",
      breaded_fish_raw_observed_cells > 0 &
        battered_fish_raw_observed_cells == 0 ~
        "BREADed_FISH_ONLY_HAS_RAW_RESPONSE",
      breaded_fish_raw_observed_cells == 0 &
        battered_fish_raw_observed_cells > 0 ~
        "BATTERED_FISH_ONLY_HAS_RAW_RESPONSE",
      breaded_fish_raw_observed_cells > 0 &
        battered_fish_raw_observed_cells > 0 ~
        "BOTH_FIELDS_HAVE_RAW_RESPONSE",
      TRUE ~ "OTHER"
    ),
    breaded_battered_intake_pattern = case_when(
      breaded_fish_component > 0 & battered_fish_component > 0 ~
        "BOTH_POSITIVE",
      breaded_fish_component > 0 & battered_fish_component == 0 ~
        "BREADed_FISH_ONLY_POSITIVE",
      breaded_fish_component == 0 & battered_fish_component > 0 ~
        "BATTERED_FISH_ONLY_POSITIVE",
      TRUE ~ "NEITHER_POSITIVE"
    )
  ) %>%
  count(
    breaded_battered_raw_pattern,
    breaded_battered_intake_pattern,
    name = "participants_n"
  ) %>%
  arrange(
    breaded_battered_raw_pattern,
    breaded_battered_intake_pattern
  )

# 7B. Organ-meat all-fields-missing zero participants.
organ_zero_all_missing <- participant_group_audit %>%
  filter(
    organ_meats_reconstructed_total == 0,
    organ_meats_all_fields_all_instances_missing
  ) %>%
  mutate(
    any_other_meat_group_positive =
      red_meats_reconstructed_total > 0 |
      processed_meats_reconstructed_total > 0 |
      poultry_reconstructed_total > 0,
    red_meats_positive = red_meats_reconstructed_total > 0,
    processed_meats_positive = processed_meats_reconstructed_total > 0,
    poultry_positive = poultry_reconstructed_total > 0,
    other_meat_groups_any_raw_response =
      red_meats_fields_with_response_n > 0 |
      processed_meats_fields_with_response_n > 0 |
      poultry_fields_with_response_n > 0
  )

organ_cross_summary <- organ_zero_all_missing %>%
  summarise(
    organ_zero_both_fields_all_instances_missing_n = n(),
    any_other_meat_group_raw_response_n = sum(
      other_meat_groups_any_raw_response,
      na.rm = TRUE
    ),
    any_other_meat_group_positive_n = sum(
      any_other_meat_group_positive,
      na.rm = TRUE
    ),
    red_meats_positive_n = sum(red_meats_positive, na.rm = TRUE),
    processed_meats_positive_n = sum(processed_meats_positive, na.rm = TRUE),
    poultry_positive_n = sum(poultry_positive, na.rm = TRUE),
    all_three_other_meat_groups_zero_n = sum(
      !any_other_meat_group_positive,
      na.rm = TRUE
    )
  )

organ_cross_pattern <- organ_zero_all_missing %>%
  mutate(
    other_meat_pattern = case_when(
      red_meats_positive & processed_meats_positive & poultry_positive ~
        "RED_PROCESSED_POULTRY_ALL_POSITIVE",
      red_meats_positive & processed_meats_positive & !poultry_positive ~
        "RED_AND_PROCESSED_POSITIVE",
      red_meats_positive & !processed_meats_positive & poultry_positive ~
        "RED_AND_POULTRY_POSITIVE",
      !red_meats_positive & processed_meats_positive & poultry_positive ~
        "PROCESSED_AND_POULTRY_POSITIVE",
      red_meats_positive & !processed_meats_positive & !poultry_positive ~
        "RED_MEATS_ONLY_POSITIVE",
      !red_meats_positive & processed_meats_positive & !poultry_positive ~
        "PROCESSED_MEATS_ONLY_POSITIVE",
      !red_meats_positive & !processed_meats_positive & poultry_positive ~
        "POULTRY_ONLY_POSITIVE",
      TRUE ~ "NO_OTHER_MEAT_GROUP_POSITIVE"
    )
  ) %>%
  count(other_meat_pattern, name = "participants_n") %>%
  arrange(desc(participants_n))

# 7C. Olive-oil zero participants: inspect actual observed raw cells.
olive_zero <- participant_group_audit %>%
  filter(olive_oil_reconstructed_total == 0) %>%
  mutate(
    olive_raw_observed_cells =
      field_response_values$raw_observed_cells_26110[
        match(eid, field_response_values$eid)
      ],
    olive_raw_positive_cells =
      field_response_values$raw_positive_cells_26110[
        match(eid, field_response_values$eid)
      ],
    olive_raw_zero_cells =
      field_response_values$raw_zero_cells_26110[
        match(eid, field_response_values$eid)
      ],
    olive_all_observed_raw_cells_zero =
      olive_raw_observed_cells > 0 &
      olive_raw_positive_cells == 0
  )

olive_zero_summary <- olive_zero %>%
  summarise(
    derived_olive_zero_n = n(),
    all_five_raw_instances_missing_n = sum(
      olive_raw_observed_cells == 0,
      na.rm = TRUE
    ),
    at_least_one_raw_instance_observed_n = sum(
      olive_raw_observed_cells > 0,
      na.rm = TRUE
    ),
    all_observed_raw_cells_zero_n = sum(
      olive_all_observed_raw_cells_zero,
      na.rm = TRUE
    ),
    any_positive_raw_cell_n = sum(
      olive_raw_positive_cells > 0,
      na.rm = TRUE
    ),
    total_observed_raw_cells = sum(
      olive_raw_observed_cells,
      na.rm = TRUE
    ),
    total_zero_raw_cells = sum(
      olive_raw_zero_cells,
      na.rm = TRUE
    ),
    total_positive_raw_cells = sum(
      olive_raw_positive_cells,
      na.rm = TRUE
    )
  )

# -----------------------------------------------------------------------------
# 8. Unique EID overlap and export
# -----------------------------------------------------------------------------

message("[6/9] Calculating unique-EID overlap and exporting results ...")

all_missing_zero_long <- bind_rows(
  participant_group_audit %>%
    filter(
      fish_seafood_reconstructed_total == 0,
      fish_seafood_all_fields_all_instances_missing
    ) %>%
    transmute(eid, food_group = "Fish and other seafood"),
  participant_group_audit %>%
    filter(
      organ_meats_reconstructed_total == 0,
      organ_meats_all_fields_all_instances_missing
    ) %>%
    transmute(eid, food_group = "Organ meats")
)

unique_eid_overlap <- all_missing_zero_long %>%
  group_by(eid) %>%
  summarise(
    all_missing_zero_groups_n = n(),
    all_missing_zero_groups = paste(food_group, collapse = " | "),
    .groups = "drop"
  )

unique_eid_overlap_summary <- unique_eid_overlap %>%
  count(
    all_missing_zero_groups_n,
    name = "unique_participants_n"
  ) %>%
  arrange(all_missing_zero_groups_n)

mapping_summary <- audit_mapping %>%
  select(food_group, field_id_chr, description, category, encoding_id) %>%
  arrange(match(food_group, all_groups), field_id_chr)

write.csv(
  mapping_summary,
  file.path(OUT_DIR, "01_original_table_mapping_validation.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  field_level_summary,
  file.path(OUT_DIR, "02_field_level_raw_response_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  component_values,
  file.path(OUT_DIR, "03_field_component_values_by_eid.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  field_response_values,
  file.path(OUT_DIR, "04_raw_response_cell_counts_by_eid.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  participant_group_audit,
  file.path(OUT_DIR, "05_participant_level_original_group_audit.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  group_reconstruction_summary,
  file.path(OUT_DIR, "06_original_group_reconstruction_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  fish_zero_all_missing,
  file.path(OUT_DIR, "07_fish_zero_all_seven_fields_missing_crosswalk.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  fish_cross_summary,
  file.path(OUT_DIR, "08_fish_zero_cross_audit_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  fish_cross_pattern,
  file.path(OUT_DIR, "09_fish_zero_breaded_battered_pattern.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  organ_zero_all_missing,
  file.path(OUT_DIR, "10_organ_zero_both_fields_missing_crosswalk.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  organ_cross_summary,
  file.path(OUT_DIR, "11_organ_zero_other_meat_cross_audit_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  organ_cross_pattern,
  file.path(OUT_DIR, "12_organ_zero_other_meat_pattern.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  olive_zero,
  file.path(OUT_DIR, "13_olive_oil_zero_raw_cell_crosswalk.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  olive_zero_summary,
  file.path(OUT_DIR, "14_olive_oil_zero_raw_cell_summary.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  unique_eid_overlap,
  file.path(OUT_DIR, "15_unique_eid_overlap_detail.csv"),
  row.names = FALSE,
  na = ""
)
write.csv(
  unique_eid_overlap_summary,
  file.path(OUT_DIR, "16_unique_eid_overlap_summary.csv"),
  row.names = FALSE,
  na = ""
)

# -----------------------------------------------------------------------------
# 9. Report and console output
# -----------------------------------------------------------------------------

message("[7/9] Writing audit report ...")

primary_reconstruction <- group_reconstruction_summary %>%
  filter(food_group %in% primary_groups)

report_lines <- c(
  "Step_03_2_4 original-table-based zero-intake cross-audit V1.0",
  "==============================================================",
  paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Matched cohort N: ", nrow(food_data)),
  paste0("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE)),
  "",
  "ORIGINAL TABLE CLASSIFICATION PRESERVED",
  "Fish and other seafood: 103150, 103160, 103190, 103230, 103200, 103210, 103220.",
  "Organ meats: 103090, 103100.",
  "Olive oil: 26110.",
  "Fried and fast foods: 103170 and 103180 remain in this group.",
  "103170/103180 are not added to Fish and other seafood.",
  "Red meats, processed meats and poultry are used only as context groups.",
  "",
  "NO ASSUMED QUESTIONNAIRE GATE FIELDS",
  "This audit does not assume 103000 or 103140 are available in the extracted dataset.",
  "",
  "ORIGINAL DERIVATION REPRODUCED",
  "Field component = rowMeans(all columns beginning p<FieldID>, na.rm=TRUE).",
  "All-missing component means are replaced with zero, matching the original workflow.",
  "Food-group total = rowSums of components belonging to that exact original group.",
  "",
  "PRIMARY GROUP RECONSTRUCTION",
  paste(capture.output(print(primary_reconstruction)), collapse = "\n"),
  "",
  "FISH CROSS-AUDIT",
  paste(capture.output(print(fish_cross_summary)), collapse = "\n"),
  paste(
    "The breaded/battered fish fields are examined as a separate context",
    "and are never included in the fish/seafood component."
  ),
  "",
  "ORGAN-MEAT CROSS-AUDIT",
  paste(capture.output(print(organ_cross_summary)), collapse = "\n"),
  paste(
    "Positive red-meat, processed-meat or poultry intake among participants",
    "with all organ-meat fields missing is contextual evidence only;",
    "it does not prove why the organ-meat fields are missing."
  ),
  "",
  "OLIVE-OIL ZERO AUDIT",
  paste(capture.output(print(olive_zero_summary)), collapse = "\n"),
  "",
  "UNIQUE EID OVERLAP",
  paste(capture.output(print(unique_eid_overlap_summary)), collapse = "\n"),
  "",
  "INTERPRETATION LIMIT",
  paste(
    "All mapped source fields missing and converted to zero is an observed",
    "data-processing pattern. Without the relevant questionnaire routing",
    "fields or authoritative response-status data in the extract, this",
    "pattern alone cannot establish true non-consumption."
  ),
  "",
  "READ-ONLY",
  "No reclassification, no changes to saved data, no cohort/split changes,",
  "and no Cox refitting."
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "17_original_table_zero_intake_cross_audit_report.txt")
)

message("[8/9] Printing summaries ...")

cat("\n============================================================\n")
cat("Step_03_2_4 original-table-based zero-intake cross-audit V1.0 completed\n")
cat("============================================================\n")
cat("Matched cohort N: ", nrow(food_data), "\n", sep = "")
cat("Original-table mapped fields audited: ", nrow(audit_mapping), "\n", sep = "")
cat("Primary reconstruction mismatches: ",
    sum(primary_reconstruction$reconstruction_mismatch_n, na.rm = TRUE),
    "\n", sep = "")
cat("Output directory: ",
    normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")

cat("\n========== ORIGINAL TABLE MAPPING ==========\n")
write_tsv_console(mapping_summary)

cat("\n========== GROUP RECONSTRUCTION SUMMARY ==========\n")
write_tsv_console(group_reconstruction_summary)

cat("\n========== FISH ZERO CROSS-AUDIT ==========\n")
write_tsv_console(fish_cross_summary)

cat("\n========== FISH BREADED/BATTERED PATTERNS ==========\n")
write_tsv_console(fish_cross_pattern)

cat("\n========== ORGAN ZERO CROSS-AUDIT ==========\n")
write_tsv_console(organ_cross_summary)

cat("\n========== ORGAN OTHER-MEAT PATTERNS ==========\n")
write_tsv_console(organ_cross_pattern)

cat("\n========== OLIVE-OIL ZERO RAW-CELL SUMMARY ==========\n")
write_tsv_console(olive_zero_summary)

cat("\n========== UNIQUE EID OVERLAP ==========\n")
write_tsv_console(unique_eid_overlap_summary)

cat("\n============================================================\n")
cat("READ-ONLY: original food-group classification preserved; no Cox refitting.\n")
cat("============================================================\n")

message("[9/9] Step_03_2_4 finished.")
