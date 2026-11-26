# =============================================================================
# Step_03_2_3 zero-intake raw-field audit v1.1
#
# Based strictly on the user's original:
#   Step_02_1_1_data_preparation_and_wrangling_food_group.R
#   Step_03_1_1_association_between_food_group_and_depression_70_30_MAIN.R
#
# PURPOSE
#   Re-audit the raw dietary fields for:
#     1. Fish and other seafood
#     2. Organ meats
#     3. Olive oil
#
#   The audit reproduces the original Step_02_1_1 field mapping and
#   process_food_group() calculation. It does NOT assume additional gate
#   fields such as 103000 or 103140.
#
# EXACT ORIGINAL DERIVATION REPRODUCED
#   For each field ID belonging to a target food group:
#     component = rowMeans(select(data, starts_with("p<FieldID>")),
#                          na.rm = TRUE)
#     component = replace_na(component, 0)
#   Then:
#     group total = rowSums(all generated component columns, na.rm = TRUE)
#
#   The script also reproduces the relevant upstream transformations from
#   Step_02_1_1:
#     - non-continuous fields (encoding_id not 0 or 80):
#         444 -> 0.25; 555 -> 0.5; 200 -> 2; 300 -> 3;
#         400 -> 4; 500 -> 5; 600 -> 6
#     - p20090: count comma-separated selections
#     - continuous fields (encoding_id == 0): divide by portion_grams when
#       exactly one portion_grams value is available
#
# READ-ONLY
#   - Does not modify any input RData/CSV files.
#   - Does not change the original food-group categories.
#   - Does not change the frozen 70/30 split.
#   - Does not refit Cox models.
#
# INPUTS (run from the project root):
#   ./data/ukb_data_dietary_org.RData
#   ./data/ukb_data_food_group.RData
#   ./data/Step_01_1_file_id_and_description_dietary.csv
#   ./data/Step_01_1_file_id_and_description_dietary_portion_data.csv
#   ./data/field.csv
#
# OUTPUT:
#   ./results/Step_03/Step_03_2_3/
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
})

options(stringsAsFactors = FALSE, scipen = 999)

# -----------------------------------------------------------------------------
# 0. Paths and target food groups
# -----------------------------------------------------------------------------

RAW_RDATA <- "./data/ukb_data_dietary_org.RData"
FOOD_GROUP_RDATA <- "./data/ukb_data_food_group.RData"
DIETARY_METADATA <- "./data/Step_01_1_file_id_and_description_dietary.csv"
PORTION_METADATA <- "./data/Step_01_1_file_id_and_description_dietary_portion_data.csv"
FIELD_METADATA <- "./data/field.csv"

OUT_DIR <- paste0(
  "./results/Step_03/",
  "Step_03_2_3"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

target_food_groups <- c(
  "Fish and other seafood",
  "Organ meats",
  "Olive oil"
)

target_prefix <- c(
  "Fish and other seafood" = "fish_seafood",
  "Organ meats" = "organ_meats",
  "Olive oil" = "olive_oil"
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

load_named_rdata <- function(path, object_name) {
  if (!file.exists(path)) {
    stop_now("Required file not found: ", path)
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

# This deliberately mirrors starts_with("p<FieldID>") in the original
# process_food_group() function. It does not assume an instance suffix.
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
      "Non-numeric values encountered in raw field column ",
      column_name, ". Examples: ",
      paste(utils::head(examples, 10), collapse = " | ")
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
# 2. Load original raw data and saved derived food-group data
# -----------------------------------------------------------------------------

message("[1/8] Loading original raw data and saved food-group data ...")

raw_data <- load_named_rdata(
  RAW_RDATA,
  "ukb_data"
)

food_data <- load_named_rdata(
  FOOD_GROUP_RDATA,
  "ukb_data_food_group"
)

if (!"eid" %in% names(raw_data)) {
  stop_now("ukb_data in the raw RData does not contain eid.")
}
if (!"eid" %in% names(food_data)) {
  stop_now("ukb_data_food_group does not contain eid.")
}

raw_data$eid_audit <- normalize_id(raw_data$eid)
food_data$eid_audit <- normalize_id(food_data$eid)

if (anyNA(raw_data$eid_audit) ||
    anyDuplicated(raw_data$eid_audit) > 0L) {
  stop_now("Raw data contains missing or duplicated EIDs.")
}
if (anyNA(food_data$eid_audit) ||
    anyDuplicated(food_data$eid_audit) > 0L) {
  stop_now("Saved food-group data contains missing or duplicated EIDs.")
}

raw_index <- match(food_data$eid_audit, raw_data$eid_audit)

if (anyNA(raw_index)) {
  stop_now(
    "Some EIDs in ukb_data_food_group.RData are absent from ",
    "ukb_data_dietary_org.RData. Unmatched EID count: ",
    sum(is.na(raw_index))
  )
}

raw_cohort <- raw_data[raw_index, , drop = FALSE]

if (!identical(raw_cohort$eid_audit, food_data$eid_audit)) {
  stop_now("EID matching validation failed.")
}

message("  Raw source N: ", nrow(raw_data))
message("  Saved food-group cohort N: ", nrow(food_data))
message("  Matched raw cohort N: ", nrow(raw_cohort))

# -----------------------------------------------------------------------------
# 3. Recreate the original dietary metadata preparation
# -----------------------------------------------------------------------------

message("[2/8] Recreating original dietary field mapping ...")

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
  stop_now(
    "Portion metadata must contain field_id and portion_grams."
  )
}
if (!all(c("field_id", "encoding_id") %in% names(field_data))) {
  stop_now("field.csv must contain field_id and encoding_id.")
}

# Same filtering and selection as the user's Step_02_1_1.
dietary_id <- dietary_id_raw %>%
  filter(
    !is.na(food_group),
    food_group != "",
    food_group != "FFQ",
    food_group != "date"
  ) %>%
  select(field_id, description, category, food_group)

field_data_selected <- field_data %>%
  select(field_id, encoding_id)

dietary_id <- dietary_id %>%
  left_join(field_data_selected, by = "field_id")

# Same de-duplication as the user's Step_02_1_1.
dietary_portion_id <- dietary_portion_id %>%
  distinct(field_id, .keep_all = TRUE)

target_mapping <- dietary_id %>%
  filter(food_group %in% target_food_groups) %>%
  mutate(
    field_id_chr = normalize_id(field_id),
    encoding_id_chr = as.character(encoding_id)
  )

if (nrow(target_mapping) == 0L) {
  stop_now(
    "No target food-group field mappings were found in ",
    DIETARY_METADATA
  )
}

mapping_counts <- target_mapping %>%
  count(food_group, name = "metadata_rows_n")

missing_target_groups <- setdiff(
  target_food_groups,
  unique(target_mapping$food_group)
)

if (length(missing_target_groups) > 0L) {
  stop_now(
    "The following target food groups are absent from dietary metadata: ",
    paste(missing_target_groups, collapse = ", ")
  )
}

# Match the effective unique field IDs used by process_food_group().
target_field_map <- target_mapping %>%
  distinct(food_group, field_id_chr, .keep_all = TRUE) %>%
  arrange(match(food_group, target_food_groups), field_id_chr)

# Confirm derived columns exist in the saved output.
for (g in target_food_groups) {
  prefix <- unname(target_prefix[g])
  if (!prefix %in% names(food_data)) {
    stop_now("Saved food-group data is missing derived column: ", prefix)
  }
}

# Export the exact field mapping used by this audit.
write.csv(
  target_mapping,
  file.path(OUT_DIR, "01_target_food_group_field_mapping.csv"),
  row.names = FALSE,
  na = ""
)

# -----------------------------------------------------------------------------
# 4. Reproduce relevant original Step_02_1_1 value transformations
# -----------------------------------------------------------------------------

message("[3/8] Reproducing original field-value transformations ...")

# Work only on a matched in-memory copy; no input file is overwritten.
audit_raw <- raw_cohort

target_field_ids <- unique(target_field_map$field_id_chr)

# 4.1 Non-continuous fields: same value substitutions as original script.
for (fid in target_field_ids) {
  meta_row <- target_field_map %>%
    filter(field_id_chr == fid) %>%
    slice(1)

  encoding_value <- meta_row$encoding_id[1]

  if (length(encoding_value) == 1L &&
      !is.na(encoding_value) &&
      !(encoding_value %in% c(0, 80))) {

    cols <- get_original_prefix_columns(audit_raw, fid)

    if (length(cols) == 0L) {
      stop_now(
        "No raw columns match starts_with('p", fid,
        "') for a mapped target field."
      )
    }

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
}

# 4.2 Special multiple-response field p20090:
#     same comma-count transformation as original Step_02_1_1.
p20090_cols <- get_original_prefix_columns(audit_raw, "20090")

if (length(p20090_cols) > 0L) {
  for (col in p20090_cols) {
    x <- audit_raw[[col]]
    x_chr <- as.character(x)
    converted <- ifelse(
      is.na(x),
      NA_real_,
      stringr::str_count(x_chr, ",") + 1
    )
    audit_raw[[col]] <- as.numeric(converted)
  }
}

# 4.3 Continuous fields: same portion_grams division as original script.
for (fid in target_field_ids) {
  meta_row <- target_field_map %>%
    filter(field_id_chr == fid) %>%
    slice(1)

  encoding_value <- meta_row$encoding_id[1]

  if (length(encoding_value) == 1L &&
      !is.na(encoding_value) &&
      encoding_value == 0) {

    fid_numeric <- suppressWarnings(as.numeric(fid))

    portion <- dietary_portion_id %>%
      filter(
        normalize_id(field_id) == fid
      ) %>%
      pull(portion_grams)

    # The original script divides only when exactly one portion value exists.
    if (length(portion) == 1L) {
      cols <- grep(
        paste0("^p", fid_numeric),
        names(audit_raw),
        value = TRUE
      )

      if (length(cols) == 0L) {
        stop_now(
          "Continuous field ", fid,
          " has no raw columns for portion conversion."
        )
      }

      for (col in cols) {
        x <- to_numeric_checked(audit_raw[[col]], col)
        audit_raw[[col]] <- x / as.numeric(portion)
      }
    }
  }
}

# -----------------------------------------------------------------------------
# 5. Reconstruct component means and group totals exactly as original function
# -----------------------------------------------------------------------------

message("[4/8] Reconstructing component means and group totals ...")

participant_results <- list()
field_results <- list()
reconstructed_group_results <- list()

pk <- fk <- gk <- 0L

for (g in target_food_groups) {

  prefix <- unname(target_prefix[g])

  field_ids <- target_field_map %>%
    filter(food_group == g) %>%
    pull(field_id_chr) %>%
    unique()

  if (length(field_ids) == 0L) {
    stop_now("No field IDs available for target group: ", g)
  }

  component_matrix <- matrix(
    0,
    nrow = nrow(audit_raw),
    ncol = length(field_ids)
  )

  colnames(component_matrix) <- paste0(prefix, "_p", field_ids)

  field_any_response_matrix <- matrix(
    FALSE,
    nrow = nrow(audit_raw),
    ncol = length(field_ids)
  )

  field_raw_cells_observed_matrix <- matrix(
    0L,
    nrow = nrow(audit_raw),
    ncol = length(field_ids)
  )

  for (j in seq_along(field_ids)) {

    fid <- field_ids[j]

    # This is the same starts_with("p<FieldID>") selection used in the
    # original process_food_group() function.
    cols <- get_original_prefix_columns(audit_raw, fid)

    if (length(cols) == 0L) {
      stop_now(
        "Mapped field ", fid, " for ", g,
        " has no raw columns matching starts_with('p", fid, "')."
      )
    }

    raw_block <- audit_raw[, cols, drop = FALSE]

    numeric_block <- lapply(
      seq_along(cols),
      function(k) to_numeric_checked(raw_block[[k]], cols[k])
    )
    names(numeric_block) <- cols

    numeric_block <- as.data.frame(
      numeric_block,
      check.names = FALSE
    )

    # Exact component calculation: rowMeans(..., na.rm = TRUE).
    component_mean <- rowMeans(
      numeric_block,
      na.rm = TRUE
    )

    # Exact intended replacement from replace_na(component, 0):
    # NaN from all-missing rows is also treated as missing.
    component_mean[is.na(component_mean)] <- 0

    component_matrix[, j] <- component_mean

    raw_nonmissing_n <- rowSums(!is.na(numeric_block))
    field_any_response_matrix[, j] <- raw_nonmissing_n > 0L
    field_raw_cells_observed_matrix[, j] <- as.integer(raw_nonmissing_n)

    # Field-level missingness and reconstructed component summary.
    fk <- fk + 1L
    field_results[[fk]] <- data.frame(
      food_group = g,
      prefix = prefix,
      field_id = fid,
      description = paste(
        unique(
          target_mapping$description[
            target_mapping$food_group == g &
              target_mapping$field_id_chr == fid
          ]
        ),
        collapse = " | "
      ),
      category = paste(
        unique(
          target_mapping$category[
            target_mapping$food_group == g &
              target_mapping$field_id_chr == fid
          ]
        ),
        collapse = " | "
      ),
      encoding_id = paste(
        unique(
          target_mapping$encoding_id[
            target_mapping$food_group == g &
              target_mapping$field_id_chr == fid
          ]
        ),
        collapse = " | "
      ),
      original_starts_with_columns_n = length(cols),
      original_starts_with_columns = paste(cols, collapse = " | "),
      participants_n = nrow(audit_raw),
      participants_with_any_raw_response_n = sum(raw_nonmissing_n > 0L),
      participants_all_raw_instances_missing_n = sum(raw_nonmissing_n == 0L),
      raw_cells_n = nrow(audit_raw) * length(cols),
      raw_cells_nonmissing_n = sum(!is.na(numeric_block)),
      raw_cells_missing_n = sum(is.na(numeric_block)),
      component_mean_zero_n = sum(component_mean == 0, na.rm = TRUE),
      component_mean_positive_n = sum(component_mean > 0, na.rm = TRUE),
      component_mean_missing_n = sum(is.na(component_mean)),
      stringsAsFactors = FALSE
    )
  }

  # Exact group total: rowSums(all generated prefix_p component columns).
  reconstructed_total <- rowSums(
    component_matrix,
    na.rm = TRUE
  )

  saved_total <- suppressWarnings(
    as.numeric(food_data[[prefix]])
  )

  difference <- reconstructed_total - saved_total
  match_flag <- !is.na(difference) & abs(difference) <= 1e-8

  n_fields_with_response <- rowSums(field_any_response_matrix)
  n_fields_all_missing <- length(field_ids) - n_fields_with_response

  n_raw_cells_observed <- rowSums(field_raw_cells_observed_matrix)

  raw_response_status <- ifelse(
    n_fields_with_response == 0L,
    "ALL_MAPPED_SOURCE_FIELDS_ALL_INSTANCES_MISSING",
    ifelse(
      n_fields_with_response == length(field_ids),
      "ALL_MAPPED_SOURCE_FIELDS_HAVE_RESPONSE",
      "PARTIAL_MAPPED_SOURCE_FIELD_RESPONSE"
    )
  )

  derived_status <- ifelse(
    is.na(saved_total),
    "SAVED_DERIVED_TOTAL_MISSING",
    ifelse(
      saved_total == 0,
      "SAVED_DERIVED_TOTAL_ZERO",
      ifelse(
        saved_total > 0,
        "SAVED_DERIVED_TOTAL_POSITIVE",
        "SAVED_DERIVED_TOTAL_NEGATIVE"
      )
    )
  )

  reconstructed_status <- ifelse(
    reconstructed_total == 0,
    "RECONSTRUCTED_TOTAL_ZERO",
    ifelse(
      reconstructed_total > 0,
      "RECONSTRUCTED_TOTAL_POSITIVE",
      "RECONSTRUCTED_TOTAL_NEGATIVE"
    )
  )

  pk <- pk + 1L
  participant_results[[pk]] <- data.frame(
    eid = food_data$eid_audit,
    food_group = g,
    prefix = prefix,
    mapped_field_ids_n = length(field_ids),
    mapped_field_ids = paste(field_ids, collapse = ";"),
    saved_derived_total = saved_total,
    reconstructed_total_from_original_fields = reconstructed_total,
    reconstructed_minus_saved = difference,
    reconstructed_matches_saved_within_1e_8 = match_flag,
    derived_status = derived_status,
    reconstructed_status = reconstructed_status,
    mapped_source_fields_with_any_response_n = n_fields_with_response,
    mapped_source_fields_all_instances_missing_n = n_fields_all_missing,
    raw_source_cells_observed_n = n_raw_cells_observed,
    raw_response_status = raw_response_status,
    stringsAsFactors = FALSE
  )

  gk <- gk + 1L
  reconstructed_group_results[[gk]] <- data.frame(
    food_group = g,
    prefix = prefix,
    mapped_field_ids_n = length(field_ids),
    mapped_field_ids = paste(field_ids, collapse = ";"),
    participants_n = nrow(audit_raw),
    saved_derived_zero_n = sum(saved_total == 0, na.rm = TRUE),
    saved_derived_positive_n = sum(saved_total > 0, na.rm = TRUE),
    saved_derived_missing_n = sum(is.na(saved_total)),
    reconstructed_zero_n = sum(reconstructed_total == 0, na.rm = TRUE),
    reconstructed_positive_n = sum(reconstructed_total > 0, na.rm = TRUE),
    reconstruction_match_n = sum(match_flag),
    reconstruction_mismatch_n = sum(!match_flag),
    max_absolute_difference = if (all(is.na(difference))) {
      NA_real_
    } else {
      max(abs(difference), na.rm = TRUE)
    },
    stringsAsFactors = FALSE
  )
}

participant_audit <- bind_rows(participant_results)
field_audit <- bind_rows(field_results)
reconstruction_summary <- bind_rows(reconstructed_group_results)

# -----------------------------------------------------------------------------
# 6. Zero-intake response-status summaries and exceptions
# -----------------------------------------------------------------------------

message("[5/8] Summarizing zero-intake source response patterns ...")

zero_intake_summary <- participant_audit %>%
  filter(derived_status == "SAVED_DERIVED_TOTAL_ZERO") %>%
  group_by(
    food_group,
    raw_response_status,
    reconstructed_status,
    reconstructed_matches_saved_within_1e_8
  ) %>%
  summarise(
    participants_n = n(),
    .groups = "drop"
  ) %>%
  arrange(food_group, raw_response_status)

# The key records for the original concern: saved derived zero AND every
# mapped raw source field/instance is missing.
zero_with_all_fields_missing <- participant_audit %>%
  filter(
    derived_status == "SAVED_DERIVED_TOTAL_ZERO",
    raw_response_status ==
      "ALL_MAPPED_SOURCE_FIELDS_ALL_INSTANCES_MISSING"
  )

# Participants whose saved total is zero but whose mapped raw fields contain
# at least one non-missing value. These are not automatically non-consumers;
# inspect the raw values and original field coding.
zero_with_observed_raw_fields <- participant_audit %>%
  filter(
    derived_status == "SAVED_DERIVED_TOTAL_ZERO",
    raw_response_status !=
      "ALL_MAPPED_SOURCE_FIELDS_ALL_INSTANCES_MISSING"
  )

# Any participant whose reconstruction does not reproduce the saved total.
reconstruction_mismatches <- participant_audit %>%
  filter(!reconstructed_matches_saved_within_1e_8)

# Distinct EID counts across the three target food groups.
zero_eid_overlap <- participant_audit %>%
  filter(
    derived_status == "SAVED_DERIVED_TOTAL_ZERO",
    raw_response_status ==
      "ALL_MAPPED_SOURCE_FIELDS_ALL_INSTANCES_MISSING"
  ) %>%
  distinct(eid, food_group) %>%
  group_by(eid) %>%
  summarise(
    target_food_groups_with_all_source_fields_missing_n = n(),
    target_food_groups = paste(food_group, collapse = " | "),
    .groups = "drop"
  )

unique_eid_overlap_summary <- zero_eid_overlap %>%
  count(
    target_food_groups_with_all_source_fields_missing_n,
    name = "unique_participants_n"
  ) %>%
  arrange(target_food_groups_with_all_source_fields_missing_n)

# -----------------------------------------------------------------------------
# 7. Export all audit outputs
# -----------------------------------------------------------------------------

message("[6/8] Exporting audit files ...")

write.csv(
  field_audit,
  file.path(OUT_DIR, "02_field_level_raw_response_audit.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  participant_audit,
  file.path(OUT_DIR, "03_participant_level_raw_response_and_reconstruction.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  reconstruction_summary,
  file.path(OUT_DIR, "04_original_derivation_reconstruction_summary.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  zero_intake_summary,
  file.path(OUT_DIR, "05_zero_intake_by_raw_response_status.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  zero_with_all_fields_missing,
  file.path(OUT_DIR, "06_zero_intake_all_mapped_raw_fields_missing.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  zero_with_observed_raw_fields,
  file.path(OUT_DIR, "07_zero_intake_with_observed_raw_fields.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  reconstruction_mismatches,
  file.path(OUT_DIR, "08_original_derivation_reconstruction_mismatches.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  zero_eid_overlap,
  file.path(OUT_DIR, "09_zero_intake_unique_eid_overlap_detail.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  unique_eid_overlap_summary,
  file.path(OUT_DIR, "10_zero_intake_unique_eid_overlap_summary.csv"),
  row.names = FALSE,
  na = ""
)

# -----------------------------------------------------------------------------
# 8. Report and console summary
# -----------------------------------------------------------------------------

message("[7/8] Writing audit report ...")

report_lines <- c(
  "Step_03_2_3 zero-intake raw-field audit v1.1",
  "============================================",
  paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Matched cohort N: ", nrow(food_data)),
  paste0("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE)),
  "",
  "SOURCE BASIS",
  "This audit follows the uploaded original Step_02_1_1 script.",
  paste(
    "It recreates dietary_id by filtering food_group != '',",
    "food_group != 'FFQ', and food_group != 'date', then joins encoding_id."
  ),
  paste(
    "It uses the exact target food_group field IDs from",
    DIETARY_METADATA
  ),
  paste(
    "It mirrors starts_with('p<FieldID>') in process_food_group(),",
    "rather than assuming fixed instance column names."
  ),
  "",
  "ORIGINAL COMPONENT AND GROUP DERIVATION",
  "Each item component is rowMeans(all columns beginning p<FieldID>, na.rm=TRUE).",
  "Missing component means are replaced with zero, as in the original function.",
  "The food-group total is the row sum of the generated component columns.",
  "",
  "IMPORTANT INTERPRETATION",
  paste(
    "An all-missing mapped raw-field pattern is not, by itself, proof of",
    "a true non-consumer or proof of questionnaire skip logic."
  ),
  paste(
    "This script does not invent or assume gate fields such as 103000",
    "or 103140. The previous v1.0 gate-field approach should not be used",
    "because those columns were not present in the user's raw dataset."
  ),
  paste(
    "The audit reports observed/missing source values and reconstructs",
    "the original derived totals. Interpretation of NA requires the",
    "actual questionnaire field definitions and coding."
  ),
  "",
  "RECONSTRUCTION QC",
  paste0(
    "Total reconstruction mismatches across the three groups: ",
    nrow(reconstruction_mismatches)
  ),
  paste0(
    "Zero-intake records with every mapped raw field missing: ",
    nrow(zero_with_all_fields_missing),
    " participant-food-group records"
  ),
  paste0(
    "Unique EIDs in those records: ",
    nrow(zero_eid_overlap)
  ),
  "",
  "NO DATA MODIFICATION / NO COX REFITTING",
  "The script is read-only. It does not alter saved food groups, categories,",
  "the 70/30 manifest, analysis cohorts, or Cox models.",
  "",
  "OUTPUT FILES",
  "01_target_food_group_field_mapping.csv",
  "02_field_level_raw_response_audit.csv",
  "03_participant_level_raw_response_and_reconstruction.csv",
  "04_original_derivation_reconstruction_summary.csv",
  "05_zero_intake_by_raw_response_status.csv",
  "06_zero_intake_all_mapped_raw_fields_missing.csv",
  "07_zero_intake_with_observed_raw_fields.csv",
  "08_original_derivation_reconstruction_mismatches.csv",
  "09_zero_intake_unique_eid_overlap_detail.csv",
  "10_zero_intake_unique_eid_overlap_summary.csv",
  "11_audit_report.txt"
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "11_audit_report.txt")
)

message("[8/8] Printing concise summaries ...")

cat("\n============================================================\n")
cat("Step_03_2_3 zero-intake raw-field audit v1.1 completed\n")
cat("============================================================\n")
cat("Matched cohort N: ", nrow(food_data), "\n", sep = "")
cat("Target food groups: ", length(target_food_groups), "\n", sep = "")
cat("Reconstruction mismatch records: ",
    nrow(reconstruction_mismatches), "\n", sep = "")
cat("Zero-intake/all-source-fields-missing records: ",
    nrow(zero_with_all_fields_missing), "\n", sep = "")
cat("Unique EIDs in those records: ",
    nrow(zero_eid_overlap), "\n", sep = "")
cat("Output directory: ",
    normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")

cat("\n========== TARGET FIELD MAPPING ==========\n")
write_tsv_console(
  target_mapping %>%
    select(food_group, field_id, description, category, encoding_id)
)

cat("\n========== RECONSTRUCTION SUMMARY ==========\n")
write_tsv_console(reconstruction_summary)

cat("\n========== ZERO-INTAKE RESPONSE SUMMARY ==========\n")
write_tsv_console(zero_intake_summary)

cat("\n========== UNIQUE EID OVERLAP SUMMARY ==========\n")
write_tsv_console(unique_eid_overlap_summary)

cat("\n============================================================\n")
cat("READ-ONLY AUDIT: no reclassification, no cohort changes, no Cox refitting.\n")
cat("============================================================\n")
