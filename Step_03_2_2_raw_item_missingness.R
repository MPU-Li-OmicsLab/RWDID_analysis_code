# =============================================================================
# Step_03_2_2 raw item missingness audit v1.0
#
# PURPOSE
#   Audit whether derived zero totals for the three reviewer-identified food
#   groups could partly reflect missing raw dietary item responses that were
#   replaced by zero during Step_02_1_1.
#
# TARGET GROUPS
#   - Fish and other seafood
#   - Organ meats
#   - Olive oil
#
# READ-ONLY:
#   - Does not modify source data.
#   - Does not rebuild food scores or categories.
#   - Does not refit Cox models.
#
# INPUTS (run from project root):
#   ./data/ukb_data_dietary_org.RData
#   ./data/ukb_data_food_group.RData
#   ./data/Step_01_1_file_id_and_description_dietary.csv
#
# KEY METHOD:
#   Step_02_1_1 creates each item-level mean using rowMeans(..., na.rm=TRUE)
#   and then replace_na(..., 0). This audit goes back to the original raw
#   p<FieldID> columns and counts missing/non-missing source responses before
#   the replacement. It links raw records to the exact EIDs retained in
#   ukb_data_food_group.RData.
#
# IMPORTANT INTERPRETATION:
#   A raw field being non-missing is evidence of a recorded response, but
#   does not by itself prove consumption. Likewise, a missing raw item field
#   does not automatically mean the participant did not consume that item.
#   This is a missingness audit, not a definitive behavioral classification.
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
})

options(stringsAsFactors = FALSE, scipen = 999)

# -----------------------------------------------------------------------------
# 0. Paths and targets
# -----------------------------------------------------------------------------

RAW_RDATA <- "./data/ukb_data_dietary_org.RData"
FOOD_GROUP_RDATA <- "./data/ukb_data_food_group.RData"
DIETARY_METADATA <- "./data/Step_01_1_file_id_and_description_dietary.csv"

OUT_DIR <- paste0(
  "./results/Step_03/",
  "Step_03_2_2"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

target_groups <- c(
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
# 1. Utilities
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
  loaded <- load(path, envir = e)
  if (!object_name %in% loaded) {
    stop_now(
      "Object '", object_name, "' not found in ", path,
      ". Objects found: ", paste(loaded, collapse = ", ")
    )
  }
  get(object_name, envir = e, inherits = FALSE)
}

safe_sum <- function(x) {
  sum(x, na.rm = TRUE)
}

# -----------------------------------------------------------------------------
# 2. Load raw data, final derived food-group cohort, and food metadata
# -----------------------------------------------------------------------------

message("[1/6] Loading source files ...")

raw_data <- load_named_rdata(
  RAW_RDATA,
  "ukb_data"
)

food_data <- load_named_rdata(
  FOOD_GROUP_RDATA,
  "ukb_data_food_group"
)

dietary_id <- read.csv(
  DIETARY_METADATA,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_raw <- c("eid")
required_food <- c("eid")
required_meta <- c("field_id", "food_group")

if (length(setdiff(required_raw, names(raw_data))) > 0L) {
  stop_now("Raw data is missing EID.")
}
if (length(setdiff(required_food, names(food_data))) > 0L) {
  stop_now("Food-group data is missing EID.")
}
if (length(setdiff(required_meta, names(dietary_id))) > 0L) {
  stop_now(
    "Dietary metadata must contain: ",
    paste(required_meta, collapse = ", ")
  )
}

raw_data$eid_audit <- normalize_id(raw_data$eid)
food_data$eid_audit <- normalize_id(food_data$eid)

if (anyNA(raw_data$eid_audit) || anyDuplicated(raw_data$eid_audit) > 0L) {
  stop_now("Raw data contains missing or duplicate EIDs.")
}
if (anyNA(food_data$eid_audit) || anyDuplicated(food_data$eid_audit) > 0L) {
  stop_now("Food-group data contains missing or duplicate EIDs.")
}

raw_index <- match(food_data$eid_audit, raw_data$eid_audit)

if (anyNA(raw_index)) {
  stop_now(
    "Some EIDs in ukb_data_food_group.RData are absent from ",
    "ukb_data_dietary_org.RData. Missing EID count: ",
    sum(is.na(raw_index))
  )
}

raw_cohort <- raw_data[raw_index, , drop = FALSE]

if (!identical(raw_cohort$eid_audit, food_data$eid_audit)) {
  stop_now("EID matching validation failed.")
}

message("  Raw source rows: ", nrow(raw_data))
message("  Derived food-group cohort rows: ", nrow(food_data))
message("  Matched raw rows: ", nrow(raw_cohort))

# -----------------------------------------------------------------------------
# 3. Validate the three derived intake columns and metadata field IDs
# -----------------------------------------------------------------------------

message("[2/6] Validating target food groups ...")

for (g in target_groups) {
  prefix <- unname(target_prefix[g])
  if (!prefix %in% names(food_data)) {
    stop_now("Missing derived intake column: ", prefix)
  }
}

dietary_id$field_id_chr <- trimws(as.character(dietary_id$field_id))
dietary_id$food_group <- trimws(as.character(dietary_id$food_group))

field_map <- dietary_id %>%
  filter(
    food_group %in% target_groups,
    !is.na(field_id_chr),
    field_id_chr != ""
  ) %>%
  distinct(food_group, field_id_chr, description)

for (g in target_groups) {
  ids <- unique(field_map$field_id_chr[field_map$food_group == g])
  if (length(ids) == 0L) {
    stop_now("No dietary field IDs found for food group: ", g)
  }
}

# -----------------------------------------------------------------------------
# 4. Participant-level raw response audit
# -----------------------------------------------------------------------------

message("[3/6] Auditing raw item responses by participant ...")

participant_results <- list()
field_results <- list()
summary_results <- list()

pk <- fk <- sk <- 0L

for (g in target_groups) {
  prefix <- unname(target_prefix[g])
  derived_intake <- suppressWarnings(as.numeric(food_data[[prefix]]))

  ids <- unique(field_map$field_id_chr[field_map$food_group == g])

  field_response_counts <- vector("list", length(ids))
  field_instance_counts <- integer(length(ids))
  field_columns_list <- vector("list", length(ids))

  for (j in seq_along(ids)) {
    fid <- ids[j]
    pattern <- paste0("^p", fid, "($|_)")
    cols <- grep(pattern, names(raw_cohort), value = TRUE)

    if (length(cols) == 0L) {
      stop_now(
        "No raw columns found for field ID ", fid,
        " (", g, "). Check the raw data column naming convention."
      )
    }

    raw_block <- raw_cohort[, cols, drop = FALSE]
    n_observed_cells <- rowSums(!is.na(raw_block))

    field_response_counts[[j]] <- n_observed_cells
    field_instance_counts[j] <- length(cols)
    field_columns_list[[j]] <- cols

    description <- unique(
      field_map$description[
        field_map$food_group == g &
          field_map$field_id_chr == fid
      ]
    )
    description <- description[!is.na(description) & description != ""]

    fk <- fk + 1L
    field_results[[fk]] <- data.frame(
      food_group = g,
      prefix = prefix,
      field_id = fid,
      description = if (length(description) > 0L) {
        paste(description, collapse = " | ")
      } else {
        NA_character_
      },
      raw_instance_columns_n = length(cols),
      participants_n = nrow(raw_cohort),
      participants_with_any_raw_response_n = sum(n_observed_cells > 0L),
      participants_all_instances_missing_n = sum(n_observed_cells == 0L),
      raw_cells_n = length(cols) * nrow(raw_cohort),
      raw_cells_nonmissing_n = sum(!is.na(as.matrix(raw_block))),
      raw_cells_missing_n = sum(is.na(as.matrix(raw_block))),
      raw_cells_missing_percent = 100 * mean(is.na(as.matrix(raw_block))),
      stringsAsFactors = FALSE
    )
  }

  field_response_matrix <- do.call(cbind, field_response_counts)
  if (is.null(dim(field_response_matrix))) {
    field_response_matrix <- matrix(
      field_response_matrix,
      ncol = 1L
    )
  }

  n_fields_with_response <- rowSums(field_response_matrix > 0L)
  n_fields_all_missing <- rowSums(field_response_matrix == 0L)
  n_fields_total <- length(ids)

  all_raw_cols <- unique(unlist(field_columns_list, use.names = FALSE))
  raw_all_block <- raw_cohort[, all_raw_cols, drop = FALSE]
  raw_cells_observed <- rowSums(!is.na(raw_all_block))
  raw_cells_total <- ncol(raw_all_block)

  raw_status <- ifelse(
    n_fields_with_response == 0L,
    "ALL_SOURCE_FIELD_IDS_MISSING",
    ifelse(
      n_fields_all_missing == 0L,
      "ALL_SOURCE_FIELD_IDS_HAVE_RESPONSE",
      "PARTIAL_SOURCE_FIELD_RESPONSE"
    )
  )

  derived_status <- ifelse(
    is.na(derived_intake),
    "DERIVED_TOTAL_MISSING",
    ifelse(
      derived_intake == 0,
      "DERIVED_TOTAL_ZERO",
      ifelse(
        derived_intake > 0,
        "DERIVED_TOTAL_POSITIVE",
        "DERIVED_TOTAL_NEGATIVE"
      )
    )
  )

  pk <- pk + 1L
  participant_results[[pk]] <- data.frame(
    eid = food_data$eid_audit,
    food_group = g,
    prefix = prefix,
    derived_intake = derived_intake,
    derived_status = derived_status,
    source_field_ids_n = n_fields_total,
    source_field_ids_with_response_n = n_fields_with_response,
    source_field_ids_all_missing_n = n_fields_all_missing,
    raw_instance_cells_n = raw_cells_total,
    raw_instance_cells_observed_n = raw_cells_observed,
    raw_instance_cells_missing_n = raw_cells_total - raw_cells_observed,
    raw_response_status = raw_status,
    stringsAsFactors = FALSE
  )

  # Group-level cross-tabulation.
  participant_tmp <- participant_results[[pk]]

  group_summary <- participant_tmp %>%
    group_by(
      food_group,
      prefix,
      derived_status,
      raw_response_status
    ) %>%
    summarise(
      participants_n = n(),
      mean_source_field_ids_with_response = mean(
        source_field_ids_with_response_n
      ),
      mean_source_field_ids_all_missing = mean(
        source_field_ids_all_missing_n
      ),
      .groups = "drop"
    )

  sk <- sk + 1L
  summary_results[[sk]] <- group_summary
}

participant_audit <- bind_rows(participant_results)
field_audit <- bind_rows(field_results)
missingness_summary <- bind_rows(summary_results)

# -----------------------------------------------------------------------------
# 5. Focus specifically on derived-zero participants
# -----------------------------------------------------------------------------

message("[4/6] Summarizing derived-zero participants ...")

derived_zero_summary <- participant_audit %>%
  filter(derived_status == "DERIVED_TOTAL_ZERO") %>%
  group_by(food_group, prefix, raw_response_status) %>%
  summarise(
    derived_zero_participants_n = n(),
    mean_source_field_ids_with_response = mean(
      source_field_ids_with_response_n
    ),
    mean_source_field_ids_all_missing = mean(
      source_field_ids_all_missing_n
    ),
    .groups = "drop"
  )

# A strict flag for derived-zero participants with no observed source response
# in any field belonging to the food group.
all_source_missing_zero <- participant_audit %>%
  filter(
    derived_status == "DERIVED_TOTAL_ZERO",
    raw_response_status == "ALL_SOURCE_FIELD_IDS_MISSING"
  )

# -----------------------------------------------------------------------------
# 6. Export all tables and report
# -----------------------------------------------------------------------------

message("[5/6] Exporting raw missingness audit ...")

write.csv(
  participant_audit,
  file.path(OUT_DIR, "01_participant_level_raw_item_missingness.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  field_audit,
  file.path(OUT_DIR, "02_field_level_raw_item_missingness.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  missingness_summary,
  file.path(OUT_DIR, "03_derived_intake_by_raw_response_status.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  derived_zero_summary,
  file.path(OUT_DIR, "04_derived_zero_participants_raw_response_summary.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  all_source_missing_zero,
  file.path(OUT_DIR, "05_derived_zero_with_all_raw_fields_missing.csv"),
  row.names = FALSE,
  na = ""
)

# Overall report.
report_lines <- c(
  "Step_03_2_2 raw item missingness audit v1.0",
  "==========================================",
  paste0("Run time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("Raw data: ", normalizePath(RAW_RDATA, mustWork = FALSE)),
  paste0("Derived food data: ", normalizePath(FOOD_GROUP_RDATA, mustWork = FALSE)),
  paste0("Metadata: ", normalizePath(DIETARY_METADATA, mustWork = FALSE)),
  paste0("Output: ", normalizePath(OUT_DIR, mustWork = FALSE)),
  "",
  paste0("Matched cohort N: ", nrow(food_data)),
  paste0("Target food groups: ", paste(target_groups, collapse = "; ")),
  "",
  "INTERPRETATION",
  paste(
    "The original Step_02_1_1 function calculates item means with",
    "rowMeans(..., na.rm=TRUE), then replaces missing item means with 0."
  ),
  paste(
    "This audit counts the original raw response availability for all",
    "source field IDs and instances belonging to each target food group."
  ),
  paste(
    "ALL_SOURCE_FIELD_IDS_MISSING means no non-missing raw value was found",
    "in any source field instance for that participant and food group."
  ),
  paste(
    "PARTIAL_SOURCE_FIELD_RESPONSE means at least one source field ID has",
    "a response while at least one other source field ID has no response."
  ),
  paste(
    "ALL_SOURCE_FIELD_IDS_HAVE_RESPONSE means every source field ID has",
    "at least one non-missing instance response."
  ),
  paste(
    "These statuses describe response availability only. They do not by",
    "themselves prove whether the participant consumed or did not consume",
    "the food. Interpret them alongside the field coding and questionnaire."
  ),
  "",
  "NO DATA MODIFICATION / NO COX REFITTING",
  paste(
    "This script is read-only. It does not change the original derived",
    "zero values, food categories, training/test cohorts, or Cox models."
  ),
  "",
  "OUTPUT FILES",
  "01_participant_level_raw_item_missingness.csv",
  "02_field_level_raw_item_missingness.csv",
  "03_derived_intake_by_raw_response_status.csv",
  "04_derived_zero_participants_raw_response_summary.csv",
  "05_derived_zero_with_all_raw_fields_missing.csv"
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "06_raw_item_missingness_audit_report.txt")
)

# -----------------------------------------------------------------------------
# 7. Console summary (write.table avoids print.default / na.print issues)
# -----------------------------------------------------------------------------

message("[6/6] Audit completed.")

cat("\n============================================================\n")
cat("Step_03_2_2 raw item missingness audit completed\n")
cat("============================================================\n")
cat("Matched cohort N: ", nrow(food_data), "\n", sep = "")
cat("Target food groups: ", length(target_groups), "\n", sep = "")
cat("Derived-zero participants with all raw fields missing: ",
    nrow(all_source_missing_zero), "\n", sep = "")
cat("Output directory: ",
    normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")

cat("\nDerived-zero participants by raw response status:\n")
utils::write.table(
  derived_zero_summary,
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
