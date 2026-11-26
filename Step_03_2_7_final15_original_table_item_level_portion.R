# =============================================================================
# Step_03_2_7 final15 original-table item-level and portion audit
# V1.0
#
# PURPOSE
#   1. Freeze the 85 rows belonging to the final 15 RWDID components from the
#      user's original 206-row food classification / portion table.
#   2. Validate every listed item, Field ID, food-group assignment, encoding,
#      and portion value against the project metadata files.
#   3. Audit item-level raw responses across the original five instances i0-i4.
#   4. Reproduce the actual Step_02_1_1 transformations and group totals,
#      including the final surviving Bread roll pseudo-component only.
#   5. Compare the original NA-to-zero processing with a diagnostic scenario
#      that preserves an all-five-instance-missing item as NA.
#   6. Report participant/event counts, quintile/category shifts, and the
#      joint 15-component evaluable cohort in Full / Training / Test.
#
# STRICT SCOPE
#   - Source mapping: only the user's attached 206-row original food table;
#     this script freezes its 85 rows belonging to the final 15 groups.
#   - No new food groups, no external dietary indicators, no questionnaire
#     Gate fields, no p20082, and no alternative dietary indices.
#   - p20091-p20094 are used only as the existing Step_02_1_1 white-bread
#     type selectors needed to reproduce its pseudo-component. They are not
#     treated as additional food exposures or food groups.
#   - The final Step_02_1_1 script overwrites pw100950_i0-i4 sequentially.
#     The surviving assignment is p101160 (Bread roll) when p20094 == '[1]'.
#     The other three white-bread pseudo rows are audited but are NOT added
#     to the final Refined grains score.
#   - Portion grams are used exactly as in Step_02_1_1: for encoding_id == 0,
#     divide the raw amount by the first distinct portion_grams value when
#     exactly one value is available. Do NOT multiply frequency by grams.
#   - Non-continuous code recoding is reproduced exactly; rowMeans over the
#     available i0-i4 cells is retained. This script does not change the
#     original main score, quintiles, categories, beta weights, cohort split,
#     or Cox models.
#   - The NA-preserved score is a diagnostic sensitivity only, not a new
#     primary exposure and not a claim that all missing cells mean non-intake.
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
#   ./results/Step_03/Step_03_2_7_final15_original_table_item_level_portion_audit_v1_0/
# =============================================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
})

options(stringsAsFactors = FALSE, scipen = 999)

# -----------------------------------------------------------------------------
# 0. Paths and frozen cohort constants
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
  "Step_03_2_7"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

INSTANCES <- 0:4
TOL <- 1e-8
ATTACHMENT_TOTAL_ROWS <- 206L
EXPECTED_FINAL15_ITEM_ROWS <- 85L
EXPECTED_EFFECTIVE_COMPONENTS <- 82L

# -----------------------------------------------------------------------------
# 1. Frozen final 15 RWDID components (original manuscript order)
# -----------------------------------------------------------------------------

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

if (nrow(food_specs) != 15L || !identical(food_specs$prefix, EXPECTED_FINAL15)) {
  stop("STOP: Frozen final 15 component order is invalid.", call. = FALSE)
}

# -----------------------------------------------------------------------------
# 2. Frozen 85-row subset of the user's original 206-row table
#    Portion values are copied from that attachment, not re-estimated.
# -----------------------------------------------------------------------------

item_map <- data.frame(
  item_order = seq_len(85),
  category = c(
    "Fruit",
    "Fruit",
    "Fruit",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Vegetable",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Cereal & Bread",
    "Dairy & Egg",
    "Dairy & Egg",
    "Dairy & Egg",
    "Dairy & Egg",
    "Dairy & Egg",
    "Dairy & Egg",
    "Dairy & Egg",
    "Dairy & Egg",
    "Dairy & Egg",
    "Dairy & Egg",
    "Dairy & Egg",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Meat & Fish",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage",
    "Water & beverage"
  ),
  food_group = c(
    "Citrus fruits",
    "Citrus fruits",
    "Citrus fruits",
    "Red/Orange vegetables",
    "Red/Orange vegetables",
    "Red/Orange vegetables",
    "Red/Orange vegetables",
    "Red/Orange vegetables",
    "Red/Orange vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Other vegetables",
    "Potatoes",
    "Potatoes",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Refined grains",
    "Eggs",
    "Eggs",
    "Eggs",
    "Eggs",
    "Eggs",
    "Low-fat dairy products",
    "Low-fat dairy products",
    "Low-fat dairy products",
    "Low-fat dairy products",
    "Low-fat dairy products",
    "Low-fat dairy products",
    "Red meats",
    "Red meats",
    "Red meats",
    "Processed meats",
    "Processed meats",
    "Processed meats",
    "Fish and other seafood",
    "Fish and other seafood",
    "Fish and other seafood",
    "Fish and other seafood",
    "Fish and other seafood",
    "Fish and other seafood",
    "Fish and other seafood",
    "Coffee",
    "Coffee",
    "Coffee",
    "Coffee",
    "Coffee",
    "Coffee",
    "Fruit juices",
    "Fruit juices",
    "Fruit juices",
    "Sweetened beverages",
    "Sweetened beverages",
    "Sweetened beverages",
    "Sweetened beverages",
    "Sweetened beverages",
    "Sweetened beverages",
    "Sweetened beverages",
    "Water",
    "Wine",
    "Wine",
    "Wine"
  ),
  food_item = c(
    "Grapefruit intake",
    "Orange intake",
    "Satsuma intake",
    "Butternut squash intake",
    "Carrot intake",
    "Sweet pepper intake",
    "Sweet potato intake",
    "Fresh tomato intake",
    "Tinned tomato intake",
    "Mixed vegetable intake",
    "Vegetable pieces intake",
    "Coleslaw intake",
    "Side salad intake",
    "Avocado intake",
    "Beetroot intake",
    "Cauliflower intake",
    "Celery intake",
    "Courgette intake",
    "Cucumber intake",
    "Garlic intake",
    "Leek intake",
    "Onion intake",
    "Parsnip intake",
    "Turnip/swede intake",
    "Other vegetables intake",
    "Boiled/baked potatoes intake",
    "Mashed potato intake",
    "Naan bread intake",
    "Garlic bread intake",
    "Crispbread intake",
    "Oatcakes intake",
    "Other bread intake",
    "White pasta intake",
    "White rice intake",
    "Sushi intake",
    "Snackpot intake",
    "Couscous intake",
    "Sliced bread intake (white)",
    "Baguette intake (white)",
    "Bap intake (white)",
    "Bread roll intake (white)",
    "Whole egg intake",
    "Omelette intake",
    "Eggs in sandwiches intake",
    "Scotch egg intake",
    "Other egg intake",
    "Low fat yogurt",
    "Semi skimmed milk",
    "Skimmed milk and cholesterol-lowering milk",
    "Low fat hard cheese intake",
    "Low fat cheese spread intake",
    "Cottage cheese intake",
    "Beef intake",
    "Pork intake",
    "Lamb intake",
    "Sausage intake",
    "Bacon intake",
    "Ham intake",
    "Tinned tuna intake",
    "Oily fish intake",
    "White fish intake",
    "Other fish intake",
    "Prawns intake",
    "Lobster/crab intake",
    "Shellfish intake",
    "Instant coffee intake",
    "Filtered coffee intake",
    "Cappuccino intake",
    "Latte intake",
    "Espresso intake",
    "Other coffee type",
    "Orange juice intake",
    "Grapefruit juice intake",
    "Pure fruit/vegetable juice intake",
    "Fizzy drink intake",
    "Squash intake",
    "Fruit smoothie intake",
    "Dairy smoothie intake",
    "Hot chocolate intake",
    "Low calorie drink intake",
    "Low calorie hot chocolate intake",
    "Drinking water intake",
    "Fortified wine intake",
    "Red wine intake",
    "White wine intake"
  ),
  attachment_field_id = c(
    "104490",
    "104530",
    "104540",
    "104150",
    "104170",
    "104290",
    "104330",
    "104340",
    "104350",
    "104060",
    "104070",
    "104080",
    "104090",
    "104100",
    "104130",
    "104180",
    "104190",
    "104200",
    "104210",
    "104220",
    "104230",
    "104260",
    "104270",
    "104360",
    "104380",
    "104030",
    "104050",
    "101230",
    "101240",
    "101250",
    "101260",
    "101270",
    "102710",
    "102730",
    "102750",
    "102760",
    "102770",
    "w-100950",
    "w-101020",
    "w-101090",
    "w-101160",
    "102940",
    "102950",
    "102960",
    "102970",
    "102980",
    "26102",
    "26131",
    "26133",
    "102810",
    "102850",
    "102870",
    "103020",
    "103030",
    "103040",
    "103010",
    "103070",
    "103080",
    "103150",
    "103160",
    "103190",
    "103230",
    "103200",
    "103210",
    "103220",
    "100250",
    "100270",
    "100290",
    "100300",
    "100310",
    "100330",
    "100190",
    "100200",
    "100210",
    "100170",
    "100180",
    "100220",
    "100230",
    "100550",
    "100160",
    "100540",
    "100150",
    "26151",
    "26152",
    "26153"
  ),
  portion_grams_attachment = c(148, 120, 70, 130, 60, 133, 130, 85, 135, 90, 90, 90, 66, 136, 48, 90, 30, 90, 60, 5, 80, 60, 65, 60, 60, 175, 180, 160, 20, 10, 13, 45, 230, 150, 278, 280, 150, 36, 95, 90, 60, 50, 120, 120, 120, 75, 125, 259, 259, 40, 15, 60, 120, 120, 120, 30, 46, 23, 92, 100, 120, 100, 60, 85, 40, 190, 190, 30, 30, 30, 190, 250, 250, 250, 330, 250, 260, 260, 143, 330, 143, 250, 50, 175, 175),
  stringsAsFactors = FALSE
) %>%
  mutate(
    group_order = match(food_group, food_specs$food_group),
    item_type = ifelse(startsWith(attachment_field_id, "w-"), "white_bread_pseudo", "original_field"),
    source_field_id = ifelse(item_type == "white_bread_pseudo", sub("^w-", "", attachment_field_id), attachment_field_id),
    pseudo_selector_field_id = dplyr::case_when(
      source_field_id == "100950" & item_type == "white_bread_pseudo" ~ "20091",
      source_field_id == "101020" & item_type == "white_bread_pseudo" ~ "20092",
      source_field_id == "101090" & item_type == "white_bread_pseudo" ~ "20093",
      source_field_id == "101160" & item_type == "white_bread_pseudo" ~ "20094",
      TRUE ~ NA_character_
    ),
    step02_pseudo_id = ifelse(item_type == "white_bread_pseudo", paste0("w", source_field_id), NA_character_),
    effective_in_final_step02_score = item_type == "original_field" | source_field_id == "101160",
    effective_step02_slot = dplyr::case_when(
      item_type == "original_field" ~ paste0("p", source_field_id),
      source_field_id == "101160" ~ "pw100950 (overwritten slot; final content is Bread roll)",
      TRUE ~ "Not retained in final Step_02_1_1 score"
    ),
    final_step02_mapping_note = dplyr::case_when(
      item_type == "original_field" ~ "Direct original Field ID component",
      source_field_id == "101160" ~ "Effective Bread roll source: p101160 selected by p20094; stored in overwritten pw100950 slot",
      source_field_id == "100950" ~ "Not independently retained: pw100950 was overwritten by later assignments; final slot carries Bread roll",
      source_field_id %in% c("101020", "101090") ~ "No corresponding pw101020/pw101090 columns survive the final sequential overwrite; zero contribution",
      TRUE ~ "Review"
    )
  )

if (nrow(item_map) != EXPECTED_FINAL15_ITEM_ROWS) {
  stop("STOP: Expected exactly 85 final-15 rows from the original 206-row table.", call. = FALSE)
}
if (sum(item_map$item_type == "original_field") != 81L ||
    sum(item_map$item_type == "white_bread_pseudo") != 4L ||
    sum(item_map$effective_in_final_step02_score) != 82L) {
  stop("STOP: Expected 81 direct Field IDs, four white-bread pseudo rows, and 82 effective Step_02_1_1 components.", call. = FALSE)
}
if (anyNA(item_map$portion_grams_attachment) ||
    any(!is.finite(item_map$portion_grams_attachment)) ||
    any(item_map$portion_grams_attachment <= 0)) {
  stop("STOP: One or more attached portion values are missing or invalid.", call. = FALSE)
}
if (sum(item_map$item_type == "original_field") != 81L ||
    sum(item_map$item_type == "white_bread_pseudo") != 4L ||
    sum(item_map$effective_in_final_step02_score) != 82L) {
  stop("STOP: Expected 81 direct Field IDs, four white-bread pseudo rows, and 82 effective Step_02_1_1 components.", call. = FALSE)
}
if (anyDuplicated(item_map$attachment_field_id) > 0L) {
  stop("STOP: Duplicate attachment Field IDs/pseudo IDs in the final-15 mapping.", call. = FALSE)
}

expected_item_counts <- data.frame(
  food_group = food_specs$food_group,
  expected_items_n = c(3L, 6L, 16L, 2L, 14L, 5L, 6L, 3L, 3L, 7L, 6L, 3L, 7L, 1L, 3L),
  stringsAsFactors = FALSE
)
observed_item_counts <- item_map %>% count(food_group, name = "observed_items_n")
item_count_check <- expected_item_counts %>%
  left_join(observed_item_counts, by = "food_group") %>%
  mutate(observed_items_n = ifelse(is.na(observed_items_n), 0L, observed_items_n),
         count_matches = expected_items_n == observed_items_n)
write.csv(item_count_check,
          file.path(OUT_DIR, "00a_final15_attachment_item_count_check.csv"),
          row.names = FALSE, na = "")
if (any(!item_count_check$count_matches)) {
  stop("STOP: Original attachment item counts do not match the frozen 15-group specification.", call. = FALSE)
}

# -----------------------------------------------------------------------------
# 3. Utility functions
# -----------------------------------------------------------------------------

stop_now <- function(...) stop(paste0(...), call. = FALSE)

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

as_numeric_safe <- function(x) suppressWarnings(as.numeric(as.character(x)))

collapse_unique <- function(x, sep = " | ") {
  z <- unique(as.character(x[!is.na(x) & as.character(x) != ""]))
  if (length(z) == 0L) return(NA_character_)
  paste(z, collapse = sep)
}

load_named_rdata <- function(path, object_name) {
  if (!file.exists(path)) stop_now("Required file not found: ", path)
  e <- new.env(parent = globalenv())
  loaded_names <- load(path, envir = e)
  if (!object_name %in% loaded_names) {
    stop_now("Object '", object_name, "' not found in ", path,
             ". Objects found: ", paste(loaded_names, collapse = ", "))
  }
  get(object_name, envir = e, inherits = FALSE)
}

get_instance_columns <- function(data, field_id) {
  prefix <- paste0("p", field_id, "_i")
  cols <- names(data)[startsWith(names(data), prefix)]
  expected <- paste0("p", field_id, "_i", INSTANCES)
  cols <- expected[expected %in% names(data)]
  unexpected <- setdiff(names(data)[startsWith(names(data), paste0("p", field_id))], expected)
  if (length(unexpected) > 0L) {
    stop_now("Unexpected raw columns for Field ID ", field_id, ": ",
             paste(unexpected, collapse = " | "))
  }
  cols
}

get_selector_columns <- function(data, field_id) {
  expected <- paste0("p", field_id, "_i", INSTANCES)
  missing <- setdiff(expected, names(data))
  if (length(missing) > 0L) {
    stop_now("Missing original Step_02_1_1 bread-type selector column(s): ",
             paste(missing, collapse = " | "))
  }
  expected
}

to_numeric_checked <- function(x, column_name) {
  if (is.numeric(x)) return(as.numeric(x))
  original_nonmissing <- !is.na(x)
  converted <- suppressWarnings(as.numeric(as.character(x)))
  bad <- original_nonmissing & is.na(converted)
  if (any(bad)) {
    examples <- unique(as.character(x[bad]))
    stop_now("Non-numeric values in raw dietary column ", column_name,
             ". Examples: ", paste(utils::head(examples, 10L), collapse = " | "))
  }
  converted
}

transform_field_block <- function(raw_data, field_id, encoding_id, portion_grams) {
  cols <- get_instance_columns(raw_data, field_id)
  if (length(cols) == 0L) stop_now("No i0-i4 raw columns found for Field ID ", field_id, ".")

  raw_block <- raw_data[, cols, drop = FALSE]
  transformed <- vector("list", length(cols))
  names(transformed) <- cols

  for (j in seq_along(cols)) {
    col <- cols[j]
    x <- to_numeric_checked(raw_block[[col]], col)

    if (!(encoding_id %in% c(0, 80))) {
      x[x == 444] <- 0.25
      x[x == 555] <- 0.5
      x[x == 200] <- 2
      x[x == 300] <- 3
      x[x == 400] <- 4
      x[x == 500] <- 5
      x[x == 600] <- 6
    } else if (encoding_id == 0) {
      if (length(portion_grams) == 1L && !is.na(portion_grams) &&
          is.finite(portion_grams) && portion_grams > 0) {
        x <- x / portion_grams
      }
    }
    # encoding_id == 80 remains unchanged, exactly as Step_02_1_1.
    transformed[[j]] <- x
  }

  transformed_block <- as.data.frame(transformed, check.names = FALSE)
  component_mean <- rowMeans(transformed_block, na.rm = TRUE)
  component_original <- component_mean
  component_original[is.na(component_original)] <- 0
  component_na_preserved <- component_mean

  raw_matrix <- as.matrix(raw_block)
  transformed_matrix <- as.matrix(transformed_block)
  list(
    raw_block = raw_block,
    transformed_block = transformed_block,
    component_original = component_original,
    component_na_preserved = component_na_preserved,
    raw_observed_n = rowSums(!is.na(raw_matrix)),
    transformed_observed_n = rowSums(!is.na(transformed_matrix)),
    transformed_positive_n = rowSums(transformed_matrix > 0, na.rm = TRUE),
    transformed_zero_n = rowSums(transformed_matrix == 0, na.rm = TRUE),
    transformed_negative_n = rowSums(transformed_matrix < 0, na.rm = TRUE),
    columns = cols
  )
}

calculate_event_rate <- function(events, non_events) {
  denominator <- events + non_events
  ifelse(denominator > 0, 100 * events / denominator, NA_real_)
}

write_tsv_console <- function(x) {
  utils::write.table(as.data.frame(x), file = "", sep = "\t",
                     row.names = FALSE, col.names = TRUE,
                     quote = FALSE, na = "NA")
}

compare_numeric <- function(a, b, tolerance = TOL) {
  a <- as_numeric_safe(a)
  b <- as_numeric_safe(b)
  (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & abs(a - b) <= tolerance)
}

# -----------------------------------------------------------------------------
# 4. Load original data, derived groups, and frozen MAIN cohorts
# -----------------------------------------------------------------------------

message("[1/10] Loading raw dietary data, derived food groups, and frozen cohorts ...")
raw_data <- load_named_rdata(RAW_RDATA, "ukb_data")
food_data <- load_named_rdata(FOOD_GROUP_RDATA, "ukb_data_food_group")
if (!file.exists(TRAIN_RDS)) stop_now("Training cohort RDS not found: ", TRAIN_RDS)
if (!file.exists(TEST_RDS)) stop_now("Test cohort RDS not found: ", TEST_RDS)
train_data <- readRDS(TRAIN_RDS)
test_data <- readRDS(TEST_RDS)

required_raw <- "eid"
if (!required_raw %in% names(raw_data) || !required_raw %in% names(food_data) ||
    !all(c("eid", "depression_status") %in% names(train_data)) ||
    !all(c("eid", "depression_status") %in% names(test_data))) {
  stop_now("One or more source objects lack required EID/depression_status fields.")
}

raw_data$eid_audit <- normalize_id(raw_data$eid)
food_data$eid_audit <- normalize_id(food_data$eid)
train_data$eid_audit <- normalize_id(train_data$eid)
test_data$eid_audit <- normalize_id(test_data$eid)
train_data$depression_status <- as_numeric_safe(train_data$depression_status)
test_data$depression_status <- as_numeric_safe(test_data$depression_status)

for (object_name in c("raw_data", "food_data", "train_data", "test_data")) {
  object_value <- get(object_name)
  if (anyNA(object_value$eid_audit) || anyDuplicated(object_value$eid_audit) > 0L) {
    stop_now(object_name, " contains missing or duplicated EIDs.")
  }
}
if (length(intersect(train_data$eid_audit, test_data$eid_audit)) > 0L) {
  stop_now("Training and test EIDs overlap.")
}
full_data <- bind_rows(train_data, test_data)
if (anyDuplicated(full_data$eid_audit) > 0L) stop_now("Full cohort contains duplicated EIDs.")
if (length(setdiff(food_data$eid_audit, raw_data$eid_audit)) > 0L) {
  stop_now("Some derived food-group EIDs are absent from raw dietary data.")
}
if (length(setdiff(full_data$eid_audit, food_data$eid_audit)) > 0L) {
  stop_now("Some frozen cohort EIDs are absent from derived food-group data.")
}
if (any(!is.na(full_data$depression_status) & !(full_data$depression_status %in% c(0, 1)))) {
  stop_now("depression_status contains values other than 0, 1, or NA.")
}

raw_index <- match(food_data$eid_audit, raw_data$eid_audit)
if (anyNA(raw_index)) stop_now("Raw/derived EID matching failed.")
raw_cohort <- raw_data[raw_index, , drop = FALSE]
if (!identical(raw_cohort$eid_audit, food_data$eid_audit)) {
  stop_now("Raw/derived EID ordering validation failed.")
}

cohort_event_summary <- bind_rows(
  full_data %>% mutate(sample = "Full"),
  train_data %>% mutate(sample = "Training"),
  test_data %>% mutate(sample = "Test")
) %>%
  group_by(sample) %>%
  summarise(
    participants_n = n(),
    depression_events_n = sum(depression_status == 1, na.rm = TRUE),
    non_events_n = sum(depression_status == 0, na.rm = TRUE),
    outcome_missing_n = sum(is.na(depression_status)),
    event_rate_percent = calculate_event_rate(depression_events_n, non_events_n),
    .groups = "drop"
  )

expected_cohorts <- data.frame(
  sample = c("Full", "Training", "Test"),
  participants_n = c(109397L, 76578L, 32819L),
  depression_events_n = c(2997L, 2122L, 875L),
  stringsAsFactors = FALSE
)
cohort_check <- cohort_event_summary %>%
  left_join(expected_cohorts, by = "sample", suffix = c("", "_expected")) %>%
  mutate(counts_match = participants_n == participants_n_expected &
           depression_events_n == depression_events_n_expected & outcome_missing_n == 0L)
write.csv(cohort_check, file.path(OUT_DIR, "00_frozen_cohort_count_check.csv"),
          row.names = FALSE, na = "")
if (any(!cohort_check$counts_match)) {
  stop_now("Frozen MAIN cohort/event counts do not match the established 70/30 split.")
}

# -----------------------------------------------------------------------------
# 5. Read metadata and validate all 85 attachment rows
# -----------------------------------------------------------------------------

message("[2/10] Validating attachment Field IDs, descriptions, encodings, and portions ...")
required_metadata_files <- c(DIETARY_METADATA, PORTION_METADATA, FIELD_METADATA)
missing_metadata_files <- required_metadata_files[!file.exists(required_metadata_files)]
if (length(missing_metadata_files) > 0L) {
  stop_now("Missing metadata file(s): ", paste(missing_metadata_files, collapse = "; "))
}

dietary_dict_raw <- read.csv(DIETARY_METADATA, stringsAsFactors = FALSE, check.names = FALSE)
portion_raw <- read.csv(PORTION_METADATA, stringsAsFactors = FALSE, check.names = FALSE)
field_raw <- read.csv(FIELD_METADATA, stringsAsFactors = FALSE, check.names = FALSE)

if (!all(c("field_id", "description", "category", "food_group") %in% names(dietary_dict_raw))) {
  stop_now("Dietary dictionary must contain field_id, description, category, food_group.")
}
if (!all(c("field_id", "portion_grams") %in% names(portion_raw))) {
  stop_now("Portion metadata must contain field_id and portion_grams.")
}
if (!all(c("field_id", "encoding_id") %in% names(field_raw))) {
  stop_now("field.csv must contain field_id and encoding_id.")
}

dietary_dict <- dietary_dict_raw %>%
  mutate(
    field_id_chr = normalize_id(field_id),
    description_norm = tolower(trimws(as.character(description))),
    category_norm = tolower(trimws(as.character(category))),
    food_group_norm = tolower(trimws(as.character(food_group)))
  )

portion_raw <- portion_raw %>%
  mutate(
    field_id_chr = normalize_id(field_id),
    portion_grams_num = suppressWarnings(as.numeric(as.character(portion_grams)))
  )
# This is the exact first-row de-duplication used in Step_02_1_1.
portion_first <- portion_raw %>% distinct(field_id_chr, .keep_all = TRUE)
portion_duplicate_summary <- portion_raw %>%
  group_by(field_id_chr) %>%
  summarise(
    portion_rows_n = n(),
    portion_values_n = n_distinct(portion_grams_num[!is.na(portion_grams_num)]),
    portion_values = collapse_unique(portion_grams_num),
    .groups = "drop"
  )

field_meta <- field_raw %>%
  mutate(
    field_id_chr = normalize_id(field_id),
    encoding_id_num = suppressWarnings(as.numeric(as.character(encoding_id)))
  ) %>%
  distinct(field_id_chr, .keep_all = TRUE) %>%
  select(field_id_chr, encoding_id = encoding_id_num)

item_map <- item_map %>%
  mutate(
    source_portion_grams = portion_first$portion_grams_num[
      match(source_field_id, portion_first$field_id_chr)
    ],
    encoding_id = field_meta$encoding_id[
      match(source_field_id, field_meta$field_id_chr)
    ],
    raw_columns = vapply(source_field_id,
                         function(fid) paste(get_instance_columns(raw_cohort, fid), collapse = " | "),
                         character(1)),
    raw_columns_n = vapply(source_field_id,
                           function(fid) length(get_instance_columns(raw_cohort, fid)),
                           integer(1)),
    portion_metadata_match = !is.na(source_portion_grams) &
      abs(source_portion_grams - portion_grams_attachment) <= TOL,
    portion_duplicate_values_consistent = vapply(source_field_id, function(fid) {
      z <- portion_duplicate_summary$portion_values_n[
        match(fid, portion_duplicate_summary$field_id_chr)
      ]
      !is.na(z) && z <= 1L
    }, logical(1)),
    field_encoding_present = !is.na(encoding_id)
  )

# Exact dictionary matching for the 81 ordinary Field ID rows.
item_map$dictionary_group_description_match <- NA
item_map$dictionary_category_match <- NA
for (i in seq_len(nrow(item_map))) {
  if (item_map$item_type[i] == "original_field") {
    hit <- dietary_dict$field_id_chr == item_map$source_field_id[i] &
      dietary_dict$food_group_norm == tolower(trimws(item_map$food_group[i])) &
      dietary_dict$description_norm == tolower(trimws(item_map$food_item[i]))
    item_map$dictionary_group_description_match[i] <- any(hit, na.rm = TRUE)
    if (any(hit, na.rm = TRUE)) {
      item_map$dictionary_category_match[i] <- any(
        dietary_dict$category_norm[hit] == tolower(trimws(item_map$category[i])),
        na.rm = TRUE
      )
    } else {
      item_map$dictionary_category_match[i] <- FALSE
    }
  }
}

# Pseudo white-bread rows are checked against their underlying amount Field IDs
# and portion/encoding metadata; they are not separate numeric UKB Field IDs.
item_map$source_field_exists_in_dictionary <- vapply(
  item_map$source_field_id,
  function(fid) any(dietary_dict$field_id_chr == fid, na.rm = TRUE),
  logical(1)
)

# All four selectors belong to the original Step_02_1_1 white-bread mapping.
selector_presence_rows <- list()
for (i in which(item_map$item_type == "white_bread_pseudo")) {
  selector_cols <- get_selector_columns(raw_cohort, item_map$pseudo_selector_field_id[i])
  selector_presence_rows[[length(selector_presence_rows) + 1L]] <- data.frame(
    attachment_field_id = item_map$attachment_field_id[i],
    food_item = item_map$food_item[i],
    selector_field_id = item_map$pseudo_selector_field_id[i],
    selector_columns_n = length(selector_cols),
    selector_columns = paste(selector_cols, collapse = " | "),
    stringsAsFactors = FALSE
  )
}
selector_presence_summary <- bind_rows(selector_presence_rows)

mapping_validation <- item_map %>%
  select(item_order, group_order, category, food_group, food_item,
         attachment_field_id, source_field_id, item_type,
         pseudo_selector_field_id, step02_pseudo_id,
         portion_grams_attachment, source_portion_grams, portion_metadata_match,
         portion_duplicate_values_consistent, encoding_id, field_encoding_present,
         raw_columns_n, raw_columns, dictionary_group_description_match,
         dictionary_category_match, source_field_exists_in_dictionary,
         effective_in_final_step02_score, effective_step02_slot,
         final_step02_mapping_note)

write.csv(mapping_validation,
          file.path(OUT_DIR, "02_attachment_85_item_mapping_and_metadata_validation.csv"),
          row.names = FALSE, na = "")
write.csv(selector_presence_summary,
          file.path(OUT_DIR, "02a_original_step02_bread_selector_dependency_audit.csv"),
          row.names = FALSE, na = "")
write.csv(portion_duplicate_summary,
          file.path(OUT_DIR, "02b_portion_metadata_duplicate_audit.csv"),
          row.names = FALSE, na = "")

bad_direct_dictionary <- item_map %>%
  filter(item_type == "original_field",
         is.na(dictionary_group_description_match) | !dictionary_group_description_match |
           is.na(dictionary_category_match) | !dictionary_category_match)
bad_metadata <- item_map %>%
  filter(!portion_metadata_match | !portion_duplicate_values_consistent |
           !field_encoding_present | raw_columns_n == 0L | !source_field_exists_in_dictionary)
if (nrow(bad_direct_dictionary) > 0L || nrow(bad_metadata) > 0L) {
  write.csv(bad_direct_dictionary,
            file.path(OUT_DIR, "02c_original_table_dictionary_mismatch_review.csv"),
            row.names = FALSE, na = "")
  write.csv(bad_metadata,
            file.path(OUT_DIR, "02d_portion_encoding_or_raw_column_mismatch_review.csv"),
            row.names = FALSE, na = "")
  stop_now("Attachment-to-project metadata validation failed. Review files 02c and 02d before proceeding.")
}

# All four pseudo rows must have the expected raw amount columns and selectors.
if (nrow(selector_presence_summary) != 4L || any(selector_presence_summary$selector_columns_n != 5L)) {
  stop_now("The four original white-bread selector mappings are incomplete.")
}

# -----------------------------------------------------------------------------
# 6. Transform all direct fields and white-bread pseudo-item diagnostics
# -----------------------------------------------------------------------------

message("[3/10] Reproducing original Step_02_1_1 item transformations ...")

component_original <- list()
component_na_preserved <- list()
item_status_vectors <- list()
item_level_rows <- list()
item_level_k <- 0L

# 6A. 81 ordinary original Field ID items.
direct_map <- item_map %>% filter(item_type == "original_field")
for (i in seq_len(nrow(direct_map))) {
  row <- direct_map[i, ]
  fid <- row$source_field_id
  transformed <- transform_field_block(
    raw_data = raw_cohort,
    field_id = fid,
    encoding_id = row$encoding_id,
    portion_grams = row$source_portion_grams
  )
  key <- paste0("direct_", fid)
  component_original[[key]] <- transformed$component_original
  component_na_preserved[[key]] <- transformed$component_na_preserved

  status <- ifelse(
    transformed$raw_observed_n == 0L,
    "ALL_FIVE_INSTANCES_MISSING",
    ifelse(transformed$raw_observed_n == length(INSTANCES),
           "ALL_FIVE_INSTANCES_OBSERVED", "PARTIAL_INSTANCE_RESPONSE")
  )
  item_status_vectors[[as.character(row$item_order)]] <- status

  item_level_k <- item_level_k + 1L
  item_level_rows[[item_level_k]] <- data.frame(
    item_order = row$item_order,
    group_order = row$group_order,
    food_group = row$food_group,
    food_item = row$food_item,
    attachment_field_id = row$attachment_field_id,
    source_field_id = fid,
    item_type = "original_field",
    effective_in_final_step02_score = TRUE,
    encoding_id = row$encoding_id,
    portion_grams_attachment = row$portion_grams_attachment,
    raw_instance_columns_n = length(transformed$columns),
    raw_instance_columns = paste(transformed$columns, collapse = " | "),
    participants_n = nrow(raw_cohort),
    participants_any_raw_response_n = sum(transformed$raw_observed_n > 0L),
    participants_all_five_instances_missing_n = sum(transformed$raw_observed_n == 0L),
    participants_partial_instance_response_n = sum(
      transformed$raw_observed_n > 0L & transformed$raw_observed_n < length(INSTANCES)
    ),
    raw_cells_observed_n = sum(transformed$raw_observed_n),
    raw_cells_missing_n = nrow(raw_cohort) * length(transformed$columns) - sum(transformed$raw_observed_n),
    transformed_positive_cells_n = sum(transformed$transformed_positive_n),
    transformed_zero_cells_n = sum(transformed$transformed_zero_n),
    transformed_negative_cells_n = sum(transformed$transformed_negative_n),
    participants_component_zero_original_n = sum(transformed$component_original == 0, na.rm = TRUE),
    participants_component_positive_original_n = sum(transformed$component_original > 0, na.rm = TRUE),
    participants_component_missing_na_preserved_n = sum(is.na(transformed$component_na_preserved)),
    participant_response_status_levels = collapse_unique(status),
    stringsAsFactors = FALSE
  )
}

# 6B. Four white-bread rows in the attachment. Their source amount fields and
#     selectors are inspected as item diagnostics. Only the Bread roll row
#     (w-101160) is used in the final Step_02_1_1 Refined grains score.
pseudo_map <- item_map %>% filter(item_type == "white_bread_pseudo")
pseudo_item_component_original <- list()
pseudo_item_component_na <- list()

for (i in seq_len(nrow(pseudo_map))) {
  row <- pseudo_map[i, ]
  fid <- row$source_field_id
  selector_fid <- row$pseudo_selector_field_id
  amount <- transform_field_block(
    raw_data = raw_cohort,
    field_id = fid,
    encoding_id = row$encoding_id,
    portion_grams = row$source_portion_grams
  )
  selector_cols <- get_selector_columns(raw_cohort, selector_fid)
  selector_block <- raw_cohort[, selector_cols, drop = FALSE]
  selected_matrix <- matrix(NA_real_, nrow = nrow(raw_cohort), ncol = length(INSTANCES))
  selector_yes_matrix <- matrix(FALSE, nrow = nrow(raw_cohort), ncol = length(INSTANCES))
  selector_observed_matrix <- matrix(FALSE, nrow = nrow(raw_cohort), ncol = length(INSTANCES))
  amount_missing_when_selected_matrix <- matrix(FALSE, nrow = nrow(raw_cohort), ncol = length(INSTANCES))

  for (j in seq_along(INSTANCES)) {
    selector_value <- as.character(selector_block[[j]])
    selector_observed_matrix[, j] <- !is.na(selector_value)
    selector_yes_matrix[, j] <- !is.na(selector_value) & selector_value == "[1]"
    selected_matrix[, j] <- ifelse(
      selector_yes_matrix[, j],
      amount$transformed_block[[j]],
      NA_real_
    )
    amount_missing_when_selected_matrix[, j] <-
      selector_yes_matrix[, j] & is.na(amount$transformed_block[[j]])
  }

  selected_block <- as.data.frame(selected_matrix)
  selected_mean <- rowMeans(selected_block, na.rm = TRUE)
  selected_original <- selected_mean
  selected_original[is.na(selected_original)] <- 0

  selector_observed_n <- rowSums(selector_observed_matrix)
  selector_yes_n <- rowSums(selector_yes_matrix)
  selected_amount_observed_n <- rowSums(!is.na(selected_matrix))
  selected_amount_missing_n <- rowSums(amount_missing_when_selected_matrix)

  # NA-preserved diagnostic: if every selector is observed and none selects
  # this item, the item contribution is a supported zero. If selection or
  # selector status is unresolved and no selected amount is observed, retain NA.
  selected_na_preserved <- selected_mean
  known_not_selected <- selector_observed_n == length(INSTANCES) & selector_yes_n == 0L
  selected_na_preserved[known_not_selected] <- 0
  unresolved_no_amount <- selected_amount_observed_n == 0L & !known_not_selected
  selected_na_preserved[unresolved_no_amount] <- NA_real_

  pseudo_item_component_original[[fid]] <- selected_original
  pseudo_item_component_na[[fid]] <- selected_na_preserved

  used_in_score <- isTRUE(row$effective_in_final_step02_score)
  if (used_in_score) {
    # Final Step_02_1_1 assigns this Bread roll vector to pw100950_i0-i4.
    component_original[["refined_grains_final_bread_roll_pw100950"]] <- selected_original
    component_na_preserved[["refined_grains_final_bread_roll_pw100950"]] <- selected_na_preserved
  }

  status <- ifelse(
    selector_observed_n == 0L,
    "SELECTOR_ALL_FIVE_INSTANCES_MISSING",
    ifelse(
      selected_amount_observed_n > 0L,
      "SELECTED_AMOUNT_OBSERVED",
      ifelse(
        known_not_selected,
        "SELECTOR_OBSERVED_ITEM_NOT_SELECTED",
        ifelse(selected_amount_missing_n > 0L,
               "SELECTED_BUT_AMOUNT_MISSING", "SELECTOR_PARTIAL_OR_UNRESOLVED")
      )
    )
  )
  item_status_vectors[[as.character(row$item_order)]] <- status

  item_level_k <- item_level_k + 1L
  item_level_rows[[item_level_k]] <- data.frame(
    item_order = row$item_order,
    group_order = row$group_order,
    food_group = row$food_group,
    food_item = row$food_item,
    attachment_field_id = row$attachment_field_id,
    source_field_id = fid,
    item_type = "white_bread_pseudo",
    effective_in_final_step02_score = used_in_score,
    encoding_id = row$encoding_id,
    portion_grams_attachment = row$portion_grams_attachment,
    raw_instance_columns_n = length(amount$columns),
    raw_instance_columns = paste(amount$columns, collapse = " | "),
    selector_field_id = selector_fid,
    selector_columns_n = length(selector_cols),
    selector_columns = paste(selector_cols, collapse = " | "),
    participants_n = nrow(raw_cohort),
    participants_any_raw_response_n = sum(amount$raw_observed_n > 0L),
    participants_all_five_instances_missing_n = sum(amount$raw_observed_n == 0L),
    participants_partial_instance_response_n = sum(
      amount$raw_observed_n > 0L & amount$raw_observed_n < length(INSTANCES)
    ),
    raw_cells_observed_n = sum(amount$raw_observed_n),
    raw_cells_missing_n = nrow(raw_cohort) * length(amount$columns) - sum(amount$raw_observed_n),
    transformed_positive_cells_n = sum(amount$transformed_positive_n),
    transformed_zero_cells_n = sum(amount$transformed_zero_n),
    transformed_negative_cells_n = sum(amount$transformed_negative_n),
    participants_selector_any_observed_n = sum(selector_observed_n > 0L),
    participants_selector_all_five_missing_n = sum(selector_observed_n == 0L),
    participants_selector_selected_at_least_once_n = sum(selector_yes_n > 0L),
    participants_selected_amount_observed_n = sum(selected_amount_observed_n > 0L),
    selected_amount_observed_cells_n = sum(selected_amount_observed_n),
    selected_but_amount_missing_cells_n = sum(selected_amount_missing_n),
    participants_component_zero_original_n = sum(selected_original == 0, na.rm = TRUE),
    participants_component_positive_original_n = sum(selected_original > 0, na.rm = TRUE),
    participants_component_missing_na_preserved_n = sum(is.na(selected_na_preserved)),
    participant_response_status_levels = collapse_unique(status),
    final_step02_mapping_note = row$final_step02_mapping_note,
    stringsAsFactors = FALSE
  )
}

item_level_summary <- bind_rows(item_level_rows) %>% arrange(item_order)
if (nrow(item_level_summary) != EXPECTED_FINAL15_ITEM_ROWS) {
  stop_now("Item-level response audit did not produce exactly 85 rows.")
}

# -----------------------------------------------------------------------------
# 7. Reconstruct each final 15 group exactly and build NA-preserved diagnostic
# -----------------------------------------------------------------------------

message("[4/10] Reconstructing the 15 original group totals ...")

# Group-specific effective item keys: 81 direct rows plus only the final
# Bread roll pseudo-component for Refined grains (82 effective components).
effective_item_map <- item_map %>% filter(effective_in_final_step02_score)
if (nrow(effective_item_map) != EXPECTED_EFFECTIVE_COMPONENTS) {
  stop_now("Expected 82 effective Step_02_1_1 components (81 direct + final Bread roll).")
}

# The final Step_02_1_1 Refined grains routine passes four pseudo IDs. Only
# pw100950 has source columns, and its final contents are the Bread roll
# assignment. The other three pseudo slots are zero after the original
# replace_na(..., 0) behavior; they are recorded, not reclassified.
pseudo_slot_audit <- data.frame(
  pseudo_id = c("w100950", "w101020", "w101090", "w101160"),
  matching_pw_columns = c("pw100950_i0-pw100950_i4", NA, NA, NA),
  final_slot_status = c(
    "PW100950_EXISTS_BUT_FINAL_CONTENT_IS_BREAD_ROLL_FROM_P101160",
    "NO_PW101020_COLUMNS_AFTER_OVERWRITE_ZERO_CONTRIBUTION",
    "NO_PW101090_COLUMNS_AFTER_OVERWRITE_ZERO_CONTRIBUTION",
    "NO_PW101160_COLUMNS_AFTER_OVERWRITE_ZERO_CONTRIBUTION"
  ),
  effective_attachment_item = c("w-101160", NA, NA, NA),
  stringsAsFactors = FALSE
)

# Build a stable vector of component keys for each food group.
group_component_keys <- vector("list", nrow(food_specs))
group_reconstruction_rows <- vector("list", nrow(food_specs))
group_score_original <- data.frame(eid_audit = food_data$eid_audit, stringsAsFactors = FALSE)
group_score_na <- data.frame(eid_audit = food_data$eid_audit, stringsAsFactors = FALSE)
group_missing_component_n <- data.frame(eid_audit = food_data$eid_audit, stringsAsFactors = FALSE)
group_status_vectors <- list()

for (g in seq_len(nrow(food_specs))) {
  sp <- food_specs[g, ]
  rows_g <- effective_item_map %>% filter(food_group == sp$food_group)
  keys <- character(0)
  for (j in seq_len(nrow(rows_g))) {
    row <- rows_g[j, ]
    if (row$item_type == "original_field") {
      keys <- c(keys, paste0("direct_", row$source_field_id))
    } else if (row$attachment_field_id == "w-101160") {
      keys <- c(keys, "refined_grains_final_bread_roll_pw100950")
    }
  }
  if (length(keys) == 0L) stop_now("No effective source components found for ", sp$food_group)
  group_component_keys[[g]] <- keys

  original_matrix <- do.call(cbind, lapply(keys, function(k) component_original[[k]]))
  strict_matrix <- do.call(cbind, lapply(keys, function(k) component_na_preserved[[k]]))
  if (is.null(dim(original_matrix))) original_matrix <- matrix(original_matrix, ncol = 1L)
  if (is.null(dim(strict_matrix))) strict_matrix <- matrix(strict_matrix, ncol = 1L)

  reconstructed_original <- rowSums(original_matrix, na.rm = TRUE)
  reconstructed_strict <- rowSums(strict_matrix, na.rm = FALSE)
  missing_component_n <- rowSums(is.na(strict_matrix))
  strict_evaluable <- missing_component_n == 0L

  saved_total <- as_numeric_safe(food_data[[sp$intake_var]])
  difference <- reconstructed_original - saved_total
  match_flag <- compare_numeric(reconstructed_original, saved_total)

  group_score_original[[sp$prefix]] <- reconstructed_original
  group_score_na[[sp$prefix]] <- reconstructed_strict
  group_missing_component_n[[paste0(sp$prefix, "_missing_item_n")]] <- missing_component_n
  group_status_vectors[[sp$prefix]] <- ifelse(
    strict_evaluable,
    "ALL_EFFECTIVE_ITEMS_HAVE_EVALUABLE_SOURCE_STATUS",
    "ONE_OR_MORE_EFFECTIVE_ITEMS_ALL_INSTANCES_MISSING_OR_UNRESOLVED"
  )

  group_reconstruction_rows[[g]] <- data.frame(
    order = sp$order,
    food_group = sp$food_group,
    prefix = sp$prefix,
    attachment_table_rows_n = sum(item_map$food_group == sp$food_group),
    effective_step02_components_n = length(keys),
    effective_component_keys = paste(keys, collapse = ";"),
    participants_n = nrow(food_data),
    saved_original_zero_n = sum(saved_total == 0, na.rm = TRUE),
    saved_original_positive_n = sum(saved_total > 0, na.rm = TRUE),
    reconstructed_original_zero_n = sum(reconstructed_original == 0, na.rm = TRUE),
    reconstructed_original_positive_n = sum(reconstructed_original > 0, na.rm = TRUE),
    na_preserved_diagnostic_evaluable_n = sum(strict_evaluable),
    na_preserved_diagnostic_missing_n = sum(!strict_evaluable),
    participants_any_effective_item_all_five_missing_n = sum(missing_component_n > 0L),
    reconstruction_match_n = sum(match_flag),
    reconstruction_mismatch_n = sum(!match_flag),
    max_absolute_difference = if (any(is.finite(difference))) max(abs(difference[is.finite(difference)])) else NA_real_,
    reconstruction_status = if (all(match_flag)) "PASS" else "REVIEW_REQUIRED",
    stringsAsFactors = FALSE
  )
}

group_reconstruction_summary <- bind_rows(group_reconstruction_rows)
write.csv(group_reconstruction_summary,
          file.path(OUT_DIR, "06_final15_group_reconstruction_and_na_preserved_summary.csv"),
          row.names = FALSE, na = "")
write.csv(pseudo_slot_audit,
          file.path(OUT_DIR, "04_refined_grains_final_step02_pseudo_slot_audit.csv"),
          row.names = FALSE, na = "")

if (any(group_reconstruction_summary$reconstruction_status != "PASS")) {
  stop_now("One or more final-15 group totals do not reproduce the saved Step_02_1_1 totals.")
}

# -----------------------------------------------------------------------------
# 8. Create diagnostic quintiles/categories without changing frozen originals
# -----------------------------------------------------------------------------

message("[5/10] Calculating diagnostic-only quintiles and category shifts ...")

diagnostic_coding <- data.frame(eid_audit = food_data$eid_audit, stringsAsFactors = FALSE)
quintile_shift_rows <- vector("list", nrow(food_specs))

for (g in seq_len(nrow(food_specs))) {
  sp <- food_specs[g, ]
  strict_score <- group_score_na[[sp$prefix]]
  original_quintile <- as.character(food_data[[sp$quintile_var]])
  original_range_num <- as.character(food_data[[sp$group_range_num_var]])
  diagnostic_quintile <- rep(NA_character_, length(strict_score))
  evaluable <- !is.na(strict_score)
  if (sum(evaluable) > 0L) {
    diagnostic_quintile[evaluable] <- paste0("Q", dplyr::ntile(strict_score[evaluable], 5L))
  }

  diagnostic_range <- rep(NA_character_, length(strict_score))
  diagnostic_range_num <- rep(NA_integer_, length(strict_score))
  if (sum(evaluable) > 0L) {
    temp <- data.frame(
      q = diagnostic_quintile[evaluable],
      score = strict_score[evaluable],
      stringsAsFactors = FALSE
    )
    q_medians <- temp %>%
      group_by(q) %>%
      summarise(median_val = median(score, na.rm = TRUE), .groups = "drop") %>%
      arrange(median_val) %>%
      mutate(group = paste0("G", row_number()))
    temp <- temp %>% left_join(q_medians %>% select(q, group), by = "q")
    group_stats <- temp %>%
      group_by(group) %>%
      summarise(
        median_val = median(score, na.rm = TRUE),
        min_val = min(score, na.rm = TRUE),
        max_val = max(score, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      arrange(median_val) %>%
      mutate(range = paste0(round(median_val, 2), " (", round(min_val, 2), "-", round(max_val, 2), ")"))
    temp <- temp %>% left_join(group_stats %>% select(group, range), by = "group")
    unique_ranges <- unique(group_stats$range)
    diagnostic_range[evaluable] <- temp$range
    diagnostic_range_num[evaluable] <- match(temp$range, unique_ranges)
  }

  diagnostic_coding[[paste0(sp$prefix, "_diagnostic_quintile")]] <- diagnostic_quintile
  diagnostic_coding[[paste0(sp$prefix, "_diagnostic_range")]] <- diagnostic_range
  diagnostic_coding[[paste0(sp$prefix, "_diagnostic_range_num")]] <- diagnostic_range_num

  q_comparable <- evaluable & !is.na(original_quintile) & !is.na(diagnostic_quintile)
  c_comparable <- evaluable & !is.na(original_range_num) & !is.na(diagnostic_range_num)
  quintile_shift_rows[[g]] <- data.frame(
    food_group = sp$food_group,
    prefix = sp$prefix,
    participants_full_food_data_n = nrow(food_data),
    na_preserved_diagnostic_evaluable_n = sum(evaluable),
    na_preserved_diagnostic_missing_n = sum(!evaluable),
    original_and_diagnostic_quintile_comparable_n = sum(q_comparable),
    diagnostic_quintile_changed_n = sum(original_quintile[q_comparable] != diagnostic_quintile[q_comparable]),
    diagnostic_quintile_changed_percent = if (sum(q_comparable) > 0L) {
      100 * mean(original_quintile[q_comparable] != diagnostic_quintile[q_comparable])
    } else NA_real_,
    original_and_diagnostic_category_comparable_n = sum(c_comparable),
    diagnostic_category_changed_n = sum(original_range_num[c_comparable] != as.character(diagnostic_range_num[c_comparable])),
    diagnostic_category_changed_percent = if (sum(c_comparable) > 0L) {
      100 * mean(original_range_num[c_comparable] != as.character(diagnostic_range_num[c_comparable]))
    } else NA_real_,
    stringsAsFactors = FALSE
  )
}

quintile_shift_summary <- bind_rows(quintile_shift_rows)
write.csv(quintile_shift_summary,
          file.path(OUT_DIR, "09_final15_diagnostic_quintile_category_shift_summary.csv"),
          row.names = FALSE, na = "")

# -----------------------------------------------------------------------------
# 9. Item-level and group-level event summaries in frozen Full/Training/Test
# -----------------------------------------------------------------------------

message("[6/10] Summarising item and group status by depression events ...")

cohort_list <- list(Full = full_data, Training = train_data, Test = test_data)
item_event_rows <- list()
item_event_k <- 0L
group_event_rows <- list()
group_event_k <- 0L
group_sensitivity_rows <- list()
group_sensitivity_k <- 0L
quintile_sample_rows <- list()
quintile_sample_k <- 0L

for (sample_name in names(cohort_list)) {
  cohort <- cohort_list[[sample_name]]
  idx <- match(cohort$eid_audit, food_data$eid_audit)
  if (anyNA(idx)) stop_now("Cohort-to-food-data EID matching failed for ", sample_name)

  # Item-level events: the 85 attachment rows remain visible, including the
  # three white-bread rows that are not used in the final Step_02 score.
  for (i in seq_len(nrow(item_map))) {
    row <- item_map[i, ]
    status <- item_status_vectors[[as.character(row$item_order)]][idx]
    tab <- data.frame(
      status = status,
      depression_status = cohort$depression_status,
      stringsAsFactors = FALSE
    ) %>%
      group_by(status) %>%
      summarise(
        participants_n = n(),
        depression_events_n = sum(depression_status == 1, na.rm = TRUE),
        non_events_n = sum(depression_status == 0, na.rm = TRUE),
        outcome_missing_n = sum(is.na(depression_status)),
        event_rate_percent = calculate_event_rate(depression_events_n, non_events_n),
        .groups = "drop"
      )
    if (nrow(tab) > 0L) {
      tab$sample <- sample_name
      tab$item_order <- row$item_order
      tab$food_group <- row$food_group
      tab$food_item <- row$food_item
      tab$attachment_field_id <- row$attachment_field_id
      tab$effective_in_final_step02_score <- row$effective_in_final_step02_score
      item_event_k <- item_event_k + 1L
      item_event_rows[[item_event_k]] <- tab
    }
  }

  # Group-level score and missingness status.
  for (g in seq_len(nrow(food_specs))) {
    sp <- food_specs[g, ]
    original_score <- as_numeric_safe(food_data[[sp$intake_var]][idx])
    strict_score <- as_numeric_safe(group_score_na[[sp$prefix]][idx])
    missing_n <- group_missing_component_n[[paste0(sp$prefix, "_missing_item_n")]][idx]
    strict_status <- ifelse(
      is.na(strict_score),
      "NA_PRESERVED_DIAGNOSTIC_MISSING",
      "NA_PRESERVED_DIAGNOSTIC_EVALUABLE"
    )
    original_status <- ifelse(
      is.na(original_score), "ORIGINAL_SCORE_MISSING",
      ifelse(original_score == 0, "ORIGINAL_DERIVED_ZERO", "ORIGINAL_DERIVED_POSITIVE")
    )

    status_tab <- data.frame(
      strict_status = strict_status,
      depression_status = cohort$depression_status,
      stringsAsFactors = FALSE
    ) %>%
      group_by(strict_status) %>%
      summarise(
        participants_n = n(),
        depression_events_n = sum(depression_status == 1, na.rm = TRUE),
        non_events_n = sum(depression_status == 0, na.rm = TRUE),
        outcome_missing_n = sum(is.na(depression_status)),
        event_rate_percent = calculate_event_rate(depression_events_n, non_events_n),
        .groups = "drop"
      )
    status_tab$sample <- sample_name
    status_tab$food_group <- sp$food_group
    group_event_k <- group_event_k + 1L
    group_event_rows[[group_event_k]] <- status_tab

    evaluable <- !is.na(strict_score)
    group_sensitivity_k <- group_sensitivity_k + 1L
    group_sensitivity_rows[[group_sensitivity_k]] <- data.frame(
      sample = sample_name,
      food_group = sp$food_group,
      participants_n = length(idx),
      original_score_zero_n = sum(original_score == 0, na.rm = TRUE),
      original_score_zero_events_n = sum(cohort$depression_status[original_score == 0] == 1, na.rm = TRUE),
      original_score_zero_non_events_n = sum(cohort$depression_status[original_score == 0] == 0, na.rm = TRUE),
      original_score_zero_event_rate_percent = calculate_event_rate(
        sum(cohort$depression_status[original_score == 0] == 1, na.rm = TRUE),
        sum(cohort$depression_status[original_score == 0] == 0, na.rm = TRUE)
      ),
      original_score_positive_n = sum(original_score > 0, na.rm = TRUE),
      original_score_positive_events_n = sum(cohort$depression_status[original_score > 0] == 1, na.rm = TRUE),
      original_score_positive_non_events_n = sum(cohort$depression_status[original_score > 0] == 0, na.rm = TRUE),
      original_score_positive_event_rate_percent = calculate_event_rate(
        sum(cohort$depression_status[original_score > 0] == 1, na.rm = TRUE),
        sum(cohort$depression_status[original_score > 0] == 0, na.rm = TRUE)
      ),
      na_preserved_evaluable_n = sum(evaluable),
      na_preserved_missing_n = sum(!evaluable),
      na_preserved_evaluable_percent = 100 * mean(evaluable),
      na_preserved_events_n = sum(cohort$depression_status[evaluable] == 1, na.rm = TRUE),
      na_preserved_non_events_n = sum(cohort$depression_status[evaluable] == 0, na.rm = TRUE),
      na_preserved_event_rate_percent = calculate_event_rate(
        sum(cohort$depression_status[evaluable] == 1, na.rm = TRUE),
        sum(cohort$depression_status[evaluable] == 0, na.rm = TRUE)
      ),
      original_median = median(original_score, na.rm = TRUE),
      na_preserved_median = if (any(evaluable)) median(strict_score[evaluable], na.rm = TRUE) else NA_real_,
      stringsAsFactors = FALSE
    )

    # Quintile/category shifts among the specified cohort participants.
    diag_q <- diagnostic_coding[[paste0(sp$prefix, "_diagnostic_quintile")]][idx]
    diag_cat <- diagnostic_coding[[paste0(sp$prefix, "_diagnostic_range_num")]][idx]
    orig_q <- as.character(food_data[[sp$quintile_var]][idx])
    orig_cat <- as.character(food_data[[sp$group_range_num_var]][idx])
    q_ok <- !is.na(diag_q) & !is.na(orig_q)
    c_ok <- !is.na(diag_cat) & !is.na(orig_cat)
    quintile_sample_k <- quintile_sample_k + 1L
    quintile_sample_rows[[quintile_sample_k]] <- data.frame(
      sample = sample_name,
      food_group = sp$food_group,
      participants_n = length(idx),
      diagnostic_evaluable_n = sum(!is.na(strict_score)),
      diagnostic_missing_n = sum(is.na(strict_score)),
      quintile_comparable_n = sum(q_ok),
      quintile_changed_n = sum(orig_q[q_ok] != diag_q[q_ok]),
      quintile_changed_percent = if (sum(q_ok) > 0L) 100 * mean(orig_q[q_ok] != diag_q[q_ok]) else NA_real_,
      category_comparable_n = sum(c_ok),
      category_changed_n = sum(orig_cat[c_ok] != as.character(diag_cat[c_ok])),
      category_changed_percent = if (sum(c_ok) > 0L) 100 * mean(orig_cat[c_ok] != as.character(diag_cat[c_ok])) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
}

item_event_summary <- bind_rows(item_event_rows) %>%
  arrange(match(sample, c("Full", "Training", "Test")), item_order, status)
group_event_summary <- bind_rows(group_event_rows) %>%
  arrange(match(sample, c("Full", "Training", "Test")), match(food_group, food_specs$food_group), strict_status)
group_sensitivity_summary <- bind_rows(group_sensitivity_rows) %>%
  arrange(match(sample, c("Full", "Training", "Test")), match(food_group, food_specs$food_group))
quintile_sample_summary <- bind_rows(quintile_sample_rows) %>%
  arrange(match(sample, c("Full", "Training", "Test")), match(food_group, food_specs$food_group))

# -----------------------------------------------------------------------------
# 10. Joint 15-component complete diagnostic cohort and final QC
# -----------------------------------------------------------------------------

message("[7/10] Summarising joint 15-component completeness and QC ...")
strict_matrix_all <- as.matrix(group_score_na[, EXPECTED_FINAL15, drop = FALSE])
joint_complete <- rowSums(is.na(strict_matrix_all)) == 0L
participant_joint <- data.frame(
  eid_audit = food_data$eid_audit,
  strict_15_component_complete = joint_complete,
  groups_with_na_preserved_missing_n = rowSums(is.na(strict_matrix_all)),
  stringsAsFactors = FALSE
)

joint_rows <- list()
for (sample_name in names(cohort_list)) {
  cohort <- cohort_list[[sample_name]]
  idx <- match(cohort$eid_audit, participant_joint$eid_audit)
  ok <- participant_joint$strict_15_component_complete[idx]
  joint_rows[[length(joint_rows) + 1L]] <- data.frame(
    sample = sample_name,
    participants_n = nrow(cohort),
    strict_15_component_complete_n = sum(ok),
    strict_15_component_incomplete_n = sum(!ok),
    strict_15_component_complete_events_n = sum(cohort$depression_status[ok] == 1, na.rm = TRUE),
    strict_15_component_complete_non_events_n = sum(cohort$depression_status[ok] == 0, na.rm = TRUE),
    strict_15_component_complete_event_rate_percent = calculate_event_rate(
      sum(cohort$depression_status[ok] == 1, na.rm = TRUE),
      sum(cohort$depression_status[ok] == 0, na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  )
}
joint_complete_summary <- bind_rows(joint_rows)

participant_joint_full <- participant_joint %>%
  inner_join(full_data %>% select(eid_audit, depression_status), by = "eid_audit")

# Full eligible participant-level count only; no source EID list is exported.
participant_joint_count_summary <- participant_joint_full %>%
  count(groups_with_na_preserved_missing_n, strict_15_component_complete,
        name = "participants_n") %>%
  arrange(groups_with_na_preserved_missing_n)

qc_summary <- data.frame(
  check = c(
    "Original attachment total row count",
    "Final 15 attachment item rows",
    "Final 15 food-group count and order",
    "Effective Step_02_1_1 components (81 direct + final Bread roll)",
    "All attachment portion values match first distinct project portion metadata",
    "All direct item descriptions/groups match original dietary dictionary",
    "All source field encoding IDs are available",
    "All raw i0-i4 amount columns are available",
    "All original white-bread selector columns are available",
    "All 15 reconstructed group totals match saved Step_02_1_1 totals",
    "Frozen MAIN cohort/event counts match"
  ),
  result = c(
    ifelse(ATTACHMENT_TOTAL_ROWS == 206L, "PASS", "FAIL"),
    ifelse(nrow(item_map) == 85L, "PASS", "FAIL"),
    ifelse(identical(food_specs$prefix, EXPECTED_FINAL15), "PASS", "FAIL"),
    ifelse(nrow(effective_item_map) == 82L, "PASS", "FAIL"),
    ifelse(all(item_map$portion_metadata_match & item_map$portion_duplicate_values_consistent), "PASS", "FAIL"),
    ifelse(nrow(bad_direct_dictionary) == 0L, "PASS", "FAIL"),
    ifelse(all(item_map$field_encoding_present), "PASS", "FAIL"),
    ifelse(all(item_map$raw_columns_n == 5L), "PASS", "FAIL"),
    ifelse(nrow(selector_presence_summary) == 4L && all(selector_presence_summary$selector_columns_n == 5L), "PASS", "FAIL"),
    ifelse(all(group_reconstruction_summary$reconstruction_status == "PASS"), "PASS", "FAIL"),
    ifelse(all(cohort_check$counts_match), "PASS", "FAIL")
  ),
  stringsAsFactors = FALSE
)

# -----------------------------------------------------------------------------
# 11. Export audit tables and a concise run report
# -----------------------------------------------------------------------------

message("[8/10] Exporting Step_03_2_7 outputs ...")

write.csv(item_map,
          file.path(OUT_DIR, "01_final15_attachment_85_item_mapping_frozen.csv"),
          row.names = FALSE, na = "")
write.csv(mapping_validation,
          file.path(OUT_DIR, "02_attachment_85_item_mapping_and_metadata_validation.csv"),
          row.names = FALSE, na = "")
write.csv(item_level_summary,
          file.path(OUT_DIR, "03_final15_item_level_raw_response_summary.csv"),
          row.names = FALSE, na = "")
write.csv(selector_presence_summary,
          file.path(OUT_DIR, "03a_original_step02_bread_selector_dependency_audit.csv"),
          row.names = FALSE, na = "")
write.csv(pseudo_slot_audit,
          file.path(OUT_DIR, "04_refined_grains_final_step02_pseudo_slot_audit.csv"),
          row.names = FALSE, na = "")
write.csv(item_event_summary,
          file.path(OUT_DIR, "05_final15_item_level_response_status_event_summary.csv"),
          row.names = FALSE, na = "")
write.csv(group_reconstruction_summary,
          file.path(OUT_DIR, "06_final15_group_reconstruction_and_na_preserved_summary.csv"),
          row.names = FALSE, na = "")
write.csv(group_event_summary,
          file.path(OUT_DIR, "07_final15_group_na_preserved_status_event_summary.csv"),
          row.names = FALSE, na = "")
write.csv(group_sensitivity_summary,
          file.path(OUT_DIR, "08_final15_group_original_vs_na_preserved_sensitivity.csv"),
          row.names = FALSE, na = "")
write.csv(quintile_shift_summary,
          file.path(OUT_DIR, "09_final15_diagnostic_quintile_category_shift_full_food_data.csv"),
          row.names = FALSE, na = "")
write.csv(quintile_sample_summary,
          file.path(OUT_DIR, "10_final15_diagnostic_quintile_category_shift_by_cohort.csv"),
          row.names = FALSE, na = "")
write.csv(joint_complete_summary,
          file.path(OUT_DIR, "11_joint_15_component_na_preserved_cohort_event_summary.csv"),
          row.names = FALSE, na = "")
write.csv(participant_joint_count_summary,
          file.path(OUT_DIR, "12_joint_15_component_missing_count_distribution.csv"),
          row.names = FALSE, na = "")
write.csv(cohort_event_summary,
          file.path(OUT_DIR, "13_frozen_cohort_event_count_reconciliation.csv"),
          row.names = FALSE, na = "")
write.csv(qc_summary,
          file.path(OUT_DIR, "14_Step_03_2_7_qc_summary.csv"),
          row.names = FALSE, na = "")

report_lines <- c(
  "Step_03_2_7 final15 original-table item-level and portion audit V1.0",
  "====================================================================",
  paste0("Original attachment rows: ", ATTACHMENT_TOTAL_ROWS),
  paste0("Final-15 mapping rows: ", nrow(item_map)),
  paste0("Direct original Field ID rows: ", sum(item_map$item_type == "original_field")),
  paste0("White-bread pseudo rows in attachment: ", sum(item_map$item_type == "white_bread_pseudo")),
  paste0("Effective Step_02_1_1 score components: ", nrow(effective_item_map)),
  paste0("Raw dietary participants: ", nrow(raw_data)),
  paste0("Derived food-group participants: ", nrow(food_data)),
  paste0("Training N/events: ", nrow(train_data), "/", sum(train_data$depression_status == 1, na.rm = TRUE)),
  paste0("Test N/events: ", nrow(test_data), "/", sum(test_data$depression_status == 1, na.rm = TRUE)),
  paste0("Full eligible N/events: ", nrow(full_data), "/", sum(full_data$depression_status == 1, na.rm = TRUE)),
  paste0("15-group exact reconstruction mismatches: ", sum(group_reconstruction_summary$reconstruction_mismatch_n)),
  paste0("Joint 15-component NA-preserved complete N in Full: ", joint_complete_summary$strict_15_component_complete_n[joint_complete_summary$sample == "Full"]),
  "",
  "Interpretation constraints:",
  "- The original Step_02_1_1 score is reconstructed; no source score is modified.",
  "- Portion grams are used only for the original encoding_id==0 division rule; no frequency*portion multiplication is performed.",
  "- The NA-preserved scenario is diagnostic only and does not assert that all missing cells represent non-intake.",
  "- The final Step_02_1_1 refined-grains pseudo mapping retains only the Bread roll source p101160 selected by p20094 in the overwritten pw100950 slot.",
  "- Three other white-bread pseudo rows are retained in the attachment mapping audit but do not contribute to the final score after the sequential overwrite.",
  "- No Gate fields, p20082, extra food groups, beta-weight recalculation, or Cox refitting are used."
)
writeLines(report_lines, con = file.path(OUT_DIR, "15_Step_03_2_7_run_report.txt"), useBytes = TRUE)

# Console summaries use write.table to avoid print.default/na.print issues.
cat("\n============================================================\n")
cat("Step_03_2_7 final15 original-table item-level and portion audit completed\n")
cat("============================================================\n")
cat("Attachment rows: ", ATTACHMENT_TOTAL_ROWS, "\n", sep = "")
cat("Final-15 table rows: ", nrow(item_map), "\n", sep = "")
cat("Effective Step_02_1_1 components: ", nrow(effective_item_map), "\n", sep = "")
cat("Raw dietary N: ", nrow(raw_data), "\n", sep = "")
cat("Full eligible N/events: ", nrow(full_data), "/",
    sum(full_data$depression_status == 1, na.rm = TRUE), "\n", sep = "")
cat("Reconstruction mismatches: ",
    sum(group_reconstruction_summary$reconstruction_mismatch_n), "\n", sep = "")
cat("Output directory: ", normalizePath(OUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("\nQC summary:\n")
write_tsv_console(qc_summary)
cat("\nGroup reconstruction summary:\n")
write_tsv_console(group_reconstruction_summary %>%
                    select(food_group, effective_step02_components_n,
                           reconstruction_mismatch_n,
                           na_preserved_diagnostic_evaluable_n,
                           na_preserved_diagnostic_missing_n,
                           reconstruction_status))
cat("\nJoint 15-component diagnostic cohort:\n")
write_tsv_console(joint_complete_summary)
cat("\nREAD-ONLY AUDIT: original scores, quintiles, categories, cohorts, beta weights, and Cox models were not modified.\n")
cat("============================================================\n")
