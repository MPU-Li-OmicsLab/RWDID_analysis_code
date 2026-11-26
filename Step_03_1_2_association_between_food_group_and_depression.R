rm(list = ls())
## -------------------- Step 0 Loading Packages. --------------------
library(tidyverse)
library(survival)
library(survivalAnalysis)
library(ggsci)
library(cols4all) # 新的颜色包
library(table1)
library(survminer)
library(gtsummary)
library(jstable)
library(forestplot)
library(glue)
library(Hmisc)
# table 1
library(gtsummary)
library(forestplot)
library(EValue)

## -------------------- Step 1 Data prepare --------------------
### -------------------- Step 1.1 loading data --------------------
# food
load('./data/ukb_data_food_group.RData')
# prs
# load('./data/ukb_data_prs.RData')
# outcomes: diseases
load('./data/ukb_data_outcomes.RData')
# outcomes: cancers
load('./data/ukb_data_cancer_outcomes.RData')
# covariates
load("./data/ukb_data_covariates.RData")

### -------------------- Step 1.2 data combination --------------------
ukb_data <- ukb_data_food_group %>%
  # left_join(ukb_data_prs) %>%
  left_join(ukb_data_outcomes) %>%
  left_join(ukb_data_cancer_outcomes) %>%
  left_join(ukb_data_covariates)

colnames(ukb_data)

table(ukb_data$depression_status)

### -------------------- Step 1.3 缺失值处理和疾病状态生成 --------------------
# 查看缺失值情况
data.frame(colSums(is.na(ukb_data[, -1])))

#### -------------------- Step 1.3.1 删除协变量缺失值 --------------------
ukb_data <- ukb_data %>%
  # filter(!is.na(depression_prs)) %>%
  filter(!is.na(twnsend)) %>%
  filter(!is.na(career)) %>%
  filter(!is.na(smoking_status)) %>%
  filter(!is.na(drink_status)) %>%
  filter(!is.na(bmi)) %>%
  filter(!is.na(education_attainment)) %>%
  filter(!is.na(physical_activity_proup)) %>%
  filter(!is.na(sedentary_group)) %>%
  filter(!is.na(central_obesity)) %>%
  filter(!is.na(triglycerides)) %>%
  filter(!is.na(hdl_cholesterol)) %>%
  filter(!is.na(household_income)) %>%
  filter(!is.na(energy_intake))

#### -------------------- Step 1.3.2 协变量诊断衍生 --------------------
colnames(ukb_data)

# 整个随访时间出现的疾病状态
ukb_data %>% select(HF_status)
# accelerometry 90011	End time of wear时间前出现的疾病状态
ukb_data %>% select(HF_baseline_status)

# 所有的诊断时间都减去基线时间，即90011	End time of wear

# 协变量中的疾病状态生成
ukb_data <- ukb_data %>%
  mutate(
    t2diabetes_status_final = pmax(t2diabetes_baseline_status, t2diabetes_baseline_dx, na.rm = TRUE),
    all_stroke_status_final = pmax(all_stroke_baseline_status, all_stroke_baseline_dx, na.rm = TRUE),
    hypertension_status_final = pmax(hypertension_baseline_status, hypertension_baseline_dx, na.rm = TRUE),
    dyslipidemia_status_final = pmax(dyslipidemia_baseline_status, dyslipidemia_baseline_dx, na.rm = TRUE),
    AF_status_final = pmax(AF_baseline_status, AF_baseline_dx, na.rm = TRUE),
    HF_status_final = pmax(HF_baseline_status, HF_baseline_dx, na.rm = TRUE),
    MI_status_final = pmax(MI_baseline_status, MI_baseline_dx, na.rm = TRUE),
    all_cancer_status_final = pmax(all_cancer_baseline_status, all_cancer_baseline_dx, na.rm = TRUE),
    cvd_status_final = pmax(all_stroke_status_final, AF_status_final, HF_status_final, MI_status_final, na.rm = TRUE)
  )

# # 肿瘤状态的NA值替换为0
# ukb_data <- ukb_data %>%
#   mutate(
#     all_cancer_status_final = ifelse(is.na(all_cancer_status_final), 0, all_cancer_status_final)
#   )

ukb_data %>% count(all_cancer_status_final)
ukb_data %>% count(HF_status_final)

## -------------------- Step 2 Data filter --------------------
### -------------------- Step 2.1 lost to follow up --------------------
ukb_data %>% count(lost_follow_up_status)
ukb_data <- ukb_data %>% 
  filter(lost_follow_up_status == 0)

### -------------------- Step 2.2 基线状态过滤 --------------------
colnames(ukb_data %>% select(ends_with("_time")))
colnames(ukb_data %>% select(ends_with("_dx")))
colnames(ukb_data %>% select(ends_with("_meds")))


# list of diseases
events <- c(
  Cs(
    depression
  )
)


table(ukb_data$depression_status)

### -------------------- Step 2.3 depression基线ICD和自我报告状态过滤 --------------------

for (event in events) {
  assign(paste0("ukb_data_", event), ukb_data %>%
           filter(eval(parse(text = paste0(event, "_time > 0")))) %>%
           filter(eval(parse(text = paste0(event, "_baseline_dx != 1")))))
}



## -------------------- Step 2.4 70/30 split manifest --------------------
# Use the original MAIN frozen participant-level 70/30 manifest for this
# reference-specific analysis; never resample participants.
# The eligible cohort has already been defined above.
#
# The split is created once from participant IDs, without using food-outcome
# associations, P values, HRs, or model performance. The same manifest is
# then reused and strictly checked by both scripts.

SPLIT_SEED <- 20261103L
TRAIN_PROP <- 0.70
# Shared, previously frozen MAIN participant-level split (READ ONLY).
SPLIT_DIR <- "./results/Step_03/ukb_70_30_split"
SPLIT_MANIFEST_FILE <- file.path(SPLIT_DIR, "ukb_70_30_split_manifest.csv")
SPLIT_CREATE_IF_MISSING <- FALSE  # Re-sampling is prohibited.
SPLIT_SCRIPT_TAG <- "ref2"

# Keep this script's exports separate from MAIN and other references.
SPLIT_OUTPUT_DIR <- "./results/Step_03/Step_03_1_2/ukb_70_30_split"
dir.create(SPLIT_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Identify the participant ID column. The original script excludes the first
# column when checking missingness; if no standard ID name is found, that
# first column is used as a fallback and is subjected to strict uniqueness QC.
ID_CANDIDATES <- c(
  "eid", "f.eid", "participant_id", "participant.id",
  "participantid", "ukb_id", "ukb_eid", "id"
)
id_match <- match(ID_CANDIDATES, tolower(names(ukb_data_depression)))
id_match <- id_match[!is.na(id_match)]

if (length(id_match) > 0L) {
  ID_COL <- names(ukb_data_depression)[id_match[1]]
} else {
  ID_COL <- names(ukb_data_depression)[1]
  message(
    "WARNING: No standard participant ID column name was found. ",
    "Using the first column as ID: ", ID_COL,
    ". Please verify this is the unique UK Biobank participant identifier."
  )
}

id_values <- trimws(as.character(ukb_data_depression[[ID_COL]]))

if (anyNA(id_values) || any(id_values == "")) {
  stop("STOP: Missing/blank participant IDs detected before the 70/30 split.")
}
if (anyDuplicated(id_values) > 0L) {
  stop(
    "STOP: Participant IDs are not unique in the eligible depression cohort. ",
    "Resolve duplicated participant rows before splitting."
  )
}

eligible_ids <- sort(id_values, method = "radix")
n_eligible <- length(eligible_ids)
n_train_expected <- as.integer(round(TRAIN_PROP * n_eligible))
n_test_expected <- n_eligible - n_train_expected

if (n_train_expected < 1L || n_test_expected < 1L) {
  stop("STOP: The eligible cohort is too small for a 70/30 split.")
}

# This script reads the MAIN manifest only; FALSE above disables the
# alternative sampling branch if the frozen manifest is missing.
if (file.exists(SPLIT_MANIFEST_FILE)) {

  split_manifest <- read.csv(
    SPLIT_MANIFEST_FILE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = c(
      participant_id = "character",
      split = "character",
      id_column = "character",
      split_seed = "integer",
      training_fraction = "numeric"
    )
  )

} else {

  if (!SPLIT_CREATE_IF_MISSING) {
    stop(
      "STOP: Shared 70/30 split manifest was not found: ",
      SPLIT_MANIFEST_FILE,
      ". Run Step_03_1_1 (main script) first to create it."
    )
  }

  set.seed(SPLIT_SEED)
  training_ids_created <- sample(
    eligible_ids,
    size = n_train_expected,
    replace = FALSE
  )

  split_manifest <- data.frame(
    participant_id = eligible_ids,
    split = ifelse(
      eligible_ids %in% training_ids_created,
      "training",
      "test"
    ),
    id_column = ID_COL,
    split_seed = SPLIT_SEED,
    training_fraction = TRAIN_PROP,
    stringsAsFactors = FALSE
  )

  write.csv(
    split_manifest,
    file = SPLIT_MANIFEST_FILE,
    row.names = FALSE,
    na = ""
  )
}

# Strict manifest validation: any cohort mismatch stops the script.
required_manifest_cols <- c(
  "participant_id", "split", "id_column",
  "split_seed", "training_fraction"
)
if (!all(required_manifest_cols %in% names(split_manifest))) {
  stop("STOP: The shared split manifest has an unexpected structure.")
}
if (anyNA(split_manifest$participant_id) ||
    any(trimws(split_manifest$participant_id) == "")) {
  stop("STOP: Missing participant IDs in the shared split manifest.")
}
if (anyDuplicated(split_manifest$participant_id) > 0L) {
  stop("STOP: Duplicate participant IDs in the shared split manifest.")
}
if (!setequal(split_manifest$participant_id, eligible_ids)) {
  missing_from_manifest <- length(setdiff(eligible_ids, split_manifest$participant_id))
  extra_in_manifest <- length(setdiff(split_manifest$participant_id, eligible_ids))
  stop(
    "STOP: Current eligible cohort does not exactly match the shared manifest. ",
    "IDs missing from manifest = ", missing_from_manifest,
    "; extra IDs in manifest = ", extra_in_manifest,
    ". Do not proceed with inconsistent cohorts."
  )
}
if (anyNA(split_manifest$id_column) ||
    any(split_manifest$id_column != ID_COL)) {
  stop("STOP: Participant ID column differs between the two scripts.")
}
if (anyNA(split_manifest$split_seed) ||
    any(split_manifest$split_seed != SPLIT_SEED)) {
  stop("STOP: Split seed differs from the frozen shared manifest.")
}
if (anyNA(split_manifest$training_fraction) ||
    any(abs(split_manifest$training_fraction - TRAIN_PROP) > 1e-12)) {
  stop("STOP: Training fraction differs from the frozen shared manifest.")
}
if (!all(split_manifest$split %in% c("training", "test"))) {
  stop("STOP: The manifest contains invalid split labels.")
}
if (sum(split_manifest$split == "training") != n_train_expected ||
    sum(split_manifest$split == "test") != n_test_expected) {
  stop("STOP: Training/test counts in the manifest do not match the 70/30 rule.")
}

# Align the manifest to the current eligible cohort's sorted ID order.
split_manifest <- split_manifest[
  match(eligible_ids, split_manifest$participant_id),
  ,
  drop = FALSE
]

training_ids <- split_manifest$participant_id[
  split_manifest$split == "training"
]
test_ids <- split_manifest$participant_id[
  split_manifest$split == "test"
]

# Export QC copies of the shared participant IDs to the REF-specific folder.
write.csv(
  data.frame(participant_id = training_ids),
  file = file.path(SPLIT_OUTPUT_DIR, "ukb_70_30_training_ids.csv"),
  row.names = FALSE
)
write.csv(
  data.frame(participant_id = test_ids),
  file = file.path(SPLIT_OUTPUT_DIR, "ukb_70_30_test_ids.csv"),
  row.names = FALSE
)

message(
  "70/30 manifest validated. Eligible N = ", n_eligible,
  "; training N = ", length(training_ids),
  "; test N = ", length(test_ids),
  "; ID column = ", ID_COL,
  "; manifest = ", normalizePath(SPLIT_MANIFEST_FILE, mustWork = FALSE)
)

## -------------------- Step 3 factor转化 --------------------

### -------------------- Step 3.1 berries --------------------
ukb_data_depression %>% count(berries_group_range)
levels_berries <- {
  vals <- sort(unique(ukb_data_depression$berries_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(berries_group_range = factor(
    berries_group_range,
    levels = levels_berries,
    ordered = FALSE
  ))

### -------------------- Step 3.2 citrus_fruits --------------------
ukb_data_depression %>% count(citrus_fruits_group_range)
levels_citrus_fruits <- {
  vals <- sort(unique(ukb_data_depression$citrus_fruits_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(citrus_fruits_group_range = factor(
    citrus_fruits_group_range,
    levels = levels_citrus_fruits,
    ordered = FALSE
  ))

### -------------------- Step 3.3 other_fruits --------------------
ukb_data_depression %>% count(other_fruits_group_range)
levels_other_fruits <- {
  vals <- sort(unique(ukb_data_depression$other_fruits_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(other_fruits_group_range = factor(
    other_fruits_group_range,
    levels = levels_other_fruits,
    ordered = FALSE
  ))

### -------------------- Step 3.4 green_leafy_veg --------------------
ukb_data_depression %>% count(green_leafy_veg_group_range)
levels_green_leafy_veg <- {
  vals <- sort(unique(ukb_data_depression$green_leafy_veg_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(green_leafy_veg_group_range = factor(
    green_leafy_veg_group_range,
    levels = levels_green_leafy_veg,
    ordered = FALSE
  ))

### -------------------- Step 3.5 red_orange_veg --------------------
ukb_data_depression %>% count(red_orange_veg_group_range)
levels_red_orange_veg <- {
  vals <- sort(unique(ukb_data_depression$red_orange_veg_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(red_orange_veg_group_range = factor(
    red_orange_veg_group_range,
    levels = levels_red_orange_veg,
    ordered = FALSE
  ))

### -------------------- Step 3.6 other_veg --------------------
ukb_data_depression %>% count(other_veg_group_range)
levels_other_veg <- {
  vals <- sort(unique(ukb_data_depression$other_veg_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(other_veg_group_range = factor(
    other_veg_group_range,
    levels = levels_other_veg,
    ordered = FALSE
  ))

### -------------------- Step 3.7 potatoes --------------------
ukb_data_depression %>% count(potatoes_group_range)
levels_potatoes <- {
  vals <- sort(unique(ukb_data_depression$potatoes_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(potatoes_group_range = factor(
    potatoes_group_range,
    levels = levels_potatoes,
    ordered = FALSE
  ))

### -------------------- Step 3.8 refined_grains --------------------
ukb_data_depression %>% count(refined_grains_group_range)
levels_refined_grains <- {
  vals <- sort(unique(ukb_data_depression$refined_grains_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(refined_grains_group_range = factor(
    refined_grains_group_range,
    levels = levels_refined_grains,
    ordered = FALSE
  ))

### -------------------- Step 3.9 whole_grains --------------------
ukb_data_depression %>% count(whole_grains_group_range)
levels_whole_grains <- {
  vals <- sort(unique(ukb_data_depression$whole_grains_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(whole_grains_group_range = factor(
    whole_grains_group_range,
    levels = levels_whole_grains,
    ordered = FALSE
  ))

### -------------------- Step 3.10 legumes --------------------
ukb_data_depression %>% count(legumes_group_range)
levels_legumes <- {
  vals <- sort(unique(ukb_data_depression$legumes_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(legumes_group_range = factor(
    legumes_group_range,
    levels = levels_legumes,
    ordered = FALSE
  ))

### -------------------- Step 3.11 nuts --------------------
ukb_data_depression %>% count(nuts_group_range)
levels_nuts <- {
  vals <- sort(unique(ukb_data_depression$nuts_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(nuts_group_range = factor(
    nuts_group_range,
    levels = levels_nuts,
    ordered = FALSE
  ))

### -------------------- Step 3.12 eggs --------------------
ukb_data_depression %>% count(eggs_group_range)
levels_eggs <- {
  vals <- sort(unique(ukb_data_depression$eggs_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(eggs_group_range = factor(
    eggs_group_range,
    levels = levels_eggs,
    ordered = FALSE
  ))

### -------------------- Step 3.13 high_fat_dairy --------------------
ukb_data_depression %>% count(high_fat_dairy_group_range)
levels_high_fat_dairy <- {
  vals <- sort(unique(ukb_data_depression$high_fat_dairy_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(high_fat_dairy_group_range = factor(
    high_fat_dairy_group_range,
    levels = levels_high_fat_dairy,
    ordered = FALSE
  ))

### -------------------- Step 3.14 low_fat_dairy --------------------
ukb_data_depression %>% count(low_fat_dairy_group_range)
levels_low_fat_dairy <- {
  vals <- sort(unique(ukb_data_depression$low_fat_dairy_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(low_fat_dairy_group_range = factor(
    low_fat_dairy_group_range,
    levels = levels_low_fat_dairy,
    ordered = FALSE
  ))

### -------------------- Step 3.15 red_meats --------------------
ukb_data_depression %>% count(red_meats_group_range)
levels_red_meats <- {
  vals <- sort(unique(ukb_data_depression$red_meats_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(red_meats_group_range = factor(
    red_meats_group_range,
    levels = levels_red_meats,
    ordered = FALSE
  ))

### -------------------- Step 3.16 processed_meats --------------------
ukb_data_depression %>% count(processed_meats_group_range)
levels_processed_meats <- {
  vals <- sort(unique(ukb_data_depression$processed_meats_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(processed_meats_group_range = factor(
    processed_meats_group_range,
    levels = levels_processed_meats,
    ordered = FALSE
  ))

### -------------------- Step 3.17 poultry --------------------
ukb_data_depression %>% count(poultry_group_range)
levels_poultry <- {
  vals <- sort(unique(ukb_data_depression$poultry_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(poultry_group_range = factor(
    poultry_group_range,
    levels = levels_poultry,
    ordered = FALSE
  ))

### -------------------- Step 3.18 fish_seafood --------------------
ukb_data_depression %>% count(fish_seafood_group_range)
levels_fish_seafood <- {
  vals <- sort(unique(ukb_data_depression$fish_seafood_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(fish_seafood_group_range = factor(
    fish_seafood_group_range,
    levels = levels_fish_seafood,
    ordered = FALSE
  ))

### -------------------- Step 3.19 organ_meats --------------------
ukb_data_depression %>% count(organ_meats_group_range)
levels_organ_meats <- {
  vals <- sort(unique(ukb_data_depression$organ_meats_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(organ_meats_group_range = factor(
    organ_meats_group_range,
    levels = levels_organ_meats,
    ordered = FALSE
  ))

### -------------------- Step 3.20 butter --------------------
ukb_data_depression %>% count(butter_group_range)
levels_butter <- {
  vals <- sort(unique(ukb_data_depression$butter_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(butter_group_range = factor(
    butter_group_range,
    levels = levels_butter,
    ordered = FALSE
  ))

### -------------------- Step 3.21 margarine -------------------
ukb_data_depression %>% count(margarine_group_range)
levels_margarine <- {
  vals <- sort(unique(ukb_data_depression$margarine_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(margarine_group_range = factor(
    margarine_group_range,
    levels = levels_margarine,
    ordered = FALSE
  ))

### -------------------- Step 3.22 olive_oil -------------------
ukb_data_depression %>% count(olive_oil_group_range)
levels_olive_oil <- {
  vals <- sort(unique(ukb_data_depression$olive_oil_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(olive_oil_group_range = factor(
    olive_oil_group_range,
    levels = levels_olive_oil,
    ordered = FALSE
  ))

### -------------------- Step 3.23 other_oil -------------------
ukb_data_depression %>% count(other_oil_group_range)
levels_other_oil <- {
  vals <- sort(unique(ukb_data_depression$other_oil_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(other_oil_group_range = factor(
    other_oil_group_range,
    levels = levels_other_oil,
    ordered = FALSE
  ))

### -------------------- Step 3.24 beer -------------------
ukb_data_depression %>% count(beer_group_range)
levels_beer <- {
  vals <- sort(unique(ukb_data_depression$beer_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(beer_group_range = factor(
    beer_group_range,
    levels = levels_beer,
    ordered = FALSE
  ))


### -------------------- Step 3.25 coffee -------------------
ukb_data_depression %>% count(coffee_group_range)

levels_coffee <- {
  vals <- sort(unique(ukb_data_depression$coffee_group_range))
  c(vals[2], vals[-2])   # 这里是你的特殊顺序调整
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(coffee_group_range = factor(
    coffee_group_range,
    levels = levels_coffee,
    ordered = FALSE
  ))

### -------------------- Step 3.26 fruit_juices -------------------
ukb_data_depression %>% count(fruit_juices_group_range)
levels_fruit_juices <- {
  vals <- sort(unique(ukb_data_depression$fruit_juices_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(fruit_juices_group_range = factor(
    fruit_juices_group_range,
    levels = levels_fruit_juices,
    ordered = FALSE
  ))

### -------------------- Step 3.27 liquor -------------------
ukb_data_depression %>% count(liquor_group_range)
levels_liquor <- {
  vals <- sort(unique(ukb_data_depression$liquor_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(liquor_group_range = factor(
    liquor_group_range,
    levels = levels_liquor,
    ordered = FALSE
  ))

### -------------------- Step 3.28 sweetened_bev -------------------
ukb_data_depression %>% count(sweetened_bev_group_range)
levels_sweetened_bev <- {
  vals <- sort(unique(ukb_data_depression$sweetened_bev_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(sweetened_bev_group_range = factor(
    sweetened_bev_group_range,
    levels = levels_sweetened_bev,
    ordered = FALSE
  ))

### -------------------- Step 3.29 tea -------------------
ukb_data_depression %>% count(tea_group_range)
levels_tea <- {
  vals <- sort(unique(ukb_data_depression$tea_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(tea_group_range = factor(
    tea_group_range,
    levels = levels_tea,
    ordered = FALSE
  ))

### -------------------- Step 3.30 water -------------------
ukb_data_depression %>% count(water_group_range)
levels_water <- {
  vals <- sort(unique(ukb_data_depression$water_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(water_group_range = factor(
    water_group_range,
    levels = levels_water,
    ordered = FALSE
  ))

### -------------------- Step 3.31 wine -------------------
ukb_data_depression %>% count(wine_group_range)
levels_wine <- {
  vals <- sort(unique(ukb_data_depression$wine_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(wine_group_range = factor(
    wine_group_range,
    levels = levels_wine,
    ordered = FALSE
  ))

### -------------------- Step 3.32 pizza -------------------
ukb_data_depression %>% count(pizza_group_range)
levels_pizza <- {
  vals <- sort(unique(ukb_data_depression$pizza_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(pizza_group_range = factor(
    pizza_group_range,
    levels = levels_pizza,
    ordered = FALSE
  ))

### -------------------- Step 3.33 snacks_pastries -------------------
ukb_data_depression %>% count(snacks_pastries_group_range)
levels_snacks_pastries <- {
  vals <- sort(unique(ukb_data_depression$snacks_pastries_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(snacks_pastries_group_range = factor(
    snacks_pastries_group_range,
    levels = levels_snacks_pastries,
    ordered = FALSE
  ))

### -------------------- Step 3.34 fried_fast_foods -------------------
ukb_data_depression %>% count(fried_fast_foods_group_range)
levels_fried_fast_foods <- {
  vals <- sort(unique(ukb_data_depression$fried_fast_foods_group_range))
  c(vals[2], vals[-2])
}

ukb_data_depression <- ukb_data_depression %>%
  mutate(fried_fast_foods_group_range = factor(
    fried_fast_foods_group_range,
    levels = levels_fried_fast_foods,
    ordered = FALSE
  ))



## -------------------- Step 3.35 Apply the shared 70/30 split --------------------
# Step 3 factor conversion above only formats exposure categories and does not
# use depression associations or outcome-derived selection. It is retained on
# the full eligible cohort to preserve the original category/reference coding.
# All outcome-associated food-group models begin in Step 4 and will use TRAINING
# only, because the existing model calls below continue to use
# ukb_data_depression as their data object.

SCRIPT_SPLIT_DIR <- file.path(SPLIT_OUTPUT_DIR, SPLIT_SCRIPT_TAG)
dir.create(SCRIPT_SPLIT_DIR, recursive = TRUE, showWarnings = FALSE)

ukb_data_depression_full <- ukb_data_depression

id_values_factorized <- trimws(
  as.character(ukb_data_depression_full[[ID_COL]])
)

if (anyNA(id_values_factorized) ||
    any(id_values_factorized == "") ||
    anyDuplicated(id_values_factorized) > 0L) {
  stop("STOP: Participant ID QC failed after Step 3 factor conversion.")
}

split_lookup <- setNames(
  split_manifest$split,
  split_manifest$participant_id
)

ukb_data_depression_full$analysis_split <- unname(
  split_lookup[id_values_factorized]
)

if (anyNA(ukb_data_depression_full$analysis_split)) {
  stop("STOP: Some eligible participants could not be assigned to training/test.")
}

ukb_data_depression_train <- ukb_data_depression_full %>%
  filter(analysis_split == "training")

ukb_data_depression_test <- ukb_data_depression_full %>%
  filter(analysis_split == "test")

# Verify exact ID identity against the shared manifest.
train_ids_observed <- sort(
  as.character(ukb_data_depression_train[[ID_COL]]),
  method = "radix"
)
test_ids_observed <- sort(
  as.character(ukb_data_depression_test[[ID_COL]]),
  method = "radix"
)

if (!identical(train_ids_observed, sort(training_ids, method = "radix"))) {
  stop("STOP: Training participant IDs do not match the shared manifest.")
}
if (!identical(test_ids_observed, sort(test_ids, method = "radix"))) {
  stop("STOP: Test participant IDs do not match the shared manifest.")
}
if (length(intersect(train_ids_observed, test_ids_observed)) != 0L) {
  stop("STOP: Participant overlap detected between training and test sets.")
}
if (!identical(
  sort(c(train_ids_observed, test_ids_observed), method = "radix"),
  eligible_ids
)) {
  stop("STOP: Training/test union does not reconstruct the eligible cohort.")
}

summarise_depression_split <- function(dat, split_label) {
  tibble(
    split = split_label,
    participants = nrow(dat),
    depression_events = sum(dat$depression_status == 1, na.rm = TRUE),
    non_events = sum(dat$depression_status == 0, na.rm = TRUE),
    missing_depression_status = sum(is.na(dat$depression_status))
  )
}

split_cohort_summary <- bind_rows(
  summarise_depression_split(ukb_data_depression_full, "full_cohort"),
  summarise_depression_split(ukb_data_depression_train, "training"),
  summarise_depression_split(ukb_data_depression_test, "test")
) %>%
  mutate(
    event_percent = ifelse(
      participants > 0,
      100 * depression_events / participants,
      NA_real_
    )
  )

write.csv(
  split_cohort_summary,
  file = file.path(SPLIT_OUTPUT_DIR, "ukb_70_30_split_cohort_summary.csv"),
  row.names = FALSE
)

# Save reference-specific factorized datasets in the REF-specific output
# directory. Participant allocation is inherited from the shared MAIN
# manifest; food factor coding remains unchanged for this script.
saveRDS(
  ukb_data_depression_train,
  file = file.path(SCRIPT_SPLIT_DIR, "ukb_depression_training_cohort.rds")
)
saveRDS(
  ukb_data_depression_test,
  file = file.path(SCRIPT_SPLIT_DIR, "ukb_depression_test_cohort.rds")
)

manifest_md5 <- unname(tools::md5sum(SPLIT_MANIFEST_FILE))

split_run_qc <- data.frame(
  script_tag = SPLIT_SCRIPT_TAG,
  id_column = ID_COL,
  split_seed = SPLIT_SEED,
  training_fraction = TRAIN_PROP,
  eligible_n = nrow(ukb_data_depression_full),
  training_n = nrow(ukb_data_depression_train),
  test_n = nrow(ukb_data_depression_test),
  eligible_events = sum(
    ukb_data_depression_full$depression_status == 1,
    na.rm = TRUE
  ),
  training_events = sum(
    ukb_data_depression_train$depression_status == 1,
    na.rm = TRUE
  ),
  test_events = sum(
    ukb_data_depression_test$depression_status == 1,
    na.rm = TRUE
  ),
  train_ids_match_manifest = TRUE,
  test_ids_match_manifest = TRUE,
  train_test_overlap_n = 0L,
  manifest_md5 = manifest_md5,
  stringsAsFactors = FALSE
)

write.csv(
  split_run_qc,
  file = file.path(SCRIPT_SPLIT_DIR, "split_run_qc.csv"),
  row.names = FALSE
)

cat("\n===== 70/30 SPLIT QC =====\n")
print(split_cohort_summary)
print(split_run_qc)

# CRITICAL: preserve all original Step 4/5 model calls and route them to the
# training set simply by replacing this working object. The test set remains
# available as ukb_data_depression_test and is saved for later frozen-score
# internal validation; it is NOT used for food-group screening in this script.
ukb_data_depression <- ukb_data_depression_train

## -------------------- Step 4 food group Model 1 --------------------
paste(colnames(ukb_data), collapse = " + ")

### -------------------- Step 4.0 模型定义与函数封装 --------------------

# Model 1 adjusted for age_food + sex + ethnicity + education_attainment + twnsend + career + smoking_status + drink_status + bmi_group + physical_activity_proup + sedentary_group + household_income + energy_intake

run_food_analysis_model1 <- function(data, var, var_num, group_name, ref_level, levels_order, variable_name, model_name = "model1") {
  
  # 构造公式
  base_covariates <- "age_food + sex + ethnicity + education_attainment + twnsend + career + smoking_status + drink_status + bmi_group + physical_activity_proup + sedentary_group + household_income + energy_intake"
  formula_str <- paste0("Surv(depression_time, depression_status) ~ ", var, " + ", base_covariates)
  formula_trend_str <- paste0("Surv(depression_time, depression_status) ~ as.numeric(", var_num, ") + ", base_covariates)
  
  # 拟合模型
  model <- coxph(as.formula(formula_str), data = data)
  model_trend <- coxph(as.formula(formula_trend_str), data = data)
  
  # 从 summary 中筛选出分组变量行
  coef_df <- summary(model)$coef
  conf_df <- summary(model)$conf.int
  rows_to_keep <- grepl(paste0("^", var), rownames(coef_df))
  
  # 导出主模型结果
  model_result <- as.data.frame(exp(coef_df[rows_to_keep, 1])) %>%
    bind_cols(as.data.frame(conf_df[rows_to_keep, 3:4])) %>%
    bind_cols(as.data.frame(coef_df[rows_to_keep, 5])) %>%
    rename(hazard_ratio = 1, ci_low = 2, ci_high = 3, p_value = 4) %>%
    mutate(
      hazard_ratio1 = formatC(hazard_ratio, format = "f", digits = 2),
      ci_low1       = formatC(ci_low, format = "f", digits = 2),
      ci_high1      = formatC(ci_high, format = "f", digits = 2),
      p_value       = ifelse(p_value < 0.001, "< 0.001", formatC(p_value, format = "f", digits = 3)),
      hr_ci         = paste0(hazard_ratio1, " (", ci_low1, ", ", ci_high1, ")")
    ) %>%
    rownames_to_column(var = "variable") %>%
    mutate(model = model_name, group = group_name) %>%
    select(variable, model, group, hr_ci, p_value, hazard_ratio, ci_low, ci_high)
  
  # p for trend
  p_trend <- summary(model_trend)$coef[1, 5]
  p_trend <- ifelse(p_trend < 0.001, "< 0.001", formatC(p_trend, format = "f", digits = 3))
  
  trend_result <- tibble(
    variable = "P for trend",
    model = model_name,
    group = group_name,
    hr_ci = NA_character_,
    p_value = p_trend,
    hazard_ratio = NA_real_,
    ci_low = NA_real_,
    ci_high = NA_real_
  )
  
  # Events/Total
  count_df <- data %>%
    group_by(.data[[var]]) %>%
    summarise(
      total  = n(),
      events = sum(depression_status == 1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      total_fmt  = formatC(total, format = "d", big.mark = ","),
      events_fmt = formatC(events, format = "d", big.mark = ","),
      Events_Total = paste0(events_fmt, "/", total_fmt)
    ) %>%
    rename(variable = !!var)
  
  # 合并整理
  final_result <- model_result %>%
    mutate(variable = str_remove(variable, paste0("^", var))) %>%
    bind_rows(
      tibble(
        variable = ref_level,
        model = model_name,
        group = group_name,
        hr_ci = "Ref.",
        p_value = "Ref.",
        hazard_ratio = 1,
        ci_low = 1,
        ci_high = 1
      )
    ) %>%
    mutate(variable = factor(variable, levels = levels_order)) %>%
    arrange(variable) %>%
    bind_rows(trend_result) %>%
    left_join(count_df, by = "variable") %>%
    select(group, model, variable, Events_Total, hr_ci, p_value, hazard_ratio, ci_low, ci_high)
  
  return(final_result)
}

run_food_analysis_two_level_model1 <- function(data, var, var_num, group_name, ref_level, levels_order, variable_name, model_name = "model1") {
  
  # 构造公式
  base_covariates <- "age_food + sex + ethnicity + education_attainment + twnsend + career + smoking_status + drink_status + bmi_group + physical_activity_proup + sedentary_group + household_income + energy_intake"
  formula_str <- paste0("Surv(depression_time, depression_status) ~ ", var, " + ", base_covariates)
  formula_trend_str <- paste0("Surv(depression_time, depression_status) ~ as.numeric(", var_num, ") + ", base_covariates)
  
  # 拟合模型
  model <- coxph(as.formula(formula_str), data = data)
  model_trend <- coxph(as.formula(formula_trend_str), data = data)
  
  # 从 summary 中筛选出分组变量行
  coef_df <- summary(model)$coef
  conf_df <- summary(model)$conf.int
  rows_to_keep <- grepl(paste0("^", var), rownames(coef_df))
  
  # 导出主模型结果
  model_result <- t(as.data.frame(exp(coef_df[rows_to_keep, 1]))) %>%
    bind_cols(t(as.data.frame(conf_df[rows_to_keep, 3:4]))) %>%
    bind_cols(as.data.frame(coef_df[rows_to_keep, 5])) %>%
    rename(hazard_ratio = 1, ci_low = 2, ci_high = 3, p_value = 4) %>%
    mutate(
      hazard_ratio1 = formatC(hazard_ratio, format = "f", digits = 2),
      ci_low1       = formatC(ci_low, format = "f", digits = 2),
      ci_high1      = formatC(ci_high, format = "f", digits = 2),
      p_value       = ifelse(p_value < 0.001, "< 0.001", formatC(p_value, format = "f", digits = 3)),
      hr_ci         = paste0(hazard_ratio1, " (", ci_low1, ", ", ci_high1, ")")
    ) %>%
    mutate(variable = variable_name, model = model_name, group = group_name) %>%
    select(variable, model, group, hr_ci, p_value, hazard_ratio, ci_low, ci_high)
  
  # p for trend
  p_trend <- summary(model_trend)$coef[1, 5]
  p_trend <- ifelse(p_trend < 0.001, "< 0.001", formatC(p_trend, format = "f", digits = 3))
  
  trend_result <- tibble(
    variable = "P for trend",
    model = model_name,
    group = group_name,
    hr_ci = NA_character_,
    p_value = p_trend,
    hazard_ratio = NA_real_,
    ci_low = NA_real_,
    ci_high = NA_real_
  )
  
  # Events/Total
  count_df <- data %>%
    group_by(.data[[var]]) %>%
    summarise(
      total  = n(),
      events = sum(depression_status == 1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      total_fmt  = formatC(total, format = "d", big.mark = ","),
      events_fmt = formatC(events, format = "d", big.mark = ","),
      Events_Total = paste0(events_fmt, "/", total_fmt)
    ) %>%
    rename(variable = !!var)
  
  # 合并整理
  final_result <- model_result %>%
    mutate(variable = str_remove(variable, paste0("^", var))) %>%
    bind_rows(
      tibble(
        variable = ref_level,
        model = model_name,
        group = group_name,
        hr_ci = "Ref.",
        p_value = "Ref.",
        hazard_ratio = 1,
        ci_low = 1,
        ci_high = 1
      )
    ) %>%
    mutate(variable = factor(variable, levels = levels_order)) %>%
    arrange(variable) %>%
    bind_rows(trend_result) %>%
    left_join(count_df, by = "variable") %>%
    select(group, model, variable, Events_Total, hr_ci, p_value, hazard_ratio, ci_low, ci_high)
  
  return(final_result)
}

### -------------------- Step 4.1 berries --------------------
levels_berries_ordered <- {
  vals <- levels_berries
  c(vals[2], vals[-2])
}


berries_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "berries_group_range",
  var_num = "berries_group_range_num",
  group_name = "Berries",
  ref_level = levels_berries_ordered[2],
  levels_order = levels_berries_ordered,
  model_name = "model1"
)

berries_model1_result

### -------------------- Step 4.2 citrus_fruits --------------------
levels_citrus_fruits_ordered <- {
  vals <- levels_citrus_fruits
  c(vals[2], vals[-2])
}

citrus_fruits_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "citrus_fruits_group_range",
  var_num = "citrus_fruits_group_range_num",
  group_name = "Citrus fruits",
  ref_level = levels_citrus_fruits_ordered[2],
  levels_order = levels_citrus_fruits_ordered,
  model_name = "model1"
)

### -------------------- Step 4.3 other_fruits --------------------
levels_other_fruits_ordered <- {
  vals <- levels_other_fruits
  c(vals[2], vals[-2])
}

other_fruits_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "other_fruits_group_range",
  var_num = "other_fruits_group_range_num",
  group_name = "Other fruits",
  ref_level = levels_other_fruits_ordered[2],
  levels_order = levels_other_fruits_ordered,
  model_name = "model1"
)

### -------------------- Step 4.4 green_leafy_veg --------------------
levels_green_leafy_veg_ordered <- {
  vals <- levels_green_leafy_veg
  c(vals[2], vals[-2])
}

green_leafy_veg_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "green_leafy_veg_group_range",
  var_num = "green_leafy_veg_group_range_num",
  group_name = "Green leafy vegetables",
  ref_level = levels_green_leafy_veg_ordered[2],
  levels_order = levels_green_leafy_veg_ordered,
  model_name = "model1"
)

### -------------------- Step 4.5 red_orange_veg --------------------
levels_red_orange_veg_ordered <- {
  vals <- levels_red_orange_veg
  c(vals[2], vals[-2])
}

red_orange_veg_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "red_orange_veg_group_range",
  var_num = "red_orange_veg_group_range_num",
  group_name = "Red/orange vegetables",
  ref_level = levels_red_orange_veg_ordered[2],
  levels_order = levels_red_orange_veg_ordered,
  model_name = "model1"
)

### -------------------- Step 4.6 other_veg --------------------
levels_other_veg_ordered <- {
  vals <- levels_other_veg
  c(vals[2], vals[-2])
}

other_veg_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "other_veg_group_range",
  var_num = "other_veg_group_range_num",
  group_name = "Other vegetables",
  ref_level = levels_other_veg_ordered[2],
  levels_order = levels_other_veg_ordered,
  model_name = "model1"
)

### -------------------- Step 4.7 potatoes --------------------
levels_potatoes_ordered <- {
  vals <- levels_potatoes
  c(vals[2], vals[-2])
}

potatoes_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "potatoes_group_range",
  var_num = "potatoes_group_range_num",
  group_name = "Potatoes",
  ref_level = levels_potatoes_ordered[2],
  levels_order = levels_potatoes_ordered,
  model_name = "model1"
)

### -------------------- Step 4.8 refined_grains --------------------
levels_refined_grains_ordered <- {
  vals <- levels_refined_grains
  c(vals[2], vals[-2])
}

refined_grains_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "refined_grains_group_range",
  var_num = "refined_grains_group_range_num",
  group_name = "Refined grains",
  ref_level = levels_refined_grains_ordered[2],
  levels_order = levels_refined_grains_ordered,
  model_name = "model1"
)

### -------------------- Step 4.9 whole_grains --------------------
levels_whole_grains_ordered <- {
  vals <- levels_whole_grains
  c(vals[2], vals[-2])
}

whole_grains_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "whole_grains_group_range",
  var_num = "whole_grains_group_range_num",
  group_name = "Whole grains",
  ref_level = levels_whole_grains_ordered[2],
  levels_order = levels_whole_grains_ordered,
  model_name = "model1"
)

### -------------------- Step 4.10 legumes --------------------
levels_legumes_ordered <- {
  vals <- levels_legumes
  c(vals[2], vals[-2])
}

legumes_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "legumes_group_range",
  var_num = "legumes_group_range_num",
  group_name = "Legumes",
  ref_level = levels_legumes_ordered[2],
  levels_order = levels_legumes_ordered,
  model_name = "model1"
)


### -------------------- Step 4.11 nuts --------------------
levels_nuts_ordered <- {
  vals <- levels_nuts
  c(vals[2], vals[-2])
}

nuts_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "nuts_group_range",
  var_num = "nuts_group_range_num",
  group_name = "Nuts",
  ref_level = levels_nuts_ordered[2],
  levels_order = levels_nuts_ordered,
  model_name = "model1"
)

### -------------------- Step 4.12 eggs --------------------
levels_eggs_ordered <- {
  vals <- levels_eggs
  c(vals[2], vals[-2])
}

eggs_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "eggs_group_range",
  var_num = "eggs_group_range_num",
  group_name = "Eggs",
  ref_level = levels_eggs_ordered[2],
  levels_order = levels_eggs_ordered,
  model_name = "model1"
)

### -------------------- Step 4.13 high_fat_dairy --------------------
levels_high_fat_dairy_ordered <- {
  vals <- levels_high_fat_dairy
  c(vals[2], vals[-2])
}

high_fat_dairy_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "high_fat_dairy_group_range",
  var_num = "high_fat_dairy_group_range_num",
  group_name = "High fat dairy",
  ref_level = levels_high_fat_dairy_ordered[2],
  levels_order = levels_high_fat_dairy_ordered,
  model_name = "model1"
)

### -------------------- Step 4.14 low_fat_dairy --------------------
levels_low_fat_dairy_ordered <- {
  vals <- levels_low_fat_dairy
  c(vals[2], vals[-2])
}

low_fat_dairy_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "low_fat_dairy_group_range",
  var_num = "low_fat_dairy_group_range_num",
  group_name = "Low fat dairy",
  ref_level = levels_low_fat_dairy_ordered[2],
  levels_order = levels_low_fat_dairy_ordered,
  model_name = "model1"
)

### -------------------- Step 4.15 red_meats --------------------
levels_red_meats_ordered <- {
  vals <- levels_red_meats
  c(vals[2], vals[-2])
}

red_meats_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "red_meats_group_range",
  var_num = "red_meats_group_range_num",
  group_name = "Red meats",
  ref_level = levels_red_meats_ordered[2],
  levels_order = levels_red_meats_ordered,
  model_name = "model1"
)

### -------------------- Step 4.16 processed_meats --------------------
levels_processed_meats_ordered <- {
  vals <- levels_processed_meats
  c(vals[2], vals[-2])
}

processed_meats_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "processed_meats_group_range",
  var_num = "processed_meats_group_range_num",
  group_name = "Processed meats",
  ref_level = levels_processed_meats_ordered[2],
  levels_order = levels_processed_meats_ordered,
  model_name = "model1"
)

### -------------------- Step 4.17 poultry --------------------
levels_poultry_ordered <- {
  vals <- levels_poultry
  c(vals[2], vals[-2])
}

poultry_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "poultry_group_range",
  var_num = "poultry_group_range_num",
  group_name = "Poultry",
  ref_level = levels_poultry_ordered[2],
  levels_order = levels_poultry_ordered,
  model_name = "model1"
)

### -------------------- Step 4.18 fish_seafood --------------------
levels_fish_seafood_ordered <- {
  vals <- levels_fish_seafood
  c(vals[2], vals[-2])
}

fish_seafood_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "fish_seafood_group_range",
  var_num = "fish_seafood_group_range_num",
  group_name = "Fish and seafood",
  ref_level = levels_fish_seafood_ordered[2],
  levels_order = levels_fish_seafood_ordered,
  model_name = "model1"
)

### -------------------- Step 4.19 organ_meats --------------------
levels_organ_meats_ordered <- {
  vals <- levels_organ_meats
  c(vals[2], vals[-2])
}

organ_meats_model1_result <- run_food_analysis_two_level_model1(
  data = ukb_data_depression,
  var = "organ_meats_group_range",
  var_num = "organ_meats_group_range_num",
  group_name = "Organ meats",
  ref_level = levels_organ_meats_ordered[2],
  variable_name = levels_organ_meats_ordered[1],
  levels_order = levels_organ_meats_ordered,
  model_name = "model1"
)

### -------------------- Step 4.20 butter --------------------
levels_butter_ordered <- {
  vals <- levels_butter
  c(vals[2], vals[-2])
}

butter_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "butter_group_range",
  var_num = "butter_group_range_num",
  group_name = "Butter",
  ref_level = levels_butter_ordered[2],
  levels_order = levels_butter_ordered,
  model_name = "model1"
)


### -------------------- Step 4.21 margarine --------------------
levels_margarine_ordered <- {
  vals <- levels_margarine
  c(vals[2], vals[-2])
}

margarine_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "margarine_group_range",
  var_num = "margarine_group_range_num",
  group_name = "Margarine",
  ref_level = levels_margarine_ordered[2],
  levels_order = levels_margarine_ordered,
  model_name = "model1"
)

### -------------------- Step 4.22 olive_oil --------------------
levels_olive_oil_ordered <- {
  vals <- levels_olive_oil
  c(vals[2], vals[-2])
}

olive_oil_model1_result <- run_food_analysis_two_level_model1(
  data = ukb_data_depression,
  var = "olive_oil_group_range",
  var_num = "olive_oil_group_range_num",
  group_name = "Olive oil",
  ref_level = levels_olive_oil_ordered[2],
  variable_name = levels_olive_oil_ordered[1],
  levels_order = levels_olive_oil_ordered,
  model_name = "model1"
)

### -------------------- Step 4.23 other_oil --------------------
levels_other_oil_ordered <- {
  vals <- levels_other_oil
  c(vals[2], vals[-2])
}

other_oil_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "other_oil_group_range",
  var_num = "other_oil_group_range_num",
  group_name = "Other oil",
  ref_level = levels_other_oil_ordered[2],
  levels_order = levels_other_oil_ordered,
  model_name = "model1"
)

### -------------------- Step 4.24 beer --------------------
levels_beer_ordered <- {
  vals <- levels_beer
  c(vals[2], vals[-2])
}

beer_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "beer_group_range",
  var_num = "beer_group_range_num",
  group_name = "Beer",
  ref_level = levels_beer_ordered[2],
  levels_order = levels_beer_ordered,
  model_name = "model1"
)

### -------------------- Step 4.25 coffee --------------------
levels_coffee_ordered <- {
  vals <- levels_coffee
  c(vals[2], vals[-2])
}

coffee_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "coffee_group_range",
  var_num = "coffee_group_range_num",
  group_name = "Coffee",
  ref_level = levels_coffee_ordered[2],
  levels_order = levels_coffee_ordered,
  model_name = "model1"
)

### -------------------- Step 4.26 fruit_juices --------------------
levels_fruit_juices_ordered <- {
  vals <- levels_fruit_juices
  c(vals[2], vals[-2])
}

fruit_juices_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "fruit_juices_group_range",
  var_num = "fruit_juices_group_range_num",
  group_name = "Fruit juices",
  ref_level = levels_fruit_juices_ordered[2],
  levels_order = levels_fruit_juices_ordered,
  model_name = "model1"
)

### -------------------- Step 4.27 liquor --------------------
levels_liquor_ordered <- {
  vals <- levels_liquor
  c(vals[2], vals[-2])
}

liquor_model1_result <- run_food_analysis_two_level_model1(
  data = ukb_data_depression,
  var = "liquor_group_range",
  var_num = "liquor_group_range_num",
  group_name = "Liquor",
  ref_level = levels_liquor_ordered[2],
  variable_name = levels_liquor_ordered[1],
  levels_order = levels_liquor_ordered,
  model_name = "model1"
)

### -------------------- Step 4.28 sweetened_bev --------------------
levels_sweetened_bev_ordered <- {
  vals <- levels_sweetened_bev
  c(vals[2], vals[-2])
}

sweetened_bev_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "sweetened_bev_group_range",
  var_num = "sweetened_bev_group_range_num",
  group_name = "Sweetened beverages",
  ref_level = levels_sweetened_bev_ordered[2],
  levels_order = levels_sweetened_bev_ordered,
  model_name = "model1"
)

### -------------------- Step 4.29 tea --------------------
levels_tea_ordered <- {
  vals <- levels_tea
  c(vals[2], vals[-2])
}

tea_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "tea_group_range",
  var_num = "tea_group_range_num",
  group_name = "Tea",
  ref_level = levels_tea_ordered[2],
  levels_order = levels_tea_ordered,
  model_name = "model1"
)

### -------------------- Step 4.30 water --------------------
levels_water_ordered <- {
  vals <- levels_water
  c(vals[2], vals[-2])
}

water_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "water_group_range",
  var_num = "water_group_range_num",
  group_name = "Water",
  ref_level = levels_water_ordered[2],
  levels_order = levels_water_ordered,
  model_name = "model1"
)

### -------------------- Step 4.31 wine --------------------
levels_wine_ordered <- {
  vals <- levels_wine
  c(vals[2], vals[-2])
}

wine_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "wine_group_range",
  var_num = "wine_group_range_num",
  group_name = "Wine",
  ref_level = levels_wine_ordered[2],
  levels_order = levels_wine_ordered,
  model_name = "model1"
)

### -------------------- Step 4.32 pizza --------------------
levels_pizza_ordered <- {
  vals <- levels_pizza
  c(vals[2], vals[-2])
}

pizza_model1_result <- run_food_analysis_two_level_model1(
  data = ukb_data_depression,
  var = "pizza_group_range",
  var_num = "pizza_group_range_num",
  group_name = "Pizza",
  ref_level = levels_pizza_ordered[2],
  variable_name = levels_pizza_ordered[1],
  levels_order = levels_pizza_ordered,
  model_name = "model1"
)


### -------------------- Step 4.33 snacks_pastries --------------------
levels_snacks_pastries_ordered <- {
  vals <- levels_snacks_pastries
  c(vals[2], vals[-2])
}

snacks_pastries_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "snacks_pastries_group_range",
  var_num = "snacks_pastries_group_range_num",
  group_name = "Snacks and pastries",
  ref_level = levels_snacks_pastries_ordered[2],
  levels_order = levels_snacks_pastries_ordered,
  model_name = "model1"
)

### -------------------- Step 4.34 fried_fast_foods --------------------
levels_fried_fast_foods_ordered <- {
  vals <- levels_fried_fast_foods
  c(vals[2], vals[-2])
}

fried_fast_foods_model1_result <- run_food_analysis_model1(
  data = ukb_data_depression,
  var = "fried_fast_foods_group_range",
  var_num = "fried_fast_foods_group_range_num",
  group_name = "Fried and fast foods",
  ref_level = levels_fried_fast_foods_ordered[2],
  levels_order = levels_fried_fast_foods_ordered,
  model_name = "model1"
)

### -------------------- Step 4.35 results combination --------------------
model1_final_result <- bind_rows(
  berries_model1_result,
  citrus_fruits_model1_result,
  other_fruits_model1_result,
  green_leafy_veg_model1_result,
  red_orange_veg_model1_result,
  other_veg_model1_result,
  potatoes_model1_result,
  refined_grains_model1_result,
  whole_grains_model1_result,
  legumes_model1_result,
  nuts_model1_result,
  eggs_model1_result,
  high_fat_dairy_model1_result,
  low_fat_dairy_model1_result,
  red_meats_model1_result,
  processed_meats_model1_result,
  poultry_model1_result,
  fish_seafood_model1_result,
  organ_meats_model1_result,
  butter_model1_result,
  margarine_model1_result,
  olive_oil_model1_result,
  other_oil_model1_result,
  beer_model1_result,
  coffee_model1_result,
  fruit_juices_model1_result,
  liquor_model1_result,
  sweetened_bev_model1_result,
  tea_model1_result,
  water_model1_result,
  wine_model1_result,
  pizza_model1_result,
  snacks_pastries_model1_result,
  fried_fast_foods_model1_result
)  %>%
  # 仅保留食物的第一行
  mutate(group = if_else(duplicated(group), NA_character_, group))


## -------------------- Step 5 food group Model 2 --------------------
paste(colnames(ukb_data), collapse = " + ")

### -------------------- Step 5.0 模型定义与函数封装 --------------------
# Model 2 adjusted for age_food + sex + ethnicity + education_attainment + twnsend + career + smoking_status + drink_status + bmi_group + physical_activity_proup + sedentary_group + household_income + energy_intake + central_obesity + triglycerides + hdl_cholesterol + t2diabetes_status_final + hypertension_status_final + dyslipidemia_status_final + cvd_status_final + all_cancer_status_final



run_food_analysis_model2 <- function(data, var, var_num, group_name, ref_level, levels_order, variable_name, model_name = "model2") {
  
  # 构造公式
  base_covariates <- "age_food + sex + ethnicity + education_attainment + twnsend + career + smoking_status + drink_status + bmi_group + physical_activity_proup + sedentary_group + household_income + energy_intake + central_obesity + triglycerides + hdl_cholesterol + t2diabetes_status_final + hypertension_status_final + dyslipidemia_status_final + cvd_status_final + all_cancer_status_final"
  formula_str <- paste0("Surv(depression_time, depression_status) ~ ", var, " + ", base_covariates)
  formula_trend_str <- paste0("Surv(depression_time, depression_status) ~ as.numeric(", var_num, ") + ", base_covariates)
  
  # 拟合模型
  model <- coxph(as.formula(formula_str), data = data)
  model_trend <- coxph(as.formula(formula_trend_str), data = data)
  
  # 从 summary 中筛选出分组变量行
  coef_df <- summary(model)$coef
  conf_df <- summary(model)$conf.int
  rows_to_keep <- grepl(paste0("^", var), rownames(coef_df))
  
  # 导出主模型结果
  model_result <- as.data.frame(exp(coef_df[rows_to_keep, 1])) %>%
    bind_cols(as.data.frame(conf_df[rows_to_keep, 3:4])) %>%
    bind_cols(as.data.frame(coef_df[rows_to_keep, 5])) %>%
    rename(hazard_ratio = 1, ci_low = 2, ci_high = 3, p_value = 4) %>%
    mutate(
      hazard_ratio1 = formatC(hazard_ratio, format = "f", digits = 2),
      ci_low1       = formatC(ci_low, format = "f", digits = 2),
      ci_high1      = formatC(ci_high, format = "f", digits = 2),
      p_value       = ifelse(p_value < 0.001, "< 0.001", formatC(p_value, format = "f", digits = 3)),
      hr_ci         = paste0(hazard_ratio1, " (", ci_low1, ", ", ci_high1, ")")
    ) %>%
    rownames_to_column(var = "variable") %>%
    mutate(model = model_name, group = group_name) %>%
    select(variable, model, group, hr_ci, p_value, hazard_ratio, ci_low, ci_high)
  
  # p for trend
  p_trend <- summary(model_trend)$coef[1, 5]
  p_trend <- ifelse(p_trend < 0.001, "< 0.001", formatC(p_trend, format = "f", digits = 3))
  
  trend_result <- tibble(
    variable = "P for trend",
    model = model_name,
    group = group_name,
    hr_ci = NA_character_,
    p_value = p_trend,
    hazard_ratio = NA_real_,
    ci_low = NA_real_,
    ci_high = NA_real_
  )
  
  # Events/Total
  count_df <- data %>%
    group_by(.data[[var]]) %>%
    summarise(
      total  = n(),
      events = sum(depression_status == 1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      total_fmt  = formatC(total, format = "d", big.mark = ","),
      events_fmt = formatC(events, format = "d", big.mark = ","),
      Events_Total = paste0(events_fmt, "/", total_fmt)
    ) %>%
    rename(variable = !!var)
  
  # 合并整理
  final_result <- model_result %>%
    mutate(variable = str_remove(variable, paste0("^", var))) %>%
    bind_rows(
      tibble(
        variable = ref_level,
        model = model_name,
        group = group_name,
        hr_ci = "Ref.",
        p_value = "Ref.",
        hazard_ratio = 1,
        ci_low = 1,
        ci_high = 1
      )
    ) %>%
    mutate(variable = factor(variable, levels = levels_order)) %>%
    arrange(variable) %>%
    bind_rows(trend_result) %>%
    left_join(count_df, by = "variable") %>%
    select(group, model, variable, Events_Total, hr_ci, p_value, hazard_ratio, ci_low, ci_high)
  
  return(final_result)
}

run_food_analysis_two_level_model2 <- function(data, var, var_num, group_name, ref_level, levels_order, variable_name, model_name = "model2") {
  
  # 构造公式
  base_covariates <- "age_food + sex + ethnicity + education_attainment + twnsend + career + smoking_status + drink_status + bmi_group + physical_activity_proup + sedentary_group + household_income + energy_intake + central_obesity + triglycerides + hdl_cholesterol + t2diabetes_status_final + hypertension_status_final + dyslipidemia_status_final + cvd_status_final + all_cancer_status_final"
  formula_str <- paste0("Surv(depression_time, depression_status) ~ ", var, " + ", base_covariates)
  formula_trend_str <- paste0("Surv(depression_time, depression_status) ~ as.numeric(", var_num, ") + ", base_covariates)
  
  # 拟合模型
  model <- coxph(as.formula(formula_str), data = data)
  model_trend <- coxph(as.formula(formula_trend_str), data = data)
  
  # 从 summary 中筛选出分组变量行
  coef_df <- summary(model)$coef
  conf_df <- summary(model)$conf.int
  rows_to_keep <- grepl(paste0("^", var), rownames(coef_df))
  
  # 导出主模型结果
  model_result <- t(as.data.frame(exp(coef_df[rows_to_keep, 1]))) %>%
    bind_cols(t(as.data.frame(conf_df[rows_to_keep, 3:4]))) %>%
    bind_cols(as.data.frame(coef_df[rows_to_keep, 5])) %>%
    rename(hazard_ratio = 1, ci_low = 2, ci_high = 3, p_value = 4) %>%
    mutate(
      hazard_ratio1 = formatC(hazard_ratio, format = "f", digits = 2),
      ci_low1       = formatC(ci_low, format = "f", digits = 2),
      ci_high1      = formatC(ci_high, format = "f", digits = 2),
      p_value       = ifelse(p_value < 0.001, "< 0.001", formatC(p_value, format = "f", digits = 3)),
      hr_ci         = paste0(hazard_ratio1, " (", ci_low1, ", ", ci_high1, ")")
    ) %>%
    mutate(variable = variable_name, model = model_name, group = group_name) %>%
    select(variable, model, group, hr_ci, p_value, hazard_ratio, ci_low, ci_high)
  
  # p for trend
  p_trend <- summary(model_trend)$coef[1, 5]
  p_trend <- ifelse(p_trend < 0.001, "< 0.001", formatC(p_trend, format = "f", digits = 3))
  
  trend_result <- tibble(
    variable = "P for trend",
    model = model_name,
    group = group_name,
    hr_ci = NA_character_,
    p_value = p_trend,
    hazard_ratio = NA_real_,
    ci_low = NA_real_,
    ci_high = NA_real_
  )
  
  # Events/Total
  count_df <- data %>%
    group_by(.data[[var]]) %>%
    summarise(
      total  = n(),
      events = sum(depression_status == 1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      total_fmt  = formatC(total, format = "d", big.mark = ","),
      events_fmt = formatC(events, format = "d", big.mark = ","),
      Events_Total = paste0(events_fmt, "/", total_fmt)
    ) %>%
    rename(variable = !!var)
  
  # 合并整理
  final_result <- model_result %>%
    mutate(variable = str_remove(variable, paste0("^", var))) %>%
    bind_rows(
      tibble(
        variable = ref_level,
        model = model_name,
        group = group_name,
        hr_ci = "Ref.",
        p_value = "Ref.",
        hazard_ratio = 1,
        ci_low = 1,
        ci_high = 1
      )
    ) %>%
    mutate(variable = factor(variable, levels = levels_order)) %>%
    arrange(variable) %>%
    bind_rows(trend_result) %>%
    left_join(count_df, by = "variable") %>%
    select(group, model, variable, Events_Total, hr_ci, p_value, hazard_ratio, ci_low, ci_high)
  
  return(final_result)
}


### -------------------- Step 5.1 berries --------------------
berries_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "berries_group_range",
  var_num = "berries_group_range_num",
  group_name = "Berries",
  ref_level = levels_berries_ordered[2],
  levels_order = levels_berries_ordered,
  model_name = "model2"
)

berries_model2_result

### -------------------- Step 5.2 citrus_fruits --------------------
citrus_fruits_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "citrus_fruits_group_range",
  var_num = "citrus_fruits_group_range_num",
  group_name = "Citrus fruits",
  ref_level = levels_citrus_fruits_ordered[2],
  levels_order = levels_citrus_fruits_ordered,
  model_name = "model2"
)

### -------------------- Step 5.3 other_fruits --------------------
other_fruits_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "other_fruits_group_range",
  var_num = "other_fruits_group_range_num",
  group_name = "Other fruits",
  ref_level = levels_other_fruits_ordered[2],
  levels_order = levels_other_fruits_ordered,
  model_name = "model2"
)

### -------------------- Step 5.4 green_leafy_veg --------------------
green_leafy_veg_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "green_leafy_veg_group_range",
  var_num = "green_leafy_veg_group_range_num",
  group_name = "Green leafy vegetables",
  ref_level = levels_green_leafy_veg_ordered[2],
  levels_order = levels_green_leafy_veg_ordered,
  model_name = "model2"
)

### -------------------- Step 5.5 red_orange_veg --------------------
red_orange_veg_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "red_orange_veg_group_range",
  var_num = "red_orange_veg_group_range_num",
  group_name = "Red/orange vegetables",
  ref_level = levels_red_orange_veg_ordered[2],
  levels_order = levels_red_orange_veg_ordered,
  model_name = "model2"
)

### -------------------- Step 5.6 other_veg --------------------
other_veg_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "other_veg_group_range",
  var_num = "other_veg_group_range_num",
  group_name = "Other vegetables",
  ref_level = levels_other_veg_ordered[2],
  levels_order = levels_other_veg_ordered,
  model_name = "model2"
)

### -------------------- Step 5.7 potatoes --------------------
potatoes_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "potatoes_group_range",
  var_num = "potatoes_group_range_num",
  group_name = "Potatoes",
  ref_level = levels_potatoes_ordered[2],
  levels_order = levels_potatoes_ordered,
  model_name = "model2"
)

### -------------------- Step 5.8 refined_grains --------------------
refined_grains_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "refined_grains_group_range",
  var_num = "refined_grains_group_range_num",
  group_name = "Refined grains",
  ref_level = levels_refined_grains_ordered[2],
  levels_order = levels_refined_grains_ordered,
  model_name = "model2"
)

### -------------------- Step 5.9 whole_grains --------------------
whole_grains_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "whole_grains_group_range",
  var_num = "whole_grains_group_range_num",
  group_name = "Whole grains",
  ref_level = levels_whole_grains_ordered[2],
  levels_order = levels_whole_grains_ordered,
  model_name = "model2"
)

### -------------------- Step 5.10 legumes --------------------
legumes_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "legumes_group_range",
  var_num = "legumes_group_range_num",
  group_name = "Legumes",
  ref_level = levels_legumes_ordered[2],
  levels_order = levels_legumes_ordered,
  model_name = "model2"
)


### -------------------- Step 5.11 nuts --------------------
nuts_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "nuts_group_range",
  var_num = "nuts_group_range_num",
  group_name = "Nuts",
  ref_level = levels_nuts_ordered[2],
  levels_order = levels_nuts_ordered,
  model_name = "model2"
)

### -------------------- Step 5.12 eggs --------------------
eggs_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "eggs_group_range",
  var_num = "eggs_group_range_num",
  group_name = "Eggs",
  ref_level = levels_eggs_ordered[2],
  levels_order = levels_eggs_ordered,
  model_name = "model2"
)

### -------------------- Step 5.13 high_fat_dairy --------------------
high_fat_dairy_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "high_fat_dairy_group_range",
  var_num = "high_fat_dairy_group_range_num",
  group_name = "High fat dairy",
  ref_level = levels_high_fat_dairy_ordered[2],
  levels_order = levels_high_fat_dairy_ordered,
  model_name = "model2"
)

### -------------------- Step 5.14 low_fat_dairy --------------------
low_fat_dairy_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "low_fat_dairy_group_range",
  var_num = "low_fat_dairy_group_range_num",
  group_name = "Low fat dairy",
  ref_level = levels_low_fat_dairy_ordered[2],
  levels_order = levels_low_fat_dairy_ordered,
  model_name = "model2"
)

### -------------------- Step 5.15 red_meats --------------------
red_meats_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "red_meats_group_range",
  var_num = "red_meats_group_range_num",
  group_name = "Red meats",
  ref_level = levels_red_meats_ordered[2],
  levels_order = levels_red_meats_ordered,
  model_name = "model2"
)

### -------------------- Step 5.16 processed_meats --------------------
processed_meats_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "processed_meats_group_range",
  var_num = "processed_meats_group_range_num",
  group_name = "Processed meats",
  ref_level = levels_processed_meats_ordered[2],
  levels_order = levels_processed_meats_ordered,
  model_name = "model2"
)

### -------------------- Step 5.17 poultry --------------------
poultry_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "poultry_group_range",
  var_num = "poultry_group_range_num",
  group_name = "Poultry",
  ref_level = levels_poultry_ordered[2],
  levels_order = levels_poultry_ordered,
  model_name = "model2"
)

### -------------------- Step 5.18 fish_seafood --------------------
fish_seafood_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "fish_seafood_group_range",
  var_num = "fish_seafood_group_range_num",
  group_name = "Fish and seafood",
  ref_level = levels_fish_seafood_ordered[2],
  levels_order = levels_fish_seafood_ordered,
  model_name = "model2"
)

### -------------------- Step 5.19 organ_meats --------------------
organ_meats_model2_result <- run_food_analysis_two_level_model2(
  data = ukb_data_depression,
  var = "organ_meats_group_range",
  var_num = "organ_meats_group_range_num",
  group_name = "Organ meats",
  ref_level = levels_organ_meats_ordered[2],
  variable_name = levels_organ_meats_ordered[1],
  levels_order = levels_organ_meats_ordered,
  model_name = "model2"
)

### -------------------- Step 5.20 butter --------------------
butter_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "butter_group_range",
  var_num = "butter_group_range_num",
  group_name = "Butter",
  ref_level = levels_butter_ordered[2],
  levels_order = levels_butter_ordered,
  model_name = "model2"
)


### -------------------- Step 5.21 margarine --------------------
margarine_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "margarine_group_range",
  var_num = "margarine_group_range_num",
  group_name = "Margarine",
  ref_level = levels_margarine_ordered[2],
  levels_order = levels_margarine_ordered,
  model_name = "model2"
)

### -------------------- Step 5.22 olive_oil --------------------
olive_oil_model2_result <- run_food_analysis_two_level_model2(
  data = ukb_data_depression,
  var = "olive_oil_group_range",
  var_num = "olive_oil_group_range_num",
  group_name = "Olive oil",
  ref_level = levels_olive_oil_ordered[2],
  variable_name = levels_olive_oil_ordered[1],
  levels_order = levels_olive_oil_ordered,
  model_name = "model2"
)

### -------------------- Step 5.23 other_oil --------------------
other_oil_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "other_oil_group_range",
  var_num = "other_oil_group_range_num",
  group_name = "Other oil",
  ref_level = levels_other_oil_ordered[2],
  levels_order = levels_other_oil_ordered,
  model_name = "model2"
)

### -------------------- Step 5.24 beer --------------------
beer_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "beer_group_range",
  var_num = "beer_group_range_num",
  group_name = "Beer",
  ref_level = levels_beer_ordered[2],
  levels_order = levels_beer_ordered,
  model_name = "model2"
)

### -------------------- Step 5.25 coffee --------------------
coffee_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "coffee_group_range",
  var_num = "coffee_group_range_num",
  group_name = "Coffee",
  ref_level = levels_coffee_ordered[2],
  levels_order = levels_coffee_ordered,
  model_name = "model2"
)

### -------------------- Step 5.26 fruit_juices --------------------
fruit_juices_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "fruit_juices_group_range",
  var_num = "fruit_juices_group_range_num",
  group_name = "Fruit juices",
  ref_level = levels_fruit_juices_ordered[2],
  levels_order = levels_fruit_juices_ordered,
  model_name = "model2"
)

### -------------------- Step 5.27 liquor --------------------
liquor_model2_result <- run_food_analysis_two_level_model2(
  data = ukb_data_depression,
  var = "liquor_group_range",
  var_num = "liquor_group_range_num",
  group_name = "Liquor",
  ref_level = levels_liquor_ordered[2],
  variable_name = levels_liquor_ordered[1],
  levels_order = levels_liquor_ordered,
  model_name = "model2"
)

### -------------------- Step 5.28 sweetened_bev --------------------
sweetened_bev_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "sweetened_bev_group_range",
  var_num = "sweetened_bev_group_range_num",
  group_name = "Sweetened beverages",
  ref_level = levels_sweetened_bev_ordered[2],
  levels_order = levels_sweetened_bev_ordered,
  model_name = "model2"
)

### -------------------- Step 5.29 tea --------------------
tea_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "tea_group_range",
  var_num = "tea_group_range_num",
  group_name = "Tea",
  ref_level = levels_tea_ordered[2],
  levels_order = levels_tea_ordered,
  model_name = "model2"
)

### -------------------- Step 5.30 water --------------------
water_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "water_group_range",
  var_num = "water_group_range_num",
  group_name = "Water",
  ref_level = levels_water_ordered[2],
  levels_order = levels_water_ordered,
  model_name = "model2"
)

### -------------------- Step 5.31 wine --------------------
wine_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "wine_group_range",
  var_num = "wine_group_range_num",
  group_name = "Wine",
  ref_level = levels_wine_ordered[2],
  levels_order = levels_wine_ordered,
  model_name = "model2"
)

### -------------------- Step 5.32 pizza --------------------
pizza_model2_result <- run_food_analysis_two_level_model2(
  data = ukb_data_depression,
  var = "pizza_group_range",
  var_num = "pizza_group_range_num",
  group_name = "Pizza",
  ref_level = levels_pizza_ordered[2],
  variable_name = levels_pizza_ordered[1],
  levels_order = levels_pizza_ordered,
  model_name = "model2"
)


### -------------------- Step 5.33 snacks_pastries --------------------
snacks_pastries_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "snacks_pastries_group_range",
  var_num = "snacks_pastries_group_range_num",
  group_name = "Snacks and pastries",
  ref_level = levels_snacks_pastries_ordered[2],
  levels_order = levels_snacks_pastries_ordered,
  model_name = "model2"
)

### -------------------- Step 5.34 fried_fast_foods --------------------
fried_fast_foods_model2_result <- run_food_analysis_model2(
  data = ukb_data_depression,
  var = "fried_fast_foods_group_range",
  var_num = "fried_fast_foods_group_range_num",
  group_name = "Fried and fast foods",
  ref_level = levels_fried_fast_foods_ordered[2],
  levels_order = levels_fried_fast_foods_ordered,
  model_name = "model2"
)

### -------------------- Step 5.35 results combination --------------------
model2_final_result <- bind_rows(
  berries_model2_result,
  citrus_fruits_model2_result,
  other_fruits_model2_result,
  green_leafy_veg_model2_result,
  red_orange_veg_model2_result,
  other_veg_model2_result,
  potatoes_model2_result,
  refined_grains_model2_result,
  whole_grains_model2_result,
  legumes_model2_result,
  nuts_model2_result,
  eggs_model2_result,
  high_fat_dairy_model2_result,
  low_fat_dairy_model2_result,
  red_meats_model2_result,
  processed_meats_model2_result,
  poultry_model2_result,
  fish_seafood_model2_result,
  organ_meats_model2_result,
  butter_model2_result,
  margarine_model2_result,
  olive_oil_model2_result,
  other_oil_model2_result,
  beer_model2_result,
  coffee_model2_result,
  fruit_juices_model2_result,
  liquor_model2_result,
  sweetened_bev_model2_result,
  tea_model2_result,
  water_model2_result,
  wine_model2_result,
  pizza_model2_result,
  snacks_pastries_model2_result,
  fried_fast_foods_model2_result
) %>%
  # 仅保留食物的第一行
  mutate(group = if_else(duplicated(group), NA_character_, group))


## -------------------- Step 6 数据导出及森林图绘制 --------------------
### -------------------- Step 6.1 数据导出 --------------------
### -------------------- Step 6.1.1 Model 1 --------------------
write.csv(model1_final_result, file = "./results/Step_03/Step_03_1_2/food_group_model1_results.csv", row.names = FALSE)

### -------------------- Step 6.1.2 Model 1 sig food group --------------------
model1_final_result_sig <- model1_final_result %>%
  # 先把 p_value 转成数值（Ref. 和 NA 会变成 NA）
  mutate(p_value_num = suppressWarnings(as.numeric(p_value))) %>%
  group_by(group) %>%
  # 保留该组中任意一行 p < 0.05 的所有行
  filter(any(p_value_num < 0.05 & !is.na(hazard_ratio), na.rm = TRUE)) %>%
  ungroup()

length(unique(model1_final_result_sig$group))

# 保存结果
write.csv(model1_final_result_sig, file = "./results/Step_03/Step_03_1_2/food_group_model1_results_sig.csv", row.names = FALSE)

### -------------------- Step 6.1.3 Model 2 --------------------
write.csv(model2_final_result, file = "./results/Step_03/Step_03_1_2/food_group_model2_results.csv", row.names = FALSE)

### -------------------- Step 6.1.4 Model 2 sig food group --------------------
model2_final_result_sig <- model2_final_result %>%
  # 先把 p_value 转成数值（Ref. 和 NA 会变成 NA）
  mutate(p_value_num = suppressWarnings(as.numeric(p_value))) %>%
  group_by(group) %>%
  # 保留该组中任意一行 p < 0.05 的所有行
  filter(any(p_value_num < 0.05 & !is.na(hazard_ratio), na.rm = TRUE)) %>%
  ungroup()

length(unique(model2_final_result_sig$group))
# [1] 10

# 保存结果
write.csv(model2_final_result_sig, file = "./results/Step_03/Step_03_1_2/food_group_model2_results_sig.csv", row.names = FALSE)


### -------------------- Step 6.2 forestplot --------------------
mycolors <- c4a("friendly13")

### -------------------- Step 6.2.1 Model 1 --------------------
forest_model1_final_result <- model1_final_result

# 根据forestplot包生成颜色的要求，先生成备用数据，并删除缺失hazard_ratio
model_col_number <- forest_model1_final_result %>%
  filter(!is.na(hazard_ratio))

# 把 p_value 转成数值
model_col_number$p_value_num <- suppressWarnings(as.numeric(model_col_number$p_value))

# 找出显著行的行号（p<0.05 且 hazard_ratio 非 NA）
sig_rows <- which(
  !is.na(model_col_number$p_value_num) &
    model_col_number$p_value_num < 0.05 &
    !is.na(model_col_number$hazard_ratio)
)

sig_rows

# 定义 fn
fn <- local({
  i <- 0
  function(..., clr.line, clr.marker){
    i <<- i + 1
    if(i %in% sig_rows){
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[1], clr.marker = mycolors[1])
    } else {
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[3], clr.marker = mycolors[3])
    }
  }
})


# 查看数据格式
colnames(forest_model1_final_result)
head(forest_model1_final_result)


# 数据标签准备
tabletext_HR <- cbind(c("Food Groups", forest_model1_final_result$group),
                      c("Consumption Level", forest_model1_final_result$variable),
                      c("Events/Total", forest_model1_final_result$Events_Total),
                      c("HR (95% CI)", forest_model1_final_result$hr_ci),
                      c("P value", forest_model1_final_result$p_value))

# 绘图
model1_forestplot <- forestplot(
  labeltext = tabletext_HR,
  graph.pos = 5,
  fn.ci_norm = fn, # g更改颜色用fn方案
  boxsize = 0.2,
  mean = c(NA, forest_model1_final_result$hazard_ratio),
  lower = c(NA, forest_model1_final_result$ci_low),
  upper = c(NA, forest_model1_final_result$ci_high),
  xlog = T,
  col = fpColors(zero = "black"),
  
  #-------------森林图细节
  zero = 1, #设置无效线参照HR值1
  graphwidth = unit(0.10,"npc"),
  lty.zero = 3, # 无效线线条类型
  lwd.zero = 1.5, # 无效线宽度
  
  #----------坐标轴设置
  xlab="Hazard ratio (95% CI)",#X轴标签
  lwd.xaxis = 1.5, #X轴线宽
  # clip=c(0.4,8),#X轴范围
  xticks = c(exp(-log(1.5)), 1, 1.5)
  # ci.vertices = TRUE,
  # ci.vertices.height = 0.05
)

# model1_forestplot

# 导出图片
pdf(file = "./results/Step_03/Step_03_1_2/food_group_model1_forestplot.pdf", width = 15, height = 35)
model1_forestplot
dev.off()


### -------------------- Step 6.2.2 Model 1 sig food group --------------------
forest_model1_final_result <- model1_final_result_sig

# 根据forestplot包生成颜色的要求，先生成备用数据，并删除缺失hazard_ratio
model_col_number <- forest_model1_final_result %>%
  filter(!is.na(hazard_ratio))

# 把 p_value 转成数值
model_col_number$p_value_num <- suppressWarnings(as.numeric(model_col_number$p_value))

# 找出显著行的行号（p<0.05 且 hazard_ratio 非 NA）
sig_rows <- which(
  !is.na(model_col_number$p_value_num) &
    model_col_number$p_value_num < 0.05 &
    !is.na(model_col_number$hazard_ratio)
)

sig_rows

# 定义 fn
fn <- local({
  i <- 0
  function(..., clr.line, clr.marker){
    i <<- i + 1
    if(i %in% sig_rows){
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[1], clr.marker = mycolors[1])
    } else {
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[3], clr.marker = mycolors[3])
    }
  }
})


# 查看数据格式
colnames(forest_model1_final_result)
head(forest_model1_final_result)


# 数据标签准备
tabletext_HR <- cbind(c("Food Groups", forest_model1_final_result$group),
                      c("Consumption Level", forest_model1_final_result$variable),
                      c("Events/Total", forest_model1_final_result$Events_Total),
                      c("HR (95% CI)", forest_model1_final_result$hr_ci),
                      c("P value", forest_model1_final_result$p_value))

# 绘图
model1_forestplot <- forestplot(
  labeltext = tabletext_HR,
  graph.pos = 5,
  fn.ci_norm = fn, # g更改颜色用fn方案
  boxsize = 0.2,
  mean = c(NA, forest_model1_final_result$hazard_ratio),
  lower = c(NA, forest_model1_final_result$ci_low),
  upper = c(NA, forest_model1_final_result$ci_high),
  xlog = T,
  col = fpColors(zero = "black"),
  
  #-------------森林图细节
  zero = 1, #设置无效线参照HR值1
  graphwidth = unit(0.10,"npc"),
  lty.zero = 3, # 无效线线条类型
  lwd.zero = 1.5, # 无效线宽度
  
  #----------坐标轴设置
  xlab="Hazard ratio (95% CI)",#X轴标签
  lwd.xaxis = 1.5, #X轴线宽
  # clip=c(0.4,8),#X轴范围
  xticks = c(exp(-log(1.5)), 1, 1.5)
  # ci.vertices = TRUE,
  # ci.vertices.height = 0.05
)

# model1_forestplot

# 导出图片
pdf(file = "./results/Step_03/Step_03_1_2/food_group_model1_forestplot_sig.pdf", width = 15, height = 20)
model1_forestplot
dev.off()

### -------------------- Step 6.2.3 Model 2 --------------------
forest_model2_final_result <- model2_final_result

# 根据forestplot包生成颜色的要求，先生成备用数据，并删除缺失hazard_ratio
model_col_number <- forest_model2_final_result %>%
  filter(!is.na(hazard_ratio))

# 把 p_value 转成数值
model_col_number$p_value_num <- suppressWarnings(as.numeric(model_col_number$p_value))

# 找出显著行的行号（p<0.05 且 hazard_ratio 非 NA）
sig_rows <- which(
  !is.na(model_col_number$p_value_num) &
    model_col_number$p_value_num < 0.05 &
    !is.na(model_col_number$hazard_ratio)
)

sig_rows

# 定义 fn
fn <- local({
  i <- 0
  function(..., clr.line, clr.marker){
    i <<- i + 1
    if(i %in% sig_rows){
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[1], clr.marker = mycolors[1])
    } else {
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[3], clr.marker = mycolors[3])
    }
  }
})


# 查看数据格式
colnames(forest_model2_final_result)
head(forest_model2_final_result)


# 数据标签准备
tabletext_HR <- cbind(c("Food Groups", forest_model2_final_result$group),
                      c("Consumption Level", forest_model2_final_result$variable),
                      c("Events/Total", forest_model2_final_result$Events_Total),
                      c("HR (95% CI)", forest_model2_final_result$hr_ci),
                      c("P value", forest_model2_final_result$p_value))

# 绘图
model2_forestplot <- forestplot(
  labeltext = tabletext_HR,
  graph.pos = 5,
  fn.ci_norm = fn, # g更改颜色用fn方案
  boxsize = 0.2,
  mean = c(NA, forest_model2_final_result$hazard_ratio),
  lower = c(NA, forest_model2_final_result$ci_low),
  upper = c(NA, forest_model2_final_result$ci_high),
  xlog = T,
  col = fpColors(zero = "black"),
  
  #-------------森林图细节
  zero = 1, #设置无效线参照HR值1
  graphwidth = unit(0.10,"npc"),
  lty.zero = 3, # 无效线线条类型
  lwd.zero = 1.5, # 无效线宽度
  
  #----------坐标轴设置
  xlab="Hazard ratio (95% CI)",#X轴标签
  lwd.xaxis = 1.5, #X轴线宽
  # clip=c(0.4,8),#X轴范围
  xticks = c(exp(-log(1.5)), 1, 1.5)
  # ci.vertices = TRUE,
  # ci.vertices.height = 0.05
)

# model2_forestplot

# 导出图片
pdf(file = "./results/Step_03/Step_03_1_2/food_group_model2_forestplot.pdf", width = 15, height = 16)
model2_forestplot
dev.off()


### -------------------- Step 6.2.4 Model 2 sig food group --------------------
forest_model2_final_result <- model2_final_result_sig

# 根据forestplot包生成颜色的要求，先生成备用数据，并删除缺失hazard_ratio
model_col_number <- forest_model2_final_result %>%
  filter(!is.na(hazard_ratio))

# 把 p_value 转成数值
model_col_number$p_value_num <- suppressWarnings(as.numeric(model_col_number$p_value))

# 找出显著行的行号（p<0.05 且 hazard_ratio 非 NA）
sig_rows <- which(
  !is.na(model_col_number$p_value_num) &
    model_col_number$p_value_num < 0.05 &
    !is.na(model_col_number$hazard_ratio)
)

sig_rows

# 定义 fn
fn <- local({
  i <- 0
  function(..., clr.line, clr.marker){
    i <<- i + 1
    if(i %in% sig_rows){
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[1], clr.marker = mycolors[1])
    } else {
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[3], clr.marker = mycolors[3])
    }
  }
})


# 查看数据格式
colnames(forest_model2_final_result)
head(forest_model2_final_result)


# 数据标签准备
tabletext_HR <- cbind(c("Food Groups", forest_model2_final_result$group),
                      c("Consumption Level", forest_model2_final_result$variable),
                      c("Events/Total", forest_model2_final_result$Events_Total),
                      c("HR (95% CI)", forest_model2_final_result$hr_ci),
                      c("P value", forest_model2_final_result$p_value))

# 绘图
model2_forestplot <- forestplot(
  labeltext = tabletext_HR,
  graph.pos = 5,
  fn.ci_norm = fn, # g更改颜色用fn方案
  boxsize = 0.2,
  mean = c(NA, forest_model2_final_result$hazard_ratio),
  lower = c(NA, forest_model2_final_result$ci_low),
  upper = c(NA, forest_model2_final_result$ci_high),
  xlog = T,
  col = fpColors(zero = "black"),
  
  #-------------森林图细节
  zero = 1, #设置无效线参照HR值1
  graphwidth = unit(0.10,"npc"),
  lty.zero = 3, # 无效线线条类型
  lwd.zero = 1.5, # 无效线宽度
  
  #----------坐标轴设置
  xlab="Hazard ratio (95% CI)",#X轴标签
  lwd.xaxis = 1.5, #X轴线宽
  # clip=c(0.4,8),#X轴范围
  xticks = c(exp(-log(1.5)), 1, 1.5)
  # ci.vertices = TRUE,
  # ci.vertices.height = 0.05
)

# model2_forestplot

# 导出图片
pdf(file = "./results/Step_03/Step_03_1_2/food_group_model2_forestplot_sig.pdf", width = 15, height = 16)
model2_forestplot
dev.off()


### -------------------- Step 6.2.5 Model 2 上半部分 --------------------
model2_final_result_84 <- model2_final_result %>%
  slice(1:84)

forest_model2_final_result <- model2_final_result_84

# 根据forestplot包生成颜色的要求，先生成备用数据，并删除缺失hazard_ratio
model_col_number <- forest_model2_final_result %>%
  filter(!is.na(hazard_ratio))

# 把 p_value 转成数值
model_col_number$p_value_num <- suppressWarnings(as.numeric(model_col_number$p_value))

# 找出显著行的行号（p<0.05 且 hazard_ratio 非 NA）
sig_rows <- which(
  !is.na(model_col_number$p_value_num) &
    model_col_number$p_value_num < 0.05 &
    !is.na(model_col_number$hazard_ratio)
)

sig_rows

# 定义 fn
fn <- local({
  i <- 0
  function(..., clr.line, clr.marker){
    i <<- i + 1
    if(i %in% sig_rows){
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[1], clr.marker = mycolors[1])
    } else {
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[3], clr.marker = mycolors[3])
    }
  }
})


# 查看数据格式
colnames(forest_model2_final_result)
head(forest_model2_final_result)


# 数据标签准备
tabletext_HR <- cbind(c("Food Groups", forest_model2_final_result$group),
                      c("Consumption Level", forest_model2_final_result$variable),
                      c("Events/Total", forest_model2_final_result$Events_Total),
                      c("HR (95% CI)", forest_model2_final_result$hr_ci),
                      c("P value", forest_model2_final_result$p_value))

# 绘图
model2_forestplot <- forestplot(
  labeltext = tabletext_HR,
  graph.pos = 5,
  fn.ci_norm = fn, # g更改颜色用fn方案
  boxsize = 0.2,
  mean = c(NA, forest_model2_final_result$hazard_ratio),
  lower = c(NA, forest_model2_final_result$ci_low),
  upper = c(NA, forest_model2_final_result$ci_high),
  xlog = T,
  col = fpColors(zero = "black"),
  
  #-------------森林图细节
  zero = 1, #设置无效线参照HR值1
  graphwidth = unit(0.10,"npc"),
  lty.zero = 3, # 无效线线条类型
  lwd.zero = 1.5, # 无效线宽度
  
  #----------坐标轴设置
  xlab="Hazard ratio (95% CI)",#X轴标签
  lwd.xaxis = 1.5, #X轴线宽
  # clip=c(0.4,8),#X轴范围
  xticks = c(exp(-log(1.5)), 1, 1.5),
  
  # ci.vertices = TRUE,
  # ci.vertices.height = 0.05
  # -------- 字体设置
  txt_gp = fpTxtGp(
    label = gpar(cex = 1.1),   # 左侧标签 fontface = "bold",
    ticks = gpar(cex = 0.8),   # 坐标轴刻度
    xlab  = gpar(cex = 0.9),   # X轴标题 
    # title = gpar(fontface = "bold", cex = 1.4)  # 图标题（如果有）
  )
)
# model2_forestplot

# 导出图片
pdf(file = "./results/Step_03/Step_03_1_2/food_group_model2_forestplot_84.pdf", width = 15, height = 20)
model2_forestplot
dev.off()


### -------------------- Step 6.2.6 Model 2 下半部分 --------------------
model2_final_result_170 <- model2_final_result %>%
  slice(85:170)

forest_model2_final_result <- model2_final_result_170

# 根据forestplot包生成颜色的要求，先生成备用数据，并删除缺失hazard_ratio
model_col_number <- forest_model2_final_result %>%
  filter(!is.na(hazard_ratio))

# 把 p_value 转成数值
model_col_number$p_value_num <- suppressWarnings(as.numeric(model_col_number$p_value))

# 找出显著行的行号（p<0.05 且 hazard_ratio 非 NA）
sig_rows <- which(
  !is.na(model_col_number$p_value_num) &
    model_col_number$p_value_num < 0.05 &
    !is.na(model_col_number$hazard_ratio)
)

sig_rows

# 定义 fn
fn <- local({
  i <- 0
  function(..., clr.line, clr.marker){
    i <<- i + 1
    if(i %in% sig_rows){
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[1], clr.marker = mycolors[1])
    } else {
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[3], clr.marker = mycolors[3])
    }
  }
})


# 查看数据格式
colnames(forest_model2_final_result)
head(forest_model2_final_result)


# 数据标签准备
tabletext_HR <- cbind(c("Food Groups", forest_model2_final_result$group),
                      c("Consumption Level", forest_model2_final_result$variable),
                      c("Events/Total", forest_model2_final_result$Events_Total),
                      c("HR (95% CI)", forest_model2_final_result$hr_ci),
                      c("P value", forest_model2_final_result$p_value))

# 绘图
model2_forestplot <- forestplot(
  labeltext = tabletext_HR,
  graph.pos = 5,
  fn.ci_norm = fn, # g更改颜色用fn方案
  boxsize = 0.2,
  mean = c(NA, forest_model2_final_result$hazard_ratio),
  lower = c(NA, forest_model2_final_result$ci_low),
  upper = c(NA, forest_model2_final_result$ci_high),
  xlog = T,
  col = fpColors(zero = "black"),
  
  #-------------森林图细节
  zero = 1, #设置无效线参照HR值1
  graphwidth = unit(0.10,"npc"),
  lty.zero = 3, # 无效线线条类型
  lwd.zero = 1.5, # 无效线宽度
  
  #----------坐标轴设置
  xlab="Hazard ratio (95% CI)",#X轴标签
  lwd.xaxis = 1.5, #X轴线宽
  # clip=c(0.4,8),#X轴范围
  xticks = c(exp(-log(1.5)), 1, 1.5),
  
  # ci.vertices = TRUE,
  # ci.vertices.height = 0.05
  # -------- 字体设置
  txt_gp = fpTxtGp(
    label = gpar(cex = 1.1),   # 左侧标签 fontface = "bold",
    ticks = gpar(cex = 0.8),   # 坐标轴刻度
    xlab  = gpar(cex = 0.9),   # X轴标题 
    # title = gpar(fontface = "bold", cex = 1.4)  # 图标题（如果有）
  )
)
# model2_forestplot

# 导出图片
pdf(file = "./results/Step_03/Step_03_1_2/food_group_model2_forestplot_170.pdf", width = 15, height = 20)
model2_forestplot
dev.off()

### -------------------- Step 6.2.7 Model 1 上半部分 --------------------
model1_final_result_84 <- model1_final_result %>%
  slice(1:84)

forest_model1_final_result <- model1_final_result_84

# 根据forestplot包生成颜色的要求，先生成备用数据，并删除缺失hazard_ratio
model_col_number <- forest_model1_final_result %>%
  filter(!is.na(hazard_ratio))

# 把 p_value 转成数值
model_col_number$p_value_num <- suppressWarnings(as.numeric(model_col_number$p_value))

# 找出显著行的行号（p<0.05 且 hazard_ratio 非 NA）
sig_rows <- which(
  !is.na(model_col_number$p_value_num) &
    model_col_number$p_value_num < 0.05 &
    !is.na(model_col_number$hazard_ratio)
)

sig_rows

# 定义 fn
fn <- local({
  i <- 0
  function(..., clr.line, clr.marker){
    i <<- i + 1
    if(i %in% sig_rows){
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[1], clr.marker = mycolors[1])
    } else {
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[3], clr.marker = mycolors[3])
    }
  }
})


# 查看数据格式
colnames(forest_model1_final_result)
head(forest_model1_final_result)


# 数据标签准备
tabletext_HR <- cbind(c("Food Groups", forest_model1_final_result$group),
                      c("Consumption Level", forest_model1_final_result$variable),
                      c("Events/Total", forest_model1_final_result$Events_Total),
                      c("HR (95% CI)", forest_model1_final_result$hr_ci),
                      c("P value", forest_model1_final_result$p_value))

# 绘图
model1_forestplot <- forestplot(
  labeltext = tabletext_HR,
  graph.pos = 5,
  fn.ci_norm = fn, # g更改颜色用fn方案
  boxsize = 0.2,
  mean = c(NA, forest_model1_final_result$hazard_ratio),
  lower = c(NA, forest_model1_final_result$ci_low),
  upper = c(NA, forest_model1_final_result$ci_high),
  xlog = T,
  col = fpColors(zero = "black"),
  
  #-------------森林图细节
  zero = 1, #设置无效线参照HR值1
  graphwidth = unit(0.10,"npc"),
  lty.zero = 3, # 无效线线条类型
  lwd.zero = 1.5, # 无效线宽度
  
  #----------坐标轴设置
  xlab="Hazard ratio (95% CI)",#X轴标签
  lwd.xaxis = 1.5, #X轴线宽
  # clip=c(0.4,8),#X轴范围
  xticks = c(exp(-log(1.5)), 1, 1.5),
  
  # ci.vertices = TRUE,
  # ci.vertices.height = 0.05
  # -------- 字体设置
  txt_gp = fpTxtGp(
    label = gpar(cex = 1.1),   # 左侧标签 fontface = "bold",
    ticks = gpar(cex = 0.8),   # 坐标轴刻度
    xlab  = gpar(cex = 0.9),   # X轴标题 
    # title = gpar(fontface = "bold", cex = 1.4)  # 图标题（如果有）
  )
)
# model1_forestplot

# 导出图片
pdf(file = "./results/Step_03/Step_03_1_2/food_group_model1_forestplot_84.pdf", width = 15, height = 20)
model1_forestplot
dev.off()


### -------------------- Step 6.2.8 Model 1 下半部分 --------------------


model1_final_result_170 <- model1_final_result %>%
  slice(85:170)

forest_model1_final_result <- model1_final_result_170

# 根据forestplot包生成颜色的要求，先生成备用数据，并删除缺失hazard_ratio
model_col_number <- forest_model1_final_result %>%
  filter(!is.na(hazard_ratio))

# 把 p_value 转成数值
model_col_number$p_value_num <- suppressWarnings(as.numeric(model_col_number$p_value))

# 找出显著行的行号（p<0.05 且 hazard_ratio 非 NA）
sig_rows <- which(
  !is.na(model_col_number$p_value_num) &
    model_col_number$p_value_num < 0.05 &
    !is.na(model_col_number$hazard_ratio)
)

sig_rows

# 定义 fn
fn <- local({
  i <- 0
  function(..., clr.line, clr.marker){
    i <<- i + 1
    if(i %in% sig_rows){
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[1], clr.marker = mycolors[1])
    } else {
      fpDrawCircleCI(..., lwd = 1.5, clr.line = mycolors[3], clr.marker = mycolors[3])
    }
  }
})


# 查看数据格式
colnames(forest_model1_final_result)
head(forest_model1_final_result)


# 数据标签准备
tabletext_HR <- cbind(c("Food Groups", forest_model1_final_result$group),
                      c("Consumption Level", forest_model1_final_result$variable),
                      c("Events/Total", forest_model1_final_result$Events_Total),
                      c("HR (95% CI)", forest_model1_final_result$hr_ci),
                      c("P value", forest_model1_final_result$p_value))

# 绘图
model1_forestplot <- forestplot(
  labeltext = tabletext_HR,
  graph.pos = 5,
  fn.ci_norm = fn, # g更改颜色用fn方案
  boxsize = 0.2,
  mean = c(NA, forest_model1_final_result$hazard_ratio),
  lower = c(NA, forest_model1_final_result$ci_low),
  upper = c(NA, forest_model1_final_result$ci_high),
  xlog = T,
  col = fpColors(zero = "black"),
  
  #-------------森林图细节
  zero = 1, #设置无效线参照HR值1
  graphwidth = unit(0.10,"npc"),
  lty.zero = 3, # 无效线线条类型
  lwd.zero = 1.5, # 无效线宽度
  
  #----------坐标轴设置
  xlab="Hazard ratio (95% CI)",#X轴标签
  lwd.xaxis = 1.5, #X轴线宽
  # clip=c(0.4,8),#X轴范围
  xticks = c(exp(-log(1.5)), 1, 1.5),
  
  # ci.vertices = TRUE,
  # ci.vertices.height = 0.05
  # -------- 字体设置
  txt_gp = fpTxtGp(
    label = gpar(cex = 1.1),   # 左侧标签 fontface = "bold",
    ticks = gpar(cex = 0.8),   # 坐标轴刻度
    xlab  = gpar(cex = 0.9),   # X轴标题 
    # title = gpar(fontface = "bold", cex = 1.4)  # 图标题（如果有）
  )
)
# model1_forestplot

# 导出图片
pdf(file = "./results/Step_03/Step_03_1_2/food_group_model1_forestplot_170.pdf", width = 15, height = 20)
model1_forestplot
dev.off()
